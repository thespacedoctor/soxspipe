"""A science recipe rectifies its extraction, merges it at the final joins and writes it last (DY-2367).

The recipe is a test double that holds what the mixin reads from its host. The transformer is the real
``image_transformer`` on the synthetic two-order map of ``_full_slit_scene``.
"""

from __future__ import annotations

import logging
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import pandas as pd
import pytest
from astropy import units as u
from astropy.io import fits
from astropy.nddata import CCDData, StdDevUncertainty

from soxspipe.commonutils import keyword_lookup
from soxspipe.commonutils.barycentric_correction import barycentric_correction
from soxspipe.commonutils.log_levels import RECIPE_LOG_LEVEL
from soxspipe.commonutils.order_blaze_curves import order_curve
from soxspipe.commonutils.phase3_spectrum import CALIBRATED_FLUX_UNIT, COUNTS_UNIT
from soxspipe.commonutils.qual_bits import QUAL_NO_DATA, QUAL_STACK_REJECTED
from soxspipe.commonutils.rectified_frame import (
    RectifiedCalibration,
    RectifiedExtraction,
    build_full_slit_transformer,
    rectify_orders,
)
from soxspipe.commonutils.slit_illumination_offsets import NO_OFFSET, SOURCE_MEASURED, resolved_offset
from soxspipe.commonutils.stack_counts import StackCounts
from soxspipe.commonutils.trace_slit_offsets import MIN_TRACE_SAMPLES
from soxspipe.recipes.rectified_2d_output import rectified_2d_output
from tests.factories import pipeline_settings
from tests.factories.flux_calibration import EXPOSURE_TIME, write_response
from tests.unit._full_slit_scene import (
    DETECTOR_COLUMNS,
    DETECTOR_PARAMS,
    DETECTOR_ROWS,
    frame_arrays,
    install_synthetic_map,
)

pytestmark = pytest.mark.unit

STEM = "20260112T012345_NIR_1_STARE_OBJ_SLIT1_0_SOXS_SN2026abc"
JOINS = {"11-10": 550.0}
LOG_STEP_KMS = 17.83


class _Recipe(rectified_2d_output):
    """The attributes of a recipe that the 2D mixin reads, with the sky-subtraction and barycentre state of a run."""

    def __init__(
        self, tmpPath: Path, log: Any, *, isScience: bool = True, isNoStack: bool = False, arm: str = "NIR"
    ) -> None:
        self.log = log
        self.arm = arm
        self.settings = {**pipeline_settings(tmpPath), "no-stack": isNoStack}
        self.kw = keyword_lookup(log=log, settings=self.settings).get
        self.detectorParams = {"log-wavelength-step-kms": LOG_STEP_KMS}
        self.productDir = str(tmpPath)
        self.filenameTemplate = f"{STEM}.fits"
        self.products: list[dict[str, Any]] = []
        self.barycentricCorrection = None
        self._isScience = isScience
        self.qc = pd.DataFrame()
        self.recipeName = "soxs-stare"
        self.dateObs = "2026-01-12T01:23:45"
        self.workspaceRootPath = str(tmpPath)
        self.currentSession = "base"

    def _is_science_spectrum(self) -> bool:
        return self._isScience

    def _stacking_override_requested(self) -> bool:
        return bool(self.settings["no-stack"])

    def add_product(self, **row: Any) -> None:
        self.products.append(row)


@pytest.fixture
def synthetic_map(log: object, monkeypatch: pytest.MonkeyPatch) -> None:
    """Patch the dispersion-map reads so that the recipe's transformer runs on the synthetic map."""
    install_synthetic_map(monkeypatch, lambda: DETECTOR_PARAMS)


def _extractor(clipRejectMask: np.ndarray | None = None, telluricCorrection: Any = None) -> SimpleNamespace:
    """Return what the recipe reads from the extractor: the trace table, the map paths, the shifts and the clip."""
    return SimpleNamespace(
        orderPixelTable=pd.DataFrame({"order": [10, 11]}),
        twoDMapPath="map.fits",
        dispersionMap="coefficients.fits",
        skyShiftsNm={10: 0.125},
        skyCorrections=None,
        telluricCorrection=telluricCorrection,
        clipRejectMask=clipRejectMask,
    )


def test_the_telluric_correction_of_the_extraction_moves_the_wavelengths_of_the_2d_orders(
    tmp_path, log, synthetic_map
) -> None:
    # ARRANGE: AN OFFSET OF 2 PX, WHICH THE 1D EXTRACTION REMOVED, TIMES THE PIXEL SCALE OF EACH COLUMN (DY-2462)
    from soxspipe.commonutils.telluric_correction import telluric_correction

    recipe = _Recipe(tmp_path, log)
    plain = recipe._rectify_extraction(_extractor(), _frame())

    # ACT
    corrected = recipe._rectify_extraction(_extractor(telluricCorrection=telluric_correction(2.0, 0.1)), _frame())

    # ASSERT
    for order in (10, 11):
        before = plain.skySubtracted[order].wavelength
        scale = np.abs(np.gradient(before))
        np.testing.assert_allclose(corrected.skySubtracted[order].wavelength, before - 2.0 * scale, atol=1e-9)


def _frame(level: float = 7.0) -> CCDData:
    shape = (DETECTOR_ROWS, DETECTOR_COLUMNS)
    return CCDData(
        np.full(shape, level),
        unit=u.electron,
        mask=np.zeros(shape, dtype=bool),
        uncertainty=StdDevUncertainty(np.full(shape, 2.0), unit=u.electron),
        meta=fits.Header(),
    )


def _write_spectrum_header(tmpPath: Path) -> None:
    """Write the ``_SPECTRUM.fits`` that the 1D pass leaves, whose primary header the 2D file starts from."""
    header = fits.Header(
        {
            "HIERARCH ESO PRO CATG": "SCI_SLIT_FLUX_NIR",
            "HIERARCH ESO SEQ ARM": "NIR",
            "EXPTIME": 60.0,
            "ORIGFILE": f"{STEM}_SPECTRUM.fits",
        }
    )
    fits.PrimaryHDU(header=header).writeto(tmpPath / f"{STEM}_SPECTRUM.fits")


def _calibrator(tmpPath: Path, recipe: _Recipe) -> SimpleNamespace:
    """Return a ``flux_calibration`` double: its bundle is the response, exposure time and airmass it used."""
    calibration = RectifiedCalibration(
        responseFunction=str(write_response(tmpPath, [490.0, 700.0], [7.0, 8.0])),
        extinctionPath="extinction.fits",
        airmass=1.3,
        exposureTime=EXPOSURE_TIME,
        arm="NIR",
        binning=1,
    )
    return SimpleNamespace(rectified_calibration=lambda: calibration)


def _extraction(recipe: _Recipe, **options: Any) -> RectifiedExtraction:
    """Return the rectified extraction of the sky-subtracted frame and of the unsubtracted one."""
    kept = recipe._rectify_extraction(_extractor(), _frame(), unsubtractedFrame=_frame(9.0), **options)
    assert kept is not None
    return kept


def _merged(tmpPath: Path, log: Any, **options: Any) -> tuple[_Recipe, Any]:
    """Return a recipe and the merged 2D counts of its sky-subtracted and unsubtracted frames."""
    recipe = _Recipe(tmpPath, log, **options)
    return recipe, recipe._merge_rectified([_extraction(recipe)], JOINS)


def test_a_science_stack_keeps_the_rectified_orders_of_the_frame_with_and_without_sky_subtraction(
    tmp_path, log, synthetic_map
) -> None:
    # ARRANGE, ACT
    kept = _extraction(_Recipe(tmp_path, log))

    # ASSERT: THE ORDERS ARE KEPT UNMERGED, SINCE THE FINAL JOINS ARE NOT KNOWN YET
    assert sorted(kept.skySubtracted) == [10, 11]
    assert sorted(kept.noSkySub) == [10, 11]
    assert kept.slitStepArcsec == 0.4
    assert kept.stepKms == LOG_STEP_KMS


def test_the_clip_rejects_of_the_extractor_reach_the_cells_of_both_rectified_frames(
    tmp_path, log, synthetic_map
) -> None:
    # ARRANGE: THE EXTRACTOR'S RESIDUAL CLIP REJECTED THE PIXEL AT DETECTOR ROW 18, COLUMN 10
    clipRejects = np.zeros((DETECTOR_ROWS, DETECTOR_COLUMNS), dtype=bool)
    clipRejects[18, 10] = True
    recipe = _Recipe(tmp_path, log)

    # ACT
    kept = recipe._rectify_extraction(_extractor(clipRejects), _frame(), unsubtractedFrame=_frame(9.0))

    # ASSERT: BOTH FRAMES FLAG THE SAME CELLS, BECAUSE THE EXTRACTION LEFT THE SAME PIXELS OUT
    assert kept.skySubtracted[10].clipRejected.any()
    np.testing.assert_array_equal(kept.skySubtracted[10].clipRejected, kept.noSkySub[10].clipRejected)


def test_an_extractor_with_no_clip_rejects_flags_no_cell(tmp_path, log, synthetic_map) -> None:
    # ARRANGE, ACT
    kept = _Recipe(tmp_path, log)._rectify_extraction(_extractor(), _frame())

    # ASSERT
    assert kept.skySubtracted[10].clipRejected is None


def test_a_frame_with_no_unsubtracted_version_keeps_the_sky_subtracted_orders_only(
    tmp_path, log, synthetic_map
) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)

    # ACT
    kept = recipe._rectify_extraction(_extractor(), _frame())

    # ASSERT
    assert kept.noSkySub is None


def test_a_frame_that_is_its_own_unsubtracted_version_is_rectified_once(tmp_path, log, synthetic_map) -> None:
    # ARRANGE: A STARE WITH NO SKY MODEL EXTRACTS THE FRAME BEFORE SKY SUBTRACTION, SO THE TWO FILES HOLD THE SAME DATA
    recipe = _Recipe(tmp_path, log)
    frame = _frame()

    # ACT
    kept = recipe._rectify_extraction(_extractor(), frame, unsubtractedFrame=frame)

    # ASSERT
    assert kept.noSkySub is kept.skySubtracted


@pytest.mark.parametrize(
    ("options", "reason"),
    [({"isScience": False}, "a standard star"), ({"isNoStack": True}, "--no-stack")],
    ids=["standard-star", "no-stack"],
)
def test_a_standard_star_and_a_run_with_no_stack_keep_no_2d_spectrum(
    tmp_path, log, synthetic_map, options: dict[str, bool], reason: str
) -> None:
    # ARRANGE, ACT
    kept = _Recipe(tmp_path, log, **options)._rectify_extraction(_extractor(), _frame())

    # ASSERT
    assert kept is None, reason


def test_an_extraction_with_no_trace_keeps_no_2d_spectrum(tmp_path, log, synthetic_map) -> None:
    # ARRANGE: THE EXTRACTION FOUND NO TRACE, SO IT HAS NO TRACE TABLE
    recipe = _Recipe(tmp_path, log)

    # ACT
    kept = recipe._rectify_extraction(SimpleNamespace(orderPixelTable=None), _frame())

    # ASSERT
    assert kept is None


def test_the_extractions_merge_at_the_joins_given_to_the_merge_with_the_grid_of_the_arm(
    tmp_path, log, synthetic_map
) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)
    kept = _extraction(recipe)

    # ACT: THE SAME ORDERS MERGED AT THE JOINS OF TWO DIFFERENT 1D STACKS
    first = recipe._merge_rectified([kept], {"11-10": 540.0})
    second = recipe._merge_rectified([kept], {"11-10": 560.0})

    # ASSERT: 30 SLIT ROWS (A 12 ARCSEC SLIT IN 0.4 ARCSEC) FOR EACH FRAME, CUT AT THE JOINS THAT WERE GIVEN
    assert first.skySubtracted.flux.shape[0] == 30
    assert first.noSkySub.flux.shape == first.skySubtracted.flux.shape
    assert first.slitStepArcsec == 0.4
    assert first.stepKms == LOG_STEP_KMS
    assert abs(first.skySubtracted.joinWavelengths[0] - 540.0) < 0.1
    assert abs(second.skySubtracted.joinWavelengths[0] - 560.0) < 0.1


def test_the_two_positions_of_a_nodding_sof_reduced_as_stare_merge_into_one_array(tmp_path, log, synthetic_map) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)
    low = recipe._rectify_extraction(_extractor(), _frame(6.0))
    high = recipe._rectify_extraction(_extractor(), _frame(12.0))

    # ACT
    both = recipe._merge_rectified([low, high], JOINS)
    single = recipe._merge_rectified([recipe._rectify_extraction(_extractor(), _frame(9.0))], JOINS)

    # ASSERT: THE MEAN OF THE TWO POSITIONS, AS THE 1D STACK OF TWO SPECTRA IS
    np.testing.assert_allclose(both.skySubtracted.flux, single.skySubtracted.flux)


def test_joins_that_do_not_chain_the_orders_leave_a_warning_and_no_2d_spectrum(tmp_path, log, synthetic_map) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)

    # ACT
    merged = recipe._merge_rectified([_extraction(recipe)], {"12-10": 550.0})

    # ASSERT
    assert merged is None
    warnings = [message for level, message in log.messages if level == "warning"]
    assert len(warnings) == 1
    assert "No rectified 2D spectrum" in warnings[0]
    assert "12" in warnings[0]


def test_no_joins_because_the_1d_extraction_found_no_trace_leave_no_2d_spectrum(tmp_path, log, synthetic_map) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)

    # ACT, ASSERT
    assert recipe._merge_rectified([_extraction(recipe)], None) is None
    assert recipe._merge_rectified([], JOINS) is None


def test_an_uncalibrated_run_writes_the_two_files_in_counts_with_a_product_row_each(
    tmp_path, log, synthetic_map
) -> None:
    # ARRANGE
    recipe, merged = _merged(tmp_path, log)
    _write_spectrum_header(tmp_path)

    # ACT
    recipe._write_rectified_2d_products(merged)

    # ASSERT: THE FILES, AS THE SOF MAP PREDICTS THEM
    for suffix, category, label in [
        ("_2D.fits", "SCI_SLIT_FLUX_2D_NIR", "SPECTRUM_2D"),
        ("_2D_NOSKYSUB.fits", "SCI_SLIT_FLUX_2D_NOSKYSUB_NIR", "SPECTRUM_2D_NOSKYSUB"),
    ]:
        path = tmp_path / f"{STEM}{suffix}"
        with fits.open(path) as hdus:
            assert [hdu.name for hdu in hdus] == ["PRIMARY", "FLUX", "ERR", "QUAL"]
            assert hdus[0].header["HIERARCH ESO PRO CATG"] == category
            assert hdus[0].header["ORIGFILE"] == path.name
            assert hdus["FLUX"].header["BUNIT"] == COUNTS_UNIT
            assert hdus["FLUX"].header["CTYPE1"] == "AWAV-LOG"
            assert hdus["FLUX"].data.shape[0] == 30
        row = next(row for row in recipe.products if row["productLabel"] == label)
        assert row["fileName"] == path.name
        assert row["filePath"] == str(path)
        assert row["label"] == "PROD"
        assert row["fileType"] == "FITS"


def test_a_set_with_no_unsubtracted_frame_writes_the_sky_subtracted_file_only(tmp_path, log, synthetic_map) -> None:
    # ARRANGE: A NOD OR OFFSET RECIPE WRITES ONE FILE
    recipe = _Recipe(tmp_path, log)
    merged = recipe._merge_rectified([recipe._rectify_extraction(_extractor(), _frame())], JOINS)
    _write_spectrum_header(tmp_path)

    # ACT
    recipe._write_rectified_2d_products(merged)

    # ASSERT
    assert [path.name for path in sorted(tmp_path.glob("*_2D*.fits"))] == [f"{STEM}_2D.fits"]
    assert [row["productLabel"] for row in recipe.products] == ["SPECTRUM_2D"]


def test_a_calibrated_run_writes_flux_in_physical_units_with_the_factors_of_the_1d_calibration(
    tmp_path, log, synthetic_map
) -> None:
    # ARRANGE: THE 1D CALIBRATOR HAD THIS RESPONSE, EXPOSURE TIME AND AIRMASS
    recipe, merged = _merged(tmp_path, log)
    _write_spectrum_header(tmp_path)

    # ACT
    recipe.rectifiedCalibrator = _calibrator(tmp_path, recipe)
    recipe._write_rectified_2d_products(merged)

    # ASSERT
    with fits.open(tmp_path / f"{STEM}_2D.fits") as hdus:
        assert hdus["FLUX"].header["BUNIT"] == CALIBRATED_FLUX_UNIT
        assert hdus[0].header["FLUXCAL"] == "ABSOLUTE"
        flux = hdus["FLUX"].data
        hasData = (hdus["QUAL"].data & QUAL_NO_DATA) == 0
        assert hasData.any()
        assert (flux[hasData] > 0).all()
        assert flux[hasData].max() < 1.0


def test_the_barycentric_correction_of_the_1d_spectrum_scales_the_wavelength_axis_of_the_2d_file(
    tmp_path, log, synthetic_map
) -> None:
    # ARRANGE
    recipe, merged = _merged(tmp_path, log)
    _write_spectrum_header(tmp_path)
    correction = barycentric_correction(barycentricKms=21.5, heliocentricKms=21.49, midpointMjd=61000.5)
    recipe.barycentricCorrection = correction
    firstBin = 1000.0 * np.exp(merged.skySubtracted.firstIndex * LOG_STEP_KMS / 299792.458)

    # ACT
    recipe._write_rectified_2d_products(merged)

    # ASSERT
    with fits.open(tmp_path / f"{STEM}_2D.fits") as hdus:
        header = hdus["FLUX"].header
        assert header["SPECSYS"] == "BARYCENT"
        assert header["CRVAL1"] == pytest.approx(firstBin * correction.wavelengthFactor, rel=1e-12)


def test_writing_forgets_the_calibrator_so_the_next_pass_starts_clean(tmp_path, log, synthetic_map) -> None:
    # ARRANGE
    recipe, merged = _merged(tmp_path, log)
    _write_spectrum_header(tmp_path)
    recipe.rectifiedCalibrator = _calibrator(tmp_path, recipe)

    # ACT
    recipe._write_rectified_2d_products(merged)

    # ASSERT
    assert recipe.rectifiedCalibrator is None


def test_writing_with_nothing_merged_writes_no_file(tmp_path, log) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)

    # ACT
    recipe._write_rectified_2d_products(None)

    # ASSERT
    assert list(tmp_path.glob("*_2D*.fits")) == []
    assert recipe.products == []


def test_writing_records_the_path_of_the_sky_subtracted_file_for_the_qc_plot(tmp_path, log, synthetic_map) -> None:
    # ARRANGE
    recipe, merged = _merged(tmp_path, log)
    _write_spectrum_header(tmp_path)

    # ACT
    recipe._write_rectified_2d_products(merged)

    # ASSERT: THE NOSKYSUB FILE IS WRITTEN TOO, AND IS NOT THE ONE RECORDED
    assert (tmp_path / f"{STEM}_2D_NOSKYSUB.fits").is_file()
    assert recipe.rectified2dPath == str(tmp_path / f"{STEM}_2D.fits")


def test_the_path_is_unset_before_anything_is_written(tmp_path, log) -> None:
    # ARRANGE, ACT
    recipe = _Recipe(tmp_path, log)

    # ASSERT
    assert recipe.rectified2dPath is None


def test_writing_with_nothing_merged_forgets_the_path_of_an_earlier_pass(tmp_path, log) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)
    recipe.rectified2dPath = str(tmp_path / "stale_2D.fits")

    # ACT
    recipe._write_rectified_2d_products(None)

    # ASSERT
    assert recipe.rectified2dPath is None


def test_the_first_column_of_the_file_is_the_first_bin_of_the_merge(tmp_path, log, synthetic_map) -> None:
    # ARRANGE
    recipe, merged = _merged(tmp_path, log)
    _write_spectrum_header(tmp_path)

    # ACT
    recipe._write_rectified_2d_products(merged)

    # ASSERT: THE MERGE STARTS AT THE BLUE END OF ORDER 10 (500 NM), AFTER THE BIN THAT IS ONLY PARTLY COVERED
    with fits.open(tmp_path / f"{STEM}_2D.fits") as hdus:
        assert hdus["FLUX"].header["CRPIX1"] == 1.0
        assert hdus["FLUX"].header["CRVAL1"] == pytest.approx(500.0, abs=0.5)


# THE REQUEST OF THE NOD AND OFFSET RECIPES


def _counts(clipped: float = 0.0) -> StackCounts:
    """Return the counts of a stack of 4 frames that clipped ``clipped`` of them at every pixel."""
    shape = (DETECTOR_ROWS, DETECTOR_COLUMNS)
    return StackCounts(np.full(shape, clipped), np.full(shape, 4.0))


def test_a_request_is_open_only_inside_its_block_and_carries_the_stack_counts(tmp_path, log) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)
    counts = _counts()

    # ACT, ASSERT: NO REQUEST OUTSIDE THE WITH BLOCK, THE COUNTS INSIDE IT
    assert recipe._rectify_request is None
    with recipe._rectifying_extractions(counts):
        assert recipe._rectify_request.stackCounts is counts
    assert recipe._rectify_request is None


def test_the_request_is_dropped_when_the_extraction_inside_it_fails(tmp_path, log) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)

    # ACT
    with pytest.raises(RuntimeError), recipe._rectifying_extractions(None):
        raise RuntimeError("extraction failed")

    # ASSERT
    assert recipe._rectify_request is None


def test_a_request_opened_inside_a_request_fails_loudly(tmp_path, log) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)

    # ACT, ASSERT: TWO OPEN REQUESTS WOULD LET ONE EXTRACTION ANSWER THE WRONG ONE
    with (
        recipe._rectifying_extractions(None),
        pytest.raises(RuntimeError, match="already open"),
        recipe._rectifying_extractions(None),
    ):
        pass


def test_the_extraction_inside_a_request_is_kept_for_the_caller_after_the_block(tmp_path, log, synthetic_map) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)

    # ACT
    with recipe._rectifying_extractions(None) as kept:
        recipe._keep_requested_extraction(_extractor(), _frame())

    # ASSERT
    (extraction,) = kept()
    assert sorted(extraction.skySubtracted) == [10, 11]
    assert extraction.noSkySub is None


def test_a_request_hands_its_stack_counts_to_the_rectification(tmp_path, log, synthetic_map) -> None:
    # ARRANGE: THE STACK CLIPPED 4 OF 4 FRAMES AT EVERY PIXEL, SO EVERY CELL IS STACK-REJECTED
    recipe = _Recipe(tmp_path, log)

    # ACT
    with recipe._rectifying_extractions(_counts(clipped=4.0)) as kept:
        recipe._keep_requested_extraction(_extractor(), _frame())

    # ASSERT
    merged = recipe._merge_rectified(kept(), JOINS)
    hasData = (merged.skySubtracted.qual & QUAL_NO_DATA) == 0
    assert (merged.skySubtracted.qual[hasData] & QUAL_STACK_REJECTED).all()


def test_asking_for_the_kept_extraction_before_the_block_has_ended_is_refused(tmp_path, log, synthetic_map) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)

    # ACT, ASSERT: AN EMPTY ANSWER WOULD LOOK LIKE AN EXTRACTION THAT WAS NOT RECTIFIED
    with recipe._rectifying_extractions(None) as kept:
        recipe._keep_requested_extraction(_extractor(), _frame())
        with pytest.raises(RuntimeError, match="still open"):
            kept()


def test_an_extraction_outside_a_request_is_not_kept(tmp_path, log, synthetic_map) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)
    rectified = []
    recipe._rectify_extraction = lambda *args: rectified.append(args)

    # ACT: NOTHING TO KEEP IT ON, AND NO ERROR
    recipe._keep_requested_extraction(_extractor(), _frame())

    # ASSERT: THE EXTRACTION IS NOT RECTIFIED, AND THE NEXT REQUEST STARTS EMPTY
    assert rectified == []
    assert recipe._rectify_request is None
    with recipe._rectifying_extractions(None) as kept:
        pass
    assert kept() == ()


def test_a_second_extraction_inside_one_request_fails_loudly(tmp_path, log, synthetic_map) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)

    # ACT, ASSERT: A REQUEST IS FOR ONE FRAME, SO A SECOND ONE IS A CALL IN THE WRONG PLACE
    with recipe._rectifying_extractions(None):
        recipe._keep_requested_extraction(_extractor(), _frame())
        with pytest.raises(RuntimeError, match="second"):
            recipe._keep_requested_extraction(_extractor(), _frame())


def test_the_kept_extraction_merges_at_the_joins_the_1d_stack_returned_after_the_block(
    tmp_path, log, synthetic_map
) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)
    with recipe._rectifying_extractions(None) as kept:
        recipe._keep_requested_extraction(_extractor(), _frame())

    # ACT: THE JOINS ARE KNOWN ONLY NOW, AFTER THE A-B AND B-A EXTRACTIONS
    merged = recipe._merge_rectified(kept(), {"11-10": 560.0})

    # ASSERT
    assert abs(merged.skySubtracted.joinWavelengths[0] - 560.0) < 0.1


def test_a_request_that_kept_nothing_leaves_nothing_to_write(tmp_path, log) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)
    with recipe._rectifying_extractions(None) as kept:
        pass

    # ACT, ASSERT
    assert recipe._merge_rectified(kept(), JOINS) is None


def test_writing_inside_an_open_request_fails_loudly(tmp_path, log) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)

    # ACT, ASSERT
    with recipe._rectifying_extractions(None), pytest.raises(RuntimeError, match="open request"):
        recipe._write_rectified_2d_products(None)


def test_the_order_level_factors_of_the_response_scale_the_sky_subtracted_orders_only(
    tmp_path, log, synthetic_map
) -> None:
    # ARRANGE: THE RESPONSE GIVES THE RED ORDER 11 FACTOR 2 (DY-2485)
    recipe = _Recipe(tmp_path, log)
    kept = _extraction(recipe)
    plain = recipe._merge_rectified([kept], JOINS)
    recipe.orderLevelFactors = {11: 2.0, 10: 1.0}

    # ACT
    scaled = recipe._merge_rectified([kept], JOINS)

    # ASSERT: ORDER 11 (RED OF THE CUT) IS DOUBLED, WITH ITS VARIANCE TIMES 4; ORDER 10 AND THE UNSUBTRACTED FRAME,
    # WHICH HOLDS THE SKY, ARE NOT CHANGED
    isRed = plain.skySubtracted.wavelength > plain.skySubtracted.joinWavelengths[0]
    hasData = plain.skySubtracted.flux != 0
    red, blue = hasData & isRed[np.newaxis, :], hasData & ~isRed[np.newaxis, :]
    assert red.any() and blue.any()
    np.testing.assert_allclose(scaled.skySubtracted.flux[red], 2.0 * plain.skySubtracted.flux[red])
    np.testing.assert_allclose(scaled.skySubtracted.variance[red], 4.0 * plain.skySubtracted.variance[red])
    np.testing.assert_allclose(scaled.skySubtracted.flux[blue], plain.skySubtracted.flux[blue])
    np.testing.assert_allclose(scaled.noSkySub.flux, plain.noSkySub.flux)


def test_the_order_curves_of_the_response_scale_the_sky_subtracted_columns_of_their_order(
    tmp_path, log, synthetic_map
) -> None:
    # ARRANGE: THE RESPONSE GIVES THE RED ORDER 11 A CURVE THAT IS 2.0 AT EVERY WAVELENGTH (DY-2717)
    recipe = _Recipe(tmp_path, log)
    kept = _extraction(recipe)
    plain = recipe._merge_rectified([kept], JOINS)
    recipe.orderCurves = {11: order_curve((500.0, 2000.0), (2.0, 2.0), (0.0, 0.0))}

    # ACT
    scaled = recipe._merge_rectified([kept], JOINS)

    # ASSERT: ORDER 11 (RED OF THE CUT) IS DOUBLED, WITH ITS VARIANCE TIMES 4; ORDER 10 AND THE UNSUBTRACTED FRAME ARE
    # NOT CHANGED
    isRed = plain.skySubtracted.wavelength > plain.skySubtracted.joinWavelengths[0]
    hasData = plain.skySubtracted.flux != 0
    red, blue = hasData & isRed[np.newaxis, :], hasData & ~isRed[np.newaxis, :]
    assert red.any() and blue.any()
    np.testing.assert_allclose(scaled.skySubtracted.flux[red], 2.0 * plain.skySubtracted.flux[red])
    np.testing.assert_allclose(scaled.skySubtracted.variance[red], 4.0 * plain.skySubtracted.variance[red])
    np.testing.assert_allclose(scaled.skySubtracted.flux[blue], plain.skySubtracted.flux[blue])
    np.testing.assert_allclose(scaled.noSkySub.flux, plain.noSkySub.flux)


def _ramp_frame() -> CCDData:
    """Return a frame whose flux rises along the slit, so a shift of the slit grid changes the rectified flux."""
    flux, _, _ = frame_arrays()
    shape = (DETECTOR_ROWS, DETECTOR_COLUMNS)
    return CCDData(
        flux,
        unit=u.electron,
        mask=np.zeros(shape, dtype=bool),
        uncertainty=StdDevUncertainty(np.full(shape, 2.0), unit=u.electron),
        meta=fits.Header(),
    )


def _direct_rectification(log: Any, slitOffsetsArcsec: dict[int, float] | None) -> dict[int, Any]:
    """Return the orders of the ramp frame rectified by the builder itself, with the given offsets."""
    extractor = _extractor()
    transformer = build_full_slit_transformer(
        log,
        {},
        extractor.orderPixelTable,
        extractor.twoDMapPath,
        extractor.dispersionMap,
        _ramp_frame(),
        extractor.skyShiftsNm,
        extractor.skyCorrections,
        slitOffsetsArcsec=slitOffsetsArcsec,
    )
    return rectify_orders(transformer, _ramp_frame())


def _resolved_offsets() -> dict[int, Any]:
    """Return the resolved slit-illumination offsets of a stare frame: order 10 measured, order 11 none."""
    return {10: resolved_offset(1.0, 0.05, SOURCE_MEASURED), 11: NO_OFFSET}


def test_a_soxs_stare_rectifies_each_order_on_its_resolved_slit_illumination_offset(
    tmp_path, log, synthetic_map
) -> None:
    # ARRANGE: THE STARE RECIPE RESOLVED AN OFFSET FOR ORDER 10 AND NONE FOR ORDER 11 (DY-2647)
    recipe = _Recipe(tmp_path, log)
    recipe.slitIlluminationResolved = _resolved_offsets()

    # ACT
    kept = recipe._rectify_extraction(_extractor(), _ramp_frame())

    # ASSERT: ORDER 10 IS SHIFTED BY ITS OFFSET, ORDER 11 IS NOT, AND THE ORDER WITH NO OFFSET GOES TO THE RECIPE LOG
    expected = _direct_rectification(log, {10: 1.0})
    unshifted = _direct_rectification(log, None)
    np.testing.assert_allclose(kept.skySubtracted[10].flux, expected[10].flux)
    assert not np.allclose(kept.skySubtracted[10].flux, unshifted[10].flux, equal_nan=True)
    np.testing.assert_allclose(kept.skySubtracted[11].flux, unshifted[11].flux)
    recipeLevel = logging.getLevelName(RECIPE_LOG_LEVEL).lower()
    recipeMessages = [message for level, message in log.messages if level == recipeLevel]
    assert any("order 11" in message and "2D" in message for message in recipeMessages)
    assert not any("order 10" in message for message in recipeMessages)
    assert not any("slit-illumination offset" in message for level, message in log.messages if level == "warning")
    sources = recipe.qc.set_index("qc_name")["qc_value"]
    assert sources["ORD10 2D SLIT SRC"] == "measured"
    assert sources["ORD11 2D SLIT SRC"] == "none"


def _trace_table(order11AboveOrder10Arcsec: float) -> pd.DataFrame:
    """Return an object trace of orders 10 and 11 that overlap at 550-560 nm, order 11 sitting higher on the slit."""
    rows = []
    for order, (low, high), slit in ((10, (500.0, 560.0), 0.0), (11, (550.0, 620.0), order11AboveOrder10Arcsec)):
        wavelength = np.linspace(low, high, 2 * MIN_TRACE_SAMPLES)
        rows.append(pd.DataFrame({"order": order, "wavelength": wavelength, "slit_position": slit}))
    return pd.concat(rows, ignore_index=True)


def test_an_order_with_no_slit_illumination_offset_is_rectified_on_the_offset_of_its_object_trace(
    tmp_path, log, synthetic_map
) -> None:
    # ARRANGE: ORDER 10 HAS A MEASURED OFFSET OF 1.0 ARCSEC AND ORDER 11 NONE, BUT ORDER 11'S TRACE SITS 0.7 ARCSEC
    # ABOVE ORDER 10'S AT THEIR JOIN (DY-2711)
    recipe = _Recipe(tmp_path, log)
    recipe.slitIlluminationResolved = _resolved_offsets()
    extractor = _extractor()
    extractor.orderPixelTable = _trace_table(0.7)

    # ACT
    kept = recipe._rectify_extraction(extractor, _ramp_frame())

    # ASSERT: ORDER 11 IS SHIFTED BY 1.0 + 0.7 ARCSEC, IS NOT WARNED ABOUT, AND ITS SOURCE IS LOGGED AND RECORDED
    expected = _direct_rectification(log, {10: 1.0, 11: 1.7})
    np.testing.assert_allclose(kept.skySubtracted[10].flux, expected[10].flux)
    np.testing.assert_allclose(kept.skySubtracted[11].flux, expected[11].flux)
    warnings = [message for level, message in log.messages if level == "warning"]
    assert not any("order 11" in message for message in warnings)
    infos = [message for level, message in log.messages if level == "info"]
    assert any("order 11" in message and "+1.700" in message and "object trace" in message for message in infos)
    sources = recipe.qc.set_index("qc_name")["qc_value"]
    assert sources["ORD10 2D SLIT SRC"] == "measured"
    assert sources["ORD11 2D SLIT SRC"] == "trace"


@pytest.mark.parametrize(
    ("instrument", "hasMeasurement", "traceOnly"),
    [("xsh", True, False), ("xsh", False, True), ("soxs", False, False)],
    ids=["xshooter-unchanged", "xshooter-nod-unchanged", "no-measurement"],
)
def test_xshooter_and_a_run_with_no_slit_illumination_measurement_rectify_with_no_shift(
    tmp_path, log, synthetic_map, instrument: str, hasMeasurement: bool, traceOnly: bool
) -> None:
    # ARRANGE: X-SHOOTER BEHAVIOUR STAYS AS IT IS (DY-123), AND A RUN THAT DID NOT MEASURE THE OFFSETS HAS NONE
    recipe = _Recipe(tmp_path, log)
    recipe.settings = {**recipe.settings, "instrument": instrument}
    recipe.slitIlluminationResolved = _resolved_offsets() if hasMeasurement else None
    recipe.slitOffsetsFromTraceOnly = traceOnly
    extractor = _extractor()
    extractor.orderPixelTable = _trace_table(0.7)

    # ACT
    kept = recipe._rectify_extraction(extractor, _ramp_frame())

    # ASSERT
    unshifted = _direct_rectification(log, None)
    for order in (10, 11):
        np.testing.assert_allclose(kept.skySubtracted[order].flux, unshifted[order].flux)
    assert not any(level == "warning" for level, _ in log.messages)


def test_a_usable_trace_with_no_usable_neighbour_is_not_shifted_and_the_warning_names_both_orders(
    tmp_path, log, synthetic_map
) -> None:
    # ARRANGE: A NOD OR AN OFFSET WHOSE ORDER 11 TRACE SCATTERS BY 2 ARCSEC (DY-2649)
    recipe = _Recipe(tmp_path, log)
    recipe.slitOffsetsFromTraceOnly = True
    trace = _trace_table(0.7)
    scatter = np.where(np.arange(len(trace)) % 2, 2.0, -2.0)
    extractor = _extractor()
    extractor.orderPixelTable = trace.assign(
        slit_position=trace["slit_position"] + np.where(trace["order"] == 11, scatter, 0.0)
    )

    # ACT
    kept = recipe._rectify_extraction(extractor, _ramp_frame())

    # ASSERT
    unshifted = _direct_rectification(log, None)
    for order in (10, 11):
        np.testing.assert_allclose(kept.skySubtracted[order].flux, unshifted[order].flux)
    warnings = [message for level, message in log.messages if level == "warning" and "uncorrected" in message]
    assert len(warnings) == 1
    assert "orders 10, 11" in warnings[0]
    assert "no neighbouring order with a usable trace overlaps it in wavelength" in warnings[0]


@pytest.mark.parametrize(
    ("kinds", "suffixes"),
    [((True,), ("_2D.fits",)), ((True, False), ("_2D.fits", "_2D_NOSKYSUB.fits"))],
    ids=["nod-or-offset", "stare"],
)
def test_a_science_stack_that_wrote_no_2d_spectrum_warns_with_the_name_of_each_missing_file(
    tmp_path, log, kinds: tuple[bool, ...], suffixes: tuple[str, ...]
) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)
    recipe.rectified2dKinds = kinds
    recipe._write_rectified_2d_products(None)

    # ACT
    recipe._report_unwritten_2d()

    # ASSERT
    names = tuple(f"{STEM}{suffix}" for suffix in suffixes)
    assert recipe.unwrittenProducts == names
    (warning,) = [message for level, message in log.messages if level == "warning"]
    assert all(name in warning for name in names)


@pytest.mark.parametrize("options", [{"isScience": False}, {"isNoStack": True}], ids=["standard-star", "no-stack"])
def test_a_run_that_makes_no_2d_spectrum_by_design_reports_none_missing(
    tmp_path, log, options: dict[str, bool]
) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log, **options)
    recipe._write_rectified_2d_products(None)

    # ACT
    recipe._report_unwritten_2d()

    # ASSERT
    assert recipe.unwrittenProducts == ()
    assert not [message for level, message in log.messages if level == "warning"]


def test_a_written_2d_spectrum_clears_the_missing_files_of_an_earlier_pass(tmp_path, log, synthetic_map) -> None:
    # ARRANGE
    recipe, merged = _merged(tmp_path, log)
    recipe.unwrittenProducts = ("old_2D.fits",)
    _write_spectrum_header(tmp_path)
    recipe._write_rectified_2d_products(merged)

    # ACT
    recipe._report_unwritten_2d()

    # ASSERT
    assert recipe.unwrittenProducts == ()


def test_a_stare_that_wrote_only_the_sky_subtracted_2d_file_reports_the_other(tmp_path, log, synthetic_map) -> None:
    """The join of a stare needs both 2D files, so each one counts on its own (DY-2778)."""
    # ARRANGE
    recipe, merged = _merged(tmp_path, log)
    recipe.rectified2dKinds = (True, False)
    merged = replace(merged, noSkySub=None)
    _write_spectrum_header(tmp_path)
    recipe._write_rectified_2d_products(merged)

    # ACT
    recipe._report_unwritten_2d()

    # ASSERT
    assert recipe.unwrittenProducts == (f"{STEM}_2D_NOSKYSUB.fits",)
    (warning,) = [message for level, message in log.messages if level == "warning"]
    assert f"{STEM}_2D_NOSKYSUB.fits" in warning
    assert f"{STEM}_2D.fits" not in warning


def _session_recipe(tmp_path: Path, log: Any, **options: bool) -> _Recipe:
    """Return a recipe that writes below the ``reduced`` folder of its session, with the 2D files of an earlier run."""
    recipe = _Recipe(tmp_path, log, **options)
    recipe.rectified2dKinds = (True, False)
    productPath = tmp_path / "sessions" / "base" / "reduced" / "2026-01-11" / "soxs-stare"
    productPath.mkdir(parents=True)
    (tmp_path / "reduced").symlink_to(tmp_path / "sessions" / "base" / "reduced")
    recipe.productDir = str(tmp_path / "reduced" / "2026-01-11" / "soxs-stare")
    for name in (f"{STEM}_SPECTRUM.fits", f"{STEM}_2D.fits", f"{STEM}_2D_NOSKYSUB.fits", "other_2D.fits"):
        (productPath / name).write_text("earlier run")
    return recipe


@pytest.mark.parametrize("isStacked", [True, False], ids=["stacked", "stacks-nothing"])
def test_the_2d_files_of_an_earlier_run_are_deleted_when_this_run_writes_none(tmp_path, log, isStacked: bool) -> None:
    """A join takes the 2D file it finds, so an old one must not stay beside the new 1D spectrum (DY-2778)."""
    # ARRANGE
    recipe = _session_recipe(tmp_path, log)
    recipe._write_rectified_2d_products(None)

    # ACT
    recipe._report_unwritten_2d(isStacked=isStacked)

    # ASSERT: ONLY THE 2D FILES OF THIS SOF ARE GONE
    assert sorted(path.name for path in Path(recipe.productDir).iterdir()) == [f"{STEM}_SPECTRUM.fits", "other_2D.fits"]
    assert bool(recipe.unwrittenProducts) is isStacked


def test_a_link_in_the_place_of_an_old_2d_file_is_not_followed(tmp_path, log) -> None:
    # ARRANGE
    recipe = _session_recipe(tmp_path, log)
    target = tmp_path / "sessions" / "base" / "reduced" / "precious.fits"
    target.write_text("keep")
    link = Path(recipe.productDir) / f"{STEM}_2D.fits"
    link.unlink()
    link.symlink_to(target)
    recipe._write_rectified_2d_products(None)

    # ACT
    recipe._report_unwritten_2d()

    # ASSERT
    assert target.read_text() == "keep"
    assert link.is_symlink()
    assert any("was not deleted" in message and link.name in message for _, message in log.messages)


def test_an_old_2d_file_outside_the_reduced_folder_of_the_session_is_kept(tmp_path, log) -> None:
    # ARRANGE: THE PRODUCT FOLDER IS A LINK THAT LEAVES THE WORKSPACE
    workspace, outside = tmp_path / "workspace", tmp_path / "outside"
    recipe = _Recipe(workspace, log)
    outside.mkdir()
    (workspace / "sessions" / "base" / "reduced").mkdir(parents=True)
    linked = workspace / "sessions" / "base" / "reduced" / "soxs-nod"
    linked.symlink_to(outside)
    recipe.productDir = str(linked)
    old = outside / f"{STEM}_2D.fits"
    old.write_text("keep")
    recipe._write_rectified_2d_products(None)

    # ACT
    recipe._report_unwritten_2d()

    # ASSERT
    assert old.read_text() == "keep"
    assert any("was not deleted" in message for _, message in log.messages)
