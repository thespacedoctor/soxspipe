"""A science recipe keeps the 2D spectrum of its extraction and writes it after flux calibration (DY-2367).

The recipe is a test double that holds what the mixin reads from its host. The transformer is the real
``image_transformer`` on the synthetic two-order map of ``_full_slit_scene``.
"""

from __future__ import annotations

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
from soxspipe.commonutils.phase3_spectrum import CALIBRATED_FLUX_UNIT, COUNTS_UNIT
from soxspipe.commonutils.qual_bits import QUAL_NO_DATA
from soxspipe.recipes.rectified_2d_output import rectified_2d_output
from tests.factories import pipeline_settings
from tests.factories.flux_calibration import EXPOSURE_TIME, write_response
from tests.unit._full_slit_scene import (
    DETECTOR_COLUMNS,
    DETECTOR_PARAMS,
    DETECTOR_ROWS,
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


def _extractor() -> SimpleNamespace:
    """Return what the recipe reads from the extractor: the trace table, the map paths and the sky shifts."""
    return SimpleNamespace(
        orderPixelTable=pd.DataFrame({"order": [10, 11]}),
        twoDMapPath="map.fits",
        dispersionMap="coefficients.fits",
        skyShiftsNm={10: 0.125},
        skyCorrections=None,
    )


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
    """Return what the 1D ``flux_calibration`` holds after it calibrated: the response, exposure time and airmass."""
    return SimpleNamespace(
        responseFunction=str(write_response(tmpPath, [490.0, 700.0], [7.0, 8.0])),
        extinctionPath="extinction.fits",
        airmass=1.3,
        exptime=EXPOSURE_TIME,
        arm="NIR",
        header=fits.Header(),
        kw=recipe.kw,
    )


def _stashed(tmpPath: Path, log: Any, **options: Any) -> _Recipe:
    """Return a recipe that has stashed the 2D spectrum of the sky-subtracted and of the unsubtracted frame."""
    recipe = _Recipe(tmpPath, log, **options)
    recipe._stash_rectified_2d(_extractor(), _frame(), JOINS, unsubtractedFrame=_frame(9.0))
    return recipe


def test_a_science_stack_keeps_the_merged_counts_of_the_frame_with_and_without_sky_subtraction(
    tmp_path, log, synthetic_map
) -> None:
    # ARRANGE, ACT
    recipe = _stashed(tmp_path, log)

    # ASSERT: ONE MERGED ARRAY OF 30 SLIT ROWS (A 12 ARCSEC SLIT IN 0.4 ARCSEC) FOR EACH FRAME
    stash = recipe.rectifiedStash
    assert set(stash.merged) == {True, False}
    assert stash.merged[True].flux.shape[0] == 30
    assert stash.slitStepArcsec == 0.4
    assert stash.stepKms == LOG_STEP_KMS
    assert stash.merged[False].flux.max() > stash.merged[True].flux.max()


def test_a_frame_with_no_unsubtracted_version_keeps_the_sky_subtracted_counts_only(
    tmp_path, log, synthetic_map
) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)

    # ACT
    recipe._stash_rectified_2d(_extractor(), _frame(), JOINS)

    # ASSERT
    assert set(recipe.rectifiedStash.merged) == {True}


@pytest.mark.parametrize(
    ("options", "reason"),
    [({"isScience": False}, "a standard star"), ({"isNoStack": True}, "--no-stack")],
    ids=["standard-star", "no-stack"],
)
def test_a_standard_star_and_a_run_with_no_stack_keep_no_2d_spectrum(
    tmp_path, log, synthetic_map, options: dict[str, bool], reason: str
) -> None:
    # ARRANGE, ACT
    recipe = _stashed(tmp_path, log, **options)

    # ASSERT
    assert recipe.rectifiedStash is None, reason


def test_joins_that_do_not_chain_the_orders_leave_a_warning_and_no_2d_spectrum(tmp_path, log, synthetic_map) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)

    # ACT
    recipe._stash_rectified_2d(_extractor(), _frame(), {"12-10": 550.0})

    # ASSERT
    assert recipe.rectifiedStash is None
    warnings = [message for level, message in log.messages if level == "warning"]
    assert len(warnings) == 1
    assert "No rectified 2D spectrum" in warnings[0]
    assert "12" in warnings[0]


def test_an_extraction_with_no_trace_keeps_no_2d_spectrum(tmp_path, log, synthetic_map) -> None:
    # ARRANGE: THE EXTRACTION FOUND NO TRACE, SO IT HAS NO ORDER JOINS AND NO TRACE TABLE
    recipe = _Recipe(tmp_path, log)

    # ACT
    recipe._stash_rectified_2d(SimpleNamespace(orderPixelTable=None), _frame(), None)

    # ASSERT
    assert recipe.rectifiedStash is None


def test_an_uncalibrated_run_writes_the_two_files_in_counts_with_a_product_row_each(
    tmp_path, log, synthetic_map
) -> None:
    # ARRANGE
    recipe = _stashed(tmp_path, log)
    _write_spectrum_header(tmp_path)

    # ACT
    recipe._write_rectified_2d_products()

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


def test_a_calibrated_run_writes_flux_in_physical_units_with_the_factors_of_the_1d_calibration(
    tmp_path, log, synthetic_map
) -> None:
    # ARRANGE: THE 1D CALIBRATOR HAD THIS RESPONSE, EXPOSURE TIME AND AIRMASS
    recipe = _stashed(tmp_path, log)
    _write_spectrum_header(tmp_path)
    calibrator = _calibrator(tmp_path, recipe)

    # ACT
    recipe._note_rectified_calibration(calibrator)
    recipe._write_rectified_2d_products()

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
    recipe = _stashed(tmp_path, log)
    _write_spectrum_header(tmp_path)
    correction = barycentric_correction(barycentricKms=21.5, heliocentricKms=21.49, midpointMjd=61000.5)
    recipe.barycentricCorrection = correction
    firstBin = 1000.0 * np.exp(recipe.rectifiedStash.merged[True].firstIndex * LOG_STEP_KMS / 299792.458)

    # ACT
    recipe._write_rectified_2d_products()

    # ASSERT
    with fits.open(tmp_path / f"{STEM}_2D.fits") as hdus:
        header = hdus["FLUX"].header
        assert header["SPECSYS"] == "BARYCENT"
        assert header["CRVAL1"] == pytest.approx(firstBin * correction.wavelengthFactor, rel=1e-12)


def test_writing_clears_what_was_kept_so_the_next_pass_starts_clean(tmp_path, log, synthetic_map) -> None:
    # ARRANGE
    recipe = _stashed(tmp_path, log)
    _write_spectrum_header(tmp_path)
    recipe._note_rectified_calibration(_calibrator(tmp_path, recipe))
    assert recipe.rectifiedCalibration is not None

    # ACT
    recipe._write_rectified_2d_products()

    # ASSERT
    assert recipe.rectifiedStash is None
    assert recipe.rectifiedCalibration is None


def test_writing_with_nothing_kept_writes_no_file(tmp_path, log) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)

    # ACT
    recipe._write_rectified_2d_products()

    # ASSERT
    assert list(tmp_path.glob("*_2D*.fits")) == []
    assert recipe.products == []


def test_only_the_extractions_inside_a_request_are_kept(tmp_path, log, synthetic_map) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)
    rejected = np.zeros((DETECTOR_ROWS, DETECTOR_COLUMNS), dtype=bool)

    # ACT, ASSERT: NO REQUEST OUTSIDE THE WITH BLOCK, THE MAP INSIDE IT
    assert recipe._rectify_request is None
    with recipe._rectifying_extractions(rejected):
        assert recipe._rectify_request.stackRejected is rejected
    assert recipe._rectify_request is None


def test_the_request_is_dropped_when_the_extraction_inside_it_fails(tmp_path, log) -> None:
    # ARRANGE
    recipe = _Recipe(tmp_path, log)

    # ACT
    with pytest.raises(RuntimeError), recipe._rectifying_extractions(None):
        raise RuntimeError("extraction failed")

    # ASSERT
    assert recipe._rectify_request is None


def test_the_first_column_of_the_file_is_the_first_bin_of_the_merge(tmp_path, log, synthetic_map) -> None:
    # ARRANGE
    recipe = _stashed(tmp_path, log)
    _write_spectrum_header(tmp_path)

    # ACT
    recipe._write_rectified_2d_products()

    # ASSERT: THE MERGE STARTS AT THE BLUE END OF ORDER 10 (500 NM), AFTER THE BIN THAT IS ONLY PARTLY COVERED
    with fits.open(tmp_path / f"{STEM}_2D.fits") as hdus:
        assert hdus["FLUX"].header["CRPIX1"] == 1.0
        assert hdus["FLUX"].header["CRVAL1"] == pytest.approx(500.0, abs=0.5)
