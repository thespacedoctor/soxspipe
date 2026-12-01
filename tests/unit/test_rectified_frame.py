"""A reduced frame becomes a merged 2D spectrum through the full-slit transformer (DY-2367).

The tests run the real ``image_transformer`` on the linear two-order synthetic map of
``test_image_transformer_full_slit``: order 10 covers 500 to 503 nm at 0.5 arcsec per pixel and order 11 covers 600 to
603 nm at 0.6 arcsec per pixel, on a full-slit grid of 24 rows of 0.5 arcsec.
"""

from __future__ import annotations

import numpy as np
import pytest
from astropy import units as u
from astropy.nddata import CCDData, StdDevUncertainty

from soxspipe.commonutils.qual_bits import QUAL_MASKED_PIXEL, QUAL_NO_DATA, QUAL_STACK_REJECTED
from soxspipe.commonutils.rectified_frame import rectify_frame, stack_rejection_map
from tests.unit._full_slit_scene import (
    DETECTOR_COLUMNS,
    DETECTOR_PARAMS,
    DETECTOR_ROWS,
    build_transformer,
    install_synthetic_map,
)

pytestmark = pytest.mark.unit

STEP_KMS = 17.83
SLIT_ROWS = 24
JOINS = {"11-10": 550.0}
COUNTS = 7.0
SIGMA = 2.0


@pytest.fixture
def synthetic_transformer(log: object, monkeypatch: pytest.MonkeyPatch):
    """Patch the dispersion-map reads and return a builder of real transformers on the synthetic map."""
    install_synthetic_map(monkeypatch, lambda: DETECTOR_PARAMS)
    return lambda **options: build_transformer(log, **options)


@pytest.fixture
def full_slit_transformer(synthetic_transformer):
    """Return a builder of full-slit transformers on 0.5 arcsec rows, which are one detector row in order 10."""
    return lambda **options: synthetic_transformer(**{"fullSlit": True, "slitStepArcsec": 0.5, **options})


def _frame(flux: float = COUNTS, mask: np.ndarray | None = None) -> CCDData:
    """Return a detector frame of constant flux and error, with the given bad-pixel mask."""
    shape = (DETECTOR_ROWS, DETECTOR_COLUMNS)
    return CCDData(
        np.full(shape, flux),
        unit=u.electron,
        mask=np.zeros(shape, dtype=bool) if mask is None else mask,
        uncertainty=StdDevUncertainty(np.full(shape, SIGMA), unit=u.electron),
    )


def _bin_of(merged: object, wavelength: float) -> int:
    return int(np.argmin(np.abs(merged.wavelength - wavelength)))


def test_the_merged_frame_has_one_row_for_each_step_of_the_slit_and_data_only_where_the_orders_are(
    full_slit_transformer,
) -> None:
    # ARRANGE
    transformer = full_slit_transformer()

    # ACT
    merged = rectify_frame(transformer, _frame(), JOINS, STEP_KMS)

    # ASSERT: ORDER 10 AND ORDER 11 HOLD FLUX, THE GAP BETWEEN THEM HOLDS NONE
    assert merged.flux.shape == (SLIT_ROWS, len(merged.wavelength))
    inOrder10 = _bin_of(merged, 501.5)
    inOrder11 = _bin_of(merged, 601.5)
    inGap = _bin_of(merged, 550.0)
    assert (merged.flux[:, inOrder10] > 0).all()
    assert (merged.flux[:, inOrder11] > 0).all()
    assert (merged.qual[:, inGap] & QUAL_NO_DATA).all()
    assert (merged.qual[:, inOrder10] & QUAL_NO_DATA).sum() == 0


def test_a_bad_pixel_sets_the_masked_pixel_bit_of_the_cells_it_falls_in_and_no_other(full_slit_transformer) -> None:
    # ARRANGE: ONE BAD PIXEL AT DETECTOR ROW 18 (THE SLIT CENTRE) AND COLUMN 10, WHICH IS 501.0 NM IN ORDER 10. THE
    # SYNTHETIC MAP PUTS ORDER 11 ON THE SAME PIXELS, SO THE CHECKS LOOK AT ORDER 10 ONLY
    mask = np.zeros((DETECTOR_ROWS, DETECTOR_COLUMNS), dtype=bool)
    mask[18, 10] = True
    transformer = full_slit_transformer()

    # ACT
    merged = rectify_frame(transformer, _frame(mask=mask), JOINS, STEP_KMS)

    # ASSERT
    flagged = ((merged.qual & QUAL_MASKED_PIXEL) > 0)[:, merged.wavelength < 550.0]
    assert flagged.any()
    assert abs(merged.wavelength[merged.wavelength < 550.0][np.argwhere(flagged)[:, 1]] - 501.0).max() < 0.2
    assert not ((merged.qual & QUAL_STACK_REJECTED) > 0).any()


def test_a_stack_rejection_sets_the_stack_rejected_bit_of_the_cells_it_falls_in_and_no_other(
    full_slit_transformer,
) -> None:
    # ARRANGE: THE STACK CLIPPED A FRAME AT ONE PIXEL, 501.0 NM IN ORDER 10
    rejected = np.zeros((DETECTOR_ROWS, DETECTOR_COLUMNS), dtype=bool)
    rejected[18, 10] = True
    transformer = full_slit_transformer()

    # ACT
    merged = rectify_frame(transformer, _frame(), JOINS, STEP_KMS, stackRejected=rejected)

    # ASSERT: BIT 8 ONLY, AND ONLY NEXT TO THE PIXEL
    flagged = ((merged.qual & QUAL_STACK_REJECTED) > 0)[:, merged.wavelength < 550.0]
    assert flagged.any()
    assert abs(merged.wavelength[merged.wavelength < 550.0][np.argwhere(flagged)[:, 1]] - 501.0).max() < 0.2
    assert not ((merged.qual & QUAL_MASKED_PIXEL) > 0).any()


def test_a_transformer_serves_two_frames_without_the_first_frames_flags_leaking_into_the_second(
    full_slit_transformer,
) -> None:
    # ARRANGE: THE FIRST FRAME HAS A BAD PIXEL AND A REJECTION, THE SECOND HAS NEITHER
    flagged = np.zeros((DETECTOR_ROWS, DETECTOR_COLUMNS), dtype=bool)
    flagged[18, 10] = True
    transformer = full_slit_transformer()
    first = rectify_frame(transformer, _frame(mask=flagged), JOINS, STEP_KMS, stackRejected=flagged)

    # ACT
    second = rectify_frame(transformer, _frame(), JOINS, STEP_KMS)

    # ASSERT
    assert (first.qual & (QUAL_MASKED_PIXEL | QUAL_STACK_REJECTED)).any()
    assert not (second.qual & (QUAL_MASKED_PIXEL | QUAL_STACK_REJECTED)).any()


def test_the_error_of_a_cell_is_the_squared_weight_sum_of_the_pixel_variances(full_slit_transformer) -> None:
    # ARRANGE
    transformer = full_slit_transformer()

    # ACT
    merged = rectify_frame(transformer, _frame(), JOINS, STEP_KMS)

    # ASSERT: A CELL OF ORDER 10 IS ONE FULL PIXEL (0.5 ARCSEC, 0.1 NM), SO ITS VARIANCE IS ONE PIXEL VARIANCE OR LESS
    # AFTER THE LOG-GRID RESAMPLING AVERAGES NEIGHBOURS
    variance = merged.variance[:, _bin_of(merged, 501.5)]
    assert (variance > 0).all()
    assert (variance <= SIGMA**2 + 1e-9).all()


def test_joins_that_do_not_chain_the_orders_of_the_frame_raise_a_value_error(full_slit_transformer) -> None:
    # ARRANGE: THE JOINS NAME ORDER 12, WHICH THE TRANSFORMER DOES NOT HAVE
    transformer = full_slit_transformer()

    # ACT, ASSERT
    with pytest.raises(ValueError, match="12"):
        rectify_frame(transformer, _frame(), {"12-10": 550.0}, STEP_KMS)


def test_no_joins_with_several_orders_raise_a_value_error(full_slit_transformer) -> None:
    # ARRANGE: THE 1D MERGE HAD ONE ORDER, BUT THE TRANSFORMER HAS TWO AND NOTHING SAYS WHICH ONE IT WAS
    transformer = full_slit_transformer()

    # ACT, ASSERT
    with pytest.raises(ValueError, match="no order join"):
        rectify_frame(transformer, _frame(), {}, STEP_KMS)


def test_the_orders_of_the_joins_alone_are_merged_when_the_transformer_holds_more(full_slit_transformer) -> None:
    # ARRANGE: THE 1D MERGE LOST ORDER 11, SO ITS JOINS HOLD ORDER 10 ONLY
    transformer = full_slit_transformer()

    # ACT
    merged = rectify_frame(transformer, _frame(), {}, STEP_KMS, orderNumbers=[10])

    # ASSERT
    assert (merged.flux[:, _bin_of(merged, 501.5)] > 0).all()
    assert merged.wavelength.max() < 504.0


def test_the_stack_rejection_map_is_true_where_any_stack_clipped_a_frame() -> None:
    # ARRANGE
    first = np.zeros((4, 4), dtype=np.uint8)
    first[0, 0] = 2
    second = np.zeros((4, 4), dtype=np.uint8)
    second[3, 3] = 1

    # ACT
    rejected = stack_rejection_map([first, second])

    # ASSERT
    assert rejected.dtype == bool
    assert rejected[0, 0]
    assert rejected[3, 3]
    assert rejected.sum() == 2


def test_the_stack_rejection_map_skips_a_frame_with_no_stack() -> None:
    # ARRANGE: A SINGLE FRAME HAS NO CLIP COUNT
    clipped = np.zeros((4, 4), dtype=np.uint8)
    clipped[1, 2] = 1

    # ACT
    rejected = stack_rejection_map([None, clipped])

    # ASSERT
    assert rejected.sum() == 1
    assert rejected[1, 2]


def test_the_stack_rejection_map_is_none_when_no_frame_was_stacked() -> None:
    # ACT, ASSERT
    assert stack_rejection_map([None, None]) is None
    assert stack_rejection_map([]) is None


def _merged_counts() -> object:
    """Return a merged 2D spectrum of two slit rows inside the 500 to 600 nm of the synthetic response curve."""
    from soxspipe.commonutils.rectified_spectrum import RectifiedOrder, merge_rectified_orders

    pixelNm = 0.05
    order = RectifiedOrder(
        wavelength=520.0 + pixelNm * np.arange(400),
        flux=np.full((2, 400), 300.0),
        variance=np.full((2, 400), 25.0),
        pixelScale=np.full(400, pixelNm),
    )
    return merge_rectified_orders({1: order}, {}, STEP_KMS)


def test_a_run_with_no_response_stays_in_counts() -> None:
    # ARRANGE
    from soxspipe.commonutils.rectified_frame import calibrate_rectified

    merged = _merged_counts()

    # ACT
    spectrum = calibrate_rectified(merged, None, log=None)

    # ASSERT
    assert not spectrum.isCalibrated
    np.testing.assert_array_equal(spectrum.flux, merged.flux)
    np.testing.assert_allclose(spectrum.err, np.sqrt(merged.variance))


def test_a_run_with_a_response_is_calibrated_by_the_factors_of_the_1d_calibration(tmp_path, log) -> None:
    # ARRANGE
    from soxspipe.commonutils.flux_calibration import calibration_factors
    from soxspipe.commonutils.rectified_frame import RectifiedCalibration, calibrate_rectified
    from soxspipe.commonutils.rectified_spectrum import flux_calibrate_rectified
    from tests.factories.flux_calibration import EXPOSURE_TIME, RESPONSE, WAVES, write_response

    merged = _merged_counts()
    responsePath = str(write_response(tmp_path, WAVES, RESPONSE))
    calibration = RectifiedCalibration(
        responseFunction=responsePath,
        extinctionPath="extinction.fits",
        airmass=1.3,
        exposureTime=EXPOSURE_TIME,
        arm="NIR",
        binning=2,
    )
    response, extinction = calibration_factors(merged.wavelength, responsePath, "extinction.fits", 1.3, "NIR", log)

    # ACT
    spectrum = calibrate_rectified(merged, calibration, log)

    # ASSERT
    expected = flux_calibrate_rectified(merged, response, extinction, EXPOSURE_TIME, 2)
    assert spectrum.isCalibrated
    np.testing.assert_array_equal(spectrum.flux, expected.flux)
    np.testing.assert_array_equal(spectrum.err, expected.err)
    assert (spectrum.flux[:, (spectrum.qual[0] & QUAL_NO_DATA) == 0] > 0).all()


def test_the_transformer_of_a_frame_is_a_full_slit_one_with_the_sky_shifts_of_the_extraction(
    synthetic_transformer, log
) -> None:
    # ARRANGE: THE FIXTURE PATCHES THE DISPERSION MAP, SO THE BUILDER MAKES A REAL TRANSFORMER ON THE SYNTHETIC MAP
    import pandas as pd

    from soxspipe.commonutils.rectified_frame import build_full_slit_transformer

    # ACT
    transformer = build_full_slit_transformer(
        log,
        {},
        pd.DataFrame({"order": [10, 11]}),
        "map.fits",
        "coefficients.fits",
        _frame(),
        skyShiftsNm={10: 0.125},
        skyCorrections=None,
    )

    # ASSERT: THE WHOLE SLIT IN THE STEP OF THE ARM, CENTRED ON THE SLIT, AND ORDER 10 SHIFTED BY THE SKY SHIFT
    assert transformer.fullSlit
    assert transformer.slitGridRows == 30
    assert transformer.slitGridStepArcsec == 0.4
    shifted = transformer.get_order_rectified()
    np.testing.assert_allclose(shifted[0]["wavelength"][0], 500.125 + 0.1 * np.arange(30), atol=1e-9)
    np.testing.assert_allclose(shifted[1]["wavelength"][0], 600.0 + 0.1 * np.arange(30), atol=1e-9)


@pytest.fixture
def alignment_scene(tmp_path):
    """Return a synthetic 2D map of four orders and its map images, as the shift-and-add plan holds them."""
    from soxspipe.commonutils.slit_alignment import build_two_d_map_images
    from tests.factories.slit_alignment import synthetic_alignment_map

    scene = synthetic_alignment_map(tmp_path)
    return scene, build_two_d_map_images(scene.wavelength, scene.slit, scene.orderMap)


def test_a_shifted_frame_is_rejected_where_either_difference_was_rejected(alignment_scene) -> None:
    # ARRANGE: THE STACKS CLIPPED A FRAME AT ROW 300, COLUMN 40 OF ORDER 1. THE B-A DIFFERENCE IS SHIFTED 3 PIXELS
    from soxspipe.commonutils.rectified_frame import combine_shifted_rejections
    from tests.factories.slit_alignment import PIXEL_ARCSEC

    scene, mapImages = alignment_scene
    rejected = np.zeros(scene.shape, dtype=bool)
    rejected[300, 40] = True

    # ACT
    combined = combine_shifted_rejections(rejected, {1: 3 * PIXEL_ARCSEC, 2: 0.0, 3: 0.0, 4: 0.0}, mapImages)

    # ASSERT: THE PIXEL STAYS (THE A-B DIFFERENCE), AND ITS SHIFTED COPY JOINS (THE B-A DIFFERENCE), 3 COLUMNS LOWER
    assert combined[300, 40]
    shifted = np.argwhere(combined[5:-5, :80] & (np.abs(scene.slit[5:-5, :80]) < 4.5)) + [5, 0]
    assert any(abs(row - 300) <= 2 and abs(column - 37) <= 2 for row, column in shifted)
    assert combined.sum() < 20


def test_a_shift_flags_no_rejection_where_nothing_was_rejected(alignment_scene) -> None:
    # ARRANGE: THE SHIFT FLAGS PIXELS WHOSE SOURCE IS OFF THE ORDER, WHICH ARE NOT REJECTIONS
    from soxspipe.commonutils.rectified_frame import combine_shifted_rejections
    from tests.factories.slit_alignment import PIXEL_ARCSEC

    scene, mapImages = alignment_scene
    rejected = np.zeros(scene.shape, dtype=bool)

    # ACT
    combined = combine_shifted_rejections(rejected, {1: 3 * PIXEL_ARCSEC, 2: -0.4, 3: 0.0, 4: 1.1}, mapImages)

    # ASSERT
    assert not combined.any()


def test_no_rejection_stays_none_through_a_shift() -> None:
    # ARRANGE
    from soxspipe.commonutils.rectified_frame import combine_shifted_rejections

    # ACT, ASSERT
    assert combine_shifted_rejections(None, {1: 0.5}, object()) is None


def test_the_only_order_of_a_frame_is_merged_when_the_1d_merge_had_no_join(full_slit_transformer) -> None:
    # ARRANGE: ONE ORDER WAS EXTRACTED, SO THE 1D MERGE REPORTED NO JOIN
    import pandas as pd

    transformer = full_slit_transformer(orderPixelTable=pd.DataFrame({"order": [10]}))

    # ACT
    merged = rectify_frame(transformer, _frame(), {}, STEP_KMS)

    # ASSERT
    assert (merged.flux[:, _bin_of(merged, 501.5)] > 0).all()
    assert merged.wavelength.max() < 504.0
