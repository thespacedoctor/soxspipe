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
from soxspipe.commonutils.rectified_frame import clipped_fraction_of_stacks, rectify_frame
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


def _fraction_at_one_pixel(fraction: float) -> np.ndarray:
    """Return a clipped-fraction image that is zero but for a block of pixels at 501.0 nm in order 10.

    A cell of order 10 is one detector row wide on this map, but its edges cut through pixel centres, so it is half of
    each of two rows. The block is four rows by three columns, so some cells lie wholly inside it.
    """
    image = np.zeros((DETECTOR_ROWS, DETECTOR_COLUMNS))
    image[16:20, 9:12] = fraction
    return image


def test_a_cell_is_stack_rejected_when_more_than_half_of_its_contributing_frames_were_clipped(
    full_slit_transformer,
) -> None:
    # ARRANGE: THE STACK CLIPPED 3 OF THE 4 FRAMES THAT CONTRIBUTED, IN A BLOCK OF PIXELS
    transformer = full_slit_transformer()

    # ACT
    merged = rectify_frame(transformer, _frame(), JOINS, STEP_KMS, clippedFraction=_fraction_at_one_pixel(0.75))

    # ASSERT: BIT 8 ONLY, AND ONLY NEXT TO THE PIXEL
    flagged = ((merged.qual & QUAL_STACK_REJECTED) > 0)[:, merged.wavelength < 550.0]
    assert flagged.any()
    assert abs(merged.wavelength[merged.wavelength < 550.0][np.argwhere(flagged)[:, 1]] - 501.0).max() < 0.2
    assert not ((merged.qual & QUAL_MASKED_PIXEL) > 0).any()


def test_a_cell_that_is_half_a_clipped_pixel_is_not_stack_rejected(full_slit_transformer) -> None:
    # ARRANGE: ONE PIXEL WITH 3 OF 4 FRAMES CLIPPED. EACH CELL IS HALF OF TWO PIXEL ROWS, SO IT TAKES THE MEAN OF THAT
    # PIXEL AND ITS UNCLIPPED NEIGHBOUR, ABOUT 0.375, WHICH IS NOT MORE THAN HALF
    transformer = full_slit_transformer()
    image = np.zeros((DETECTOR_ROWS, DETECTOR_COLUMNS))
    image[18, 10] = 0.75

    # ACT
    merged = rectify_frame(transformer, _frame(), JOINS, STEP_KMS, clippedFraction=image)

    # ASSERT
    assert not ((merged.qual & QUAL_STACK_REJECTED) > 0).any()


@pytest.mark.parametrize("fraction", [0.25, 0.5])
def test_a_cell_is_not_stack_rejected_when_half_or_fewer_of_its_contributing_frames_were_clipped(
    full_slit_transformer, fraction: float
) -> None:
    # ARRANGE: ONE OF FOUR FRAMES, AND TWO OF FOUR, WERE CLIPPED. "MORE THAN HALF" LEAVES BOTH UNFLAGGED
    transformer = full_slit_transformer()

    # ACT
    merged = rectify_frame(transformer, _frame(), JOINS, STEP_KMS, clippedFraction=_fraction_at_one_pixel(fraction))

    # ASSERT
    assert not ((merged.qual & QUAL_STACK_REJECTED) > 0).any()


def test_a_cell_takes_the_area_weighted_mean_of_the_clipped_fractions_of_its_pixels(full_slit_transformer) -> None:
    # ARRANGE: EVERY FRAME WAS CLIPPED IN SIX ROWS OF PIXELS AND NONE ELSEWHERE. A CELL ON THE EDGE OF THE BLOCK IS HALF
    # CLIPPED AND HALF NOT, SO ITS MEAN IS EXACTLY HALF, WHICH IS NOT MORE THAN HALF
    transformer = full_slit_transformer()
    fraction = np.zeros((DETECTOR_ROWS, DETECTOR_COLUMNS))
    fraction[16:22, :] = 1.0

    # ACT
    merged = rectify_frame(transformer, _frame(), JOINS, STEP_KMS, clippedFraction=fraction)

    # ASSERT: THE CELLS INSIDE THE BLOCK ARE FLAGGED AND THE EDGE CELLS ARE NOT: ABOUT FIVE SLIT ROWS OF THE SIX
    flagged = ((merged.qual & QUAL_STACK_REJECTED) > 0)[:, merged.wavelength < 550.0]
    assert 4 <= flagged.any(axis=1).sum() <= 6


def test_a_transformer_serves_two_frames_without_the_first_frames_flags_leaking_into_the_second(
    full_slit_transformer,
) -> None:
    # ARRANGE: THE FIRST FRAME HAS A BAD PIXEL AND A REJECTION, THE SECOND HAS NEITHER
    flagged = np.zeros((DETECTOR_ROWS, DETECTOR_COLUMNS), dtype=bool)
    flagged[18, 10] = True
    transformer = full_slit_transformer()
    first = rectify_frame(transformer, _frame(mask=flagged), JOINS, STEP_KMS, clippedFraction=flagged)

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


def _small_frame() -> CCDData:
    """Return a 4 by 4 frame with no mask."""
    return CCDData(np.ones((4, 4)), unit=u.electron, mask=np.zeros((4, 4), dtype=bool))


def _stack(clipped: dict[tuple[int, int], int], frames: int = 4, masked: tuple[tuple[int, int], ...] = ()) -> CCDData:
    """Return a stack of ``frames`` frames with its counts, and ``masked`` pixels that a mask left out of one frame."""
    stack = _small_frame()
    count = np.zeros((4, 4), dtype=np.uint16)
    for position, number in clipped.items():
        count[position] = number
    contributing = np.full((4, 4), frames, dtype=np.uint16)
    for position in masked:
        contributing[position] -= 1
    stack.clippedCount = count
    stack.contributingCount = contributing
    return stack


def test_the_clipped_fraction_of_a_stack_is_its_clipped_frames_over_its_contributing_frames() -> None:
    # ARRANGE: AT (0, 0) 3 OF 4 FRAMES WERE CLIPPED. AT (1, 1) 1 OF 3 THAT CONTRIBUTED, A MASK HAVING LEFT ONE OUT
    stack = _stack({(0, 0): 3, (1, 1): 1}, masked=((1, 1),))

    # ACT
    fraction = clipped_fraction_of_stacks([stack])

    # ASSERT: THE FRAME THAT AN INPUT MASK LEFT OUT DOES NOT COUNT AS CONTRIBUTING
    assert fraction[0, 0] == pytest.approx(0.75)
    assert fraction[1, 1] == pytest.approx(1 / 3)
    assert fraction[2, 2] == 0.0
    assert fraction.dtype == np.float32


def test_the_two_stacks_of_a_pair_pool_their_clipped_and_contributing_frames() -> None:
    # ARRANGE: THE A STACK CLIPPED 2 OF 4 FRAMES AT (0, 0), THE B STACK 1 OF 2 THERE, SO THE PAIR CLIPPED 3 OF 6
    first = _stack({(0, 0): 2, (3, 3): 4})
    second = _stack({(0, 0): 1, (2, 2): 2}, frames=2)

    # ACT
    fraction = clipped_fraction_of_stacks([first, second])

    # ASSERT: ONE RULE FOR THE A-B FRAME: CLIPPED FRAMES OVER ALL THE FRAMES OF BOTH STACKS
    assert fraction[0, 0] == pytest.approx(0.5)
    assert fraction[3, 3] == pytest.approx(4 / 6)
    assert fraction[2, 2] == pytest.approx(2 / 6)


def test_a_stack_of_one_frame_adds_one_unclipped_contributing_frame_where_it_is_not_masked() -> None:
    # ARRANGE: THE B SIDE IS ONE FRAME, WHICH CARRIES NO COUNT AND IS MASKED AT (0, 0)
    first = _stack({(0, 0): 3, (1, 1): 2})
    single = _small_frame()
    single.mask[0, 0] = True

    # ACT
    fraction = clipped_fraction_of_stacks([first, single])

    # ASSERT: AT (1, 1) 2 OF 5 FRAMES, AT (0, 0) 3 OF 4 BECAUSE THE SINGLE FRAME IS MASKED THERE
    assert fraction[1, 1] == pytest.approx(2 / 5)
    assert fraction[0, 0] == pytest.approx(3 / 4)


def test_the_clipped_fraction_is_none_when_no_frame_was_stacked() -> None:
    # ARRANGE: A SINGLE FRAME CARRIES NO COUNT
    single = _small_frame()

    # ACT, ASSERT
    assert clipped_fraction_of_stacks([single, single]) is None
    assert clipped_fraction_of_stacks([]) is None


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


def test_a_shifted_frame_averages_the_clipped_fraction_of_the_difference_with_that_of_its_shifted_copy(
    alignment_scene,
) -> None:
    # ARRANGE: ONE PIXEL OF ORDER 1 (ROW 300, COLUMN 40) HAD ALL ITS FRAMES CLIPPED. THE B-A HALF IS SHIFTED 3 PIXELS
    from soxspipe.commonutils.rectified_frame import combine_shifted_fractions
    from tests.factories.slit_alignment import PIXEL_ARCSEC

    scene, mapImages = alignment_scene
    fraction = np.zeros(scene.shape, dtype=np.float32)
    fraction[300, 40] = 1.0

    # ACT
    combined = combine_shifted_fractions(fraction, {1: 3 * PIXEL_ARCSEC, 2: 0.0, 3: 0.0, 4: 0.0}, mapImages)

    # ASSERT: THE COMBINED FRAME IS THE MEAN OF TWO HALVES. THE PIXEL IS CLIPPED IN ONE HALF AND ITS SHIFTED COPY (3
    # COLUMNS LOWER) IN THE OTHER, SO NEITHER REACHES MORE THAN HALF OF THE FRAMES THAT CONTRIBUTE
    assert combined[300, 40] == pytest.approx(0.5, abs=0.05)
    window = combined[295:306, 30:45]
    assert window.max() <= 0.5 + 0.05
    assert combined.sum() < 5


def test_a_pixel_clipped_in_every_frame_of_both_halves_stays_over_half_after_the_shift(alignment_scene) -> None:
    # ARRANGE: EVERY PIXEL IS CLIPPED IN ALL ITS FRAMES, INCLUDING THOSE WHOSE SHIFTED SOURCE IS OFF THE ORDER
    from soxspipe.commonutils.rectified_frame import combine_shifted_fractions
    from tests.factories.slit_alignment import PIXEL_ARCSEC

    scene, mapImages = alignment_scene
    fraction = np.ones(scene.shape, dtype=np.float32)

    # ACT
    combined = combine_shifted_fractions(fraction, {1: 3 * PIXEL_ARCSEC, 2: -0.4, 3: 0.0, 4: 1.1}, mapImages)

    # ASSERT: A PIXEL WHOSE SHIFTED SOURCE IS OFF THE ORDER HAS NO SECOND HALF, SO IT KEEPS ITS OWN FRACTION
    np.testing.assert_allclose(combined, 1.0, atol=1e-5)


def test_a_shift_gives_no_clipped_fraction_where_nothing_was_clipped(alignment_scene) -> None:
    # ARRANGE
    from soxspipe.commonutils.rectified_frame import combine_shifted_fractions
    from tests.factories.slit_alignment import PIXEL_ARCSEC

    scene, mapImages = alignment_scene

    # ACT
    combined = combine_shifted_fractions(
        np.zeros(scene.shape, dtype=np.float32), {1: 3 * PIXEL_ARCSEC, 2: -0.4, 3: 0.0, 4: 1.1}, mapImages
    )

    # ASSERT
    assert not combined.any()


def test_no_clipped_fraction_stays_none_through_a_shift() -> None:
    # ARRANGE
    from soxspipe.commonutils.rectified_frame import combine_shifted_fractions

    # ACT, ASSERT
    assert combine_shifted_fractions(None, {1: 0.5}, object()) is None


def test_the_only_order_of_a_frame_is_merged_when_the_1d_merge_had_no_join(full_slit_transformer) -> None:
    # ARRANGE: ONE ORDER WAS EXTRACTED, SO THE 1D MERGE REPORTED NO JOIN
    import pandas as pd

    transformer = full_slit_transformer(orderPixelTable=pd.DataFrame({"order": [10]}))

    # ACT
    merged = rectify_frame(transformer, _frame(), {}, STEP_KMS)

    # ASSERT
    assert (merged.flux[:, _bin_of(merged, 501.5)] > 0).all()
    assert merged.wavelength.max() < 504.0


def test_the_rectified_orders_merged_later_equal_the_frame_merged_at_once(full_slit_transformer) -> None:
    # ARRANGE
    from soxspipe.commonutils.rectified_frame import merge_extracted_orders, rectify_orders

    transformer = full_slit_transformer()
    rejected = np.zeros((DETECTOR_ROWS, DETECTOR_COLUMNS), dtype=bool)
    rejected[18, 10] = True

    # ACT
    orders = rectify_orders(transformer, _frame(), rejected)
    later = merge_extracted_orders(orders, JOINS, STEP_KMS)

    # ASSERT: THE JOINS ARE NOT NEEDED UNTIL THE MERGE, SO THE 1D STACK'S FINAL JOINS CAN BE USED
    atOnce = rectify_frame(transformer, _frame(), JOINS, STEP_KMS, clippedFraction=rejected)
    assert sorted(orders) == [10, 11]
    np.testing.assert_array_equal(later.flux, atOnce.flux)
    np.testing.assert_array_equal(later.qual, atOnce.qual)


def test_the_orders_are_cut_at_the_joins_given_at_the_merge(full_slit_transformer) -> None:
    # ARRANGE: THE SAME RECTIFIED ORDERS, MERGED WITH TWO DIFFERENT JOINS IN THE GAP BETWEEN THEM
    from soxspipe.commonutils.rectified_frame import merge_extracted_orders, rectify_orders

    orders = rectify_orders(full_slit_transformer(), _frame(), None)

    # ACT
    first = merge_extracted_orders(orders, {"11-10": 540.0}, STEP_KMS)
    second = merge_extracted_orders(orders, {"11-10": 560.0}, STEP_KMS)

    # ASSERT: THE JOIN IS SNAPPED TO A BIN EDGE, SO IT SHOWS IN THE RESULT
    assert first.joinWavelengths != second.joinWavelengths
    assert abs(first.joinWavelengths[0] - 540.0) < 0.1
    assert abs(second.joinWavelengths[0] - 560.0) < 0.1


def test_a_frame_has_no_unsubtracted_version_apart_from_the_masks_of_the_sky_subtracted_one() -> None:
    # ARRANGE: THE SKY SUBTRACTION FLAGGED A PIXEL THAT THE DETRENDED FRAME DOES NOT FLAG
    from soxspipe.commonutils.rectified_frame import unsubtracted_frame

    detrended = _frame(9.0)
    detrended.mask[3, 4] = True
    skySubtracted = _frame(2.0)
    skySubtracted.mask[5, 6] = True

    # ACT
    kept = unsubtracted_frame(detrended, skySubtracted)

    # ASSERT: THE COUNTS ARE THE DETRENDED ONES, BOTH FLAGS ARE SET, AND NEITHER INPUT CHANGED
    assert (kept.data == 9.0).all()
    assert kept.mask[3, 4]
    assert kept.mask[5, 6]
    assert not detrended.mask[5, 6]
    assert not skySubtracted.mask[3, 4]
    assert kept.uncertainty is detrended.uncertainty


def test_a_frame_with_no_mask_takes_the_mask_of_the_sky_subtracted_frame() -> None:
    # ARRANGE
    from soxspipe.commonutils.rectified_frame import unsubtracted_frame

    detrended = _frame(9.0)
    detrended.mask = None
    skySubtracted = _frame(2.0)
    skySubtracted.mask[5, 6] = True

    # ACT
    kept = unsubtracted_frame(detrended, skySubtracted)

    # ASSERT
    assert kept.mask[5, 6]
    assert kept.mask.sum() == 1


def _merged_row(flux: list[float], variance: list[float], qual: list[int], firstIndex: int = 0) -> object:
    from soxspipe.commonutils.log_wavelength_grid import grid_wavelength
    from soxspipe.commonutils.rectified_spectrum import RectifiedMerged

    return RectifiedMerged(
        firstIndex=firstIndex,
        wavelength=grid_wavelength(firstIndex + np.arange(len(flux)), STEP_KMS),
        flux=np.array([flux], dtype=float),
        variance=np.array([variance], dtype=float),
        qual=np.array([qual], dtype=np.int32),
        joinWavelengths=(),
    )


def test_the_mean_of_two_positions_has_the_mean_flux_and_the_variance_of_a_mean() -> None:
    # ARRANGE
    from soxspipe.commonutils.rectified_frame import mean_merged

    first = _merged_row([10.0, 20.0], [4.0, 4.0], [0, 0])
    second = _merged_row([30.0, 40.0], [8.0, 8.0], [0, 0])

    # ACT
    mean = mean_merged([first, second], STEP_KMS)

    # ASSERT: THE 1D STACK OF TWO SPECTRA IS THEIR MEAN, WITH VARIANCE SUM / N**2
    np.testing.assert_allclose(mean.flux, [[20.0, 30.0]])
    np.testing.assert_allclose(mean.variance, [[3.0, 3.0]])
    assert (mean.qual == 0).all()


def test_the_mean_leaves_out_a_position_with_no_data_and_flags_the_cell_as_stack_rejected() -> None:
    # ARRANGE: THE SECOND POSITION HAS NO DATA IN THE FIRST CELL, AND NEITHER HAS ANY IN THE SECOND
    from soxspipe.commonutils.rectified_frame import mean_merged

    first = _merged_row([10.0, 0.0, 5.0], [4.0, 0.0, 1.0], [2, QUAL_NO_DATA, 0])
    second = _merged_row([0.0, 0.0, 7.0], [0.0, 0.0, 1.0], [QUAL_NO_DATA, QUAL_NO_DATA, 0])

    # ACT
    mean = mean_merged([first, second], STEP_KMS)

    # ASSERT: ONE CONTRIBUTOR GIVES ITS OWN VALUES AND BITS PLUS BIT 8, NONE GIVES BIT 1 ALONE, TWO GIVE THE MEAN
    assert mean.flux[0, 0] == 10.0
    assert mean.variance[0, 0] == 4.0
    assert mean.qual[0, 0] == QUAL_MASKED_PIXEL | QUAL_STACK_REJECTED
    assert mean.flux[0, 1] == 0.0
    assert mean.qual[0, 1] == QUAL_NO_DATA
    assert mean.flux[0, 2] == 6.0
    assert mean.qual[0, 2] == 0


def test_the_mean_of_one_position_is_that_position() -> None:
    # ARRANGE
    from soxspipe.commonutils.rectified_frame import mean_merged

    only = _merged_row([10.0, 20.0], [4.0, 4.0], [0, 0])

    # ACT, ASSERT
    assert mean_merged([only], STEP_KMS) is only


def test_the_extractions_of_two_positions_merge_with_the_joins_of_the_stack_and_average(full_slit_transformer) -> None:
    # ARRANGE: TWO POSITIONS OF ONE SOF, THE SECOND WITH TWICE THE FLUX, AND THE SKY-SUBTRACTED FRAME ONLY
    from soxspipe.commonutils.rectified_frame import RectifiedExtraction, merge_extractions, rectify_orders

    transformer = full_slit_transformer()
    positions = [
        RectifiedExtraction(rectify_orders(transformer, _frame(level), None), None, STEP_KMS, 0.5)
        for level in (6.0, 12.0)
    ]

    # ACT
    merged = merge_extractions(positions, JOINS)

    # ASSERT: THE MEAN OF THE TWO LEVELS, AND NO FRAME BEFORE SKY SUBTRACTION
    single = rectify_frame(transformer, _frame(9.0), JOINS, STEP_KMS)
    np.testing.assert_allclose(merged.skySubtracted.flux, single.flux)
    assert merged.noSkySub is None
    assert merged.stepKms == STEP_KMS
    assert merged.slitStepArcsec == 0.5


def test_the_frame_before_sky_subtraction_merges_too_when_every_position_has_it(full_slit_transformer) -> None:
    # ARRANGE
    from soxspipe.commonutils.rectified_frame import RectifiedExtraction, merge_extractions, rectify_orders

    transformer = full_slit_transformer()
    orders = rectify_orders(transformer, _frame(), None)
    extraction = RectifiedExtraction(orders, orders, STEP_KMS, 0.5)

    # ACT
    merged = merge_extractions([extraction], JOINS)

    # ASSERT
    np.testing.assert_array_equal(merged.noSkySub.flux, merged.skySubtracted.flux)


def test_merging_no_extraction_raises_a_value_error() -> None:
    # ARRANGE
    from soxspipe.commonutils.rectified_frame import merge_extractions

    # ACT, ASSERT
    with pytest.raises(ValueError, match="no rectified extraction"):
        merge_extractions([], JOINS)


def test_positions_that_cover_different_bins_average_on_the_union_of_their_grids() -> None:
    # ARRANGE: THE FIRST POSITION COVERS BINS 0 TO 3 AND THE SECOND BINS 2 TO 5, AS THE ORDERS' COVERAGE DIFFERS
    from soxspipe.commonutils.log_wavelength_grid import grid_wavelength
    from soxspipe.commonutils.rectified_frame import mean_merged

    first = _merged_row([10.0, 10.0, 10.0, 10.0], [4.0] * 4, [0] * 4, firstIndex=0)
    second = _merged_row([30.0, 30.0, 30.0, 30.0], [4.0] * 4, [0] * 4, firstIndex=2)

    # ACT
    mean = mean_merged([first, second], STEP_KMS)

    # ASSERT: SIX BINS ON THE GRID. WHERE ONE POSITION HAS NO BIN, THE OTHER'S VALUE STANDS: A SPECTRUM WITH NO ROW IN
    # A BIN IS NOT REJECTED THERE, AS IN THE 1D STACK
    assert mean.firstIndex == 0
    np.testing.assert_allclose(mean.wavelength, grid_wavelength(np.arange(6), STEP_KMS), rtol=1e-12)
    np.testing.assert_allclose(mean.flux, [[10.0, 10.0, 20.0, 20.0, 30.0, 30.0]])
    np.testing.assert_allclose(mean.variance, [[4.0, 4.0, 2.0, 2.0, 4.0, 4.0]])
    assert (mean.qual == 0).all()
