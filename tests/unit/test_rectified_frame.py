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

from soxspipe.commonutils.qual_bits import QUAL_CLIP_REJECTED, QUAL_MASKED_PIXEL, QUAL_NO_DATA, QUAL_STACK_REJECTED
from soxspipe.commonutils.rectified_frame import CLIP_REJECT_IMAGE, merge_extracted_orders, rectify_orders
from soxspipe.commonutils.stack_counts import StackCounts
from tests.factories.stacks import unclipped_counts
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


def _rectify_and_merge(
    transformer,
    frame: CCDData,
    joins,
    stackCounts: StackCounts | None = None,
    orderNumbers=None,
    clipRejects: np.ndarray | None = None,
):
    """Rectify a frame and merge its orders at the given joins, as a recipe does in two steps."""
    orders = rectify_orders(transformer, frame, stackCounts, clipRejects)
    return merge_extracted_orders(orders, joins, STEP_KMS, orderNumbers)


def _bin_of(merged: object, wavelength: float) -> int:
    return int(np.argmin(np.abs(merged.wavelength - wavelength)))


def test_the_merged_frame_has_one_row_for_each_step_of_the_slit_and_data_only_where_the_orders_are(
    full_slit_transformer,
) -> None:
    # ARRANGE
    transformer = full_slit_transformer()

    # ACT
    merged = _rectify_and_merge(transformer, _frame(), JOINS)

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
    merged = _rectify_and_merge(transformer, _frame(mask=mask), JOINS)

    # ASSERT
    flagged = ((merged.qual & QUAL_MASKED_PIXEL) > 0)[:, merged.wavelength < 550.0]
    assert flagged.any()
    assert abs(merged.wavelength[merged.wavelength < 550.0][np.argwhere(flagged)[:, 1]] - 501.0).max() < 0.2
    assert not ((merged.qual & QUAL_STACK_REJECTED) > 0).any()


def test_a_clip_reject_in_a_detector_pixel_sets_clip_rejected_bit_in_the_cells_it_falls_in_and_not_masked_pixel_bit(
    full_slit_transformer,
) -> None:
    # ARRANGE: THE RESIDUAL CLIP REJECTED THE PIXEL AT DETECTOR ROW 18 (THE SLIT CENTRE), COLUMN 10 (501.0 NM IN
    # ORDER 10)
    clipRejects = np.zeros((DETECTOR_ROWS, DETECTOR_COLUMNS), dtype=bool)
    clipRejects[18, 10] = True
    transformer = full_slit_transformer()

    # ACT
    merged = _rectify_and_merge(transformer, _frame(), JOINS, clipRejects=clipRejects)

    # ASSERT: THE CELLS OF ORDER 10 AROUND THE PIXEL CARRY QUAL_CLIP_REJECTED, AND NOTHING ELSE DOES
    inOrder10 = merged.wavelength < 550.0
    flagged = ((merged.qual & QUAL_CLIP_REJECTED) > 0)[:, inOrder10]
    assert flagged.any()
    assert abs(merged.wavelength[inOrder10][np.argwhere(flagged)[:, 1]] - 501.0).max() < 0.2
    # THE PIXEL IS ON THE SLIT CENTRE, SO IT FALLS HALF IN THE ROW BELOW IT AND HALF IN THE ROW ABOVE (0.5 ARCSEC ROWS)
    assert sorted(set(np.argwhere(flagged)[:, 0])) == [SLIT_ROWS // 2 - 1, SLIT_ROWS // 2]
    assert not ((merged.qual & QUAL_MASKED_PIXEL) > 0).any()


def test_no_clip_rejects_set_no_clip_rejected_bit(full_slit_transformer) -> None:
    # ARRANGE
    transformer = full_slit_transformer()

    # ACT
    merged = _rectify_and_merge(transformer, _frame(), JOINS)

    # ASSERT
    assert not ((merged.qual & QUAL_CLIP_REJECTED) > 0).any()


def test_the_clip_rejects_of_one_frame_do_not_carry_over_to_the_next_frame_on_the_same_transformer(
    full_slit_transformer,
) -> None:
    # ARRANGE: THE TRANSFORMER KEEPS WHAT IT CACHED FOR THE FIRST FRAME
    clipRejects = np.zeros((DETECTOR_ROWS, DETECTOR_COLUMNS), dtype=bool)
    clipRejects[18, 10] = True
    transformer = full_slit_transformer()
    _rectify_and_merge(transformer, _frame(), JOINS, clipRejects=clipRejects)

    # ACT
    merged = _rectify_and_merge(transformer, _frame(), JOINS)

    # ASSERT
    assert not ((merged.qual & QUAL_CLIP_REJECTED) > 0).any()


def test_the_clip_reject_image_of_an_earlier_frame_is_not_kept_for_a_frame_with_no_clip_rejects(
    full_slit_transformer,
) -> None:
    # ARRANGE: THE TRANSFORMER KEEPS THE CLIP-REJECT IMAGE OF THE FIRST FRAME UNLESS THE NEXT FRAME REPLACES IT
    clipRejects = np.zeros((DETECTOR_ROWS, DETECTOR_COLUMNS), dtype=bool)
    clipRejects[18, 10] = True
    transformer = full_slit_transformer()
    rectify_orders(transformer, _frame(), None, clipRejects)

    # ACT
    rectify_orders(transformer, _frame(), None)

    # ASSERT: THE IMAGE IS GONE, NOT ZEROED, SO NO RESAMPLING PASS WAS SPENT ON IT
    for image in transformer.get_order_rectified():
        assert CLIP_REJECT_IMAGE not in image


FRAMES = 4


def _counts_at_one_block(clipped: float) -> StackCounts:
    """Return the counts of a stack of four frames that clipped ``clipped`` of them in a block of pixels at 501.0 nm.

    A cell of order 10 is one detector row wide on this map, but its edges cut through pixel centres, so it is half of
    each of two rows. The block is four rows by three columns, so some cells lie wholly inside it.
    """
    image = np.zeros((DETECTOR_ROWS, DETECTOR_COLUMNS))
    image[16:20, 9:12] = clipped
    return StackCounts(image, np.full(image.shape, float(FRAMES)))


def test_a_cell_is_stack_rejected_when_more_than_half_of_its_contributing_frames_were_clipped(
    full_slit_transformer,
) -> None:
    # ARRANGE: THE STACK CLIPPED 3 OF THE 4 FRAMES THAT CONTRIBUTED, IN A BLOCK OF PIXELS
    transformer = full_slit_transformer()

    # ACT
    merged = _rectify_and_merge(transformer, _frame(), JOINS, _counts_at_one_block(3.0))

    # ASSERT: QUAL_STACK_REJECTED ONLY, AND ONLY NEXT TO THE PIXEL
    flagged = ((merged.qual & QUAL_STACK_REJECTED) > 0)[:, merged.wavelength < 550.0]
    assert flagged.any()
    assert abs(merged.wavelength[merged.wavelength < 550.0][np.argwhere(flagged)[:, 1]] - 501.0).max() < 0.2
    assert not ((merged.qual & QUAL_MASKED_PIXEL) > 0).any()


def test_a_cell_that_is_half_a_clipped_pixel_is_not_stack_rejected(full_slit_transformer) -> None:
    # ARRANGE: ONE PIXEL WITH 3 OF 4 FRAMES CLIPPED. EACH CELL IS HALF OF TWO PIXEL ROWS, SO IT TAKES THE MEAN OF THAT
    # PIXEL AND ITS UNCLIPPED NEIGHBOUR, ABOUT 0.375, WHICH IS NOT MORE THAN HALF
    transformer = full_slit_transformer()
    image = np.zeros((DETECTOR_ROWS, DETECTOR_COLUMNS))
    image[18, 10] = 3.0
    counts = StackCounts(image, np.full(image.shape, float(FRAMES)))

    # ACT
    merged = _rectify_and_merge(transformer, _frame(), JOINS, counts)

    # ASSERT
    assert not ((merged.qual & QUAL_STACK_REJECTED) > 0).any()


@pytest.mark.parametrize("clipped", [1.0, 2.0])
def test_a_cell_is_not_stack_rejected_when_half_or_fewer_of_its_contributing_frames_were_clipped(
    full_slit_transformer, clipped: float
) -> None:
    # ARRANGE: ONE OF FOUR FRAMES, AND TWO OF FOUR, WERE CLIPPED. "MORE THAN HALF" LEAVES BOTH UNFLAGGED
    transformer = full_slit_transformer()

    # ACT
    merged = _rectify_and_merge(transformer, _frame(), JOINS, _counts_at_one_block(clipped))

    # ASSERT
    assert not ((merged.qual & QUAL_STACK_REJECTED) > 0).any()


def test_a_cell_takes_the_area_weighted_mean_of_the_clipped_fractions_of_its_pixels(full_slit_transformer) -> None:
    # ARRANGE: EVERY FRAME WAS CLIPPED IN SIX ROWS OF PIXELS AND NONE ELSEWHERE. A CELL ON THE EDGE OF THE BLOCK IS HALF
    # CLIPPED AND HALF NOT, SO ITS MEAN IS EXACTLY HALF, WHICH IS NOT MORE THAN HALF
    transformer = full_slit_transformer()
    clipped = np.zeros((DETECTOR_ROWS, DETECTOR_COLUMNS))
    clipped[16:22, :] = float(FRAMES)
    counts = StackCounts(clipped, np.full(clipped.shape, float(FRAMES)))

    # ACT
    merged = _rectify_and_merge(transformer, _frame(), JOINS, counts)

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
    block = np.zeros(flagged.shape)
    block[16:22, :] = float(FRAMES)
    first = _rectify_and_merge(
        transformer, _frame(mask=flagged), JOINS, StackCounts(block, np.full(block.shape, float(FRAMES)))
    )

    # ACT
    second = _rectify_and_merge(transformer, _frame(), JOINS)

    # ASSERT
    assert (first.qual & (QUAL_MASKED_PIXEL | QUAL_STACK_REJECTED)).any()
    assert not (second.qual & (QUAL_MASKED_PIXEL | QUAL_STACK_REJECTED)).any()


def test_the_error_of_a_cell_is_the_squared_weight_sum_of_the_pixel_variances(full_slit_transformer) -> None:
    # ARRANGE
    transformer = full_slit_transformer()

    # ACT
    merged = _rectify_and_merge(transformer, _frame(), JOINS)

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
        _rectify_and_merge(transformer, _frame(), {"12-10": 550.0})


def test_no_joins_with_several_orders_raise_a_value_error(full_slit_transformer) -> None:
    # ARRANGE: THE 1D MERGE HAD ONE ORDER, BUT THE TRANSFORMER HAS TWO AND NOTHING SAYS WHICH ONE IT WAS
    transformer = full_slit_transformer()

    # ACT, ASSERT
    with pytest.raises(ValueError, match="no order join"):
        _rectify_and_merge(transformer, _frame(), {})


def test_the_orders_of_the_joins_alone_are_merged_when_the_transformer_holds_more(full_slit_transformer) -> None:
    # ARRANGE: THE 1D MERGE LOST ORDER 11, SO ITS JOINS HOLD ORDER 10 ONLY
    transformer = full_slit_transformer()

    # ACT
    merged = _rectify_and_merge(transformer, _frame(), {}, orderNumbers=[10])

    # ASSERT
    assert (merged.flux[:, _bin_of(merged, 501.5)] > 0).all()
    assert merged.wavelength.max() < 504.0


def _merged_counts() -> object:
    """Return a merged 2D spectrum of two slit rows inside the 500 to 600 nm of the synthetic response curve."""
    from soxspipe.commonutils.rectified_spectrum import RectifiedOrder, merge_rectified_orders

    pixelNm = 0.05
    order = RectifiedOrder(
        wavelength=520.0 + pixelNm * np.arange(400),
        flux=np.full((2, 400), 300.0),
        variance=np.full((2, 400), 25.0),
        pixelScale=np.full(400, pixelNm),
        **unclipped_counts((2, 400)),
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


def _fraction(counts: StackCounts) -> np.ndarray:
    """Return the clipped frames over the contributing frames, 0 where none contributed."""
    return np.divide(
        counts.clipped, counts.contributing, out=np.zeros(np.shape(counts.clipped)), where=counts.contributing > 0
    )


def test_a_shifted_frame_pools_the_counts_of_the_difference_with_those_of_its_shifted_copy(alignment_scene) -> None:
    # ARRANGE: ONE PIXEL OF ORDER 1 (ROW 300, COLUMN 40) HAD ALL 4 OF ITS FRAMES CLIPPED. THE B-A HALF IS SHIFTED 3
    # PIXELS
    from soxspipe.commonutils.rectified_frame import combine_shifted_counts
    from tests.factories.slit_alignment import PIXEL_ARCSEC

    scene, mapImages = alignment_scene
    clipped = np.zeros(scene.shape, dtype=np.float32)
    clipped[300, 40] = 4.0
    counts = StackCounts(clipped, np.full(scene.shape, 4.0, dtype=np.float32))

    # ACT
    combined = combine_shifted_counts(counts, {1: 3 * PIXEL_ARCSEC, 2: 0.0, 3: 0.0, 4: 0.0}, mapImages)

    # ASSERT: THE PIXEL IS CLIPPED IN ONE HALF AND ITS SHIFTED COPY IN THE OTHER IS NOT, SO 4 OF 8 FRAMES, NOT MORE
    # THAN HALF
    fraction = _fraction(combined)
    assert fraction[300, 40] == pytest.approx(0.5, abs=0.05)
    assert fraction[295:306, 30:45].max() <= 0.5 + 0.05
    assert fraction.sum() < 5


def test_the_halves_of_a_shifted_frame_pool_by_frames_not_by_the_mean_of_their_fractions(alignment_scene) -> None:
    # ARRANGE: THE PIXEL CLIPPED 4 OF 4 FRAMES, BUT THE PIXEL 3 AWAY THAT THE SHIFT BRINGS ON TOP OF IT HAD 12 FRAMES
    # AND
    # CLIPPED NONE. THE MEAN OF THE TWO FRACTIONS WOULD BE 0.5, BUT THE FRAMES ARE 4 OF 16
    from soxspipe.commonutils.rectified_frame import combine_shifted_counts
    from tests.factories.slit_alignment import PIXEL_ARCSEC

    scene, mapImages = alignment_scene
    clipped = np.zeros(scene.shape, dtype=np.float32)
    contributing = np.full(scene.shape, 12.0, dtype=np.float32)
    clipped[300, 40] = 4.0
    contributing[300, 40] = 4.0
    counts = StackCounts(clipped, contributing)

    # ACT
    combined = combine_shifted_counts(counts, {1: 3 * PIXEL_ARCSEC, 2: 0.0, 3: 0.0, 4: 0.0}, mapImages)

    # ASSERT
    assert combined.clipped[300, 40] / combined.contributing[300, 40] == pytest.approx(4 / 16, abs=0.03)


def test_a_pixel_clipped_in_every_frame_of_both_halves_stays_over_half_after_the_shift(alignment_scene) -> None:
    # ARRANGE: EVERY PIXEL IS CLIPPED IN ALL ITS FRAMES, INCLUDING THOSE WHOSE SHIFTED SOURCE IS OFF THE ORDER
    from soxspipe.commonutils.rectified_frame import combine_shifted_counts
    from tests.factories.slit_alignment import PIXEL_ARCSEC

    scene, mapImages = alignment_scene
    counts = StackCounts(np.full(scene.shape, 4.0, dtype=np.float32), np.full(scene.shape, 4.0, dtype=np.float32))

    # ACT
    combined = combine_shifted_counts(counts, {1: 3 * PIXEL_ARCSEC, 2: -0.4, 3: 0.0, 4: 1.1}, mapImages)

    # ASSERT: A PIXEL WHOSE SHIFTED SOURCE IS OFF THE ORDER HAS NO SECOND HALF, SO IT KEEPS ITS OWN COUNTS
    np.testing.assert_allclose(_fraction(combined), 1.0, atol=1e-5)


def test_a_shift_gives_no_clipped_frames_where_nothing_was_clipped(alignment_scene) -> None:
    # ARRANGE
    from soxspipe.commonutils.rectified_frame import combine_shifted_counts
    from tests.factories.slit_alignment import PIXEL_ARCSEC

    scene, mapImages = alignment_scene
    counts = StackCounts(np.zeros(scene.shape, dtype=np.float32), np.full(scene.shape, 4.0, dtype=np.float32))

    # ACT
    combined = combine_shifted_counts(counts, {1: 3 * PIXEL_ARCSEC, 2: -0.4, 3: 0.0, 4: 1.1}, mapImages)

    # ASSERT
    assert not combined.clipped.any()
    assert (combined.contributing >= 4.0 - 1e-5).all()


def test_the_only_order_of_a_frame_is_merged_when_the_1d_merge_had_no_join(full_slit_transformer) -> None:
    # ARRANGE: ONE ORDER WAS EXTRACTED, SO THE 1D MERGE REPORTED NO JOIN
    import pandas as pd

    transformer = full_slit_transformer(orderPixelTable=pd.DataFrame({"order": [10]}))

    # ACT
    merged = _rectify_and_merge(transformer, _frame(), {})

    # ASSERT
    assert (merged.flux[:, _bin_of(merged, 501.5)] > 0).all()
    assert merged.wavelength.max() < 504.0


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


def _merged_row(
    flux: list[float],
    variance: list[float],
    qual: list[int],
    firstIndex: int = 0,
    clipped: list[float] | None = None,
    contributing: list[float] | None = None,
) -> object:
    from soxspipe.commonutils.log_wavelength_grid import grid_wavelength
    from soxspipe.commonutils.rectified_spectrum import RectifiedMerged

    return RectifiedMerged(
        firstIndex=firstIndex,
        wavelength=grid_wavelength(firstIndex + np.arange(len(flux)), STEP_KMS),
        flux=np.array([flux], dtype=float),
        variance=np.array([variance], dtype=float),
        qual=np.array([qual], dtype=np.int32),
        joinWavelengths=(),
        clippedFrames=np.array([[0.0] * len(flux) if clipped is None else clipped], dtype=float),
        contributingFrames=np.array([[1.0] * len(flux) if contributing is None else contributing], dtype=float),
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
    assert not mean.clippedFrames.any()


def test_the_mean_leaves_out_a_position_with_no_data_and_does_not_flag_the_cell_for_that_alone() -> None:
    # ARRANGE: THE SECOND POSITION HAS NO DATA IN THE FIRST CELL, AND NEITHER HAS ANY IN THE SECOND
    from soxspipe.commonutils.rectified_frame import mean_merged

    first = _merged_row([10.0, 0.0, 5.0], [4.0, 0.0, 1.0], [QUAL_MASKED_PIXEL, QUAL_NO_DATA, 0])
    second = _merged_row([0.0, 0.0, 7.0], [0.0, 0.0, 1.0], [QUAL_NO_DATA, QUAL_NO_DATA, 0])

    # ACT
    mean = mean_merged([first, second], STEP_KMS)

    # ASSERT: ONE CONTRIBUTOR GIVES ITS OWN VALUES AND BITS, NONE GIVES THE NO-DATA BIT ALONE, TWO GIVE THE MEAN. A
    # POSITION THAT IS NOT THERE IS NOT A CLIPPED FRAME
    assert mean.flux[0, 0] == 10.0
    assert mean.variance[0, 0] == 4.0
    assert mean.qual[0, 0] == QUAL_MASKED_PIXEL
    assert mean.flux[0, 1] == 0.0
    assert mean.qual[0, 1] == QUAL_NO_DATA
    assert mean.flux[0, 2] == 6.0
    assert mean.qual[0, 2] == 0


def test_the_clipped_and_contributing_frames_of_the_positions_pool_before_the_majority_test() -> None:
    # ARRANGE: IN CELL 0 POSITION A CLIPPED 3 OF 4 FRAMES AND B NONE OF 4: 3 OF 8. IN CELL 1 B CLIPPED 2 OF 4: 5 OF 8
    from soxspipe.commonutils.rectified_frame import mean_merged

    first = _merged_row([1.0, 1.0], [1.0, 1.0], [0, 0], clipped=[3.0, 3.0], contributing=[4.0, 4.0])
    second = _merged_row([1.0, 1.0], [1.0, 1.0], [0, 0], clipped=[0.0, 2.0], contributing=[4.0, 4.0])

    # ACT
    mean = mean_merged([first, second], STEP_KMS)

    # ASSERT: ONE POSITION OVER HALF DOES NOT FLAG THE CELL, AND THE POOLED FRAMES OVER HALF DO. THE MEAN HOLDS THE SUMS
    assert not mean.qual[0, 0] & QUAL_STACK_REJECTED
    assert mean.qual[0, 1] & QUAL_STACK_REJECTED
    np.testing.assert_allclose(mean.clippedFrames, [[3.0, 5.0]])
    np.testing.assert_allclose(mean.contributingFrames, [[8.0, 8.0]])


def test_a_position_that_is_not_in_a_cell_adds_none_of_its_frames_to_the_pool() -> None:
    # ARRANGE: B HAS NO DATA IN CELL 0, THOUGH ITS COUNTS THERE ARE 4 OF 4. A CLIPPED 1 OF 4
    from soxspipe.commonutils.rectified_frame import mean_merged

    first = _merged_row([5.0], [1.0], [0], clipped=[1.0], contributing=[4.0])
    second = _merged_row([0.0], [0.0], [QUAL_NO_DATA], clipped=[4.0], contributing=[4.0])

    # ACT
    mean = mean_merged([first, second], STEP_KMS)

    # ASSERT
    assert mean.qual[0, 0] == 0
    np.testing.assert_allclose(mean.clippedFrames, [[1.0]])
    np.testing.assert_allclose(mean.contributingFrames, [[4.0]])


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
    single = _rectify_and_merge(transformer, _frame(9.0), JOINS)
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
