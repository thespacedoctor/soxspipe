"""The rectified orders of an arm merge into one 2D array at the joins of the 1D merge (DY-2365).

Each slit row of the 2D array is the 1D merge of that row's pixels: the same grid, the same cuts at the same joins, the
same squared-weight variance. A bin with no pixel left has flux 0, variance 0 and ``QUAL_NO_DATA``.
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.log_grid_merge import OrderPixels, merge_orders_on_log_grid
from soxspipe.commonutils.log_wavelength_grid import bin_edges, grid_step_kms, grid_wavelength
from soxspipe.commonutils.qual_bits import (
    QUAL_CLIP_REJECTED,
    QUAL_MASKED_PIXEL,
    QUAL_NO_DATA,
    QUAL_SLIT_EDGE,
    QUAL_STACK_REJECTED,
)
from soxspipe.commonutils.rectified_spectrum import RectifiedOrder, merge_rectified_orders
from tests.factories import soxs_merge_extractor
from tests.factories.stacks import unclipped_counts

pytestmark = pytest.mark.unit

STEP_KMS = 13.16
PIXEL_NM = 0.01
SLIT_ROWS = 5
SIGMA_SQUARED = 4.0


def _order(
    start: float,
    count: int,
    level: float,
    badPixel: np.ndarray | None = None,
    clippedFrames: np.ndarray | None = None,
    contributingFrames: np.ndarray | None = None,
    pixelNm: float = PIXEL_NM,
) -> RectifiedOrder:
    """Return an order whose slit row ``r`` holds the flux ``level + r``."""
    rowLevel = level + np.arange(SLIT_ROWS)[:, None]
    unclipped = unclipped_counts((SLIT_ROWS, count))
    return RectifiedOrder(
        wavelength=start + pixelNm * np.arange(count),
        flux=np.broadcast_to(rowLevel, (SLIT_ROWS, count)).copy(),
        variance=np.full((SLIT_ROWS, count), SIGMA_SQUARED),
        pixelScale=np.full(count, pixelNm),
        badPixel=badPixel,
        clippedFrames=unclipped["clippedFrames"] if clippedFrames is None else clippedFrames,
        contributingFrames=unclipped["contributingFrames"] if contributingFrames is None else contributingFrames,
    )


def _one_dimensional_merge(orders: list[RectifiedOrder], joins: list[float], row: int) -> object:
    """Return the 1D merge of one slit row of the orders, which is what the 1D spectrum does with its pixels."""
    pixels = [
        OrderPixels(
            wavelength=order.wavelength,
            pixelScale=order.pixelScale,
            keep=np.ones(len(order.wavelength), dtype=bool),
            values={"flux": order.flux[row]},
            variance=order.variance[row],
        )
        for order in orders
    ]
    return merge_orders_on_log_grid(pixels, joins, STEP_KMS)


def test_the_stack_reject_bit_is_the_last_bit_of_the_cascade() -> None:
    # ARRANGE, ACT: THE STACK REJECT IS SET LAST, ON THE MERGED GRID, SO IT HAS THE HIGHEST BIT (DY-1322)
    bits = [QUAL_MASKED_PIXEL, QUAL_SLIT_EDGE, QUAL_NO_DATA, QUAL_STACK_REJECTED]

    # ASSERT
    assert bits == sorted(bits)
    assert max(bits) == QUAL_STACK_REJECTED


def test_every_slit_row_is_the_one_dimensional_merge_of_its_pixels_at_the_same_join() -> None:
    # ARRANGE: TWO ORDERS THAT OVERLAP FROM 1010 TO 1012 NM, JOINED AT 1011 NM, AS THE 1D MERGE HAS THEM
    red = _order(1010.0, 1000, level=100.0)
    blue = _order(1000.0, 1200, level=10.0)

    # ACT
    merged = merge_rectified_orders({2: red, 1: blue}, {"2-1": 1011.0}, STEP_KMS)

    # ASSERT
    for row in range(SLIT_ROWS):
        oneD = _one_dimensional_merge([red, blue], [1011.0], row)
        assert merged.firstIndex == oneD.firstIndex
        np.testing.assert_array_equal(merged.wavelength, oneD.wavelength)
        np.testing.assert_array_equal(merged.flux[row], oneD.values["flux"])
        np.testing.assert_array_equal(merged.variance[row], oneD.variance)
        assert merged.joinWavelengths == oneD.joinWavelengths


def test_the_snapped_joins_of_the_1d_merge_give_the_same_cuts_as_the_joins_before_snapping() -> None:
    # ARRANGE: THE 1D MERGE RETURNS ITS JOINS AFTER SNAPPING THEM TO A BIN EDGE, AND THE 2D MERGE IS GIVEN THOSE
    red = _order(1010.0, 1000, level=100.0)
    blue = _order(1000.0, 1200, level=10.0)
    first = merge_rectified_orders({2: red, 1: blue}, {"2-1": 1011.0}, STEP_KMS)

    # ACT
    again = merge_rectified_orders({2: red, 1: blue}, {"2-1": first.joinWavelengths[0]}, STEP_KMS)

    # ASSERT
    np.testing.assert_array_equal(again.flux, first.flux)
    np.testing.assert_array_equal(again.qual, first.qual)
    assert again.joinWavelengths == first.joinWavelengths


def test_the_orders_are_cut_at_the_join_with_no_blend_between_them() -> None:
    # ARRANGE
    red = _order(1010.0, 1000, level=100.0)
    blue = _order(1000.0, 1200, level=10.0)

    # ACT
    merged = merge_rectified_orders({2: red, 1: blue}, {"2-1": 1011.0}, STEP_KMS)

    # ASSERT: BLUE FLUX BELOW THE JOIN, RED ABOVE IT, AND NO OTHER VALUE
    below = merged.wavelength < merged.joinWavelengths[0]
    np.testing.assert_allclose(merged.flux[0][below], 10.0)
    np.testing.assert_allclose(merged.flux[0][~below], 100.0)


def test_a_slit_row_keeps_its_own_values_and_the_array_is_slit_rows_by_wavelength_bins() -> None:
    # ARRANGE
    order = _order(1000.0, 500, level=7.0)

    # ACT
    merged = merge_rectified_orders({3: order}, {}, STEP_KMS)

    # ASSERT
    assert merged.flux.shape == (SLIT_ROWS, len(merged.wavelength))
    assert merged.variance.shape == merged.flux.shape
    assert merged.qual.shape == merged.flux.shape
    np.testing.assert_allclose(merged.flux[:, 10], 7.0 + np.arange(SLIT_ROWS))


def test_the_variance_of_a_bin_is_the_sum_of_the_squared_weights_times_the_pixel_variances() -> None:
    # ARRANGE: EACH BIN IS 4 EQUAL PIXELS, EACH WITH THE WEIGHT 1/4, SO THE VARIANCE IS 4 * (1/4)^2 * SIGMA^2
    edges = bin_edges(0, 49, STEP_KMS)
    pixelEdges = np.concatenate(
        [np.linspace(lower, upper, 4, endpoint=False) for lower, upper in zip(edges[:-1], edges[1:], strict=True)]
        + [edges[-1:]]
    )
    centres = (pixelEdges[:-1] + pixelEdges[1:]) / 2.0
    widths = np.diff(pixelEdges)
    order = RectifiedOrder(
        wavelength=centres,
        flux=np.full((SLIT_ROWS, len(centres)), 5.0),
        variance=np.full((SLIT_ROWS, len(centres)), SIGMA_SQUARED),
        pixelScale=widths,
        **unclipped_counts((SLIT_ROWS, len(centres))),
    )

    # ACT
    merged = merge_rectified_orders({1: order}, {}, STEP_KMS)

    # ASSERT: THE INSIDE BINS, AWAY FROM THE PARTLY COVERED ENDS
    np.testing.assert_allclose(merged.variance[:, 5:-5], SIGMA_SQUARED / 4.0, rtol=1e-6)
    np.testing.assert_allclose(merged.flux[:, 5:-5], 5.0, rtol=1e-9)


def test_the_pixel_scale_defaults_to_the_central_difference_of_the_column_wavelengths() -> None:
    # ARRANGE
    withScale = _order(1000.0, 400, level=3.0)
    withoutScale = replace(withScale, pixelScale=None)

    # ACT
    explicit = merge_rectified_orders({1: withScale}, {}, STEP_KMS)
    default = merge_rectified_orders({1: withoutScale}, {}, STEP_KMS)

    # ASSERT: THE TWO END COLUMNS HAVE NO CENTRAL DIFFERENCE AND DROP OUT, AS IN THE EXTRACTION
    np.testing.assert_allclose(default.flux[:, 3:-3], explicit.flux[:, 3:-3])
    assert np.all(default.qual[:, 3:-3] == 0)


def test_a_bin_in_the_gap_between_two_orders_has_flux_0_variance_0_and_the_no_data_bit() -> None:
    # ARRANGE: NO PIXEL COVERS 1005 TO 1006 NM
    red = _order(1006.0, 500, level=100.0)
    blue = _order(1000.0, 500, level=10.0)

    # ACT
    merged = merge_rectified_orders({2: red, 1: blue}, {"2-1": 1005.5}, STEP_KMS)

    # ASSERT
    inGap = (merged.wavelength > 1005.05) & (merged.wavelength < 1005.95)
    assert inGap.any()
    assert np.all(merged.flux[:, inGap] == 0.0)
    assert np.all(merged.variance[:, inGap] == 0.0)
    assert np.all(merged.qual[:, inGap] == QUAL_NO_DATA)
    assert np.all(merged.qual[:, (merged.wavelength < 1004.9) | (merged.wavelength > 1006.1)] == 0)


def test_a_bin_that_loses_every_pixel_has_the_no_data_bit_and_one_that_loses_some_has_no_flag() -> None:
    # ARRANGE: SLIT ROW 1 HAS NO FINITE PIXEL BETWEEN 1001 AND 1002 NM. ROW 2 LOSES EVERY OTHER PIXEL IN THE SAME RANGE
    order = _order(1000.0, 500, level=10.0)
    flux = order.flux.copy()
    inRange = (order.wavelength >= 1001.0) & (order.wavelength < 1002.0)
    flux[1, inRange] = np.nan
    flux[2, np.flatnonzero(inRange)[::2]] = np.nan
    order = replace(order, flux=flux)

    # ACT
    merged = merge_rectified_orders({1: order}, {}, STEP_KMS)

    # ASSERT
    inside = (merged.wavelength > 1001.1) & (merged.wavelength < 1001.9)
    assert np.all(merged.qual[1, inside] == QUAL_NO_DATA)
    assert np.all(merged.flux[1, inside] == 0.0)
    assert np.all(merged.qual[2, inside] == 0)
    np.testing.assert_allclose(merged.flux[2, inside], 12.0)
    assert np.all(merged.qual[0] == 0)


def test_a_bad_pixel_sets_masked_pixel_bit_on_the_bins_it_overlaps_and_on_no_other() -> None:
    # ARRANGE: COLUMN 100 (1001.0 NM) OF SLIT ROW 3 IS A BAD PIXEL
    badPixel = np.zeros((SLIT_ROWS, 500), dtype=bool)
    badPixel[3, 100] = True
    order = _order(1000.0, 500, level=10.0, badPixel=badPixel)

    # ACT
    merged = merge_rectified_orders({1: order}, {}, STEP_KMS)

    # ASSERT
    flagged = np.flatnonzero(((merged.qual & QUAL_MASKED_PIXEL) > 0).any(axis=0))
    assert len(flagged) >= 1
    assert np.all(np.abs(merged.wavelength[flagged] - 1001.0) < 0.05)
    assert list(np.flatnonzero(merged.qual.any(axis=1))) == [3]


def test_a_clip_reject_sets_clip_rejected_not_masked_pixel_on_the_bins_it_overlaps_only() -> None:
    # ARRANGE: COLUMN 100 (1001.0 NM) OF SLIT ROW 3 IS A PIXEL THE RESIDUAL CLIP REJECTED
    clipRejected = np.zeros((SLIT_ROWS, 500), dtype=bool)
    clipRejected[3, 100] = True
    order = replace(_order(1000.0, 500, level=10.0), clipRejected=clipRejected)

    # ACT
    merged = merge_rectified_orders({1: order}, {}, STEP_KMS)

    # ASSERT
    flagged = np.flatnonzero(((merged.qual & QUAL_CLIP_REJECTED) > 0).any(axis=0))
    assert len(flagged) >= 1
    assert np.all(np.abs(merged.wavelength[flagged] - 1001.0) < 0.05)
    assert list(np.flatnonzero(merged.qual.any(axis=1))) == [3]
    assert not (merged.qual & QUAL_MASKED_PIXEL).any()


def test_a_bad_pixel_and_a_clip_reject_in_one_cell_set_masked_pixel_and_clip_rejected() -> None:
    # ARRANGE
    badPixel = np.zeros((SLIT_ROWS, 500), dtype=bool)
    clipRejected = np.zeros((SLIT_ROWS, 500), dtype=bool)
    badPixel[2, 100] = clipRejected[2, 100] = True
    order = replace(_order(1000.0, 500, level=10.0, badPixel=badPixel), clipRejected=clipRejected)

    # ACT
    merged = merge_rectified_orders({1: order}, {}, STEP_KMS)

    # ASSERT
    assert set(np.unique(merged.qual[2])) == {0, QUAL_MASKED_PIXEL | QUAL_CLIP_REJECTED}


def _clipped_block(clipped: float, frames: float = 4.0) -> tuple[np.ndarray, np.ndarray]:
    """Return count images with ``clipped`` of ``frames`` frames clipped at columns 190 to 209 of slit row 1."""
    clippedFrames = np.zeros((SLIT_ROWS, 500))
    clippedFrames[1, 190:210] = clipped
    return clippedFrames, np.full((SLIT_ROWS, 500), frames)


def test_a_cell_with_over_half_its_frames_clipped_sets_stack_rejected_on_the_bins_it_overlaps_only() -> None:
    # ARRANGE: THE STACK CLIPPED 3 OF THE 4 FRAMES IN A BLOCK OF CELLS OF SLIT ROW 1 AROUND 1002.0 NM
    clipped, contributing = _clipped_block(3.0)
    order = _order(1000.0, 500, level=10.0, clippedFrames=clipped, contributingFrames=contributing)

    # ACT
    merged = merge_rectified_orders({1: order}, {}, STEP_KMS)

    # ASSERT
    flagged = np.flatnonzero((merged.qual[1] & QUAL_STACK_REJECTED) > 0)
    assert len(flagged) >= 1
    assert np.all(np.abs(merged.wavelength[flagged] - 1002.0) < 0.15)
    assert not (merged.qual[[0, 2, 3, 4]] & QUAL_STACK_REJECTED).any()
    assert not (merged.qual & QUAL_SLIT_EDGE).any()


@pytest.mark.parametrize("clipped", [1.0, 2.0])
def test_a_cell_with_half_or_fewer_of_its_frames_clipped_has_no_stack_rejected_bit(clipped: float) -> None:
    # ARRANGE: ONE OF FOUR FRAMES, AND TWO OF FOUR. "MORE THAN HALF" LEAVES BOTH UNFLAGGED
    clippedFrames, contributing = _clipped_block(clipped)
    order = _order(1000.0, 500, level=10.0, clippedFrames=clippedFrames, contributingFrames=contributing)

    # ACT
    merged = merge_rectified_orders({1: order}, {}, STEP_KMS)

    # ASSERT
    assert not (merged.qual & QUAL_STACK_REJECTED).any()


def test_a_frame_that_an_input_mask_left_out_does_not_count_as_contributing() -> None:
    # ARRANGE: TWO OF THREE CONTRIBUTING FRAMES WERE CLIPPED, THOUGH THE STACK HAD FOUR
    clipped, contributing = _clipped_block(2.0, frames=3.0)
    order = _order(1000.0, 500, level=10.0, clippedFrames=clipped, contributingFrames=contributing)

    # ACT
    merged = merge_rectified_orders({1: order}, {}, STEP_KMS)

    # ASSERT
    assert ((merged.qual[1] & QUAL_STACK_REJECTED) > 0).any()


def test_the_merge_carries_the_frame_counts_of_each_bin_as_the_overlap_weighted_means_of_its_cells() -> None:
    # ARRANGE: EVERY CELL HAS 1 OF 4 FRAMES CLIPPED
    order = _order(
        1000.0,
        500,
        level=10.0,
        clippedFrames=np.full((SLIT_ROWS, 500), 1.0),
        contributingFrames=np.full((SLIT_ROWS, 500), 4.0),
    )

    # ACT
    merged = merge_rectified_orders({1: order}, {}, STEP_KMS)

    # ASSERT
    hasData = (merged.qual & QUAL_NO_DATA) == 0
    np.testing.assert_allclose(merged.clippedFrames[hasData], 1.0)
    np.testing.assert_allclose(merged.contributingFrames[hasData], 4.0)
    assert not np.isnan(merged.clippedFrames).any()
    assert not merged.clippedFrames[~hasData].any()


def test_a_pixel_that_is_lost_does_not_pass_its_flags_to_the_bins() -> None:
    # ARRANGE: THE BAD PIXEL AND THE CLIPPED FRAMES SIT IN A CELL WITH NO FINITE FLUX, SO THE CELL IS LEFT OUT
    badPixel = np.zeros((SLIT_ROWS, 500), dtype=bool)
    badPixel[0, 100] = True
    clipped = np.zeros((SLIT_ROWS, 500))
    clipped[0, 100] = 4.0
    order = _order(
        1000.0,
        500,
        level=10.0,
        badPixel=badPixel,
        clippedFrames=clipped,
        contributingFrames=np.full((SLIT_ROWS, 500), 4.0),
    )
    flux = order.flux.copy()
    flux[0, 100] = np.nan
    order = replace(order, flux=flux)

    # ACT
    merged = merge_rectified_orders({1: order}, {}, STEP_KMS)

    # ASSERT
    assert not merged.qual.any()


def test_the_merged_grid_is_the_log_grid_of_the_arm() -> None:
    # ARRANGE
    order = _order(1000.0, 300, level=1.0)

    # ACT
    merged = merge_rectified_orders({1: order}, {}, STEP_KMS)

    # ASSERT
    expected = grid_wavelength(merged.firstIndex + np.arange(len(merged.wavelength)), STEP_KMS)
    np.testing.assert_array_equal(merged.wavelength, expected)


def test_three_orders_are_cut_at_both_joins_in_the_order_the_joins_chain_them() -> None:
    # ARRANGE: THE ORDER NUMBERS RUN 5 (RED), 3, 4 (BLUE) SO THE NUMBERS ALONE DO NOT SAY THE WAVELENGTH ORDER
    red = _order(1020.0, 800, level=300.0)
    middle = _order(1010.0, 1200, level=200.0)
    blue = _order(1000.0, 1200, level=100.0)
    joins = {"5-3": 1021.0, "3-4": 1011.0}

    # ACT
    merged = merge_rectified_orders({4: blue, 5: red, 3: middle}, joins, STEP_KMS)

    # ASSERT
    oneD = _one_dimensional_merge([red, middle, blue], [1021.0, 1011.0], 0)
    np.testing.assert_array_equal(merged.flux[0], oneD.values["flux"])
    assert merged.joinWavelengths == oneD.joinWavelengths
    assert len(merged.joinWavelengths) == 2


@pytest.mark.parametrize(
    "orderJoins",
    [
        {},
        {"2-1": 1011.0},
        {"2-1": 1011.0, "1-0": 1005.0},
        {"2-1": 1011.0, "2-0": 1005.0},
        {"2-1": 1011.0, "0-3": 1005.0},
        {"2-1": 1011.0, "3-4": 1005.0},
    ],
)
def test_joins_that_do_not_chain_exactly_the_orders_are_refused(orderJoins: dict[str, float]) -> None:
    # ARRANGE: THREE ORDERS NEED TWO JOINS THAT CHAIN THEM
    orders = {n: _order(1000.0 + n, 300, level=1.0) for n in (1, 2, 3)}

    # ACT, ASSERT
    with pytest.raises(ValueError, match="do not chain"):
        merge_rectified_orders(orders, orderJoins, STEP_KMS)


def test_a_join_key_that_is_not_two_order_numbers_is_refused() -> None:
    # ARRANGE
    orders = {1: _order(1000.0, 300, level=1.0), 2: _order(1004.0, 300, level=1.0)}

    # ACT, ASSERT
    with pytest.raises(ValueError, match="not of the form"):
        merge_rectified_orders(orders, {"red-blue": 1004.0}, STEP_KMS)


def test_no_rectified_order_is_refused() -> None:
    # ARRANGE, ACT, ASSERT
    with pytest.raises(ValueError, match="no rectified order"):
        merge_rectified_orders({}, {}, STEP_KMS)


def test_orders_with_different_numbers_of_slit_rows_are_refused() -> None:
    # ARRANGE
    tall = _order(1000.0, 300, level=1.0)
    short = RectifiedOrder(
        wavelength=1010.0 + PIXEL_NM * np.arange(300),
        flux=tall.flux[:3, :],
        variance=tall.variance[:3, :],
        pixelScale=tall.pixelScale,
        **unclipped_counts((3, 300)),
    )

    # ACT, ASSERT
    with pytest.raises(ValueError, match="same number of slit rows"):
        merge_rectified_orders({2: short, 1: tall}, {"2-1": 1008.0}, STEP_KMS)


@pytest.mark.parametrize("name", ["variance", "badPixel", "clipRejected", "clippedFrames", "contributingFrames"])
def test_an_image_whose_shape_differs_from_the_flux_is_refused(name: str) -> None:
    # ARRANGE
    good = _order(1000.0, 300, level=1.0)
    fields = {
        "wavelength": good.wavelength,
        "flux": good.flux,
        "variance": good.variance,
        "pixelScale": good.pixelScale,
        "badPixel": np.zeros(good.flux.shape, dtype=bool),
        "clipRejected": np.zeros(good.flux.shape, dtype=bool),
        "clippedFrames": np.zeros(good.flux.shape),
        "contributingFrames": np.ones(good.flux.shape),
    }
    fields[name] = np.zeros((SLIT_ROWS, 299))

    # ACT, ASSERT
    with pytest.raises(ValueError, match=f"{name} has the shape"):
        merge_rectified_orders({1: RectifiedOrder(**fields)}, {}, STEP_KMS)


def test_a_flux_image_that_is_not_two_dimensional_is_refused() -> None:
    # ARRANGE
    order = RectifiedOrder(
        wavelength=np.arange(10.0) + 1000.0,
        flux=np.ones(10),
        variance=np.ones(10),
        pixelScale=np.ones(10),
        **unclipped_counts((10,)),
    )

    # ACT, ASSERT
    with pytest.raises(ValueError, match="needs 2 dimensions"):
        merge_rectified_orders({1: order}, {}, STEP_KMS)


def test_wavelengths_or_pixel_scales_that_do_not_match_the_columns_are_refused() -> None:
    # ARRANGE
    good = _order(1000.0, 300, level=1.0)
    badWavelength = replace(good, wavelength=good.wavelength[:-1])
    badScale = replace(good, pixelScale=good.pixelScale[:-1])

    # ACT, ASSERT
    with pytest.raises(ValueError, match="columns, but there are"):
        merge_rectified_orders({1: badWavelength}, {}, STEP_KMS)
    with pytest.raises(ValueError, match="pixel scale needs one value"):
        merge_rectified_orders({1: badScale}, {}, STEP_KMS)


def test_a_cell_with_a_negative_variance_is_lost_like_a_cell_that_is_not_finite() -> None:
    # ARRANGE: SLIT ROW 2 HAS A NEGATIVE VARIANCE AND A BAD PIXEL AT COLUMN 100, WHICH IS ALSO OVER-FLUXED
    badPixel = np.zeros((SLIT_ROWS, 500), dtype=bool)
    badPixel[2, 100] = True
    order = _order(1000.0, 500, level=10.0, badPixel=badPixel)
    variance = order.variance.copy()
    variance[2, 100] = -1.0
    flux = order.flux.copy()
    flux[2, 100] = 1.0e6
    lost = replace(order, flux=flux, variance=variance)

    # ACT
    merged = merge_rectified_orders({1: lost}, {}, STEP_KMS)

    # ASSERT: THE CELL ADDS NO FLUX, NO VARIANCE AND NO FLAG
    assert not merged.qual.any()
    np.testing.assert_allclose(merged.flux[2], 12.0)
    assert (merged.variance >= 0).all()


def test_the_2d_merge_cuts_at_the_joins_the_real_1d_merge_chooses_and_snaps(log: object) -> None:
    # ARRANGE: THE 1D MERGE PICKS THE JOIN IN horne_extraction._order_joins AND SNAPS IT. THE 2D ROW HAS THE SAME PIXELS
    red = _order(1010.0, 1000, level=100.0, pixelNm=0.05)
    blue = _order(1000.0, 400, level=10.0, pixelNm=0.05)
    table = pd.concat(
        [
            pd.DataFrame(
                {
                    "order": number,
                    "wavelengthMean": order.wavelength,
                    "pixelScaleNm": 0.05,
                    "extractedFluxOptimal": order.flux[1],
                    "extractedFluxBoxcarRobust": order.flux[1],
                    "varianceSpectrum": order.variance[1],
                    "skyFlux": 1.5,
                }
            )
            for number, order in ((2, red), (1, blue))
        ]
    )
    extractor = soxs_merge_extractor(log, "NIR")

    # ACT
    oneD, orderJoins = extractor.merge_extracted_orders(table)
    twoD = merge_rectified_orders({2: red, 1: blue}, orderJoins, grid_step_kms(extractor.detectorParams, 1))

    # ASSERT: THE JOINS ARE THE 1D ONES, SNAPPED, AND THE 2D ROW IS THE 1D FLUX AT EVERY BIN
    assert list(orderJoins) == ["2-1"]
    assert twoD.joinWavelengths == (orderJoins["2-1"],)
    assert 1010.0 < orderJoins["2-1"] < 1020.0
    np.testing.assert_allclose(twoD.wavelength, oneD["WAVE"].values.value)
    np.testing.assert_allclose(twoD.flux[1], oneD["FLUX_COUNTS"].values.value, rtol=1e-6)
