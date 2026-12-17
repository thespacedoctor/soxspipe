"""Per-pixel flag bits reach the bins of the log-wavelength merge (DY-2352).

A bin carries a flag bit when any pixel that overlaps it with a weight above 0 carries it. A pixel the merge leaves out
(``keep`` is *False*) has no weight, so its flags do not reach any bin.
"""

from __future__ import annotations

import numpy as np
import pytest

from soxspipe.commonutils.log_grid_merge import SHARE_TOLERANCE, OrderPixels, merge_orders_on_log_grid
from soxspipe.commonutils.log_wavelength_grid import grid_index, grid_wavelength
from soxspipe.commonutils.qual_bits import QUAL_MASKED_PIXEL, QUAL_SLIT_EDGE

pytestmark = pytest.mark.unit

STEP_KMS = 13.16
PIXEL_NM = 0.05


def _order(
    start: float,
    count: int,
    flags: np.ndarray | None = None,
    keep: np.ndarray | None = None,
    flagShares: dict[int, np.ndarray] | None = None,
) -> OrderPixels:
    return OrderPixels(
        wavelength=start + PIXEL_NM * np.arange(count),
        pixelScale=np.full(count, PIXEL_NM),
        keep=np.ones(count, dtype=bool) if keep is None else keep,
        values={"flux": np.full(count, 50.0)},
        variance=np.full(count, 4.0),
        flags=flags,
        flagShares=flagShares or {},
    )


def _bin_of(merged: object, wavelength: float) -> int:
    return int(grid_index(wavelength, STEP_KMS)) - merged.firstIndex


def test_a_merge_of_pixels_with_no_flags_gives_every_bin_the_flag_value_zero() -> None:
    # ARRANGE
    order = _order(1000.0, 200)

    # ACT
    merged = merge_orders_on_log_grid([order], [], STEP_KMS)

    # ASSERT
    assert merged.flags.shape == merged.wavelength.shape
    assert not merged.flags.any()


def test_a_flagged_pixel_sets_its_bits_on_the_bins_it_overlaps_and_on_no_other() -> None:
    # ARRANGE: PIXEL 100 (WAVELENGTH 1005.0 NM) IS MASKED, PIXEL 120 (1006.0 NM) IS ON THE SLIT EDGE
    flags = np.zeros(200, dtype=np.int64)
    flags[100] = QUAL_MASKED_PIXEL
    flags[120] = QUAL_SLIT_EDGE

    # ACT
    merged = merge_orders_on_log_grid([_order(1000.0, 200, flags=flags)], [], STEP_KMS)

    # ASSERT
    assert merged.flags[_bin_of(merged, 1005.0)] & QUAL_MASKED_PIXEL
    assert merged.flags[_bin_of(merged, 1006.0)] & QUAL_SLIT_EDGE
    assert merged.flags[_bin_of(merged, 1003.0)] == 0
    assert merged.flags[_bin_of(merged, 1008.0)] == 0
    assert set(np.unique(merged.flags)) == {0, QUAL_MASKED_PIXEL, QUAL_SLIT_EDGE}


def test_a_bin_takes_the_bits_of_every_pixel_that_overlaps_it() -> None:
    # ARRANGE: PIXELS 100 AND 101 MEET AT 1005.025 NM. THE BIN THAT HOLDS THAT WAVELENGTH OVERLAPS BOTH
    flags = np.zeros(200, dtype=np.int64)
    flags[100] = QUAL_MASKED_PIXEL
    flags[101] = QUAL_SLIT_EDGE

    # ACT
    merged = merge_orders_on_log_grid([_order(1000.0, 200, flags=flags)], [], STEP_KMS)

    # ASSERT
    assert merged.flags[_bin_of(merged, 1005.025)] == QUAL_MASKED_PIXEL | QUAL_SLIT_EDGE


def test_a_pixel_the_merge_leaves_out_does_not_flag_the_bin_that_a_kept_pixel_fills() -> None:
    # ARRANGE: PIXELS 99 AND 100 MEET AT 1004.975 NM. PIXEL 100 IS MASKED, AND THE VARIANCE CLIP LEAVES IT OUT
    flags = np.zeros(200, dtype=np.int64)
    flags[100] = QUAL_MASKED_PIXEL
    keep = np.ones(200, dtype=bool)
    keep[100] = False

    # ACT
    merged = merge_orders_on_log_grid([_order(1000.0, 200, flags=flags, keep=keep)], [], STEP_KMS)

    # ASSERT: THE BIN ON THE MEETING POINT HAS DATA FROM PIXEL 99 ONLY, SO IT CARRIES NO BIT. NO BIN CARRIES ONE
    assert merged.hasData[_bin_of(merged, 1004.975)]
    assert not merged.flags.any()


def test_a_bin_with_no_data_carries_no_pixel_bits() -> None:
    # ARRANGE: THE GAP BETWEEN THE TWO ORDERS HAS NO PIXEL, SO NO BITS
    flags = np.full(400, QUAL_MASKED_PIXEL | QUAL_SLIT_EDGE, dtype=np.int64)
    red = _order(1031.5, 400, flags=flags)
    blue = _order(1000.0, 400, flags=flags)

    # ACT
    merged = merge_orders_on_log_grid([red, blue], [1025.0], STEP_KMS)

    # ASSERT
    inGap = (merged.wavelength > 1020.1) & (merged.wavelength < 1031.4)
    assert inGap.any()
    assert not merged.hasData[inGap].any()
    assert (merged.flags[inGap] == 0).all()
    assert (merged.flags[merged.hasData] == QUAL_MASKED_PIXEL | QUAL_SLIT_EDGE).all()


def test_the_bits_follow_the_order_each_bin_comes_from() -> None:
    # ARRANGE: ONLY THE RED ORDER IS MASKED. THE JOIN IS AT 1007.5 NM
    red = _order(1005.0, 200, flags=np.full(200, QUAL_MASKED_PIXEL, dtype=np.int64))
    blue = _order(995.0, 300)

    # ACT
    merged = merge_orders_on_log_grid([red, blue], [1007.5], STEP_KMS)

    # ASSERT
    above = merged.wavelength > 1007.6
    below = merged.wavelength < 1007.4
    assert (merged.flags[above] == QUAL_MASKED_PIXEL).all()
    assert (merged.flags[below] == 0).all()
    assert grid_wavelength(merged.firstIndex, STEP_KMS) < 1007.4


def _merged_flags(share: np.ndarray, threshold: float, keep: np.ndarray | None = None) -> np.ndarray:
    """The flags of the merge of one order whose masked share is ``share``."""
    order = _order(1000.0, 200, keep=keep, flagShares={QUAL_MASKED_PIXEL: share})
    return merge_orders_on_log_grid([order], [], STEP_KMS, flagShareThreshold=threshold).flags


@pytest.mark.parametrize("share", [1e-3, SHARE_TOLERANCE, 1e-15, 1e-300])
def test_at_threshold_zero_any_positive_share_sets_the_bit(share: float) -> None:
    # ACT AND ASSERT
    np.testing.assert_array_equal(_merged_flags(np.full(200, share), 0.0), QUAL_MASKED_PIXEL)


def test_at_threshold_zero_a_share_of_zero_sets_no_bit() -> None:
    # ACT AND ASSERT
    assert not _merged_flags(np.zeros(200), 0.0).any()


@pytest.mark.parametrize(
    ("share", "isFlagged"),
    [(0.05, False), (0.05 + SHARE_TOLERANCE / 10, False), (0.05 + 10 * SHARE_TOLERANCE, True), (0.051, True)],
)
def test_above_threshold_zero_a_share_must_pass_the_threshold_by_more_than_the_rounding(
    share: float, isFlagged: bool
) -> None:
    # ACT AND ASSERT
    np.testing.assert_array_equal(_merged_flags(np.full(200, share), 0.05), QUAL_MASKED_PIXEL if isFlagged else 0)


@pytest.mark.parametrize(
    ("share", "message"),
    [
        (np.zeros((200, 1)), "one value for each of the 200 pixels"),
        (np.zeros(199), "one value for each of the 200 pixels"),
        (np.full(200, np.nan), "finite"),
        (np.full(200, np.inf), "finite"),
        (np.full(200, -0.01), "from 0 to 1"),
        (np.full(200, 1.01), "from 0 to 1"),
    ],
)
def test_a_share_that_is_not_a_fraction_of_each_pixel_is_refused(share: np.ndarray, message: str) -> None:
    # ACT AND ASSERT: THE ERROR NAMES THE BIT, SO THE BAD COLUMN CAN BE FOUND
    with pytest.raises(ValueError, match=rf"QUAL bit {QUAL_MASKED_PIXEL}.*{message}"):
        _merged_flags(share, 0.05)


def test_one_nan_share_among_good_ones_is_refused() -> None:
    # ARRANGE
    share = np.zeros(200)
    share[100] = np.nan

    # ACT AND ASSERT
    with pytest.raises(ValueError, match="finite"):
        _merged_flags(share, 0.05)


def test_shares_that_rounding_puts_just_outside_0_to_1_are_accepted() -> None:
    # ARRANGE
    share = np.zeros(200)
    share[:100] = -1e-16
    share[100:] = 1 + 1e-15

    # ACT
    flags = _merged_flags(share, 0.05)

    # ASSERT
    assert set(np.unique(flags)) == {0, QUAL_MASKED_PIXEL}


def test_a_pixel_that_is_left_out_with_a_share_of_zero_is_accepted() -> None:
    # ARRANGE: A RUN OF SLICES WITH NO DATA
    keep = np.ones(200, dtype=bool)
    keep[90:110] = False

    # ACT AND ASSERT
    assert not _merged_flags(np.zeros(200), 0.05, keep=keep).any()
