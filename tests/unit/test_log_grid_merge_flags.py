"""Per-pixel flag bits reach the bins of the log-wavelength merge (DY-2352).

A bin carries a flag bit when any pixel that overlaps it with a weight above 0 carries it. A pixel the merge leaves out
(``keep`` is *False*) has no weight, so its flags do not reach any bin.
"""

from __future__ import annotations

import numpy as np
import pytest

from soxspipe.commonutils.log_grid_merge import OrderPixels, merge_orders_on_log_grid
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
) -> OrderPixels:
    return OrderPixels(
        wavelength=start + PIXEL_NM * np.arange(count),
        pixelScale=np.full(count, PIXEL_NM),
        keep=np.ones(count, dtype=bool) if keep is None else keep,
        values={"flux": np.full(count, 50.0)},
        variance=np.full(count, 4.0),
        flags=flags,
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
