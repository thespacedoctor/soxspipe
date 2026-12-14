"""Unit tests for the rule that drops saturated VIS lamp flats from the master flat (DY-2749)."""

from __future__ import annotations

import numpy as np
import pytest

from soxspipe.commonutils.saturated_flats import (
    SATURATED_FLAT_PIXEL_LIMIT,
    frame_record,
    in_order_saturated_count,
    select_unsaturated_flats,
    too_few_flats_message,
)
from soxspipe.commonutils.saturation import checks_saturated_flats, keeps_saturated_mask, saturated_frame

pytestmark = pytest.mark.unit


def test_the_limit_is_200_saturated_in_order_pixels() -> None:
    assert SATURATED_FLAT_PIXEL_LIMIT == 200


def test_frames_over_the_limit_are_dropped_and_the_rest_kept() -> None:
    # ACT
    keptIndices, droppedIndices = select_unsaturated_flats([0, 201, 149, 200, 50000])

    # ASSERT
    assert keptIndices == (0, 2, 3)
    assert droppedIndices == (1, 4)


def test_a_spot_only_set_drops_nothing() -> None:
    # ACT
    keptIndices, droppedIndices = select_unsaturated_flats([117, 125, 0, 149])

    # ASSERT
    assert keptIndices == (0, 1, 2, 3)
    assert droppedIndices == ()


def test_too_few_flats_left_after_a_drop_gives_the_failure_message() -> None:
    # ACT
    message = too_few_flats_message(droppedCount=4, frameCount=5, minFrames=5)

    # ASSERT
    assert message == (
        "4 of 5 flats saturated (more than 200 saturated in-order pixels); too few left to build the master flat "
        "(1 left, at least 5 needed)"
    )


@pytest.mark.parametrize(
    ("droppedCount", "frameCount"),
    [(0, 3), (2, 12), (15, 20)],
    ids=["nothing dropped from a small set", "enough left", "exactly the minimum left"],
)
def test_no_failure_when_nothing_is_dropped_or_enough_frames_are_left(droppedCount: int, frameCount: int) -> None:
    assert too_few_flats_message(droppedCount=droppedCount, frameCount=frameCount, minFrames=5) is None


def test_in_order_count_keeps_only_saturated_pixels_inside_the_orders() -> None:
    # ARRANGE
    saturatedMask = np.zeros((4, 6), dtype=bool)
    saturatedMask[0, 0] = True
    saturatedMask[1, 2:4] = True
    outsideOrders = np.ones((4, 6), dtype=bool)
    outsideOrders[:, 2:4] = False

    # ACT
    count = in_order_saturated_count(saturatedMask, outsideOrders)

    # ASSERT
    assert count == 2


def test_frame_record_finds_the_record_of_one_frame_only() -> None:
    # ARRANGE
    records = (saturated_frame(1.0, 3, None), saturated_frame(2.0, 7, None))

    # ACT AND ASSERT
    assert frame_record(records, 2.0) == records[1]
    assert frame_record(records, 3.0) is None


@pytest.mark.parametrize(
    ("instrument", "arm", "expected"),
    [("soxs", "VIS", True), ("soxs", "NIR", False), ("xsh", "VIS", False)],
    ids=["soxs vis", "soxs nir", "xshooter vis"],
)
def test_only_the_soxs_vis_lamp_flat_recipe_checks_and_keeps_saturated_masks(
    instrument: str, arm: str, expected: bool
) -> None:
    assert checks_saturated_flats(instrument, arm) is expected
    assert keeps_saturated_mask("soxs-mflat", instrument, arm) is expected


def test_the_science_recipes_keep_their_saturated_masks_on_every_arm() -> None:
    assert keeps_saturated_mask("soxs-stare", "xsh", "NIR") is True
    assert keeps_saturated_mask("soxs-mbias", "soxs", "VIS") is False
