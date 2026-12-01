"""The per-pixel counts of a stack travel with it as a value, not as attributes of the frame (DY-2367)."""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest
from astropy import units as u
from astropy.nddata import CCDData

from soxspipe.commonutils.stack_counts import STACK_COUNT_DTYPE, StackCounts, counts_of_single_frame, pool_stack_counts

pytestmark = pytest.mark.unit


def _counts(clipped: dict[tuple[int, int], int], frames: int = 4) -> StackCounts:
    """Return the counts of a 4 by 4 stack of ``frames`` frames that clipped ``clipped`` frames at some pixels."""
    clippedImage = np.zeros((4, 4), dtype=STACK_COUNT_DTYPE)
    for position, number in clipped.items():
        clippedImage[position] = number
    return StackCounts(clippedImage, np.full((4, 4), frames, dtype=STACK_COUNT_DTYPE))


def test_the_count_type_holds_a_stack_of_thousands_of_frames() -> None:
    # ARRANGE, ACT, ASSERT: A COUNT IS AT MOST THE NUMBER OF FRAMES, SO ITS TYPE MUST NOT WRAP AT 255
    assert np.iinfo(STACK_COUNT_DTYPE).max >= 65535


def test_the_counts_of_a_stack_cannot_be_reassigned() -> None:
    # ARRANGE
    counts = _counts({})

    # ACT, ASSERT
    with pytest.raises(dataclasses.FrozenInstanceError):
        counts.clipped = np.zeros((4, 4))


def test_a_single_frame_is_never_clipped_and_contributes_where_it_is_not_masked() -> None:
    # ARRANGE
    mask = np.zeros((4, 4), dtype=bool)
    mask[0, 0] = True
    frame = CCDData(np.ones((4, 4)), unit=u.electron, mask=mask)

    # ACT
    counts = counts_of_single_frame(frame)

    # ASSERT
    assert not counts.clipped.any()
    assert counts.contributing[0, 0] == 0
    assert counts.contributing[1, 1] == 1
    assert counts.contributing.dtype == np.dtype(STACK_COUNT_DTYPE)


def test_a_single_frame_with_no_mask_contributes_everywhere() -> None:
    # ARRANGE
    frame = CCDData(np.ones((4, 4)), unit=u.electron)

    # ACT
    counts = counts_of_single_frame(frame)

    # ASSERT
    assert (counts.contributing == 1).all()


def test_pooled_counts_add_the_clipped_and_the_contributing_frames_of_every_stack() -> None:
    # ARRANGE: THE A STACK CLIPPED 2 OF 4 FRAMES AT (0, 0), THE B STACK 1 OF 2 THERE, SO THE PAIR CLIPPED 3 OF 6
    first = _counts({(0, 0): 2, (3, 3): 4})
    second = _counts({(0, 0): 1, (2, 2): 2}, frames=2)

    # ACT
    pooled = pool_stack_counts([first, second])

    # ASSERT
    assert pooled.clipped[0, 0] == 3
    assert pooled.contributing[0, 0] == 6
    assert pooled.clipped[3, 3] == 4
    assert pooled.clipped[2, 2] == 2


def test_pooling_does_not_wrap_the_unsigned_count_type() -> None:
    # ARRANGE: TWO STACKS NEAR THE TOP OF THE COUNT TYPE
    top = np.iinfo(STACK_COUNT_DTYPE).max
    big = StackCounts(np.full((2, 2), top, dtype=STACK_COUNT_DTYPE), np.full((2, 2), top, dtype=STACK_COUNT_DTYPE))

    # ACT
    pooled = pool_stack_counts([big, big])

    # ASSERT
    assert pooled.contributing[0, 0] == 2 * int(top)


def test_pooling_no_stack_raises_a_value_error() -> None:
    # ACT, ASSERT
    with pytest.raises(ValueError, match="no stack"):
        pool_stack_counts([])


def test_the_fraction_of_a_pooled_pair_is_the_clipped_frames_over_all_frames_of_both_stacks() -> None:
    # ARRANGE: A CLIPPED 3 OF 4 AND B CLIPPED 2 OF 4 AT (0, 0), WHILE B CLIPPED NONE AT (1, 1) WHERE A CLIPPED 3 OF 4
    first = _counts({(0, 0): 3, (1, 1): 3})
    second = _counts({(0, 0): 2})

    # ACT
    pooled = pool_stack_counts([first, second])

    # ASSERT: 5 OF 8 IS OVER HALF, AND 3 OF 8 IS NOT
    assert pooled.clipped[0, 0] / pooled.contributing[0, 0] == pytest.approx(5 / 8)
    assert pooled.clipped[1, 1] / pooled.contributing[1, 1] == pytest.approx(3 / 8)
