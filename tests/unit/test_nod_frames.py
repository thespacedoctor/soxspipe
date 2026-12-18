"""The A/B split, the balance check and the per-order rule of the nod frames (DY-2194)."""

from __future__ import annotations

from typing import Any

import pytest

from soxspipe.commonutils.nod_frames import aligns_each_order, check_ab_balance, expected_slit_position, split_ab_frames

pytestmark = pytest.mark.unit

OFFSET_KEYWORD = "ESO SEQ CUMOFF Y"


class FakeFrame:
    """A frame that carries only a header."""

    def __init__(self, offset: float) -> None:
        self.header = {OFFSET_KEYWORD: offset}


def _keyword(name: str) -> str:
    return {"NOD_CUMULATIVE_OFFSETY": OFFSET_KEYWORD}[name]


def test_split_ab_frames_puts_positive_offsets_in_a_and_the_rest_in_b() -> None:
    # ARRANGE
    frames = [FakeFrame(2.1), FakeFrame(-2.9), FakeFrame(2.1), FakeFrame(-2.9), FakeFrame(0.0)]
    names = ["a1", "b1", "a2", "b2", "zero"]

    # ACT
    allA, allB, offsetsA, offsetsB, namesA, namesB = split_ab_frames(frames, names, _keyword)

    # ASSERT
    assert allA == [frames[0], frames[2]]
    assert allB == [frames[1], frames[3], frames[4]]
    assert offsetsA == [2.1, 2.1]
    assert offsetsB == [-2.9, -2.9, 0.0]
    assert namesA == ["a1", "a2"]
    assert namesB == ["b1", "b2", "zero"]


def test_check_ab_balance_returns_the_distinct_a_offsets(log: Any) -> None:
    # ACT
    uniqueOffsets = check_ab_balance(log, [2.1, 2.1, 1.0], [-2.9, -2.9, -4.0])

    # ASSERT
    assert sorted(uniqueOffsets) == [1.0, 2.1]
    printed = [message for level, message in log.messages if level == "print"]
    assert printed == ["# PROCESSING 3 AB NODDING CYCLES WITH 2 UNIQUE PAIRS OF OFFSET LOCATIONS"]


def test_check_ab_balance_announces_a_single_pair_without_a_plural(log: Any) -> None:
    # ACT
    check_ab_balance(log, [2.1], [-2.9])

    # ASSERT
    printed = [message for level, message in log.messages if level == "print"]
    assert printed == ["# PROCESSING 1 AB NODDING CYCLES WITH 1 UNIQUE PAIR OF OFFSET LOCATIONS"]


def test_check_ab_balance_refuses_unequal_numbers_of_a_and_b_frames(log: Any) -> None:
    # ACT / ASSERT
    with pytest.raises(Exception, match="Found 2 A frames and 1 B frames"):
        check_ab_balance(log, [2.1, 2.1], [-2.9])

    assert any(level == "error" for level, _ in log.messages)


def test_check_ab_balance_refuses_a_set_with_no_a_frames(log: Any) -> None:
    # ACT / ASSERT
    with pytest.raises(Exception, match="Did not find frames with a positive offset"):
        check_ab_balance(log, [], [])


def test_check_ab_balance_in_nod_mode_refuses_unequal_numbers_of_a_and_b_frames(log: Any) -> None:
    # ACT / ASSERT
    with pytest.raises(Exception, match="Found 10 A frames and 5 B frames"):
        check_ab_balance(log, [2.5] * 10, [-2.5] * 5, mode="nod")


def test_check_ab_balance_in_stare_mode_accepts_unequal_numbers_with_a_warning(log: Any) -> None:
    # ACT
    uniqueOffsets = check_ab_balance(log, [2.5] * 10, [-2.5] * 5, mode="stare")

    # ASSERT
    assert uniqueOffsets == [2.5]
    warnings = [message for level, message in log.messages if level == "warning"]
    assert len(warnings) == 1
    assert "10 A frames and 5 B frames" in warnings[0]
    assert not any(level == "error" for level, _ in log.messages)
    printed = [message for level, message in log.messages if level == "print"]
    assert printed == ["# PROCESSING 10 A FRAMES AND 5 B FRAMES WITH 1 UNIQUE PAIR OF OFFSET LOCATIONS"]


def test_check_ab_balance_in_stare_mode_gives_no_warning_for_equal_numbers(log: Any) -> None:
    # ACT
    check_ab_balance(log, [2.5, 2.5], [-2.5, -2.5], mode="stare")

    # ASSERT
    assert not any(level == "warning" for level, _ in log.messages)


@pytest.mark.parametrize(
    ("offsetsA", "offsetsB", "message"),
    [
        ([2.5, 2.5], [], "Found 2 A frames and 0 B frames"),
        ([], [-2.5, -2.5], "Found 0 A frames and 2 B frames"),
    ],
)
def test_check_ab_balance_in_stare_mode_refuses_a_position_with_no_frames(
    log: Any, offsetsA: list[float], offsetsB: list[float], message: str
) -> None:
    # ACT / ASSERT
    with pytest.raises(Exception, match=message):
        check_ab_balance(log, offsetsA, offsetsB, mode="stare")

    assert any(level == "error" for level, _ in log.messages)


def test_check_ab_balance_refuses_an_unknown_mode(log: Any) -> None:
    # ACT / ASSERT
    with pytest.raises(ValueError, match="offset"):
        check_ab_balance(log, [2.5], [-2.5], mode="offset")


@pytest.mark.parametrize(
    ("instrument", "arm", "expected"),
    [
        ("soxs", "VIS", True),
        ("soxs", "vis", True),
        ("soxs", "NIR", False),
        ("soxs", "UVB", False),
        ("xsh", "VIS", False),
    ],
)
def test_only_soxs_vis_aligns_each_order(instrument: str, arm: str, expected: bool) -> None:
    assert aligns_each_order(instrument, arm) is expected


def test_the_object_is_expected_at_minus_the_mean_offset_of_the_frames() -> None:
    # ACT / ASSERT: THE SLIT COORDINATE RUNS AGAINST THE NOD OFFSET (DY-2746)
    assert expected_slit_position([FakeFrame(2.1)], _keyword) == -2.1
    assert expected_slit_position([FakeFrame(-2.5), FakeFrame(-2.1)], _keyword) == pytest.approx(2.3)


def test_the_object_is_expected_where_the_slit_alignment_moved_the_jittered_frames() -> None:
    # ARRANGE: THE SECOND FRAME HOLDS THE OBJECT 2 ARCSEC BELOW THE FIRST, AND THE ALIGNMENT PUT IT BACK (DY-2746)
    frames = [FakeFrame(2.0), FakeFrame(4.0)]

    # ACT
    slitPosition = expected_slit_position(frames, _keyword, [{10: 0.0, 11: 0.0}, {10: -2.0, 11: -2.0}])

    # ASSERT
    assert slitPosition == -2.0


def test_frames_of_a_group_that_needed_no_alignment_have_no_shift() -> None:
    assert expected_slit_position([FakeFrame(2.1)], _keyword, [{}]) == -2.1
