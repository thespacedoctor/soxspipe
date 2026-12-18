"""A measured shift between the nod positions is checked against the commanded throw (DY-2786)."""

from __future__ import annotations

from types import SimpleNamespace
from typing import Any

import pandas as pd
import pytest

from soxspipe.commonutils.keyword_lookup import AbsentKeywordError
from soxspipe.commonutils.nod_frames import commanded_throw
from soxspipe.commonutils.nod_shift_and_add import (
    MAX_THROW_DIFFERENCE_ARCSEC,
    plausible_plan,
    shift_and_add_plan,
)
from soxspipe.commonutils.slit_alignment import slit_shifts

pytestmark = pytest.mark.unit

MAP_IMAGES = SimpleNamespace(orders=(1, 2, 3))
THROW = 4.0
KEYWORDS = {"NOD_CUMULATIVE_OFFSETY": "ESO SEQ CUMOFF Y", "MJDOBS": "MJD-OBS"}


def _plan(shifts: dict[int, float], filledOrders: tuple[int, ...] = ()) -> shift_and_add_plan:
    return shift_and_add_plan(shifts, MAP_IMAGES, len(filledOrders), filledOrders)


@pytest.mark.parametrize("sign", [1, -1])
@pytest.mark.parametrize("difference", [0.0, MAX_THROW_DIFFERENCE_ARCSEC, -MAX_THROW_DIFFERENCE_ARCSEC])
def test_a_shift_up_to_the_limit_from_the_throw_passes_whatever_its_sign(
    log: Any, sign: int, difference: float
) -> None:
    # ARRANGE
    plan = _plan(dict.fromkeys((1, 2, 3), sign * (THROW + difference)))

    # ACT, ASSERT
    assert plausible_plan(log, plan, THROW) is plan


@pytest.mark.parametrize("sign", [1, -1])
@pytest.mark.parametrize("difference", [1.01, -1.01, -THROW])
def test_a_shift_past_the_limit_in_every_order_gives_no_plan(log: Any, sign: int, difference: float) -> None:
    # ARRANGE
    plan = _plan(dict.fromkeys((1, 2, 3), sign * (THROW + difference)))

    # ACT, ASSERT
    assert plausible_plan(log, plan, THROW) is None


def test_with_no_commanded_throw_the_check_is_skipped(log: Any) -> None:
    # ARRANGE
    plan = _plan({1: 0.1, 2: 0.1, 3: 0.1})

    # ACT, ASSERT
    assert plausible_plan(log, plan, None) is plan


def test_no_plan_stays_no_plan(log: Any) -> None:
    # ACT, ASSERT
    assert plausible_plan(log, None, THROW) is None


def test_an_order_past_the_limit_takes_the_median_of_the_orders_that_pass(log: Any) -> None:
    # ARRANGE
    plan = _plan({1: -4.0, 2: -0.5, 3: -4.4})

    # ACT
    checked = plausible_plan(log, plan, THROW)

    # ASSERT
    assert dict(checked.orderShifts) == pytest.approx({1: -4.0, 2: -4.2, 3: -4.4})
    assert checked.filledOrders == (2,)
    assert checked.fallbackCount == 1
    assert any("order 2: -0.500" in str(message) for _, message in log.messages)


def test_an_order_filled_from_a_rejected_order_is_filled_again_from_the_orders_that_pass(log: Any) -> None:
    # ARRANGE: ORDER 3 HOLDS THE MEDIAN OF A GOOD AND A FALSE SHIFT, WHICH IS ITSELF WITHIN THE LIMIT
    plan = _plan({1: -4.5, 2: -2.0, 3: -3.25}, filledOrders=(3,))

    # ACT
    checked = plausible_plan(log, plan, THROW)

    # ASSERT
    assert dict(checked.orderShifts) == pytest.approx({1: -4.5, 2: -4.5, 3: -4.5})
    assert checked.filledOrders == (2, 3)


def test_a_filled_order_cannot_pass_for_the_measured_ones(log: Any) -> None:
    # ARRANGE: THE MEDIAN OF TWO FALSE SHIFTS HAPPENS TO AGREE WITH THE THROW
    plan = _plan({1: -2.0, 2: -6.0, 3: -4.0}, filledOrders=(3,))

    # ACT, ASSERT
    assert plausible_plan(log, plan, THROW) is None


def _frame(mjd: float, offset: object = None) -> SimpleNamespace:
    header = {"MJD-OBS": mjd}
    if offset is not None:
        header["ESO SEQ CUMOFF Y"] = offset
    return SimpleNamespace(header=header)


def test_the_throw_is_the_distance_between_the_earliest_a_and_b_frames() -> None:
    # ARRANGE: THE ALIGNMENT MOVES EACH GROUP ONTO ITS EARLIEST FRAME, AND THE OFFSETS ARE JITTERED
    framesA = [_frame(4.0, 3.0), _frame(1.0, 2.1)]
    framesB = [_frame(2.0, -2.5), _frame(3.0, -1.6)]

    # ACT, ASSERT
    assert commanded_throw(framesA, framesB, KEYWORDS.get) == pytest.approx(4.6)


@pytest.mark.parametrize("offset", [None, "unknown", float("nan")], ids=["missing", "text", "nan"])
def test_headers_with_no_usable_offset_give_no_throw(offset: object) -> None:
    # ACT, ASSERT
    assert commanded_throw([_frame(1.0, 2.1)], [_frame(2.0, offset)], KEYWORDS.get) is None


def test_an_alias_with_no_header_card_gives_no_throw() -> None:
    # ARRANGE
    def kw(alias: str) -> str:
        if alias == "NOD_CUMULATIVE_OFFSETY":
            raise AbsentKeywordError(alias)
        return KEYWORDS[alias]

    # ACT, ASSERT
    assert commanded_throw([_frame(1.0, 2.1)], [_frame(2.0, -2.5)], kw) is None


@pytest.mark.parametrize("mjds", [(float("nan"), 1.0), (1.0, float("nan")), (float("-inf"), 1.0)])
def test_a_date_that_is_not_finite_gives_no_throw(mjds: tuple[float, float]) -> None:
    # ARRANGE: THE EARLIEST FRAME OF THE GROUP IS UNKNOWN
    framesA = [_frame(mjd, offset) for mjd, offset in zip(mjds, (2.1, 3.0), strict=True)]

    # ACT, ASSERT
    assert commanded_throw(framesA, [_frame(2.0, -2.5)], KEYWORDS.get) is None


@pytest.mark.parametrize("perOrder", [True, False])
def test_the_throw_is_read_from_the_reference_frames_of_the_slit_alignment(log: Any, perOrder: bool) -> None:
    # ARRANGE: JITTERED OFFSETS, WITH THE EARLIEST FRAME NOT THE FIRST OF ITS GROUP
    groups = (
        [_frame(5.0, 3.0), _frame(1.0, 2.1), _frame(4.0, 2.6)],
        [_frame(6.0, -1.6), _frame(3.0, -2.0), _frame(2.0, -2.5)],
    )
    referenceOffsets = []
    for frames in groups:
        positions = pd.DataFrame(
            {
                "frame": [str(index) for index in range(len(frames))],
                "mjd": [frame.header["MJD-OBS"] for frame in frames],
                "order": 1,
                "position_arcsec": 0.0,
            }
        )
        shifts, _ = slit_shifts(log, positions, perOrder)
        (reference,) = shifts.loc[shifts["is_reference"], "frame"]
        referenceOffsets.append(frames[int(reference)].header["ESO SEQ CUMOFF Y"])

    # ACT
    throwArcsec = commanded_throw(*groups, KEYWORDS.get)

    # ASSERT
    assert throwArcsec == pytest.approx(abs(referenceOffsets[0] - referenceOffsets[1]))
