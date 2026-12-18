"""The slit shift between the nod positions from the traces of the two extractions, and the flags it moves (DY-2786)."""

from __future__ import annotations

from types import SimpleNamespace
from typing import Any

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.nod_shift_and_add import (
    plan_from_extraction_traces,
    shift_and_add_plan,
    shift_flags_along_slit,
)
from soxspipe.commonutils.slit_alignment import build_two_d_map_images
from soxspipe.recipes.nod_2d_pair import HeldPosition, _combined_clip_rejects

pytestmark = pytest.mark.unit

MAP_IMAGES = SimpleNamespace(orders=(1, 2, 3))
ARCSEC_PER_PIXEL = 0.5


def _trace(positions: dict[int, float], start: float = 500.0, stop: float = 600.0) -> pd.DataFrame:
    """Return a trace table with a flat trace at the slit position of each order."""
    wavelength = np.linspace(start, stop, 40)
    return pd.concat(
        [pd.DataFrame({"order": o, "wavelength": wavelength, "slit_position": p}) for o, p in positions.items()]
    )


def test_each_order_takes_its_own_b_minus_a_shift(log: Any) -> None:
    # ACT
    plan = plan_from_extraction_traces(
        log, _trace({1: 2.0, 2: 2.1, 3: 2.2}), _trace({1: -2.0, 2: -2.4, 3: -2.0}), MAP_IMAGES, perOrder=True
    )

    # ASSERT
    assert dict(plan.orderShifts) == pytest.approx({1: -4.0, 2: -4.5, 3: -4.2})
    assert plan.fallbackCount == 0


def test_an_arm_with_one_shift_per_frame_takes_the_median_for_every_order(log: Any) -> None:
    # ACT
    plan = plan_from_extraction_traces(
        log, _trace({1: 2.0, 2: 2.1, 3: 2.2}), _trace({1: -2.0, 2: -2.4, 3: -2.0}), MAP_IMAGES, perOrder=False
    )

    # ASSERT
    assert dict(plan.orderShifts) == pytest.approx({1: -4.2, 2: -4.2, 3: -4.2})


def test_an_order_traced_at_one_position_only_takes_the_median_shift_and_is_named(log: Any) -> None:
    # ACT
    plan = plan_from_extraction_traces(
        log, _trace({1: 2.0, 2: 2.0}), _trace({1: -2.0, 2: -2.0, 3: -2.0}), MAP_IMAGES, perOrder=True
    )

    # ASSERT
    assert plan.orderShifts[3] == pytest.approx(-4.0)
    assert plan.fallbackCount == 1
    assert any("orders 3" in str(message) for level, message in log.messages if level == "warning")


@pytest.mark.parametrize(
    "traceB",
    [
        _trace({2: -2.0}),
        _trace({1: -2.0}, start=700.0, stop=800.0),
        pd.DataFrame({"order": [1, 2, 3]}),
    ],
    ids=["no-common-order", "no-common-wavelength", "no-slit-positions"],
)
@pytest.mark.parametrize("perOrder", [True, False])
def test_traces_with_nothing_in_common_give_no_plan(log: Any, traceB: pd.DataFrame, perOrder: bool) -> None:
    # ACT, ASSERT
    assert plan_from_extraction_traces(log, _trace({1: 2.0}), traceB, MAP_IMAGES, perOrder) is None


def _map_images() -> Any:
    rows, columns = np.mgrid[0:20, 0:12].astype(float)
    return build_two_d_map_images(500.0 + 0.1 * columns, ARCSEC_PER_PIXEL * (rows - 10), np.ones((20, 12)))


def _flags(*pixels: tuple[int, int]) -> np.ndarray:
    flags = np.zeros((20, 12), dtype=bool)
    for pixel in pixels:
        flags[pixel] = True
    return flags


def test_flags_move_with_the_object_and_one_whose_source_is_off_the_detector_is_clear() -> None:
    # ARRANGE: THE B OBJECT IS 6 ROWS BELOW THE A OBJECT, SO ITS FLAG AT ROW 5 MOVES TO ROW 11
    flags = _flags((5, 4))

    # ACT
    shifted = shift_flags_along_slit(flags, {1: -6 * ARCSEC_PER_PIXEL}, _map_images())

    # ASSERT
    assert [tuple(pixel) for pixel in np.argwhere(shifted)] == [(11, 4)]
    assert [tuple(pixel) for pixel in np.argwhere(flags)] == [(5, 4)]


def _held(rejects: np.ndarray | None) -> HeldPosition:
    return HeldPosition(None, None, "map.fits", "disp.fits", None, None, None, rejects)


def test_the_average_carries_the_clip_rejects_of_both_extractions() -> None:
    # ARRANGE
    plan = shift_and_add_plan({1: -6 * ARCSEC_PER_PIXEL}, _map_images())

    # ACT, ASSERT
    both = _combined_clip_rejects(_held(_flags((2, 2))), _held(_flags((5, 4))), plan)
    assert [tuple(pixel) for pixel in np.argwhere(both)] == [(2, 2), (11, 4)]
    onlyB = _combined_clip_rejects(_held(None), _held(_flags((5, 4))), plan)
    assert [tuple(pixel) for pixel in np.argwhere(onlyB)] == [(11, 4)]
    onlyA = _flags((2, 2))
    assert _combined_clip_rejects(_held(onlyA), _held(None), plan) is onlyA
    assert _combined_clip_rejects(_held(None), _held(None), plan) is None
