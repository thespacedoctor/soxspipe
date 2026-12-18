"""The slit offsets of a nod or offset 2D spectrum, which come from the object trace alone (DY-2649)."""

from __future__ import annotations

import logging
from typing import Any

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.log_levels import RECIPE_LOG_LEVEL
from soxspipe.commonutils.slit_illumination_offsets import SOURCE_NEIGHBOUR, SOURCE_NONE, SOURCE_TRACE
from soxspipe.commonutils.trace_only_slit_offsets import (
    MIN_DETECTED_FRACTION,
    trace_only_offsets,
)

pytestmark = pytest.mark.unit

# BLUE TO RED, AS THE SOXS VIS ORDERS ARE NUMBERED. EACH ORDER OVERLAPS THE NEXT
VIS_RANGES = {2: (350.0, 440.0), 3: (424.0, 547.0), 1: (525.0, 680.0), 4: (662.0, 850.0)}
VIS_SLITS = {2: 1.0, 3: 1.2, 1: -0.9, 4: -0.7}
RECIPE_LEVEL = logging.getLevelName(RECIPE_LOG_LEVEL).lower()


def _trace_table(
    slits: dict[int, float], ranges: dict[int, tuple[float, float]], scattered: tuple[int, ...] = ()
) -> pd.DataFrame:
    """Return a flat trace for each order. A scattered order is too noisy to be measured."""
    tables = []
    for order, slit in slits.items():
        noise = 2.0 * np.where(np.arange(40) % 2, 1.0, -1.0) if order in scattered else 0.0
        wavelength = np.linspace(*ranges[order], 40)
        tables.append(pd.DataFrame({"order": order, "wavelength": wavelength, "slit_position": slit + noise}))
    return pd.concat(tables, ignore_index=True)


def _messages(log: Any, level: str) -> list[str]:
    return [str(message) for each, message in log.messages if each == level]


def test_the_trace_places_every_order_of_a_bright_frame(log: Any) -> None:
    filled = trace_only_offsets(log, _trace_table(VIS_SLITS, VIS_RANGES), 0.98)

    assert {entry.source for entry in filled.values()} == {SOURCE_TRACE}
    assert filled[1].offset - filled[3].offset == pytest.approx(-2.1)
    assert len(_messages(log, "warning")) == 1


@pytest.mark.parametrize(("fraction", "isShifted"), [(0.599, False), (MIN_DETECTED_FRACTION, True), (None, True)])
def test_a_trace_detected_in_too_few_samples_shifts_no_order_and_warns(
    log: Any, fraction: float | None, isShifted: bool
) -> None:
    # ACT: THE FITTED TRACE IS SMOOTH, SO ITS SCATTER DOES NOT SHOW THAT THE OBJECT IS FAINT. None MEANS NO QC
    filled = trace_only_offsets(log, _trace_table(VIS_SLITS, VIS_RANGES), fraction)

    # ASSERT
    assert {entry.source for entry in filled.values()} == {SOURCE_TRACE if isShifted else SOURCE_NONE}
    faint = [message for message in _messages(log, "warning") if "too faint" in message]
    assert len(faint) == (0 if isShifted else 1)
    assert len(_messages(log, "warning")) == 1
    if not isShifted:
        assert "60%" in faint[0]
        assert "uncorrected" in faint[0]


def test_an_order_with_a_scattered_trace_takes_the_offset_of_its_nearest_placed_neighbour_in_wavelength(
    log: Any,
) -> None:
    # ARRANGE: ORDER 2 IS NEXT TO ORDER 3 IN WAVELENGTH, NOT TO ORDER 1
    table = _trace_table(VIS_SLITS, VIS_RANGES, scattered=(2,))

    # ACT
    filled = trace_only_offsets(log, table, 0.9)

    # ASSERT
    assert filled[2].source == SOURCE_NEIGHBOUR
    assert filled[2].offset == filled[3].offset
    assert filled[3].source == SOURCE_TRACE
    borrowed = [message for message in _messages(log, "warning") if "order 2" in message]
    assert len(borrowed) == 1
    assert "nearest" in borrowed[0]
    assert "uncorrected" not in borrowed[0]


def test_an_order_that_overlaps_no_neighbour_borrows_with_a_recipe_log_message_and_no_warning(log: Any) -> None:
    # ARRANGE: SOXS NIR ORDER 10 STARTS REDWARD OF THE END OF ORDER 11
    ranges = {12: (1549.0, 1693.0), 11: (1690.0, 1847.0), 10: (1858.0, 2031.0)}

    # ACT
    filled = trace_only_offsets(log, _trace_table({12: 0.0, 11: 0.4, 10: 0.5}, ranges), 0.9)

    # ASSERT
    assert filled[10].source == SOURCE_NEIGHBOUR
    assert filled[10].offset == filled[11].offset == pytest.approx(0.2)
    assert not any("order 10" in message for message in _messages(log, "warning"))
    recipeLog = _messages(log, RECIPE_LEVEL)
    assert len(recipeLog) == 1
    assert "order 10" in recipeLog[0]
    assert "+0.200" in recipeLog[0]


def test_an_order_midway_between_two_placed_orders_takes_the_mean_of_their_offsets(log: Any) -> None:
    # ARRANGE: ORDER 22 IS SCATTERED, WITH A RUN OF TWO ORDERS ON EACH SIDE
    ranges = {order: (800.0 + 40 * (24 - order), 845.0 + 40 * (24 - order)) for order in (24, 23, 22, 21, 20)}
    table = _trace_table({24: 0.0, 23: 0.4, 22: 0.0, 21: 0.0, 20: 1.0}, ranges, scattered=(22,))

    # ACT
    filled = trace_only_offsets(log, table, 0.9)

    # ASSERT
    assert (filled[23].offset, filled[21].offset) == (pytest.approx(0.2), pytest.approx(-0.5))
    assert filled[22].source == SOURCE_NEIGHBOUR
    assert filled[22].offset == pytest.approx(-0.15)


def test_every_order_stays_uncorrected_when_the_trace_places_none(log: Any) -> None:
    filled = trace_only_offsets(log, _trace_table(VIS_SLITS, VIS_RANGES, scattered=(3, 1)), 0.9)

    assert {entry.source for entry in filled.values()} == {SOURCE_NONE}
    warnings = _messages(log, "warning")
    assert len(warnings) == 1
    assert "no order" in warnings[0]
    assert "uncorrected" in warnings[0]


def test_a_trace_table_with_no_slit_positions_places_no_order(log: Any) -> None:
    filled = trace_only_offsets(log, pd.DataFrame({"order": [10, 11]}), None)

    assert {order: entry.source for order, entry in filled.items()} == {10: SOURCE_NONE, 11: SOURCE_NONE}


def test_an_order_with_no_wavelengths_has_no_known_neighbour_and_stays_uncorrected(log: Any) -> None:
    table = _trace_table(VIS_SLITS, VIS_RANGES)
    table.loc[table["order"] == 4, "wavelength"] = np.nan

    filled = trace_only_offsets(log, table, 0.9)

    assert filled[4].source == SOURCE_NONE
    assert any("order 4" in message and "uncorrected" in message for message in _messages(log, "warning"))


def test_an_order_between_two_separate_groups_takes_the_offset_its_nearest_neighbour_has_in_its_own_group(
    log: Any,
) -> None:
    # ARRANGE: ORDERS 25-23 AND ORDERS 20-19 OVERLAP WITHIN THEIR GROUP ONLY. ORDER 22 OVERLAPS NEITHER GROUP, IS ONE
    # ORDER FROM 23 AND TWO FROM 20, AND ORDER 21 IS SCATTERED, ONE ORDER FROM 20 AND TWO FROM 23
    ranges = {
        25: (800.0, 845.0),
        24: (840.0, 885.0),
        23: (880.0, 925.0),
        22: (960.0, 980.0),
        21: (982.0, 1005.0),
        20: (1010.0, 1055.0),
        19: (1050.0, 1095.0),
    }
    slits = {25: 0.0, 24: 0.4, 23: 1.0, 22: 7.0, 21: 7.0, 20: 5.0, 19: 5.6}

    # ACT
    filled = trace_only_offsets(log, _trace_table(slits, ranges, scattered=(21,)), 0.9)

    # ASSERT: EACH GROUP HAS ITS OWN ZERO, SO THE 4 ARCSEC BETWEEN THE GROUPS IS NOT IN ANY OFFSET
    assert [filled[order].offset for order in (25, 24, 23)] == pytest.approx([-0.4, 0.0, 0.6])
    assert [filled[order].offset for order in (20, 19)] == pytest.approx([-0.3, 0.3])
    assert (filled[22].source, filled[21].source) == (SOURCE_NEIGHBOUR, SOURCE_NEIGHBOUR)
    assert filled[22].offset == filled[23].offset
    assert filled[21].offset == filled[20].offset


@pytest.mark.parametrize("fraction", [None, np.nan, np.inf])
def test_an_unknown_detected_fraction_skips_the_faint_check_with_one_recipe_log_line(
    log: Any, fraction: float | None
) -> None:
    # ACT
    filled = trace_only_offsets(log, _trace_table(VIS_SLITS, VIS_RANGES), fraction)

    # ASSERT: THE TRACE IS STILL USED, AND THE ONLY WARNING IS THE ONE ABOUT RELATIVE SLIT POSITIONS
    assert {entry.source for entry in filled.values()} == {SOURCE_TRACE}
    recipeLog = _messages(log, RECIPE_LEVEL)
    assert len(recipeLog) == 1
    assert "skipped" in recipeLog[0]
    assert len(_messages(log, "warning")) == 1


def test_a_known_detected_fraction_logs_no_skipped_check(log: Any) -> None:
    trace_only_offsets(log, _trace_table(VIS_SLITS, VIS_RANGES), 0.9)

    assert _messages(log, RECIPE_LEVEL) == []


@pytest.mark.parametrize("fraction", [None, 0.05])
def test_the_table_of_a_boxcar_leaves_every_order_uncorrected_with_no_warning(log: Any, fraction: float | None) -> None:
    # ACT: A BOXCAR HAS NO TRACE, SO ITS TABLE NAMES THE ORDERS ONLY (DY-2746)
    filled = trace_only_offsets(log, pd.DataFrame({"order": [1, 2]}), fraction)

    # ASSERT
    assert {order: entry.source for order, entry in filled.items()} == {1: SOURCE_NONE, 2: SOURCE_NONE}
    assert _messages(log, "warning") == []
    assert len(_messages(log, RECIPE_LEVEL)) == 1
