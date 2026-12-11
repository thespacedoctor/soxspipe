"""An order with no slit-illumination offset takes one from the object trace, so the 2D trace lines up (DY-2711).

The trace tables are synthetic: each order's object trace is a straight line of slit position against wavelength,
and neighbouring orders overlap in wavelength the way echelle orders do.
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.slit_illumination_offsets import (
    NO_OFFSET,
    SOURCE_MEASURED,
    SOURCE_NONE,
    SOURCE_TRACE,
    resolved_offset,
)
from soxspipe.commonutils.trace_slit_offsets import trace_fallback_offsets

pytestmark = pytest.mark.unit

# THE WAVELENGTH RANGE OF EACH ORDER (NM), BLUE TO RED: 2, 3, 1, 4 AS ON THE SOXS VIS ARM
ORDER_RANGES = {2: (348.0, 440.0), 3: (424.0, 547.0), 1: (525.0, 681.0), 4: (662.0, 851.0)}
SAMPLES_PER_ORDER = 200


def _trace_table(slitAt: Callable[[int, np.ndarray], np.ndarray], noiseArcsec: float = 0.0) -> pd.DataFrame:
    """Return a trace table whose order ``o`` sits at slit position ``slitAt(o, wavelength)``."""
    rng = np.random.default_rng(7)
    frames = []
    for order, (low, high) in ORDER_RANGES.items():
        wavelength = np.linspace(low, high, SAMPLES_PER_ORDER)
        slit = slitAt(order, wavelength) + rng.normal(0.0, noiseArcsec, wavelength.size)
        frames.append(pd.DataFrame({"order": order, "wavelength": wavelength, "slit_position": slit}))
    return pd.concat(frames, ignore_index=True)


def _drifting_object(shifts: dict[int, float]) -> Callable[[int, np.ndarray], np.ndarray]:
    """Return ``slitAt`` for an object that drifts by 0.002 arcsec/nm, displaced in each order by ``shifts``."""
    return lambda order, wavelength: 0.002 * (wavelength - 600.0) + shifts[order]


def test_an_order_with_no_slit_illumination_offset_takes_the_offset_of_its_trace_relative_to_its_neighbours(
    log,
) -> None:
    # ARRANGE: ORDERS 2, 3 AND 4 HAVE MEASURED OFFSETS THAT MATCH WHERE THEIR TRACES SIT; ORDER 1 HAS NONE
    shifts = {2: 0.4, 3: -0.2, 1: -1.5, 4: 0.3}
    resolved = {
        1: NO_OFFSET,
        2: resolved_offset(0.4, 0.05, SOURCE_MEASURED),
        3: resolved_offset(-0.2, 0.05, SOURCE_MEASURED),
        4: resolved_offset(0.3, 0.05, SOURCE_MEASURED),
    }

    # ACT
    filled = trace_fallback_offsets(log, resolved, _trace_table(_drifting_object(shifts)))

    # ASSERT: ORDER 1 TAKES ITS SHIFT FROM THE TRACE, THE MEASURED ORDERS ARE KEPT AS THEY ARE
    assert filled[1].source == SOURCE_TRACE
    assert filled[1].offset == pytest.approx(-1.5, abs=1e-6)
    assert {order: filled[order] for order in (2, 3, 4)} == {order: resolved[order] for order in (2, 3, 4)}


def test_with_no_order_measured_the_trace_offsets_line_the_orders_up_with_a_median_of_zero(log) -> None:
    # ARRANGE: THE DY-2711 CASE, NO VIS ORDER HAS A SLIT-ILLUMINATION OFFSET
    shifts = {2: 1.2, 3: -0.3, 1: -1.8, 4: -1.3}
    resolved = dict.fromkeys(ORDER_RANGES, NO_OFFSET)

    # ACT
    filled = trace_fallback_offsets(log, resolved, _trace_table(_drifting_object(shifts), noiseArcsec=0.05))

    # ASSERT: EACH ORDER MOVES BY ITS SHIFT LESS THE MEDIAN SHIFT, SO THE DRIFT ACROSS THE JOINS IS KEPT
    medianShift = np.median(list(shifts.values()))
    for order, shift in shifts.items():
        assert filled[order].source == SOURCE_TRACE
        assert filled[order].offset == pytest.approx(shift - medianShift, abs=0.03)
        assert 0.0 < filled[order].offsetErr < 0.1


def test_an_order_whose_trace_is_missing_or_too_scattered_keeps_no_offset_and_breaks_the_chain(log) -> None:
    # ARRANGE: ORDER 3 HAS NO TRACE SAMPLES AND ORDER 4'S TRACE SCATTERS BY 2 ARCSEC
    shifts = {2: 0.5, 3: 0.0, 1: -1.0, 4: 0.0}
    table = _trace_table(_drifting_object(shifts))
    table = table.loc[table["order"] != 3].copy()
    isOrder4 = table["order"] == 4
    table.loc[isOrder4, "slit_position"] += np.random.default_rng(1).normal(0.0, 2.0, isOrder4.sum())
    resolved = dict.fromkeys(ORDER_RANGES, NO_OFFSET)

    # ACT
    filled = trace_fallback_offsets(log, resolved, table)

    # ASSERT: NO ORDER IS LEFT WITH A NEIGHBOUR TO LINE UP WITH (2 AND 1 DO NOT OVERLAP), SO NONE GETS AN OFFSET
    assert {order: entry.source for order, entry in filled.items()} == dict.fromkeys(ORDER_RANGES, SOURCE_NONE)


def test_a_trace_table_without_slit_positions_changes_nothing(log) -> None:
    # ARRANGE: A BOXCAR FALLBACK EXTRACTION HAS AN ORDER COLUMN ONLY
    resolved = {1: NO_OFFSET, 2: resolved_offset(0.4, 0.05, SOURCE_MEASURED)}

    # ACT
    filled = trace_fallback_offsets(log, resolved, pd.DataFrame({"order": [1, 2]}))

    # ASSERT
    assert filled == resolved


def test_the_inputs_are_not_modified(log) -> None:
    # ARRANGE
    shifts = {2: 1.0, 3: 0.0, 1: -1.0, 4: 0.0}
    resolved = dict.fromkeys(ORDER_RANGES, NO_OFFSET)
    table = _trace_table(_drifting_object(shifts))
    tableBefore = table.copy()

    # ACT
    trace_fallback_offsets(log, resolved, table)

    # ASSERT
    assert resolved == dict.fromkeys(ORDER_RANGES, NO_OFFSET)
    pd.testing.assert_frame_equal(table, tableBefore)


def test_a_run_of_orders_with_no_offset_lines_up_with_its_nearest_measured_order(log) -> None:
    # ARRANGE: THE MEASURED OFFSETS OF ORDERS 2 AND 3 DISAGREE WITH THEIR TRACES BY 0.4 ARCSEC, AS FLEXURE AND THE
    # TRACE NEED NOT AGREE EXACTLY. ORDERS 1 AND 4 HAVE NONE, AND ORDER 3 IS THEIR NEAREST MEASURED ORDER
    shifts = {2: 0.0, 3: 0.0, 1: 0.6, 4: 0.9}
    resolved = {
        2: resolved_offset(0.4, 0.05, SOURCE_MEASURED),
        3: resolved_offset(0.0, 0.05, SOURCE_MEASURED),
        1: NO_OFFSET,
        4: NO_OFFSET,
    }

    # ACT
    filled = trace_fallback_offsets(log, resolved, _trace_table(_drifting_object(shifts)))

    # ASSERT: ORDERS 1 AND 4 CHAIN FROM ORDER 3, SO THE 3-1 AND 1-4 JOINS ARE CONTINUOUS
    assert filled[1].offset == pytest.approx(0.6, abs=1e-6)
    assert filled[4].offset == pytest.approx(0.9, abs=1e-6)


def test_an_order_with_no_offset_between_two_measured_orders_takes_the_mean_of_what_each_implies(log) -> None:
    # ARRANGE: ORDER 3 SITS BETWEEN MEASURED ORDERS 2 AND 1, WHICH DISAGREE WITH THE TRACE BY 0.4 ARCSEC
    shifts = {2: 0.0, 3: 0.0, 1: 0.0, 4: 0.0}
    resolved = {
        2: resolved_offset(0.4, 0.05, SOURCE_MEASURED),
        3: NO_OFFSET,
        1: resolved_offset(0.0, 0.05, SOURCE_MEASURED),
        4: resolved_offset(0.0, 0.05, SOURCE_MEASURED),
    }

    # ACT
    filled = trace_fallback_offsets(log, resolved, _trace_table(_drifting_object(shifts)))

    # ASSERT: THE MISMATCH IS SPLIT BETWEEN THE 2-3 AND 3-1 JOINS
    assert filled[3].offset == pytest.approx(0.2, abs=1e-6)


def test_a_run_with_no_anchored_order_warns_that_its_slit_positions_are_relative(log) -> None:
    # ARRANGE: THE DY-2711 CASE, NO ORDER OF THE RUN HAS A SLIT-ILLUMINATION OFFSET
    shifts = {2: 1.2, 3: -0.3, 1: -1.8, 4: -1.3}
    resolved = dict.fromkeys(ORDER_RANGES, NO_OFFSET)

    # ACT
    trace_fallback_offsets(log, resolved, _trace_table(_drifting_object(shifts)))

    # ASSERT: ONE WARNING FOR THE RUN, NAMING ITS ORDERS AND SAYING THE POSITIONS ARE RELATIVE TO A MEDIAN OF ZERO
    warnings = [message for level, message in log.messages if level == "warning"]
    assert len(warnings) == 1
    assert "orders 2, 3, 1, 4" in warnings[0]
    assert "median" in warnings[0]
    assert "slit centre" in warnings[0]


def test_a_run_with_an_anchored_order_does_not_warn(log) -> None:
    # ARRANGE: ORDER 3 HAS A MEASURED OFFSET, SO THE OTHER ORDERS LINE UP WITH IT
    shifts = {2: 0.4, 3: -0.2, 1: -1.5, 4: 0.3}
    resolved = {**dict.fromkeys(ORDER_RANGES, NO_OFFSET), 3: resolved_offset(-0.2, 0.05, SOURCE_MEASURED)}

    # ACT
    trace_fallback_offsets(log, resolved, _trace_table(_drifting_object(shifts)))

    # ASSERT
    assert not [message for level, message in log.messages if level == "warning"]
