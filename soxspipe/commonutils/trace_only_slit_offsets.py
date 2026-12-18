"""The slit offset of every order of a nod or offset 2D spectrum, taken from the object trace alone (DY-2649).

A nod or an offset measures no slit illumination, so its 2D spectrum lines the orders up with the offsets that
``trace_slit_offsets`` measures at the order joins. This module adds the rules for a trace that cannot do that (rulings
of Dave, 2026-12-18). The stare recipe does not use them.

1. **A faint object.** The trace table holds the *fitted* trace, which is smooth also when the fit follows noise, so its
   scatter does not show that the object is faint. The fraction of the samples in which the object was detected does
   (the ``SAMPLES DET FRAC`` QC). Below ``MIN_DETECTED_FRACTION`` no order of the frame is shifted. The check is
   skipped, with a recipe log message, when the fraction is not known.
2. **An order the trace cannot place**, because its own trace is too scattered or because no order with a usable trace
   overlaps it in wavelength. It takes the offset of its nearest placed neighbour (source ``neighbour``), so it does not
   stay behind when its neighbours move. The nearest one is the fewest orders away along the wavelength axis. The offset
   is relative to the group of overlapping orders that the neighbour belongs to. Between two that are equally near, one
   on each side, it takes the mean of their offsets, as ``trace_slit_offsets`` does for measured orders, so the two
   joins share the difference.
3. **No order placed.** Every order stays uncorrected (source ``none``).
4. **No object trace at all.** The table of a boxcar extraction names the orders only (DY-2746). Every order stays
   uncorrected, and none of the checks above applies. The recipe has already warned that there is no trace.

The module is pure Python, numpy and pandas, logs through the logger it is given, and modifies no input.
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import numpy as np
import pandas as pd

from soxspipe.commonutils.log_levels import RECIPE_LOG_LEVEL
from soxspipe.commonutils.slit_illumination_offsets import (
    NO_OFFSET,
    SOURCE_NEIGHBOUR,
    SOURCE_NONE,
    resolved_offset,
)
from soxspipe.commonutils.trace_slit_offsets import fit_order_traces, trace_fallback_offsets

__all__ = ["MIN_DETECTED_FRACTION", "known_fraction", "trace_only_offsets"]

# THE SMALLEST FRACTION OF THE TRACE SAMPLES WITH A DETECTED OBJECT AT WHICH THE TRACE LINES THE ORDERS UP. ON 30 NODS,
# THE TWO VIS FRAMES WHOSE FALSE TRACE MOVED ORDERS APART HAD 0.17 AND 0.55, AND THE FAINTEST FRAME ABOVE IT 0.68
MIN_DETECTED_FRACTION = 0.6


def known_fraction(fraction: float | None) -> float | None:
    """*the detected fraction, or None when it was not measured or is not finite*"""
    return fraction if fraction is not None and np.isfinite(fraction) else None


def trace_only_offsets(
    log: Any, traceTable: pd.DataFrame, detectedFraction: float | None = None
) -> dict[int, resolved_offset]:
    """*the slit offset of every order of a frame that has no slit-illumination measurement*

    See the module docstring for the rules.

    **Key Arguments:**

    - ``log`` -- logger. An order that is not corrected, and an order whose own trace is unusable, is logged as a
      warning. An order that takes a neighbour's offset only because no order overlaps it goes to the recipe log
    - ``traceTable`` -- the object-trace samples, with the columns ``order``, ``wavelength`` (nm) and
      ``slit_position`` (arcsec). The table of a boxcar extraction has ``order`` alone
    - ``detectedFraction`` -- the fraction of the trace samples in which the object was detected. When it is *None*
      (the default) or not finite, the trace is used unchecked and the recipe log says so

    **Return:**

    - ``filled`` -- ``{order: resolved_offset}`` for every order of the table, with source ``trace``, ``neighbour`` or
      ``none``

    **Usage:**

    ```python
    from soxspipe.commonutils.trace_only_slit_offsets import trace_only_offsets
    filled = trace_only_offsets(log, extractor.orderPixelTable, 0.93)
    ```
    """
    unplaced = {int(order): NO_OFFSET for order in traceTable["order"].unique()}
    if "slit_position" not in traceTable:
        log.log(
            RECIPE_LOG_LEVEL,
            "There is no object trace to line up the orders along the slit, so the rectified 2D spectrum is not "
            "corrected",
        )
        return unplaced
    fraction = known_fraction(detectedFraction)
    if fraction is None:
        log.log(
            RECIPE_LOG_LEVEL,
            "The fraction of the trace samples in which the object was detected is not known, so the check for an "
            "object too faint to line up the orders of the rectified 2D spectrum was skipped",
        )
    elif fraction < MIN_DETECTED_FRACTION:
        log.warning(
            f"The object was detected in {fraction:.1%} of the trace samples, under the "
            f"{MIN_DETECTED_FRACTION:.0%} needed, so its trace is too faint to line up the orders. The rectified 2D "
            "spectrum is uncorrected, and the object may jump along the slit at the order joins"
        )
        return unplaced
    placed = trace_fallback_offsets(log, unplaced, traceTable)
    if all(entry.source == SOURCE_NONE for entry in placed.values()):
        log.warning(
            "The object trace gives a slit offset for no order, because it is too scattered or the orders with a "
            "usable trace do not overlap in wavelength. The rectified 2D spectrum is uncorrected, and the object may "
            "jump along the slit at the order joins"
        )
        return placed
    filled = _with_neighbour_offsets(placed, _wavelength_sequence(traceTable))
    _log_unplaced_orders(log, placed, filled, usableOrders=set(fit_order_traces(traceTable)))
    return filled


def _wavelength_sequence(traceTable: pd.DataFrame) -> list[int]:
    """*the orders from blue to red. VIS order numbers do not follow wavelength. An order with no wavelength is left
    out*"""
    samples = traceTable.loc[np.isfinite(traceTable["wavelength"]) & (traceTable["wavelength"] > 0)]
    return [int(order) for order in samples.groupby("order")["wavelength"].min().sort_values().index]


def _with_neighbour_offsets(placed: Mapping[int, resolved_offset], sequence: list[int]) -> dict[int, resolved_offset]:
    """*a copy of ``placed`` in which each order with source ``none`` takes the offset of its nearest placed orders*"""
    lenders = [index for index, order in enumerate(sequence) if placed[order].source != SOURCE_NONE]
    filled = dict(placed)
    for index, order in enumerate(sequence):
        if placed[order].source != SOURCE_NONE:
            continue
        nearest = min(abs(lender - index) for lender in lenders)
        entries = [placed[sequence[lender]] for lender in lenders if abs(lender - index) == nearest]
        filled[order] = resolved_offset(
            float(np.mean([entry.offset for entry in entries])),
            float(max(entry.offsetErr for entry in entries)),
            SOURCE_NEIGHBOUR,
        )
    return filled


def _log_unplaced_orders(
    log: Any,
    placed: Mapping[int, resolved_offset],
    filled: Mapping[int, resolved_offset],
    usableOrders: set[int],
) -> None:
    """*log each order that the trace did not place, and what the 2D spectrum does with it*"""
    for order in sorted(order for order, entry in placed.items() if entry.source == SOURCE_NONE):
        entry = filled[order]
        if entry.source == SOURCE_NONE:
            log.warning(
                f"order {order}: the object trace has no wavelengths, so the rectified 2D spectrum places this order "
                "uncorrected, and the object may jump along the slit at its order joins"
            )
            continue
        action = (
            f"so the rectified 2D spectrum shifts this order by {entry.offset:+.3f} arcsec, the offset of the nearest "
            "order that the trace does place"
        )
        if order in usableOrders:
            log.log(
                RECIPE_LOG_LEVEL,
                f"order {order}: no order with a usable object trace overlaps it in wavelength, {action}",
            )
        else:
            log.warning(
                f"order {order}: the object trace is too scattered to measure a slit offset, {action}. The object may "
                "jump along the slit at its order joins"
            )
