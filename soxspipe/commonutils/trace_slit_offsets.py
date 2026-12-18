"""Slit offsets measured from the object trace, for orders that have no slit-illumination offset (DY-2711).

The rectified 2D spectrum places each order on the slit at its slit-illumination offset, so the object sits at the
same slit position on both sides of an order join (DY-2647). An order whose offset could be neither measured nor
borrowed (source ``none``) would be placed with no shift. When the spatial solution is old, the object then jumps
along the slit at the joins of that order: by up to 1.8 arcsec on a VIS SLIT5.0 frame reduced with calibrations
146 days older than the science frame.

This module gives such an order an offset from the object trace instead. The trace of the object must be continuous
across an order join, so at each join the fitted traces of the two orders are read at the middle of their wavelength
overlap, and the difference is the change of offset from the bluer order to the redder one. Chaining the joins gives
the offsets of a run of overlapping orders up to one constant:

- When the run holds orders with a slit-illumination offset, only the orders with source ``none`` take a trace
  offset, and each is lined up with its nearest such order along the run (the mean of the two when one lies at the
  same distance on each side). A measured offset need not agree exactly with the trace, so lining an order up with a
  distant measured order, or with the median of them all, would leave a jump at the join with its own neighbour: on
  a NIR stare frame that put 0.56 arcsec at the 20-19 join.
- When the run holds none, the constant makes the median offset of the run zero, so the 2D spectrum keeps the object
  near the slit position the dispersion map gives it. The orders then line up with each other, but their slit
  positions are relative, not tied to the slit centre, so a warning names the orders of the run.

An order joins a run only if its trace has at least ``MIN_TRACE_SAMPLES`` samples that scatter about the fit by no
more than ``MAX_TRACE_SCATTER_ARCSEC``. An order in a run of one, or with no usable trace, keeps ``none``. The helper
reads the trace table only, so the nod and offset recipes use it too (DY-2649). It is pure Python, numpy and
pandas, logs through the logger it is given, and returns new objects without modifying its inputs. Only orders that
are keys of ``resolved`` are placed.
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any, NamedTuple

import numpy as np
import pandas as pd

from soxspipe.commonutils.slit_illumination_offsets import SOURCE_NONE, SOURCE_TRACE, resolved_offset

__all__ = ["fit_order_traces", "order_trace", "trace_fallback_offsets"]

# A TRACE NEEDS AT LEAST THIS MANY SAMPLES IN AN ORDER TO BE FITTED
MIN_TRACE_SAMPLES = 20
# THE LARGEST ROBUST SCATTER (ARCSEC) OF AN ORDER'S TRACE SAMPLES ABOUT THEIR FIT. THE SLIT POSITIONS ARE READ AT
# WHOLE PIXELS, WHICH ALONE SCATTERS THEM BY ABOUT 0.1 ARCSEC ON THE VIS ARM
MAX_TRACE_SCATTER_ARCSEC = 0.5
# THE DEGREE OF THE SLIT POSITION AGAINST WAVELENGTH FIT, AS FOR THE TRACE-CENTRED RECTIFICATION OF THE EXTRACTION
TRACE_FIT_DEGREE = 3
# THE SCALE FROM A MEDIAN ABSOLUTE DEVIATION TO A STANDARD DEVIATION
MAD_TO_SIGMA = 1.4826
TRACE_COLUMNS = ("order", "wavelength", "slit_position")


class order_trace(NamedTuple):
    """The fit of one order's trace: slit position (arcsec) against wavelength (nm), its range and its scatter."""

    coeffs: np.ndarray
    wavelengthMin: float
    wavelengthMax: float
    scatterArcsec: float

    def slit_at(self, wavelength: float) -> float:
        """*the fitted slit position at a wavelength*"""
        return float(np.polyval(self.coeffs, wavelength))


def fit_order_traces(traceTable: pd.DataFrame) -> dict[int, order_trace]:
    """*fit the slit position of the object trace against wavelength in every order whose trace is usable*

    **Key Arguments:**

    - ``traceTable`` -- the trace samples, with the columns ``order``, ``wavelength`` (nm) and ``slit_position``
      (arcsec). A table that lacks one of them has no usable trace

    **Return:**

    - ``traces`` -- ``{order: order_trace}`` for each order with at least ``MIN_TRACE_SAMPLES`` finite samples that
      scatter about the fit by no more than ``MAX_TRACE_SCATTER_ARCSEC``

    **Usage:**

    ```python
    from soxspipe.commonutils.trace_slit_offsets import fit_order_traces
    traces = fit_order_traces(extractor.orderPixelTable)
    ```
    """
    if not set(TRACE_COLUMNS).issubset(traceTable.columns):
        return {}
    traces = {}
    for order, samples in traceTable.groupby("order"):
        wavelength = samples["wavelength"].to_numpy(dtype=float)
        slit = samples["slit_position"].to_numpy(dtype=float)
        # THE 2D MAP HOLDS ZERO WAVELENGTH OUTSIDE THE ORDERS
        isFinite = np.isfinite(wavelength) & np.isfinite(slit) & (wavelength > 0)
        wavelength, slit = wavelength[isFinite], slit[isFinite]
        if wavelength.size < MIN_TRACE_SAMPLES or np.unique(wavelength).size <= TRACE_FIT_DEGREE:
            continue
        coeffs = np.polyfit(wavelength, slit, TRACE_FIT_DEGREE)
        residuals = slit - np.polyval(coeffs, wavelength)
        scatter = float(MAD_TO_SIGMA * np.median(np.abs(residuals - np.median(residuals))))
        if scatter <= MAX_TRACE_SCATTER_ARCSEC:
            traces[int(order)] = order_trace(coeffs, float(wavelength.min()), float(wavelength.max()), scatter)
    return traces


def _overlapping_runs(traces: Mapping[int, order_trace]) -> list[list[int]]:
    """*the orders grouped into runs, blue to red, in which each order overlaps the next in wavelength*"""
    runs: list[list[int]] = []
    for order in sorted(traces, key=lambda order: traces[order].wavelengthMin):
        if runs and traces[runs[-1][-1]].wavelengthMax >= traces[order].wavelengthMin:
            runs[-1].append(order)
        else:
            runs.append([order])
    return runs


def _relative_offsets(run: list[int], traces: Mapping[int, order_trace]) -> dict[int, float]:
    """*the offsets of a run of orders relative to its first order, from the trace difference at each join*"""
    relative = {run[0]: 0.0}
    for blue, red in zip(run[:-1], run[1:], strict=True):
        joinNm = 0.5 * (traces[blue].wavelengthMax + traces[red].wavelengthMin)
        relative[red] = relative[blue] + traces[red].slit_at(joinNm) - traces[blue].slit_at(joinNm)
    return relative


def trace_fallback_offsets(
    log: Any, resolved: Mapping[int, resolved_offset], traceTable: pd.DataFrame
) -> dict[int, resolved_offset]:
    """*give each order with no slit-illumination offset an offset measured from the object trace, where it can*

    See the module docstring for the method.

    **Key Arguments:**

    - ``log`` -- logger. A run of orders with no slit-illumination offset, placed with a median offset of zero, is
      logged as a warning
    - ``resolved`` -- ``{order: resolved_offset}`` of ``slit_illumination_offsets.resolve_order_offsets``
    - ``traceTable`` -- the object-trace samples, with the columns ``order``, ``wavelength`` (nm) and
      ``slit_position`` (arcsec)

    **Return:**

    - ``filled`` -- a new ``{order: resolved_offset}`` with the same orders. An order with source ``none`` that the
      trace places takes source ``trace``, with its trace scatter as the uncertainty; every other entry is unchanged

    **Usage:**

    ```python
    from soxspipe.commonutils.trace_slit_offsets import trace_fallback_offsets
    filled = trace_fallback_offsets(log, resolved, extractor.orderPixelTable)
    ```

    A recipe that measures no slit illumination (nod and offset, DY-2649) calls
    ``trace_only_slit_offsets.trace_only_offsets``, which passes ``{order: NO_OFFSET for order in orders}``, so every
    order that the trace places takes a ``trace`` offset.
    """
    filled = dict(resolved)
    traces = {order: trace for order, trace in fit_order_traces(traceTable).items() if order in resolved}
    for run in _overlapping_runs(traces):
        if len(run) < 2:
            continue
        relative = _relative_offsets(run, traces)
        if all(resolved[order].source == SOURCE_NONE for order in run):
            _warn_relative_run(log, run)
        for order, offset in _run_offsets(run, relative, resolved).items():
            filled[order] = resolved_offset(offset, traces[order].scatterArcsec, SOURCE_TRACE)
    return filled


def _warn_relative_run(log: Any, run: list[int]) -> None:
    """*warn that a run of orders with no slit-illumination offset is placed with a median trace offset of zero*"""
    orders = ", ".join(str(order) for order in run)
    log.warning(
        f"orders {orders}: no order of this run has a slit-illumination offset, so their slit offsets in the "
        "rectified 2D spectrum come from the object trace alone, set so that their median is zero. The orders line "
        "up with each other, but their slit positions are relative and not tied to the slit centre, so the absolute "
        "slit position of the object may be off"
    )


def _run_offsets(
    run: list[int], relative: Mapping[int, float], resolved: Mapping[int, resolved_offset]
) -> dict[int, float]:
    """*the trace offset of each order of a run with source ``none``: lined up with its nearest anchored orders, or,
    with no anchored order in the run, with a median offset of zero*"""
    anchorIndices = [index for index, order in enumerate(run) if resolved[order].source != SOURCE_NONE]
    if not anchorIndices:
        constant = -float(np.median(list(relative.values())))
        return {order: relative[order] + constant for order in run}
    offsets = {}
    for index, order in enumerate(run):
        if resolved[order].source != SOURCE_NONE:
            continue
        nearest = min(abs(anchor - index) for anchor in anchorIndices)
        constants = [
            resolved[run[anchor]].offset - relative[run[anchor]]
            for anchor in anchorIndices
            if abs(anchor - index) == nearest
        ]
        offsets[order] = relative[order] + float(np.mean(constants))
    return offsets
