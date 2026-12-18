"""The final slit-illumination offset of every order, and where it came from (DY-2646).

``measure_slit_illumination`` fits an offset for each order from the order's own data, and an order whose fit is
rejected has none. This module turns that table into the one offset per order that the overlap mask, the Horne
extraction and the 2D build all read, together with its source. For a SOXS order the fallback order is:

1. ``measured`` -- the order's own fitted offset.
2. ``halves`` -- a continuum order rejected only by the halves gate, whose blue and red halves both fitted, takes the
   mean of the two halves, with an uncertainty of half their difference. That uncertainty must not exceed
   ``max-order-scatter-arcsec``, the gate every fitted offset passes.
3. ``partner`` -- VIS only: the own offset (``measured`` or ``halves``) of the partner order (2 with 3, 1 with 4),
   used as it is, because partners share the same slit direction. A VIS order never borrows from the other pair.
4. ``none`` -- no offset. The order's slit ends are not masked, and a message goes to the recipe log.

The rectified 2D spectrum alone has one more source, ``trace``: an order left with ``none`` takes an offset measured
from its object trace (``trace_slit_offsets.trace_fallback_offsets``, DY-2711). In a nod or offset 2D spectrum, an
order that the trace cannot place takes the offset of its nearest placed neighbour, with the source ``neighbour``
(``trace_only_slit_offsets``, DY-2649).

A NIR order borrows nothing. A borrowed frame-median offset was ruled out on 2026-12-05: on SwiftJ0840 NIR
20260115T041050 it masked nine more orders, moved their 1D flux by up to 124% and broke the object trace.

An X-Shooter order keeps only its own fitted offset (``measured``) or the offset that ``measure_slit_illumination``
borrowed for it (``partner``), and every other order is ``none`` with no message: X-Shooter behaviour is unchanged
(DY-123). This module is pure Python and numpy and returns new objects without modifying its inputs.
"""

from collections.abc import Mapping
from typing import Any, NamedTuple

import numpy as np
import pandas as pd

from soxspipe.commonutils.instrument_identifier import SOXS_INSTRUMENT, instrument_identifier
from soxspipe.commonutils.log_levels import RECIPE_LOG_LEVEL
from soxspipe.commonutils.slit_illumination import (
    METHOD_CONTINUUM,
    STATUS_BORROWED,
    STATUS_FAILED,
    STATUS_FITTED,
)

__all__ = [
    "SOURCE_HALVES",
    "SOURCE_MEASURED",
    "SOURCE_NEIGHBOUR",
    "SOURCE_NONE",
    "SOURCE_PARTNER",
    "SOURCE_TRACE",
    "VIS_PARTNER_ORDERS",
    "applied_offsets",
    "resolve_order_offsets",
    "resolved_offset",
]

SOURCE_MEASURED = "measured"
SOURCE_HALVES = "halves"
SOURCE_PARTNER = "partner"
SOURCE_NONE = "none"
SOURCE_TRACE = "trace"
SOURCE_NEIGHBOUR = "neighbour"

# THE SOXS VIS ORDERS THAT SHARE A SLIT DIRECTION, SO ONE MAY LEND ITS OFFSET TO THE OTHER UNCHANGED (DY-2646 RULING)
VIS_PARTNER_ORDERS = {1: 4, 4: 1, 2: 3, 3: 2}


class resolved_offset(NamedTuple):
    """The slit offset of one order in arcsec, its uncertainty in arcsec, and its source. NaN offsets for ``none``."""

    offset: float
    offsetErr: float
    source: str


NO_OFFSET = resolved_offset(np.nan, np.nan, SOURCE_NONE)


def _measured_offset(row: Mapping[str, Any]) -> resolved_offset | None:
    """*the order's own fitted offset, or None*"""
    if row["status"] == STATUS_FITTED and np.isfinite(row["offset"]):
        return resolved_offset(float(row["offset"]), float(row["offsetErr"]), SOURCE_MEASURED)
    return None


def _halves_offset(row: Mapping[str, Any], maxOffsetErrArcsec: float) -> resolved_offset | None:
    """*the mean of a rejected continuum order's two half offsets, or None*"""
    halves = np.array([row["blueOffset"], row["redOffset"]], dtype=float)
    isHalvesRow = row["status"] == STATUS_FAILED and row["method"] == METHOD_CONTINUUM
    if not (isHalvesRow and np.isfinite(halves).all()):
        return None
    halvesErr = abs(halves[0] - halves[1]) / 2
    if halvesErr > maxOffsetErrArcsec:
        return None
    return resolved_offset(float(halves.mean()), float(halvesErr), SOURCE_HALVES)


def _partner_offset(order: int, ownOffsets: Mapping[int, resolved_offset], arm: str) -> resolved_offset | None:
    """*the own offset of a SOXS VIS order's partner, relabelled ``partner``, or None. A NIR order borrows nothing*"""
    if str(arm).upper() != "VIS":
        return None
    lender = ownOffsets.get(VIS_PARTNER_ORDERS.get(order))
    return None if lender is None else lender._replace(source=SOURCE_PARTNER)


def _xsh_offsets(offsets: pd.DataFrame) -> dict[int, resolved_offset]:
    """*X-Shooter: each order's own fitted offset or the offset the measurement borrowed for it, else none*"""
    resolved = {}
    for row in offsets.to_dict("records"):
        order = int(row["order"])
        isUsable = row["status"] in (STATUS_FITTED, STATUS_BORROWED) and np.isfinite(row["offset"])
        source = SOURCE_MEASURED if row["status"] == STATUS_FITTED else SOURCE_PARTNER
        resolved[order] = (
            resolved_offset(float(row["offset"]), float(row["offsetErr"]), source) if isUsable else NO_OFFSET
        )
    return dict(sorted(resolved.items()))


def resolve_order_offsets(
    log: Any, offsets: pd.DataFrame, arm: str, instrument: Any, maxOffsetErrArcsec: float
) -> dict[int, resolved_offset]:
    """*the final slit-illumination offset of every order in ``offsets``, and where it came from*

    See the module docstring for the fallback order. A fallback offset is logged at INFO, and an order left with no
    offset is logged as a warning, on SOXS only.

    **Key Arguments:**

    - ``log`` -- logger
    - ``offsets`` -- the per-order offsets table of a ``slit_illumination_result``
    - ``arm`` -- the spectrograph arm, ``VIS`` or ``NIR`` for SOXS. Case is ignored
    - ``instrument`` -- the instrument identifier, ``soxs`` or ``xsh``. Case is ignored
    - ``maxOffsetErrArcsec`` -- the largest accepted uncertainty of a ``halves`` offset in arcsec, the result's
      ``maxOffsetErrArcsec`` (``max-order-scatter-arcsec``)

    **Return:**

    - ``resolved`` -- ``{order: resolved_offset(offset, offsetErr, source)}`` for every order of ``offsets``, sorted by
      order. ``source`` is ``measured``, ``halves``, ``partner`` or ``none``

    **Usage:**

    ```python
    from soxspipe.commonutils.slit_illumination_offsets import resolve_order_offsets
    resolved = resolve_order_offsets(log, result.offsets, "NIR", "soxs", result.maxOffsetErrArcsec)
    ```
    """
    log.debug("starting the ``resolve_order_offsets`` function")
    if instrument_identifier(instrument) != SOXS_INSTRUMENT:
        return _xsh_offsets(offsets)
    ownOffsets = {}
    for row in offsets.to_dict("records"):
        ownOffset = _measured_offset(row) or _halves_offset(row, maxOffsetErrArcsec)
        if ownOffset is not None:
            ownOffsets[int(row["order"])] = ownOffset
    resolved = {}
    for order in sorted(int(order) for order in offsets["order"]):
        resolved[order] = ownOffsets.get(order) or _partner_offset(order, ownOffsets, arm) or NO_OFFSET
        _log_fallback(log, order, resolved[order])
    log.debug("completed the ``resolve_order_offsets`` function")
    return resolved


def _log_fallback(log: Any, order: int, entry: resolved_offset) -> None:
    """*log an order whose offset is not its own fit: at INFO for a fallback offset, to the recipe log for none*"""
    if entry.source == SOURCE_MEASURED:
        return
    if entry.source == SOURCE_NONE:
        log.log(
            RECIPE_LOG_LEVEL,
            f"order {order}: no slit-illumination offset could be measured or borrowed, so its slit ends are not "
            "masked from the sky model",
        )
        return
    log.info(
        f"order {order}: the slit-illumination offset is {entry.offset:+.3f} ± {entry.offsetErr:.3f} arcsec, from "
        f"the {entry.source} fallback"
    )


def applied_offsets(resolved: Mapping[int, resolved_offset]) -> dict[int, float]:
    """*``{order: offset}`` for every resolved order that has an offset, the form the mask and extraction read*

    **Key Arguments:**

    - ``resolved`` -- the ``{order: resolved_offset}`` from ``resolve_order_offsets``

    **Return:**

    - ``offsets`` -- ``{order: offset}`` in arcsec, leaving out every order whose source is ``none``

    **Usage:**

    ```python
    from soxspipe.commonutils.slit_illumination_offsets import applied_offsets, resolve_order_offsets
    offsets = applied_offsets(resolve_order_offsets(log, result.offsets, "NIR", "soxs", result.maxOffsetErrArcsec))
    ```
    """
    return {order: entry.offset for order, entry in resolved.items() if entry.source != SOURCE_NONE}
