"""The both-lit overlap mask: the slit-end pixels where the science sky and the master flat are not both lit.

Spatial flexure shifts the science slit image along the slit by an offset δ per order (``slit_illumination``). The
master flat keeps its own lit edges, so at one slit end the science is lit where the flat falls away, and at the other
the flat is lit where the science is dark. Neither end can be fixed by a coordinate shift, so it is excluded from the
sky model instead. For each order the kept range is [max(l, l+δ) + m, min(u, u+δ) − m], where l and u are the flat's
lit edges and m is a margin. This module is pure numpy and returns new objects without modifying its inputs.
"""

import math
from collections.abc import Mapping
from numbers import Real
from typing import NamedTuple

import numpy as np

from soxspipe.commonutils.slit_illumination import (
    STATUS_BORROWED,
    STATUS_FITTED,
    _read_disp_map,
    slit_illumination_result,
)
from soxspipe.commonutils.slit_illumination_profiles import in_order_pixels

__all__ = [
    "FLAT_FIT_CLEARANCE_ARCSEC",
    "fit_offset",
    "flat_fit_offsets",
    "flat_fit_ranges_from_result",
    "exclude_mask_from_result",
    "kept_slit_range",
    "overlap_exclude_mask",
    "usable_flat_edges",
    "usable_offsets",
]


# THE SLIT-END ROLL-OFF OF THE SOXS NIR MASTER FLAT REACHES THIS FAR (ARCSEC) INSIDE ITS LIT EDGE (DY-1958), SO A FIT OF
# THE FLAT'S SLIT PROFILE STARTS NO NEARER THE EDGE (DY-2147). THE SHIPPED VIS OVERLAP MARGIN IS THE SAME DISTANCE; THE
# SHIPPED NIR MARGIN (0.9, DY-2745) IS WIDER
FLAT_FIT_CLEARANCE_ARCSEC = 0.45


def usable_offsets(offsets):
    """*``{order: offset}`` for every order whose offset was fitted or borrowed and is finite*"""
    isUsable = offsets["status"].isin([STATUS_FITTED, STATUS_BORROWED]) & np.isfinite(
        offsets["offset"].to_numpy(dtype=float)
    )
    usable = offsets.loc[isUsable]
    return dict(zip(usable["order"].astype(int), usable["offset"].astype(float), strict=True))


def usable_flat_edges(flatEdges):
    """*``{order: (lower, upper)}`` for every order whose flat edges are finite*"""
    lower = flatEdges["lower"].to_numpy(dtype=float)
    upper = flatEdges["upper"].to_numpy(dtype=float)
    isUsable = np.isfinite(lower) & np.isfinite(upper)
    orders = flatEdges["order"].to_numpy()[isUsable]
    return {int(order): (lo, up) for order, lo, up in zip(orders, lower[isUsable], upper[isUsable], strict=True)}


def kept_slit_range(lower, upper, offset, marginArcsec):
    """*the slit range of one order where both the science sky and the master flat are lit, less the margin*

    **Key Arguments:**

    - ``lower`` -- the flat's lower lit edge in arcsec
    - ``upper`` -- the flat's upper lit edge in arcsec
    - ``offset`` -- the order's slit offset in arcsec
    - ``marginArcsec`` -- how far inside the both-lit range the limits sit, in arcsec

    **Return:**

    - ``keepLower`` -- the lower limit of the kept range in arcsec
    - ``keepUpper`` -- the upper limit of the kept range in arcsec. Not above ``keepLower`` if the range is empty

    **Usage:**

    ```python
    from soxspipe.commonutils.slit_illumination_mask import kept_slit_range
    keepLower, keepUpper = kept_slit_range(-5.0, 5.0, 1.0, 0.3)
    ```
    """
    return max(lower, lower + offset) + marginArcsec, min(upper, upper + offset) - marginArcsec


class fit_offset(NamedTuple):
    """The slit offset (arcsec) of one order's flat fit range, the extra inset (arcsec) at each end, and the source."""

    offset: float
    extraInset: float
    source: str


def flat_fit_offsets(result: slit_illumination_result) -> dict[int, fit_offset]:
    """*the slit offset, the extra inset and where they came from, for every order with finite flat edges*

    An order with a usable offset (fitted or borrowed, and finite) has its own. Any other order takes the median offset
    of the frame's usable orders. A frame with no usable order takes an offset of 0 and an extra inset of
    ``result.maxOffsetErrArcsec`` at each end, because the offset is then unknown to that much (DY-1977).

    **Key Arguments:**

    - ``result`` -- the ``slit_illumination_result`` from ``measure_slit_illumination``

    **Return:**

    - ``fitOffsets`` -- ``{order: fit_offset(offset, extraInset, source)}``, where ``source`` is ``"measured"``,
      ``"median"`` or ``"zero"``. Empty when the result holds no flat edges

    **Caveat:**

    The median over the usable orders assumes that every order shifts along the slit by the same sign and size. That
    holds for the SOXS NIR orders, where the rule is used. It does not hold for the VIS r and i orders, which move with
    opposite signs, so do not use the median for VIS without reworking it (DY-1977).

    **Usage:**

    ```python
    from soxspipe.commonutils.slit_illumination_mask import flat_fit_offsets
    fitOffsets = flat_fit_offsets(result)
    ```
    """
    usable = usable_offsets(result.offsets)
    if usable:
        fallback = fit_offset(float(np.median(list(usable.values()))), 0.0, "median")
    else:
        fallback = fit_offset(0.0, float(result.maxOffsetErrArcsec), "zero")
    return {
        order: fit_offset(usable[order], 0.0, "measured") if order in usable else fallback
        for order in usable_flat_edges(result.flatEdges)
    }


def flat_fit_ranges_from_result(result):
    """*the slit range of every order over which to fit the master flat's slit profile, from a measurement*

    The both-lit range of the order (``kept_slit_range``) for its offset (``flat_fit_offsets``), inset at each end by
    what the overlap margin leaves short of ``FLAT_FIT_CLEARANCE_ARCSEC``, so the fit stays that far from the flat's lit
    edge whatever overlap margin the workspace settings hold. A workspace that kept the older 0.3 arcsec margin is inset
    by 0.15 arcsec, and one with a shipped SOXS margin (0.45 arcsec VIS, 0.9 arcsec NIR) is not inset. A frame with no
    usable offset is inset by a further ``max-order-scatter-arcsec`` at each end. An order whose range is empty is left
    out.

    **Key Arguments:**

    - ``result`` -- the ``slit_illumination_result`` from ``measure_slit_illumination``

    **Return:**

    - ``fitRanges`` -- ``{order: (lower, upper)}`` in arcsec. Empty if the result holds no flat edges

    **Usage:**

    ```python
    from soxspipe.commonutils.slit_illumination_mask import flat_fit_ranges_from_result
    fitRanges = flat_fit_ranges_from_result(result)
    ```
    """
    inset = max(0.0, FLAT_FIT_CLEARANCE_ARCSEC - result.overlapMarginArcsec)
    edges = usable_flat_edges(result.flatEdges)
    fitRanges = {}
    for order, fitOffset in flat_fit_offsets(result).items():
        keepLower, keepUpper = kept_slit_range(*edges[order], fitOffset.offset, result.overlapMarginArcsec)
        fitLower, fitUpper = keepLower + inset, keepUpper - inset
        fitLower, fitUpper = fitLower + fitOffset.extraInset, fitUpper - fitOffset.extraInset
        if fitLower < fitUpper:
            fitRanges[order] = (fitLower, fitUpper)
    return fitRanges


def _offsets_by_order(offsets):
    """*``{order: offset}`` from an offsets table (its usable rows) or from a mapping (its finite entries)*"""
    if isinstance(offsets, Mapping):
        return {int(order): float(offset) for order, offset in offsets.items() if math.isfinite(offset)}
    return usable_offsets(offsets)


def overlap_exclude_mask(log, slit, orderMap, flatEdges, offsets, marginArcsec):
    """*the pixels of each order that lie outside the range where both the science sky and the master flat are lit*

    An order is masked only if it has an offset and finite flat edges. Given an offsets table, an order has an offset
    if it is usable (fitted or borrowed); given an ``{order: offset}`` mapping, every finite entry is used (the resolved
    offsets of ``slit_illumination_offsets``, DY-2646). Any other order is
    left unmasked, as is an order whose kept range is empty, which is logged as a warning. Only pixels that belong to
    a whole-numbered order and have a finite slit position can be excluded, so inter-order pixels never are. A pixel
    exactly on a limit of the kept range is kept.

    **Key Arguments:**

    - ``log`` -- logger
    - ``slit`` -- the 2D map's SLIT image in arcsec, at the frame's binning
    - ``orderMap`` -- the 2D map's ORDER image, the same shape as ``slit``
    - ``flatEdges`` -- the per-order flat edges from ``slit_illumination.flat_slit_edges``
    - ``offsets`` -- the per-order offsets table from ``slit_illumination.fit_order_offsets``, or an
      ``{order: offset}`` mapping in arcsec
    - ``marginArcsec`` -- how far inside the both-lit range the mask edges sit, in arcsec; finite and not negative

    **Return:**

    - ``excludeMask`` -- boolean image, the shape of ``slit``, True for a pixel to exclude from the sky model

    **Usage:**

    ```python
    from soxspipe.commonutils.slit_illumination_mask import overlap_exclude_mask
    excludeMask = overlap_exclude_mask(
        log, slit, orderMap, result.flatEdges, result.offsets, result.overlapMarginArcsec
    )
    ```
    """
    log.debug("starting the ``overlap_exclude_mask`` function")
    slit = np.asarray(slit, dtype=float)
    orderMap = np.asarray(orderMap, dtype=float)
    if slit.shape != orderMap.shape:
        raise ValueError(f"image shapes differ: SLIT {slit.shape}, ORDER {orderMap.shape}")
    isNumber = isinstance(marginArcsec, Real) and not isinstance(marginArcsec, bool)
    if not (isNumber and math.isfinite(marginArcsec) and marginArcsec >= 0):
        raise ValueError(f"the overlap margin must be a finite number of arcsec, not negative: {marginArcsec!r}")

    excludeMask = np.zeros(slit.shape, dtype=bool)
    isInOrder = in_order_pixels(orderMap, slit)
    flatByOrder = usable_flat_edges(flatEdges)
    for order, offset in _offsets_by_order(offsets).items():
        if order not in flatByOrder:
            continue
        lower, upper = flatByOrder[order]
        keepLower, keepUpper = kept_slit_range(lower, upper, offset, marginArcsec)
        if not keepLower < keepUpper:
            log.warning(
                f"order {order} is not masked: its both-lit slit range "
                f"[{keepLower:.2f}, {keepUpper:.2f}] arcsec is empty"
            )
            continue
        isOrder = isInOrder & (orderMap == order)
        # THE NAN SLIT OF A NON-ORDER PIXEL MAKES BOTH COMPARISONS FALSE, AND isOrder EXCLUDES IT ANYWAY
        with np.errstate(invalid="ignore"):
            excludeMask |= isOrder & ((slit < keepLower) | (slit > keepUpper))

    log.debug(f"the overlap mask excludes {np.count_nonzero(excludeMask)} pixels")
    log.debug("completed the ``overlap_exclude_mask`` function")
    return excludeMask


def exclude_mask_from_result(log, result, twoDMapPath, binx, biny, kw, offsetsByOrder=None):
    """*the sky-model exclusion mask for a slit-illumination measurement*

    Without ``offsetsByOrder`` the usable offsets of the measurement are masked, and nothing is masked if the
    measurement was not applied. With ``offsetsByOrder`` exactly those offsets are masked, and nothing is masked if it
    is empty. A resolved fallback offset can exist when no order was fitted (DY-2646).

    **Key Arguments:**

    - ``log`` -- logger
    - ``result`` -- the ``slit_illumination_result`` from ``measure_slit_illumination``
    - ``twoDMapPath`` -- path to the 2D dispersion map the measurement used
    - ``binx`` -- binning in the x-axis
    - ``biny`` -- binning in the y-axis
    - ``kw`` -- fits keyword lookup dictionary, used to read the map's own binning
    - ``offsetsByOrder`` -- optional ``{order: offset}`` in arcsec, from
      ``slit_illumination_offsets.applied_offsets``. Default *None*

    **Return:**

    - ``excludeMask`` -- boolean image at the frame's binning, True for a pixel to exclude from the sky model, or
      *None* if there is no offset to mask

    **Usage:**

    ```python
    from soxspipe.commonutils.slit_illumination_mask import exclude_mask_from_result
    excludeMask = exclude_mask_from_result(log, result, twoDMapPath, binx, biny, kw)
    ```
    """
    log.debug("starting the ``exclude_mask_from_result`` function")
    offsets = result.offsets if offsetsByOrder is None else offsetsByOrder
    hasOffsets = result.isApplied if offsetsByOrder is None else bool(offsetsByOrder)
    if not hasOffsets:
        return None
    _, slit, orderMap = _read_disp_map(twoDMapPath, binx, biny, kw)
    excludeMask = overlap_exclude_mask(log, slit, orderMap, result.flatEdges, offsets, result.overlapMarginArcsec)
    log.debug("completed the ``exclude_mask_from_result`` function")
    return excludeMask
