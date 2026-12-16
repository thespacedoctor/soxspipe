#!/usr/bin/env python
"""
*Merge the extracted echelle orders of a SOXS arm onto its fixed log-wavelength grid*

Each order is cut at its join with the next order, and the join is snapped to the nearest bin edge, so no bin takes
flux from two orders and there is no overlap-weighted sum between orders. Within its cut, an order gives every bin
that its pixels cover wholly. A bin that the order covers only in part at an end is dropped. A bin that no pixel
overlaps, such as a bin in the gap between two orders, has no data: it holds 0 and its ``hasData`` entry is *False*, and
nothing is interpolated across it. See ``log_wavelength_grid`` for the grid and the resampling weights.

The module holds no recipe state: every function takes and returns numbers and arrays.

:Author:
    David Young

:Date Created:
    November 27, 2026
"""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import NamedTuple

import numpy as np

from soxspipe.commonutils.log_wavelength_grid import (
    OverlapWeights,
    bin_edges,
    covered_bin_range,
    grid_wavelength,
    overlap_weights,
    snap_to_edge_index,
    usable_pixel_mask,
)

# THE NAMES OF THE DENSITY COLUMNS THE MERGE RESAMPLES
FLUX_KEY = "flux"
SKY_KEY = "sky"
BOXCAR_KEY = "boxcar"
DENSITY_KEY = "density"

# A BIN SHARE WITHIN THIS OF A THRESHOLD ABOVE 0 COUNTS AS AT THE THRESHOLD, SO THE ROUNDING OF THE MEAN CANNOT SET A
# BIT. A PIXEL SHARE MAY ALSO LIE THIS FAR OUTSIDE 0 TO 1
SHARE_TOLERANCE = 1e-9


def _check_flag_share(bit: int, share: np.ndarray, pixelCount: int) -> None:
    """*refuse a share that the threshold test of the merge cannot use, such as NaN, which would never set the bit*

    **Key Arguments:**

    - ``bit`` -- the quality bit of the share, named in the error
    - ``share`` -- the share of each pixel
    - ``pixelCount`` -- the number of pixels of the order

    **Raises:**

    - ``ValueError`` -- if the share is not one finite value from 0 to 1 for each pixel
    """
    if share.shape != (pixelCount,):
        raise ValueError(
            f"The weight share of QUAL bit {bit} must have one value for each of the {pixelCount} pixels, "
            f"not the shape {share.shape}."
        )
    isFinite = np.isfinite(share)
    if not isFinite.all():
        raise ValueError(f"The weight share of QUAL bit {bit} is not finite for {np.sum(~isFinite)} pixels.")
    if np.any((share < -SHARE_TOLERANCE) | (share > 1 + SHARE_TOLERANCE)):
        raise ValueError(
            f"The weight share of QUAL bit {bit} must be from 0 to 1, not {share.min():.6g} to {share.max():.6g}."
        )


@dataclass(frozen=True)
class OrderPixels:
    """*the extracted pixels of one order*

    **Key Arguments:**

    - ``wavelength`` -- the wavelength at the centre of each pixel (nm)
    - ``pixelScale`` -- the width of each pixel in wavelength (nm)
    - ``keep`` -- *True* for each pixel to use. A pixel left out leaves a hole, which other pixels do not fill
    - ``values`` -- the density columns to resample, by name, one value per pixel
    - ``variance`` -- the variance of the flux of each pixel
    - ``flags`` -- the quality bits of each pixel (see ``qual_bits``), or *None* when no pixel carries one
    - ``flagShares`` -- for each bit that needs a share of the weight, the share (0 to 1) of each pixel. The share then
      decides the bit, and the bit in ``flags`` is not read. Default empty: ``flags`` gives every bit

    **Raises:**

    - ``ValueError`` -- if a share is not one finite value from 0 to 1 for each pixel
    """

    wavelength: np.ndarray
    pixelScale: np.ndarray
    keep: np.ndarray
    values: Mapping[str, np.ndarray]
    variance: np.ndarray
    flags: np.ndarray | None = None
    flagShares: Mapping[int, np.ndarray] = field(default_factory=dict)

    def __post_init__(self) -> None:
        for bit, share in self.flagShares.items():
            _check_flag_share(bit, np.asarray(share, dtype=float), len(self.wavelength))

    def pixel_edges(self) -> tuple[np.ndarray, np.ndarray]:
        """*the lower and upper edge of each pixel*

        **Return:**

        - ``lower``, ``upper`` -- the edges in nm: the centre minus and plus half the pixel width
        """
        halfWidth = np.asarray(self.pixelScale, dtype=float) / 2.0
        wavelength = np.asarray(self.wavelength, dtype=float)
        return wavelength - halfWidth, wavelength + halfWidth


@dataclass(frozen=True)
class MergedOnGrid:
    """*the merged spectrum on the log-wavelength grid*

    **Key Arguments:**

    - ``firstIndex`` -- the grid index of the first bin
    - ``wavelength`` -- the grid point of each bin (nm)
    - ``hasData`` -- *True* for each bin that at least one pixel overlaps
    - ``values`` -- the resampled density columns by name, 0 in a bin with no data
    - ``variance`` -- the resampled variance, 0 in a bin with no data
    - ``flags`` -- the quality bits of each bin, 0 in a bin with no data: a bit that any pixel overlapping the bin
      carries, or, for a bit with ``flagShares``, a bit whose mean share in the bin is above the threshold
    - ``joinWavelengths`` -- the wavelength (nm) of each join after it was snapped to a bin edge, from red to blue
    """

    firstIndex: int
    wavelength: np.ndarray
    hasData: np.ndarray
    values: Mapping[str, np.ndarray]
    variance: np.ndarray
    flags: np.ndarray
    joinWavelengths: tuple[float, ...]


class _Segment(NamedTuple):
    """The bins ``firstIndex`` to ``lastIndex`` that one order gives."""

    order: OrderPixels
    firstIndex: int
    lastIndex: int


def _order_bin_range(
    order: OrderPixels, lowerCutEdge: int | None, upperCutEdge: int | None, stepKms: float
) -> tuple[int, int]:
    """*the first and last bin an order gives: the bins it covers wholly and that lie between its two cuts*

    **Key Arguments:**

    - ``order`` -- the pixels of the order
    - ``lowerCutEdge`` -- the edge index of the cut on the blue side, or *None* for the bluest order
    - ``upperCutEdge`` -- the edge index of the cut on the red side, or *None* for the reddest order
    - ``stepKms`` -- the step of the grid in km/s

    **Return:**

    - ``firstIndex``, ``lastIndex`` -- the grid indices of the first and last bin. ``lastIndex`` is below
      ``firstIndex`` when the order gives no bin
    """
    lower, upper = order.pixel_edges()
    isUsable = usable_pixel_mask(lower, upper)
    if not isUsable.any():
        return 0, -1
    firstIndex, lastIndex = covered_bin_range(lower[isUsable].min(), upper[isUsable].max(), stepKms)
    # EDGE m IS THE LOWER EDGE OF BIN m, SO A BIN LIES BELOW THE CUT AT EDGE m WHEN ITS INDEX IS BELOW m
    if lowerCutEdge is not None:
        firstIndex = max(firstIndex, lowerCutEdge)
    if upperCutEdge is not None:
        lastIndex = min(lastIndex, upperCutEdge - 1)
    return firstIndex, lastIndex


def _order_segments(orders: Sequence[OrderPixels], joinEdges: Sequence[int], stepKms: float) -> list[_Segment]:
    """*the bins each order gives between its cuts, leaving out an order that gives none*

    **Key Arguments:**

    - ``orders`` -- the orders from the reddest to the bluest
    - ``joinEdges`` -- the edge index of each join, red pair first
    - ``stepKms`` -- the step of the grid in km/s

    **Return:**

    - ``segments`` -- one ``_Segment`` for each order that gives at least one bin

    **Raises:**

    - ``ValueError`` -- if no bin of the grid lies wholly inside the pixels of any order
    """
    segments = []
    for position, order in enumerate(orders):
        upperCut = joinEdges[position - 1] if position > 0 else None
        lowerCut = joinEdges[position] if position < len(joinEdges) else None
        firstIndex, lastIndex = _order_bin_range(order, lowerCut, upperCut, stepKms)
        if lastIndex >= firstIndex:
            segments.append(_Segment(order, firstIndex, lastIndex))
    if not segments:
        raise ValueError("No bin of the log-wavelength grid lies inside the extracted wavelength range.")
    return segments


class _Filled(NamedTuple):
    """The bins of the segments on one unbroken grid."""

    firstIndex: int
    hasData: np.ndarray
    values: dict[str, np.ndarray]
    variance: np.ndarray
    flags: np.ndarray


def _bin_flags(order: OrderPixels, weights: OverlapWeights, flagShareThreshold: float) -> np.ndarray:
    """*the quality bits that the pixels of an order give each bin*

    **Key Arguments:**

    - ``order`` -- the pixels of the order
    - ``weights`` -- the overlap of the pixels with the bins, which also weights the flux
    - ``flagShareThreshold`` -- the share that a bit with ``flagShares`` must pass

    **Return:**

    - ``flags`` -- the integer bits of each bin, 0 where the bin has no data
    """
    flags = np.zeros(weights.binCount, dtype=np.int64)
    if order.flags is not None:
        sharedBits = sum(order.flagShares)
        flags |= weights.combine_flags(np.asarray(order.flags, dtype=np.int64) & ~sharedBits)
    # AT THRESHOLD 0 ANY SHARE ABOVE 0 SETS THE BIT. A SUM OF ZEROS HAS NO ROUNDING TO ALLOW FOR
    limit = flagShareThreshold + SHARE_TOLERANCE if flagShareThreshold > 0 else 0.0
    for bit, share in order.flagShares.items():
        flags[weights.mean(share) > limit] |= bit
    return flags


def _fill_segments(segments: Sequence[_Segment], stepKms: float, flagShareThreshold: float) -> _Filled:
    """*resample each segment onto its bins and place them on one unbroken grid*

    A bin that two segments both claim keeps the first one's value. Bins no segment claims keep 0 and no data.

    **Key Arguments:**

    - ``segments`` -- the segments from the reddest order to the bluest
    - ``stepKms`` -- the step of the grid in km/s
    - ``flagShareThreshold`` -- the share that a bit with ``flagShares`` must pass

    **Return:**

    - ``filled`` -- the grid index of the first bin, ``hasData`` (*True* for each bin that at least one pixel
      overlaps), the resampled density columns by name, the resampled variance and the quality bits of each bin
    """
    firstIndex = min(segment.firstIndex for segment in segments)
    binCount = max(segment.lastIndex for segment in segments) - firstIndex + 1
    hasData = np.zeros(binCount, dtype=bool)
    variance = np.zeros(binCount)
    flags = np.zeros(binCount, dtype=np.int64)
    values = {name: np.zeros(binCount) for name in segments[0].order.values}

    for order, segmentFirst, segmentLast in segments:
        lower, upper = order.pixel_edges()
        weights = overlap_weights(lower, upper, bin_edges(segmentFirst, segmentLast, stepKms), order.keep)
        window = slice(segmentFirst - firstIndex, segmentLast - firstIndex + 1)
        fill = weights.hasData & ~hasData[window]
        for name, column in order.values.items():
            values[name][window][fill] = weights.mean(column)[fill]
        variance[window][fill] = weights.propagate_variance(order.variance)[fill]
        flags[window][fill] = _bin_flags(order, weights, flagShareThreshold)[fill]
        hasData[window] |= fill
    return _Filled(firstIndex, hasData, values, variance, flags)


def merge_orders_on_log_grid(
    orders: Sequence[OrderPixels],
    joinWavelengths: Sequence[float],
    stepKms: float,
    flagShareThreshold: float = 0.0,
) -> MergedOnGrid:
    """*resample the orders onto the log-wavelength grid, each order cut at its joins*

    **Key Arguments:**

    - ``orders`` -- the orders from the reddest to the bluest
    - ``joinWavelengths`` -- the wavelength of the join of each pair of neighbouring orders (nm), red pair first
    - ``stepKms`` -- the step of the grid in km/s
    - ``flagShareThreshold`` -- a bit with ``flagShares`` is set on a bin when the mean share of the bin, weighted as
      the flux is, is greater than this. Default 0: any share above 0 sets the bit

    **Return:**

    - ``merged`` -- the ``MergedOnGrid`` spectrum. Its grid is unbroken from the first to the last bin that holds data

    **Raises:**

    - ``ValueError`` -- if there is not one join for each pair of neighbouring orders, or if no bin of the grid lies
      wholly inside the pixels of an order
    """
    if len(joinWavelengths) != max(len(orders) - 1, 0):
        raise ValueError(
            f"Expected one join for each pair of neighbouring orders ({max(len(orders) - 1, 0)}), "
            f"got {len(joinWavelengths)}."
        )
    joinEdges = [snap_to_edge_index(wavelength, stepKms) for wavelength in joinWavelengths]
    filled = _fill_segments(_order_segments(orders, joinEdges, stepKms), stepKms, flagShareThreshold)
    return MergedOnGrid(
        firstIndex=filled.firstIndex,
        wavelength=grid_wavelength(filled.firstIndex + np.arange(len(filled.hasData)), stepKms),
        hasData=filled.hasData,
        values=filled.values,
        variance=filled.variance,
        flags=filled.flags,
        joinWavelengths=tuple(float(grid_wavelength(edge - 0.5, stepKms)) for edge in joinEdges),
    )
