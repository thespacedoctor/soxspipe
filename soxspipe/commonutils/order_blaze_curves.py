#!/usr/bin/env python
"""
*Correct the shape of a listed echelle order over its overlap with a curve measured on a flux standard (DY-2717)*

In NIR order 24 the star's blaze falls toward the red faster than the flat lamp's blaze does, so after flat division
the order is 20-30% low over its overlap with order 23 (DY-2618). One scalar per order (``order_join_levels``) cannot
correct a tilt. The flux standard measures, for each order listed in the arm's ``curve-orders`` setting, the absolute
curve catalogue / (order rate x response) in fixed 5 nm bins over each overlap the order has with a neighbour. The
corrections of every extraction of the standard are pooled per bin. The response product stores the curves in its
``ORDER_CURVES`` extension, and science spectra multiply the listed orders by them before the merge.

Each curve also has a node of 1.0 at the centre of the bin just outside its measured bins, toward the middle of the
order, so the correction falls back to none instead of changing the rest of the order. Between the nodes the curve is
linear; beyond the last measured bin it keeps that bin's value to the end of the order, and on the other side of the
1.0 node it is 1.0. Where the 1.0 node of one overlap falls on a measured bin of another overlap of the same order,
the 1.0 node wins.

A bin needs ``MIN_SAMPLES_PER_BIN`` samples and a signal-to-noise of at least ``MIN_BIN_SNR``; other bins are left out
and the curve bridges them. When the bins next to the 1.0 node are left out, the curve ramps from 1.0 across the gap
to the nearest measured bin, so the fall back takes more than one bin.

The module holds no recipe state: every function takes and returns numbers, arrays and tables.

:Author:
    David Young

:Date Created:
    December 12, 2026
"""

from __future__ import annotations

import math
from collections import defaultdict
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd

from soxspipe.commonutils.order_join_levels import FLUX_COLUMNS, SETTINGS_BLOCK, VARIANCE_COLUMN

# THE KEY OF THE ARM BLOCK OF THE ORDER-LEVEL SETTINGS THAT LISTS THE ORDERS THAT GET A CURVE
CURVE_ORDERS_KEY = "curve-orders"
# THE EXTENSION OF THE RESPONSE PRODUCT THAT HOLDS THE CURVES
CURVES_EXTNAME = "ORDER_CURVES"

# THE WIDTH OF THE CURVE BINS (NM). THE BIN EDGES ARE WHOLE MULTIPLES OF IT, SO EVERY EXTRACTION USES THE SAME BINS
BIN_WIDTH_NM = 5.0
# THE FEWEST SAMPLES, AND THE LOWEST SIGNAL-TO-NOISE OF THEIR SUMMED COUNTS, A BIN NEEDS TO GIVE A CURVE VALUE
MIN_SAMPLES_PER_BIN = 5
MIN_BIN_SNR = 10.0
# THE STANDARD ERROR OF THE MEDIAN OF NORMAL SAMPLES IS THIS FACTOR TIMES THE STANDARD ERROR OF THEIR MEAN
MEDIAN_ERROR_FACTOR = 1.2533
MAD_TO_SIGMA = 1.4826


def read_curve_orders(settings: Mapping[str, Any], arm: str) -> tuple[int, ...]:
    """*read the orders of an arm that get a correction curve*

    **Key Arguments:**

    - ``settings`` -- the pipeline settings
    - ``arm`` -- the arm, for example ``NIR``

    **Return:**

    - ``orders`` -- the order numbers of ``order-join-levels: <arm>: curve-orders``, empty when the arm lists none

    **Raises:**

    - ``ValueError`` -- if a listed order is not a whole number
    """
    block = (settings.get(SETTINGS_BLOCK) or {}).get(arm.lower()) or {}
    orders = block.get(CURVE_ORDERS_KEY) or []
    for order in orders:
        if isinstance(order, bool) or not isinstance(order, int):
            raise ValueError(
                f"{SETTINGS_BLOCK} {arm.lower()} {CURVE_ORDERS_KEY} must list order numbers, but it holds {order!r}"
            )
    return tuple(orders)


@dataclass(frozen=True)
class curve_region:
    """*the wavelengths of one order over which one curve is measured*

    **Key Arguments:**

    - ``order`` -- the order the curve belongs to
    - ``low``, ``high`` -- the edges (nm) of the bins the curve is measured in
    - ``unitNode`` -- the centre (nm) of the bin just outside the measured bins, toward the middle of the order, where
      the curve is 1.0
    """

    order: int
    low: float
    high: float
    unitNode: float

    def bins(self) -> list[tuple[float, float]]:
        """*the edges of each measured bin, from low to high*"""
        count = round((self.high - self.low) / BIN_WIDTH_NM)
        return [(self.low + index * BIN_WIDTH_NM, self.low + (index + 1) * BIN_WIDTH_NM) for index in range(count)]


def _wavelength_range(extractedOrdersDF: pd.DataFrame, order: int) -> tuple[float, float]:
    wavelength = extractedOrdersDF.loc[extractedOrdersDF["order"] == order, "wavelengthMean"]
    return float(wavelength.min()), float(wavelength.max())


def curve_regions(
    extractedOrdersDF: pd.DataFrame, orderSequence: Sequence[int], curveOrders: Sequence[int]
) -> tuple[curve_region, ...]:
    """*the regions of the listed orders: one for each overlap a listed order has with a neighbouring order*

    In the overlap with the redder neighbour the bins start at the bin edge at or below the start of the overlap, and
    the 1.0 node is the centre of the bin below that. In the overlap with the bluer neighbour the bins end at the bin
    edge at or above the end of the overlap, and the 1.0 node is the centre of the bin above that.

    **Key Arguments:**

    - ``extractedOrdersDF`` -- the extraction table
    - ``orderSequence`` -- the orders from the reddest to the bluest
    - ``curveOrders`` -- the orders that get a curve

    **Return:**

    - ``regions`` -- the ``curve_region`` of each overlap of each listed order. An order that is not in the sequence
      or overlaps no neighbour has none
    """
    regions = []
    for index, order in enumerate(orderSequence):
        if order not in curveOrders:
            continue
        orderLow, orderHigh = _wavelength_range(extractedOrdersDF, order)
        if index > 0:
            redLow, _ = _wavelength_range(extractedOrdersDF, orderSequence[index - 1])
            if orderHigh > redLow:
                edge = math.floor(redLow / BIN_WIDTH_NM) * BIN_WIDTH_NM
                high = math.ceil(orderHigh / BIN_WIDTH_NM) * BIN_WIDTH_NM
                regions.append(curve_region(order, edge, high, edge - BIN_WIDTH_NM / 2.0))
        if index < len(orderSequence) - 1:
            _, blueHigh = _wavelength_range(extractedOrdersDF, orderSequence[index + 1])
            if blueHigh > orderLow:
                edge = math.ceil(blueHigh / BIN_WIDTH_NM) * BIN_WIDTH_NM
                low = math.floor(orderLow / BIN_WIDTH_NM) * BIN_WIDTH_NM
                regions.append(curve_region(order, low, edge, edge + BIN_WIDTH_NM / 2.0))
    return tuple(regions)


@dataclass(frozen=True)
class curve_samples:
    """*the flat-fielded samples of one region of one extraction of a flux standard*

    **Key Arguments:**

    - ``region`` -- the ``curve_region``
    - ``wavelength`` -- the wavelength of each sample (nm)
    - ``counts`` -- the flat-fielded counts per pixel of each sample. The log-grid merge takes the overlap-weighted
      mean of the pixels in each bin, so the merged spectrum, and the response fitted to it, are per pixel too
    - ``variance`` -- the variance of ``counts``
    """

    region: curve_region
    wavelength: np.ndarray
    counts: np.ndarray
    variance: np.ndarray


def collect_curve_samples(
    extractedOrdersDF: pd.DataFrame, orderSequence: Sequence[int], curveOrders: Sequence[int]
) -> tuple[curve_samples, ...]:
    """*the samples of each region of the listed orders, for the response to measure the curves from*

    **Key Arguments:**

    - ``extractedOrdersDF`` -- the flat-fielded extraction table, with its order levels applied
    - ``orderSequence`` -- the orders from the reddest to the bluest
    - ``curveOrders`` -- the orders that get a curve

    **Return:**

    - ``samples`` -- the ``curve_samples`` of each region, empty when no order is listed or none overlaps
    """
    if not curveOrders:
        return ()
    collected = []
    for region in curve_regions(extractedOrdersDF, orderSequence, curveOrders):
        low, high = region.low, region.high
        rows = extractedOrdersDF.loc[
            (extractedOrdersDF["order"] == region.order) & extractedOrdersDF["wavelengthMean"].between(low, high)
        ]
        collected.append(
            curve_samples(
                region=region,
                wavelength=rows["wavelengthMean"].to_numpy(dtype=float),
                counts=rows["extractedFluxOptimal"].to_numpy(dtype=float),
                variance=rows[VARIANCE_COLUMN].to_numpy(dtype=float),
            )
        )
    return tuple(collected)


@dataclass(frozen=True)
class order_curve:
    """*the correction curve of one order*

    **Key Arguments:**

    - ``wavelength`` -- the node wavelengths (nm), ascending: the 1.0 nodes and the measured bin centres
    - ``factor`` -- the factor at each node, 1.0 at a 1.0 node
    - ``error`` -- the error of each factor, 0.0 at a 1.0 node
    """

    wavelength: tuple[float, ...]
    factor: tuple[float, ...]
    error: tuple[float, ...]

    def factor_at(self, wavelength: np.ndarray) -> np.ndarray:
        """*the factor at each wavelength: linear between the nodes, the end value beyond them*"""
        return np.interp(np.asarray(wavelength, dtype=float), self.wavelength, self.factor)


def _bin_corrections(samples: curve_samples, corrections: np.ndarray, low: float, high: float) -> np.ndarray | None:
    """*the corrections of the samples in one bin, or None when the bin has too few samples or too low a S/N*"""
    inBin = (samples.wavelength >= low) & (samples.wavelength < high) & np.isfinite(corrections)
    if inBin.sum() < MIN_SAMPLES_PER_BIN:
        return None
    noise = math.sqrt(float(np.nansum(samples.variance[inBin])))
    if noise <= 0 or float(np.nansum(samples.counts[inBin])) / noise < MIN_BIN_SNR:
        return None
    return corrections[inBin]


def _median_and_error(values: np.ndarray) -> tuple[float, float]:
    median = float(np.median(values))
    if values.size < 2:
        return median, math.nan
    mad = float(np.median(np.abs(values - median)))
    return median, MEDIAN_ERROR_FACTOR * MAD_TO_SIGMA * mad / math.sqrt(values.size)


def _sample_corrections(samples: curve_samples, calibration: Callable[[np.ndarray], np.ndarray]) -> np.ndarray:
    """*the absolute correction catalogue / (counts x response) of each sample, NaN where it is not positive*"""
    with np.errstate(divide="ignore", invalid="ignore"):
        corrections = 1.0 / (samples.counts * calibration(samples.wavelength))
    corrections[~np.isfinite(corrections) | (corrections <= 0)] = np.nan
    return corrections


def _pooled_bins(
    samples: Sequence[curve_samples], calibration: Callable[[np.ndarray], np.ndarray]
) -> tuple[dict[int, dict[float, list[np.ndarray]]], dict[int, set[float]]]:
    """*the corrections of every set of samples, pooled per order and bin centre, and the 1.0 nodes of each order*"""
    pooled: dict[int, dict[float, list[np.ndarray]]] = defaultdict(lambda: defaultdict(list))
    unitNodes: dict[int, set[float]] = defaultdict(set)
    for one in samples:
        corrections = _sample_corrections(one, calibration)
        for low, high in one.region.bins():
            values = _bin_corrections(one, corrections, low, high)
            if values is not None:
                pooled[one.region.order][(low + high) / 2.0].append(values)
                unitNodes[one.region.order].add(one.region.unitNode)
    return pooled, unitNodes


def _curve_from_bins(perBin: Mapping[float, list[np.ndarray]], unitNodes: set[float]) -> order_curve:
    """*the curve of one order: the median of the pooled corrections of each bin, and 1.0 at each 1.0 node*

    A 1.0 node replaces a measured bin at the same centre, so a correction never leaks past the overlap it belongs to.
    """
    nodes = {centre: _median_and_error(np.concatenate(values)) for centre, values in perBin.items()}
    for centre in unitNodes:
        nodes[centre] = (1.0, 0.0)
    centres = sorted(nodes)
    return order_curve(tuple(centres), tuple(nodes[c][0] for c in centres), tuple(nodes[c][1] for c in centres))


def measure_order_curves(
    samples: Sequence[curve_samples], calibration: Callable[[np.ndarray], np.ndarray]
) -> dict[int, order_curve]:
    """*measure the absolute curve of each listed order from the standard's samples*

    Each sample's correction is 1 / (counts x ``calibration``), that is catalogue / (counts per second x response).
    The corrections of every set of samples are pooled per bin, and the curve takes their median. The samples carry
    the same order levels as the merged spectrum the response is fitted to.

    **Key Arguments:**

    - ``samples`` -- the ``curve_samples`` of every flat-fielded extraction of the standard
    - ``calibration`` -- the response times the extinction correction, over the exposure time, the dispersion binning
      and the catalogue flux, at given wavelengths

    **Return:**

    - ``curves`` -- the ``order_curve`` of each order with at least one measured bin
    """
    pooled, unitNodes = _pooled_bins(samples, calibration)
    return {order: _curve_from_bins(perBin, unitNodes[order]) for order, perBin in pooled.items()}


def order_curves_hdu(curves: Mapping[int, order_curve]) -> Any:
    """*the table extension of the response product that stores the curves*

    ``ORDER_CURVES`` has one row per node: ``ORDER``, ``WAVE`` (nm), ``FACTOR`` and ``FACTOR_ERR``. An empty table
    says that the standard measured no curve for the listed orders.

    **Key Arguments:**

    - ``curves`` -- the ``order_curve`` of each order

    **Return:**

    - ``hdu`` -- the ``ORDER_CURVES`` binary-table HDU
    """
    import astropy.units as u
    from astropy.io import fits
    from astropy.table import Table

    orders = sorted(curves)
    table = Table(
        {
            "ORDER": np.array([order for order in orders for _ in curves[order].wavelength], dtype=np.int32),
            "WAVE": np.array([w for order in orders for w in curves[order].wavelength], dtype=float) * u.nm,
            "FACTOR": np.array([f for order in orders for f in curves[order].factor], dtype=float),
            "FACTOR_ERR": np.array([e for order in orders for e in curves[order].error], dtype=float),
        }
    )
    hdu = fits.table_to_hdu(table)
    hdu.name = CURVES_EXTNAME
    return hdu


def read_order_curves(responsePath: str) -> dict[int, order_curve] | None:
    """*read the curve of each order from a response product*

    **Key Arguments:**

    - ``responsePath`` -- the path of the ``_RESP.fits`` product

    **Return:**

    - ``curves`` -- the ``order_curve`` of each order, or *None* when the product has no ``ORDER_CURVES`` extension
      (a product made before DY-2717, or for an arm that lists no order)
    """
    from astropy.io import fits

    with fits.open(responsePath) as hdul:
        if CURVES_EXTNAME not in hdul:
            return None
        data = hdul[CURVES_EXTNAME].data
        rows = sorted(
            zip(data["ORDER"], data["WAVE"], data["FACTOR"], data["FACTOR_ERR"], strict=True),
            key=lambda row: (int(row[0]), float(row[1])),
        )
    curves: dict[int, list[tuple[float, float, float]]] = defaultdict(list)
    for order, wave, factor, error in rows:
        curves[int(order)].append((float(wave), float(factor), float(error)))
    return {order: order_curve(*map(tuple, zip(*nodes, strict=True))) for order, nodes in curves.items()}


def response_order_curves(
    responsePath: str | bool, settings: Mapping[str, Any], arm: str, log: Any
) -> dict[int, order_curve] | None:
    """*the curves a science reduction applies: those of its response product, for the orders the arm lists*

    **Key Arguments:**

    - ``responsePath`` -- the path of the ``_RESP.fits`` product, or *False* when the SOF has none
    - ``settings`` -- the pipeline settings
    - ``arm`` -- the arm, for example ``NIR``
    - ``log`` -- logger

    **Return:**

    - ``curves`` -- the ``order_curve`` of each listed order the response holds, or *None* when there is no response,
      the arm lists no order, or the response holds no curve for a listed order. A response without ``ORDER_CURVES``,
      or without the curve of a listed order, logs a WARNING: the order then keeps its flat-fielded shape
    """
    curveOrders = read_curve_orders(settings, arm) if responsePath else ()
    if not curveOrders:
        return None
    curves = read_order_curves(responsePath)
    listed = ", ".join(map(str, curveOrders))
    if curves is None:
        log.warning(
            f"The response `{responsePath}` has no order curve (it was made before DY-2717), so order {listed} keeps "
            "its flat-fielded shape in the merge."
        )
        return None
    missing = [order for order in curveOrders if order not in curves]
    if missing:
        log.warning(
            f"The response `{responsePath}` has no order curve for order {', '.join(map(str, missing))}, so it keeps "
            "its flat-fielded shape in the merge."
        )
    selected = {order: curves[order] for order in curveOrders if order in curves}
    return selected or None


def apply_order_curves(extractedOrdersDF: pd.DataFrame, curves: Mapping[int, order_curve]) -> pd.DataFrame:
    """*multiply the counts of each order that has a curve by the curve at each wavelength, the variance by its square*

    **Key Arguments:**

    - ``extractedOrdersDF`` -- the extraction table
    - ``curves`` -- the ``order_curve`` of each order to correct

    **Return:**

    - ``corrected`` -- a new table. The input table is not changed
    """
    orders = extractedOrdersDF["order"].to_numpy()
    wavelength = extractedOrdersDF["wavelengthMean"].to_numpy(dtype=float)
    perRow = np.ones(len(extractedOrdersDF))
    for order, curve in curves.items():
        isOrder = orders == order
        perRow[isOrder] = curve.factor_at(wavelength[isOrder])
    corrected = extractedOrdersDF.copy()
    for column in FLUX_COLUMNS:
        if column in corrected.columns:
            corrected[column] = corrected[column].to_numpy(dtype=float) * perRow
    if VARIANCE_COLUMN in corrected.columns:
        corrected[VARIANCE_COLUMN] = corrected[VARIANCE_COLUMN].to_numpy(dtype=float) * perRow**2
    return corrected
