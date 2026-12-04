#!/usr/bin/env python
"""
*Correct the level of each echelle order at its joins with factors measured on a flux standard (DY-2485)*

Neighbouring orders can disagree in level across their overlap even after flat division: at the VIS r/i join the
star's light reaches order i 10% lower, relative to order r, than the lamp light of the flat does. The order merge
cuts each overlap in two, so the merged spectrum steps at the cut. The flux standard measures the step: in the overlap
of each join, the ratio of the flat-fielded counts of the red order to those of the blue order. One fixed reference
order per arm keeps factor 1.0, and the factors of the other orders chain from it, join by join. Science spectra apply
the factors of the standard's response product to their orders before the merge.

A join whose ratio cannot be measured (no overlap, too few good pixels, or a ratio whose error is above the limit)
takes the ratio 1.0, which is what the merge used before this correction. A join with no data is logged at WARNING; a
join whose measured ratio is too uncertain is logged at INFO. A join listed in the arm's ``skip-joins`` setting is
measured and recorded, but takes the ratio 1.0 in the chain, logged at INFO with its ratio (DY-2585).

The module holds no recipe state: every function takes and returns numbers, arrays and tables.

:Author:
    David Young

:Date Created:
    December 2, 2026
"""

from __future__ import annotations

import dataclasses
import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from enum import Enum
from typing import Any

import numpy as np
import pandas as pd

# THE BLOCK OF THE USER SETTINGS THAT HOLDS THE ORDER-LEVEL SETTINGS, ONE SUB-BLOCK PER ARM
SETTINGS_BLOCK = "order-join-levels"
REFERENCE_ORDER_KEY = "reference-order"
OVERLAP_BINS_KEY = "overlap-bins"
MAX_RATIO_ERROR_KEY = "max-ratio-error"
SKIP_JOINS_KEY = "skip-joins"

# THE FEWEST GOOD PIXELS EACH ORDER NEEDS IN ONE OVERLAP BIN FOR THE BIN TO GIVE A RATIO
MIN_PIXELS_PER_BIN = 3
# THE STANDARD ERROR OF THE MEDIAN OF NORMAL SAMPLES IS THIS FACTOR TIMES THE STANDARD ERROR OF THEIR MEAN
MEDIAN_ERROR_FACTOR = 1.2533

# THE EXTENSIONS OF THE RESPONSE PRODUCT THAT HOLD THE JOIN RATIOS AND THE ORDER FACTORS
JOINS_EXTNAME = "ORDER_JOINS"
FACTORS_EXTNAME = "ORDER_LEVELS"
REFERENCE_ORDER_CARD = "REFORDER"
# THE ORDER_JOINS COLUMN THAT SAYS WHETHER A JOIN'S RATIO WAS CHAINED. A RESPONSE WITHOUT IT WAS MADE BEFORE DY-2585
APPLIED_COLUMN = "APPLIED"

# THE COLUMNS OF THE EXTRACTION TABLE THAT HOLD THE OBJECT COUNTS, WHICH THE FACTORS SCALE, AND THEIR VARIANCE
FLUX_COLUMNS = ("extractedFluxOptimal", "extractedFluxBoxcar", "extractedFluxBoxcarRobust")
VARIANCE_COLUMN = "varianceSpectrum"

# QC NAMES. THE JOIN KEY IS "<RED ORDER>-<BLUE ORDER>"
NOT_MEASURED = "not measured"
REFERENCE_ORDER_QC = "ORDER LEVEL REF"
UNMEASURED_COUNT_QC = "N ORDER JOINS UNMEASURED"


def join_ratio_qc_name(redOrder: int, blueOrder: int) -> str:
    """*the name of the QC that holds the ratio of one join*

    **Key Arguments:**

    - ``redOrder`` -- the order on the red side of the join
    - ``blueOrder`` -- the order on the blue side of the join

    **Return:**

    - ``name`` -- ``ORDER JOIN RATIO <red>-<blue>``
    """
    return f"ORDER JOIN RATIO {redOrder}-{blueOrder}"


@dataclass(frozen=True)
class order_level_settings:
    """*the order-level settings of one arm*

    **Key Arguments:**

    - ``referenceOrder`` -- the order that keeps factor 1.0
    - ``overlapBins`` -- the number of wavelength bins each overlap is split into
    - ``maxRatioError`` -- the largest error of a measured ratio. A ratio with a larger error is not used
    - ``skipJoins`` -- the keys (``"<red order>-<blue order>"``) of the joins whose ratio is measured but not applied.
      Default: none
    """

    referenceOrder: int
    overlapBins: int
    maxRatioError: float
    skipJoins: tuple[str, ...] = ()


def read_order_level_settings(settings: Mapping[str, Any], arm: str) -> order_level_settings | None:
    """*read the order-level settings of an arm*

    **Key Arguments:**

    - ``settings`` -- the pipeline settings
    - ``arm`` -- the arm, for example ``VIS``

    **Return:**

    - ``levelSettings`` -- the ``order_level_settings``, or *None* when the arm has no block or its reference order is
      *null*, which switches the correction off

    **Raises:**

    - ``ValueError`` -- if the number of bins is below 1, the error limit is not above 0, or a skipped join is not a
      ``"<red order>-<blue order>"`` key
    """
    block = (settings.get(SETTINGS_BLOCK) or {}).get(arm.lower())
    if not block or block.get(REFERENCE_ORDER_KEY) is None:
        return None
    levelSettings = order_level_settings(
        referenceOrder=int(block[REFERENCE_ORDER_KEY]),
        overlapBins=int(block[OVERLAP_BINS_KEY]),
        maxRatioError=float(block[MAX_RATIO_ERROR_KEY]),
        skipJoins=_read_skip_joins(block.get(SKIP_JOINS_KEY), arm),
    )
    if levelSettings.overlapBins < 1:
        raise ValueError(f"`{SETTINGS_BLOCK}: {arm.lower()}: {OVERLAP_BINS_KEY}` must be 1 or more.")
    if not levelSettings.maxRatioError > 0:
        raise ValueError(f"`{SETTINGS_BLOCK}: {arm.lower()}: {MAX_RATIO_ERROR_KEY}` must be above 0.")
    return levelSettings


def _read_skip_joins(value: Any, arm: str) -> tuple[str, ...]:
    """*the join keys of the ``skip-joins`` setting, checked*

    **Raises:**

    - ``ValueError`` -- if the setting is not a list, or a key is not ``"<red order>-<blue order>"``
    """
    from soxspipe.commonutils.toolkit import order_join_key, parse_order_join_key

    settingName = f"`{SETTINGS_BLOCK}: {arm.lower()}: {SKIP_JOINS_KEY}`"
    if value is None:
        return ()
    if not isinstance(value, list):
        raise ValueError(f"{settingName} must be a list of `<red order>-<blue order>` join keys, not `{value}`.")
    keys = []
    for key in value:
        try:
            keys.append(order_join_key(*parse_order_join_key(key)))
        except ValueError as error:
            raise ValueError(f"{settingName} lists `{key}`, which is not a join key: {error}") from error
    return tuple(keys)


class join_reason_kind(Enum):
    """*the kind of reason a join ratio was not measured*

    - ``NO_DATA`` -- the overlap holds too little data to measure a ratio
    - ``TOO_UNCERTAIN`` -- a ratio was measured, but its error is above ``max-ratio-error``
    """

    NO_DATA = "no data"
    TOO_UNCERTAIN = "too uncertain"


@dataclass(frozen=True)
class join_ratio:
    """*the level of the red order of a join over that of its blue order, in their overlap*

    **Key Arguments:**

    - ``redOrder`` -- the order on the red side of the join
    - ``blueOrder`` -- the order on the blue side of the join
    - ``ratio`` -- the ratio, 1.0 when it was not measured
    - ``error`` -- the error of the ratio, NaN when it was not measured
    - ``reason`` -- why the ratio was not measured, or *None* when it was
    - ``reasonKind`` -- the ``join_reason_kind`` of the reason, or *None* when the ratio was measured or no kind was
      given. A join without a kind is logged as one with no data
    - ``isApplied`` -- *False* when the join is in ``skip-joins``: its ratio is kept but chains as 1.0. Default *True*
    """

    redOrder: int
    blueOrder: int
    ratio: float
    error: float
    reason: str | None = None
    reasonKind: join_reason_kind | None = None
    isApplied: bool = True

    @property
    def is_measured(self) -> bool:
        """*True when the ratio was measured*"""
        return self.reason is None

    @property
    def key(self) -> str:
        """*the join key,* ``"<red order>-<blue order>"``"""
        from soxspipe.commonutils.toolkit import order_join_key

        return order_join_key(self.redOrder, self.blueOrder)

    @property
    def chained_ratio(self) -> float:
        """*the ratio the chain uses: 1.0 for a skipped join, else the ratio (1.0 when unmeasured)*"""
        return self.ratio if self.isApplied else 1.0

    @property
    def chained_relative_variance(self) -> float:
        """*the relative variance the join adds to the chain: 0 for a skipped or unmeasured join*"""
        return (self.error / self.ratio) ** 2 if self.isApplied and self.is_measured else 0.0


def mark_skipped_joins(ratios: Sequence[join_ratio], skipJoins: Sequence[str]) -> tuple[join_ratio, ...]:
    """*mark the joins listed in* ``skip-joins`` *as not applied, keeping their ratios*

    **Key Arguments:**

    - ``ratios`` -- the ``join_ratio`` of each join
    - ``skipJoins`` -- the keys of the joins to skip

    **Return:**

    - ``marked`` -- new ``join_ratio`` objects, in the same order. The input is not changed
    """
    return tuple(dataclasses.replace(one, isApplied=False) if one.key in skipJoins else one for one in ratios)


def _unmeasured(redOrder: int, blueOrder: int, reason: str, reasonKind: join_reason_kind) -> join_ratio:
    """*a join ratio of 1.0 that could not be measured*"""
    return join_ratio(redOrder, blueOrder, 1.0, math.nan, reason, reasonKind)


def unmeasured_join_ratios(orderJoins: Mapping[str, float] | None, reason: str) -> tuple[join_ratio, ...]:
    """*a ratio of 1.0, not measured, for each join of a merge*

    **Key Arguments:**

    - ``orderJoins`` -- the joins of the merge, keyed ``"<red order>-<blue order>"`` in merge order, or *None*
    - ``reason`` -- why no ratio was measured. Its kind is ``NO_DATA``

    **Return:**

    - ``ratios`` -- one unmeasured ``join_ratio`` per join, empty when there is no join
    """
    from soxspipe.commonutils.toolkit import parse_order_join_key

    return tuple(
        _unmeasured(*parse_order_join_key(key), reason, join_reason_kind.NO_DATA) for key in (orderJoins or {})
    )


@dataclass(frozen=True)
class order_pixels:
    """*the good pixels of one order: wavelength (nm), flat-fielded counts and their variance*"""

    wavelength: np.ndarray
    flux: np.ndarray
    variance: np.ndarray


def _good_pixels(wavelength: Any, flux: Any, variance: Any) -> order_pixels:
    """*the pixels with a finite wavelength and flux and a finite, positive variance*"""
    wavelength = np.asarray(wavelength, dtype=float)
    flux = np.asarray(flux, dtype=float)
    variance = np.asarray(variance, dtype=float)
    isGood = np.isfinite(wavelength) & np.isfinite(flux) & np.isfinite(variance) & (variance > 0)
    return order_pixels(wavelength[isGood], flux[isGood], variance[isGood])


def _bin_ratios(red: order_pixels, blue: order_pixels, edges: np.ndarray) -> np.ndarray:
    """*the ratio of the median red counts to the median blue counts in each bin that both orders fill*

    A bin where either order has fewer than ``MIN_PIXELS_PER_BIN`` pixels, or a median that is not above 0, gives none.
    """
    ratios = []
    for lower, upper in zip(edges[:-1], edges[1:], strict=True):
        inRed = red.flux[(red.wavelength >= lower) & (red.wavelength < upper)]
        inBlue = blue.flux[(blue.wavelength >= lower) & (blue.wavelength < upper)]
        if len(inRed) < MIN_PIXELS_PER_BIN or len(inBlue) < MIN_PIXELS_PER_BIN:
            continue
        redLevel, blueLevel = np.median(inRed), np.median(inBlue)
        if redLevel > 0 and blueLevel > 0:
            ratios.append(redLevel / blueLevel)
    return np.asarray(ratios, dtype=float)


def _propagated_error(red: order_pixels, blue: order_pixels, lower: float, upper: float, ratio: float) -> float:
    """*the error of the ratio from the variance of the pixels in the whole overlap*"""
    inRed = (red.wavelength >= lower) & (red.wavelength <= upper)
    inBlue = (blue.wavelength >= lower) & (blue.wavelength <= upper)
    redSum, blueSum = red.flux[inRed].sum(), blue.flux[inBlue].sum()
    if redSum <= 0 or blueSum <= 0:
        return math.inf
    relativeVariance = red.variance[inRed].sum() / redSum**2 + blue.variance[inBlue].sum() / blueSum**2
    return MEDIAN_ERROR_FACTOR * ratio * math.sqrt(relativeVariance)


def measure_join_ratio(
    redOrder: int,
    blueOrder: int,
    red: order_pixels,
    blue: order_pixels,
    levelSettings: order_level_settings,
) -> join_ratio:
    """*measure the level of the red order over that of the blue order in their overlap*

    The overlap is split into ``overlapBins`` equal bins in wavelength. Each bin that both orders fill gives the ratio
    of their median counts, and the join ratio is the median of the bin ratios. Its error is the larger of the
    standard error of that median (from the scatter of the bin ratios) and the error the pixel variances give, so a
    ratio that drifts across the overlap, such as at an order edge where the flat falls away, gets a large error.

    **Key Arguments:**

    - ``redOrder`` -- the order on the red side of the join
    - ``blueOrder`` -- the order on the blue side of the join
    - ``red`` -- the good pixels of the red order
    - ``blue`` -- the good pixels of the blue order
    - ``levelSettings`` -- the ``order_level_settings`` of the arm

    **Return:**

    - ``ratio`` -- the ``join_ratio``. It is 1.0 with a reason when the orders do not overlap, when fewer than half
      the bins (and at least 2) give a ratio, or when the error is above ``maxRatioError``
    """
    if not len(red.wavelength) or not len(blue.wavelength):
        return _unmeasured(redOrder, blueOrder, "an order has no good pixels", join_reason_kind.NO_DATA)
    lower = max(red.wavelength.min(), blue.wavelength.min())
    upper = min(red.wavelength.max(), blue.wavelength.max())
    if not upper > lower:
        return _unmeasured(redOrder, blueOrder, "the orders do not overlap", join_reason_kind.NO_DATA)

    edges = np.linspace(lower, upper, levelSettings.overlapBins + 1)
    edges[-1] = np.nextafter(upper, math.inf)
    ratios = _bin_ratios(red, blue, edges)
    minBins = max(2, math.ceil(levelSettings.overlapBins / 2))
    if len(ratios) < minBins:
        return _unmeasured(
            redOrder,
            blueOrder,
            f"{len(ratios)} of {levelSettings.overlapBins} overlap bins have good data",
            join_reason_kind.NO_DATA,
        )

    ratio = float(np.median(ratios))
    scatterError = MEDIAN_ERROR_FACTOR * float(np.std(ratios, ddof=1)) / math.sqrt(len(ratios))
    error = max(scatterError, _propagated_error(red, blue, lower, upper, ratio))
    if not error <= levelSettings.maxRatioError:
        return _unmeasured(
            redOrder,
            blueOrder,
            f"the ratio {ratio:.3f} has error {error:.3f}, above the limit {levelSettings.maxRatioError}",
            join_reason_kind.TOO_UNCERTAIN,
        )
    return join_ratio(redOrder, blueOrder, ratio, error)


def measure_join_ratios(
    extractedOrdersDF: pd.DataFrame, orderSequence: Sequence[int], levelSettings: order_level_settings
) -> tuple[join_ratio, ...]:
    """*measure the ratio of each join between neighbouring orders of an extraction*

    **Key Arguments:**

    - ``extractedOrdersDF`` -- the extraction table, with ``order``, ``wavelengthMean``, ``extractedFluxOptimal`` and
      ``varianceSpectrum`` columns
    - ``orderSequence`` -- the orders from the reddest to the bluest
    - ``levelSettings`` -- the ``order_level_settings`` of the arm

    **Return:**

    - ``ratios`` -- one ``join_ratio`` for each pair of neighbouring orders, red pair first
    """
    pixels = {}
    for order in orderSequence:
        rows = extractedOrdersDF.loc[extractedOrdersDF["order"] == order]
        pixels[order] = _good_pixels(rows["wavelengthMean"], rows[FLUX_COLUMNS[0]], rows[VARIANCE_COLUMN])
    return tuple(
        measure_join_ratio(red, blue, pixels[red], pixels[blue], levelSettings)
        for red, blue in zip(orderSequence[:-1], orderSequence[1:], strict=True)
    )


def combine_join_ratios(ratios: Sequence[join_ratio]) -> tuple[join_ratio, ...]:
    """*combine several measurements of each join, such as those of the two nod positions of a standard*

    The measured ratios of a join are averaged with inverse-variance weights. A join with no measured ratio keeps the
    reason of its first measurement whose ratio was too uncertain, because a ratio was then measured at one position.
    Otherwise it keeps the reason of its first measurement.

    **Key Arguments:**

    - ``ratios`` -- the ``join_ratio`` measurements, in any number per join

    **Return:**

    - ``combined`` -- one ``join_ratio`` per join, in the order each join was first seen
    """
    byJoin: dict[tuple[int, int], list[join_ratio]] = {}
    for one in ratios:
        byJoin.setdefault((one.redOrder, one.blueOrder), []).append(one)
    combined = []
    for (red, blue), measurements in byJoin.items():
        measured = [one for one in measurements if one.is_measured]
        if not measured:
            uncertain = [one for one in measurements if one.reasonKind is join_reason_kind.TOO_UNCERTAIN]
            combined.append(uncertain[0] if uncertain else measurements[0])
            continue
        weights = np.array([1.0 / one.error**2 for one in measured])
        values = np.array([one.ratio for one in measured])
        combined.append(
            join_ratio(
                red, blue, float(np.sum(weights * values) / weights.sum()), float(1.0 / math.sqrt(weights.sum()))
            )
        )
    return tuple(combined)


@dataclass(frozen=True)
class order_factor:
    """*the factor that corrects the level of one order, and its error relative to the reference order*"""

    factor: float
    error: float


def _chain_sequence(ratios: Sequence[join_ratio]) -> list[int]:
    """*the orders from the reddest to the bluest that the joins chain*

    **Raises:**

    - ``ValueError`` -- if a join does not start at the blue order of the join before it
    """
    sequence = [ratios[0].redOrder]
    for one in ratios:
        if one.redOrder != sequence[-1]:
            raise ValueError(f"The order joins do not chain: join {one.key} follows order {sequence[-1]}.")
        sequence.append(one.blueOrder)
    return sequence


def chain_order_factors(ratios: Sequence[join_ratio], referenceOrder: int) -> dict[int, order_factor]:
    """*the factor of each order, chained join by join from the reference order, which keeps 1.0*

    The corrected counts of an order are its counts times its factor. Across a join with ratio ``q`` (red over blue),
    the blue order's factor is the red order's factor times ``q``. An unmeasured join, and a join that is not applied
    (``isApplied`` *False*), chains ``q`` = 1.0 and adds no error. The error of a factor adds the relative errors of
    the joins between its order and the reference in quadrature.

    **Key Arguments:**

    - ``ratios`` -- the ``join_ratio`` of each join, red pair first, chaining the orders from red to blue
    - ``referenceOrder`` -- the order that keeps factor 1.0

    **Return:**

    - ``factors`` -- the ``order_factor`` of each order

    **Raises:**

    - ``ValueError`` -- if the joins do not chain, or the reference order is not one of the orders they chain
    """
    if not ratios:
        return {referenceOrder: order_factor(1.0, 0.0)}
    sequence = _chain_sequence(ratios)
    if referenceOrder not in sequence:
        raise ValueError(
            f"The reference order {referenceOrder} is not one of the merged orders ({', '.join(map(str, sequence))})."
        )
    start = sequence.index(referenceOrder)
    factors = {referenceOrder: order_factor(1.0, 0.0)}
    relativeVariance = 0.0
    # BLUEWARD OF THE REFERENCE: THE BLUE ORDER'S FACTOR IS THE RED ORDER'S FACTOR TIMES THE RATIO
    for one in ratios[start:]:
        relativeVariance += one.chained_relative_variance
        factor = factors[one.redOrder].factor * one.chained_ratio
        factors[one.blueOrder] = order_factor(factor, factor * math.sqrt(relativeVariance))
    relativeVariance = 0.0
    # REDWARD OF THE REFERENCE: THE RED ORDER'S FACTOR IS THE BLUE ORDER'S FACTOR OVER THE RATIO
    for one in reversed(ratios[:start]):
        relativeVariance += one.chained_relative_variance
        factor = factors[one.blueOrder].factor / one.chained_ratio
        factors[one.redOrder] = order_factor(factor, factor * math.sqrt(relativeVariance))
    return factors


def apply_order_factors(extractedOrdersDF: pd.DataFrame, factors: Mapping[int, float]) -> pd.DataFrame:
    """*scale the object counts of each order by its factor, and their variance by the factor squared*

    The sky column is left as it is: the factors are measured on a point source, and the sky fills the slit as the
    flat lamp does.

    **Key Arguments:**

    - ``extractedOrdersDF`` -- the extraction table
    - ``factors`` -- the factor of each order. An order with no factor keeps its counts

    **Return:**

    - ``corrected`` -- a new table. The input table is not changed
    """
    perRow = extractedOrdersDF["order"].map(lambda order: factors.get(int(order), 1.0)).to_numpy(dtype=float)
    corrected = extractedOrdersDF.copy()
    for column in FLUX_COLUMNS:
        if column in corrected.columns:
            corrected[column] = corrected[column].to_numpy(dtype=float) * perRow
    if VARIANCE_COLUMN in corrected.columns:
        corrected[VARIANCE_COLUMN] = corrected[VARIANCE_COLUMN].to_numpy(dtype=float) * perRow**2
    return corrected


def correct_order_levels(
    extractedOrdersDF: pd.DataFrame,
    orderSequence: Sequence[int],
    levelSettings: order_level_settings | None,
    factors: Mapping[int, float] | None,
    log: Any,
    arm: str = "",
) -> tuple[pd.DataFrame, tuple[join_ratio, ...]]:
    """*measure the join ratios of a standard and correct its orders, or apply the factors of a response*

    **Key Arguments:**

    - ``extractedOrdersDF`` -- the flat-fielded extraction table
    - ``orderSequence`` -- the orders from the reddest to the bluest
    - ``levelSettings`` -- the ``order_level_settings`` of the arm when this is a flux standard whose ratios are to be
      measured, else *None*
    - ``factors`` -- the factor of each order, read from the response product, or *None*. Measured ratios take
      precedence
    - ``log`` -- logger
    - ``arm`` -- the arm, named in the warnings. Default ``""``

    **Return:**

    - ``corrected`` -- the corrected table, or the input table itself when there is nothing to apply
    - ``ratios`` -- the ``join_ratio`` of each join measured here, empty when none was measured. The joins in
      ``skip-joins`` are not marked here: the response marks them after it combines the measurements
    """
    ratios: tuple[join_ratio, ...] = ()
    if levelSettings is not None:
        ratios = measure_join_ratios(extractedOrdersDF, orderSequence, levelSettings)
        try:
            chained = chain_order_factors(
                mark_skipped_joins(ratios, levelSettings.skipJoins), levelSettings.referenceOrder
            )
        except ValueError as error:
            # THE REFERENCE ORDER WAS NOT MERGED, OR THE JOINS DO NOT CHAIN: THE STANDARD'S ORDERS KEEP THEIR LEVELS
            log.warning(f"The {arm} orders of the flux standard keep their levels before the merge: {error}")
            return extractedOrdersDF, ratios
        factors = {order: one.factor for order, one in chained.items()}
    elif factors:
        missing = [order for order in orderSequence if order not in factors]
        if missing:
            log.warning(
                f"The response has no level factor for order {', '.join(map(str, missing))}, so it keeps factor 1.0."
            )
    if not factors:
        return extractedOrdersDF, ratios
    summary = ", ".join(f"{order}: {factors.get(order, 1.0):.4f}" for order in orderSequence)
    log.info(f"Order level factors applied before the merge: {summary}")
    return apply_order_factors(extractedOrdersDF, factors), ratios


@dataclass(frozen=True)
class order_levels:
    """*the joins measured on a standard and the factors chained from them*

    **Key Arguments:**

    - ``referenceOrder`` -- the order that keeps factor 1.0
    - ``joins`` -- the ``join_ratio`` of each join, red pair first
    - ``factors`` -- the ``order_factor`` of each order
    """

    referenceOrder: int
    joins: tuple[join_ratio, ...]
    factors: Mapping[int, order_factor]

    def plain_factors(self) -> dict[int, float]:
        """*the factor of each order, without its error*"""
        return {order: one.factor for order, one in self.factors.items()}


def levels_from_ratios(
    ratios: Sequence[join_ratio], referenceOrder: int, log: Any, skipJoins: Sequence[str] = ()
) -> order_levels:
    """*combine the measured join ratios of a standard and chain the order factors from the reference order*

    A join that has no data to measure a ratio (``NO_DATA``) logs a WARNING that names it. A join whose ratio was
    measured with an error above the limit (``TOO_UNCERTAIN``) logs the same message at INFO, since most NIR overlaps
    drift and would otherwise warn on every run. Either way the join takes the ratio 1.0. A measured join in
    ``skipJoins`` keeps its ratio in the joins but chains 1.0, logged at INFO with its ratio. When the reference order
    is not one of the merged orders, every factor is 1.0 and a WARNING says so.

    **Key Arguments:**

    - ``ratios`` -- every ``join_ratio`` measured on the standard, in any number per join
    - ``referenceOrder`` -- the order that keeps factor 1.0
    - ``log`` -- logger
    - ``skipJoins`` -- the keys of the joins whose ratio is not applied. Default: none

    **Return:**

    - ``levels`` -- the ``order_levels``
    """
    joins = mark_skipped_joins(combine_join_ratios(ratios), skipJoins)
    for one in joins:
        if one.is_measured:
            if not one.isApplied:
                log.info(
                    f"The level ratio {one.ratio:.4f} of order join {one.key} is not applied ({SETTINGS_BLOCK} "
                    f"{SKIP_JOINS_KEY}), so the join takes the ratio 1.0."
                )
            continue
        message = (
            f"The level ratio of order join {one.key} could not be measured on the flux standard ({one.reason}), "
            "so the join takes the ratio 1.0."
        )
        if one.reasonKind is join_reason_kind.TOO_UNCERTAIN:
            log.info(message)
        else:
            log.warning(message)
    try:
        factors = chain_order_factors(joins, referenceOrder)
    except ValueError as error:
        log.warning(f"{error} Every order keeps the level factor 1.0.")
        orders = {order for one in joins for order in (one.redOrder, one.blueOrder)}
        factors = {order: order_factor(1.0, 0.0) for order in sorted(orders)}
    return order_levels(referenceOrder, joins, factors)


def order_levels_hdus(levels: order_levels) -> list[Any]:
    """*the two table extensions of the response product that store the order levels*

    ``ORDER_JOINS`` has one row per join: ``RED_ORDER``, ``BLUE_ORDER``, ``RATIO`` (red over blue), ``RATIO_ERR`` (NaN
    when not measured), ``MEASURED`` and ``APPLIED`` (*False* for a join in ``skip-joins``, whose ratio chains as
    1.0). ``ORDER_LEVELS`` has one row per order: ``ORDER``, ``FACTOR`` and ``FACTOR_ERR``, and its header card
    ``REFORDER`` names the reference order.

    **Key Arguments:**

    - ``levels`` -- the ``order_levels``

    **Return:**

    - ``hdus`` -- the ``ORDER_JOINS`` and ``ORDER_LEVELS`` binary-table HDUs
    """
    from astropy.io import fits
    from astropy.table import Table

    from soxspipe.commonutils.fits_headers import set_header_card

    joins = Table(
        {
            "RED_ORDER": np.array([one.redOrder for one in levels.joins], dtype=np.int32),
            "BLUE_ORDER": np.array([one.blueOrder for one in levels.joins], dtype=np.int32),
            "RATIO": np.array([one.ratio for one in levels.joins], dtype=float),
            "RATIO_ERR": np.array([one.error for one in levels.joins], dtype=float),
            "MEASURED": np.array([one.is_measured for one in levels.joins], dtype=bool),
            APPLIED_COLUMN: np.array([one.isApplied for one in levels.joins], dtype=bool),
        }
    )
    orders = sorted(levels.factors)
    factors = Table(
        {
            "ORDER": np.array(orders, dtype=np.int32),
            "FACTOR": np.array([levels.factors[order].factor for order in orders], dtype=float),
            "FACTOR_ERR": np.array([levels.factors[order].error for order in orders], dtype=float),
        }
    )
    joinsHDU = fits.table_to_hdu(joins)
    joinsHDU.name = JOINS_EXTNAME
    factorsHDU = fits.table_to_hdu(factors)
    factorsHDU.name = FACTORS_EXTNAME
    set_header_card(factorsHDU.header, REFERENCE_ORDER_CARD, levels.referenceOrder, "Order that keeps level factor 1.0")
    return [joinsHDU, factorsHDU]


def _stored_joins(data: Any) -> tuple[join_ratio, ...]:
    """*the joins of an* ``ORDER_JOINS`` *table, as* ``join_ratio`` *objects*"""
    hasApplied = APPLIED_COLUMN in data.columns.names
    joins = []
    for row in data:
        isMeasured = bool(row["MEASURED"])
        joins.append(
            join_ratio(
                redOrder=int(row["RED_ORDER"]),
                blueOrder=int(row["BLUE_ORDER"]),
                ratio=float(row["RATIO"]) if isMeasured else 1.0,
                error=float(row["RATIO_ERR"]) if isMeasured else math.nan,
                reason=None if isMeasured else "not measured on the standard",
                isApplied=bool(row[APPLIED_COLUMN]) if hasApplied else True,
            )
        )
    return tuple(joins)


def read_order_level_factors(
    responsePath: str, skipJoins: Sequence[str] = (), log: Any = None
) -> dict[int, float] | None:
    """*read the factor of each order from a response product*

    A response made with this release has an ``APPLIED`` column in ``ORDER_JOINS``, and its ``ORDER_LEVELS`` factors
    are returned as stored. A response made before DY-2585 has no such column, so its ``ORDER_LEVELS`` may hold the
    factor of a join that is now skipped. Its factors are chained again from its stored ``ORDER_JOINS`` ratios and
    ``REFORDER``, with the joins in ``skipJoins`` taken at 1.0. With no join to skip, this gives the stored factors.

    **Key Arguments:**

    - ``responsePath`` -- the path of the ``_RESP.fits`` product
    - ``skipJoins`` -- the keys of the joins whose ratio is not applied, used only for a response made before
      DY-2585. Default: none
    - ``log`` -- logger, for the INFO line of each skipped join of an old response. Default: none

    **Return:**

    - ``factors`` -- the factor of each order, or *None* when the product has no ``ORDER_LEVELS`` extension (a
      product made before DY-2485, or with the correction switched off)

    **Raises:**

    - ``ValueError`` -- if a response made before DY-2585 has a join to skip but no ``REFORDER`` card
    """
    from astropy.io import fits

    with fits.open(responsePath) as hdul:
        if FACTORS_EXTNAME not in hdul:
            return None
        data = hdul[FACTORS_EXTNAME].data
        factors = {int(order): float(factor) for order, factor in zip(data["ORDER"], data["FACTOR"], strict=True)}
        if JOINS_EXTNAME not in hdul or APPLIED_COLUMN in hdul[JOINS_EXTNAME].columns.names:
            return factors
        joins = mark_skipped_joins(_stored_joins(hdul[JOINS_EXTNAME].data), skipJoins)
        referenceOrder = hdul[FACTORS_EXTNAME].header.get(REFERENCE_ORDER_CARD)
    skipped = [one for one in joins if not one.isApplied and one.is_measured]
    if not skipped:
        return factors
    if referenceOrder is None:
        # EVERY RESPONSE WITH ORDER_LEVELS WRITES REFORDER; WITHOUT IT THE FACTORS CANNOT BE CHAINED AGAIN
        raise ValueError(
            f"The response `{responsePath}` has no {REFERENCE_ORDER_CARD} card in {FACTORS_EXTNAME}, so its order "
            f"factors cannot be chained again without the skipped joins. Reduce its flux standard again."
        )
    if log is not None:
        for one in skipped:
            log.info(
                f"The response `{responsePath}` was made before {SKIP_JOINS_KEY}: the level ratio {one.ratio:.4f} of "
                f"its order join {one.key} is not applied, and its order factors are chained again."
            )
    try:
        chained = chain_order_factors(joins, int(referenceOrder))
    except ValueError:
        # THE REFERENCE ORDER WAS NOT MERGED ON THE STANDARD, SO EVERY STORED FACTOR IS ALREADY 1.0
        return factors
    return {order: one.factor for order, one in chained.items()}


def response_order_level_factors(
    responsePath: str | bool, settings: Mapping[str, Any], arm: str, log: Any
) -> dict[int, float] | None:
    """*the order factors a science reduction applies: those of its response product*

    **Key Arguments:**

    - ``responsePath`` -- the path of the ``_RESP.fits`` product, or *False* when the SOF has none
    - ``settings`` -- the pipeline settings
    - ``arm`` -- the arm, for example ``VIS``
    - ``log`` -- logger

    **Return:**

    - ``factors`` -- the factor of each order, or *None* when there is no response, the arm's correction is switched
      off, or the response has no factors. The last logs a WARNING: every order then keeps factor 1.0. A response made
      before DY-2585 has its factors chained again without the arm's ``skip-joins`` (see ``read_order_level_factors``)
    """
    levelSettings = read_order_level_settings(settings, arm) if responsePath else None
    if levelSettings is None:
        return None
    factors = read_order_level_factors(responsePath, levelSettings.skipJoins, log)
    if factors is None:
        log.warning(
            f"The response `{responsePath}` has no order level factors (it was made before DY-2485), so every order "
            "keeps factor 1.0 in the merge."
        )
    return factors


def order_levels_qc_rows(levels: order_levels) -> list[dict[str, Any]]:
    """*the QC rows of the order levels: the reference order, each join's ratio and error, and the unmeasured count*

    An unmeasured join's ratio row reads ``not measured`` and has no error row, so the QC that names the join says
    that it fell back to 1.0.

    **Key Arguments:**

    - ``levels`` -- the ``order_levels``

    **Return:**

    - ``rows`` -- dictionaries with ``name``, ``value`` and ``comment``
    """
    rows = [{"name": REFERENCE_ORDER_QC, "value": int(levels.referenceOrder), "comment": "Order with level factor 1.0"}]
    for one in levels.joins:
        name = join_ratio_qc_name(one.redOrder, one.blueOrder)
        if not one.is_measured:
            rows.append({"name": name, "value": NOT_MEASURED, "comment": "Order level ratio not measured, 1.0 used"})
            continue
        comment = "Red over blue order level in overlap"
        if not one.isApplied:
            comment = f"{comment}, not applied"
        rows.append({"name": name, "value": round(one.ratio, 4), "comment": comment})
        rows.append({"name": f"{name} ERR", "value": round(one.error, 4), "comment": "Error of the order level ratio"})
    unmeasured = sum(not one.is_measured for one in levels.joins)
    rows.append({"name": UNMEASURED_COUNT_QC, "value": unmeasured, "comment": "Order joins whose level ratio is 1.0"})
    return rows
