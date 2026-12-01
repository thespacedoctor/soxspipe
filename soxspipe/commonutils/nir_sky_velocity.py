"""The NIR sky correction as one velocity shift across the orders (DY-2477).

The sky-line fit of ``nir_sky_refit`` models the offset of a frame as a detector motion in px, which each row turns into
nm with its own pixel scale. Two orders that overlap in wavelength have different pixel scales there, so the same
wavelength got a different correction in each. A frame offset is a velocity (Dave, 2026-11-27): the correction of a
row is ``wavelength * v(wavelength)``, and ``v`` is one smooth polynomial in wavelength for all the orders that take
part. The orders named by the ``own-correction-orders`` setting (default 10, 11 and 12) are the exception and keep the
pixel model.

A shared velocity cannot move two overlapping orders apart, so it cannot follow a tilt along one order. From the order
named by ``own-tilt-min-order`` (default 15, DY-2502) each velocity order also gets an offset and a slope of its own,
fitted by the pixel model's helpers and added to its velocity polynomial.
"""

from __future__ import annotations

import math
from collections.abc import Mapping
from dataclasses import dataclass, replace
from typing import NamedTuple

import numpy as np
import pandas as pd

from soxspipe.commonutils import nir_sky_refit
from soxspipe.commonutils.nir_sky_refit import (
    MATCH_ITERATIONS,
    MAX_GLOBAL_RMS_PX,
    MIN_GLOBAL_LINES,
    _fit_order_slopes,
    _fit_with_offsets,
    _offsets_px,
    check_lines_have_geometry,
    empty_lines,
    fallback_result,
    is_usable_geometry,
    match_order_lines,
    nir_order_sky_lines,
    order_geometry,
    order_offset,
    order_sky_correction,
    robust_fit,
    seed_matches,
    sky_refit_result,
    sky_tuning_settings,
    usable_lines,
)
from soxspipe.commonutils.ug_wavelength_transfer import detector_px_to_nm_shift, nm_shift_to_detector_px


def detector_px_to_velocity(shiftPx: float, dispersionNmPerPx: float, wavelengthNm: float) -> float:
    """*the velocity (``Δλ/λ``, unitless) that moves a wavelength as a detector motion does*

    A detector motion of ``shiftPx`` corrects the wavelength by ``-dispersion * shiftPx`` nm
    (``detector_px_to_nm_shift``).
    Over the wavelength that is a velocity: positive when the correction adds to the wavelength.

    **Key Arguments:**

    - ``shiftPx`` -- the detector motion along the dispersion axis (px)
    - ``dispersionNmPerPx`` -- the signed dispersion d(wavelength)/d(pixel) of the order (nm/px)
    - ``wavelengthNm`` -- the wavelength (nm) at which the motion is taken

    **Return:**

    - ``velocity`` -- the fractional wavelength shift ``Δλ/λ``

    **Raises:**

    - ``ValueError`` -- if the dispersion is zero or not finite

    **Usage:**

    ```python
    velocity = detector_px_to_velocity(2.0, -0.06, 1200.0)
    ```
    """
    return detector_px_to_nm_shift(shiftPx, dispersionNmPerPx) / wavelengthNm


def velocity_to_detector_px(velocity: float, dispersionNmPerPx: float, wavelengthNm: float) -> float:
    """*the detector motion (px) that moves a wavelength by a velocity; the inverse of ``detector_px_to_velocity``*

    **Key Arguments:**

    - ``velocity`` -- the fractional wavelength shift ``Δλ/λ``
    - ``dispersionNmPerPx`` -- the signed dispersion d(wavelength)/d(pixel) of the order (nm/px)
    - ``wavelengthNm`` -- the wavelength (nm) at which the velocity is taken

    **Return:**

    - ``shiftPx`` -- the detector motion along the dispersion axis (px)

    **Raises:**

    - ``ValueError`` -- if the dispersion is zero or not finite

    **Usage:**

    ```python
    shiftPx = velocity_to_detector_px(1.0e-4, -0.06, 1200.0)
    ```
    """
    return nm_shift_to_detector_px(velocity * wavelengthNm, dispersionNmPerPx)


@dataclass(frozen=True)
class sky_velocity:
    """*one velocity (``Δλ/λ``) that is a polynomial in wavelength: ``sum_k c_k x^k`` with ``x = (λ - centre) / half``*

    **Key Arguments:**

    - ``centreNm`` -- the wavelength (nm) where ``x`` is 0
    - ``halfRangeNm`` -- the wavelength (nm) where ``x`` is 1, away from the centre
    - ``coefficients`` -- ``c_0, c_1, ...`` (unitless)

    **Raises:**

    - ``ValueError`` -- if the half-range is not a finite number above 0, or there are no coefficients

    **Usage:**

    ```python
    velocity = sky_velocity(centreNm=1400.0, halfRangeNm=500.0, coefficients=(1.0e-4, 2.0e-5))
    ```
    """

    centreNm: float
    halfRangeNm: float
    coefficients: tuple[float, ...]

    def __post_init__(self) -> None:
        if not (math.isfinite(self.halfRangeNm) and self.halfRangeNm > 0) or len(self.coefficients) == 0:
            raise ValueError(
                "a sky velocity needs a finite half-range above 0 nm and at least one coefficient, "
                f"got {self.halfRangeNm!r} and {self.coefficients!r}"
            )

    def fraction_at(self, wavelengthNm: float | np.ndarray) -> np.ndarray:
        """*the velocity ``Δλ/λ`` at each wavelength*

        **Key Arguments:**

        - ``wavelengthNm`` -- the wavelengths (nm)

        **Return:**

        - ``velocity`` -- the velocity at each wavelength, unitless

        **Usage:**

        ```python
        shiftNm = wavelengthNm * velocity.fraction_at(wavelengthNm)
        ```
        """
        position = (np.asarray(wavelengthNm, dtype=float) - self.centreNm) / self.halfRangeNm
        return np.polynomial.polynomial.polyval(position, self.coefficients)


def velocity_correction(
    order: int,
    velocity: sky_velocity,
    geometry: order_geometry,
    nLines: int,
    globalSeedLines: int | None = None,
    ownSeedLines: int | None = None,
    perOrderOffsetPx: float = 0.0,
    perOrderSlopePx: float = 0.0,
) -> order_sky_correction:
    """*the ``order_sky_correction`` of an order that takes the velocity ``velocity``*

    ``shiftPx`` and ``alongPx`` are the detector motion at the order's centre and its linear change along the order that
    the velocity amounts to, at the order's median dispersion. They feed the ``SKY SHIFT O<n> PX`` QC and the logs, and
    do not take part in the correction.

    **Key Arguments:**

    - ``order`` -- the order
    - ``velocity`` -- the ``sky_velocity``
    - ``geometry`` -- the order's ``order_geometry``
    - ``nLines`` -- the lines of this order kept by the fit
    - ``globalSeedLines`` -- see ``order_sky_correction``. Default *None*
    - ``ownSeedLines`` -- see ``order_sky_correction``. Default *None*
    - ``perOrderOffsetPx`` -- the offset (px) that the order's own tilt term adds, kept for the logs. Default 0
    - ``perOrderSlopePx`` -- the slope (px per unit position along the order) that the order's own tilt term adds, kept
      for the logs. Default 0

    **Return:**

    - ``correction`` -- the ``order_sky_correction``, whose ``velocity`` is set

    **Usage:**

    ```python
    correction = velocity_correction(17, velocity, geometry[17], nLines=9)
    ```
    """
    # THE BLUE END, CENTRE AND RED END OF THE ORDER
    sampleNm = geometry.centreNm + np.array([-1.0, 0.0, 1.0]) * geometry.halfRangeNm
    shiftsNm = sampleNm * velocity.fraction_at(sampleNm)
    blueShiftPx, centreShiftPx, redShiftPx = nm_shift_to_detector_px(shiftsNm, geometry.dispersionNmPerPx)
    return order_sky_correction(
        order=int(order),
        shiftPx=float(centreShiftPx),
        alongPx=(float((redShiftPx - blueShiftPx) / 2),),
        perOrderSlopePx=float(perOrderSlopePx),
        nLines=int(nLines),
        geometry=geometry,
        perOrderOffsetPx=float(perOrderOffsetPx),
        globalSeedLines=globalSeedLines,
        ownSeedLines=ownSeedLines,
        velocity=velocity,
    )


def _velocity_range(geometry: Mapping[int, order_geometry]) -> tuple[float, float]:
    """*the centre and half-range (nm) of the wavelengths that the orders of ``geometry`` cover*

    **Key Arguments:**

    - ``geometry`` -- ``{order: order_geometry}``

    **Return:**

    - ``(centreNm, halfRangeNm)`` -- the middle and half the width of the range
    """
    lowNm = min(g.centreNm - g.halfRangeNm for g in geometry.values())
    highNm = max(g.centreNm + g.halfRangeNm for g in geometry.values())
    return (highNm + lowNm) / 2, (highNm - lowNm) / 2


def _px_weights(lines: pd.DataFrame, geometry: Mapping[int, order_geometry]) -> np.ndarray:
    """*the factor that turns a line's offset in nm into detector motion (px) on its own order's signed pixel scale*

    **Key Arguments:**

    - ``lines`` -- the matched lines, with ``order`` and optionally ``pixelScaleNm``
    - ``geometry`` -- ``{order: order_geometry}``

    **Return:**

    - ``weights`` -- one factor (px/nm) per line
    """
    orders = lines["order"].to_numpy()
    if "pixelScaleNm" in lines.columns:
        scales = lines["pixelScaleNm"].to_numpy(dtype=float)
    else:
        scales = np.array([geometry[o].medianPixelScaleNm for o in orders])
    signs = np.array([np.sign(geometry[o].dispersionNmPerPx) for o in orders])
    return -signs / scales


def fit_velocity_model(
    lines: pd.DataFrame, geometry: Mapping[int, order_geometry], settings: sky_tuning_settings
) -> sky_refit_result:
    """*fit one velocity polynomial in wavelength to the matched sky lines of the orders in ``geometry``*

    A line at ``observedNm`` is ``catalogueNm - observedNm`` from where it belongs, which the model takes as
    ``observedNm * v(observedNm)``. The fit runs in px, each line's offset divided by its own pixel scale, so the
    clipping limit and the scatter limit are the same as for the pixel model, and a line weighs as its centroid
    precision does. Every order with a usable geometry gets a correction, an order with no lines taking the velocity
    at its wavelengths.

    **Key Arguments:**

    - ``lines`` -- one row per matched line: ``order``, ``catalogueNm``, ``observedNm`` (nm) and optionally
      ``pixelScaleNm`` at the line. Rows with a non-finite value or a non-positive pixel scale are dropped, and so are
      the rows of an order whose geometry is not usable
    - ``geometry`` -- ``{order: order_geometry}`` of every order to correct
    - ``settings`` -- the ``sky_tuning_settings``: ``velocityDeg`` and ``clipSigma`` are used

    **Return:**

    - ``result`` -- the ``sky_refit_result``, with ``velocity`` and ``coefficients`` of the velocity polynomial. Its
      ``fallbackReason`` is set, and its corrections are empty, when there are too few lines, the model is
      rank-deficient or the lines scatter more than ``MAX_GLOBAL_RMS_PX``

    **Raises:**

    - ``ValueError`` -- if a line belongs to an order that has no geometry

    **Usage:**

    ```python
    result = fit_velocity_model(matchedLines, geometry, read_sky_tuning_settings(None))
    ```
    """
    lines = lines.reset_index(drop=True)
    check_lines_have_geometry(lines["order"], geometry)
    geometry = {o: g for o, g in geometry.items() if is_usable_geometry(g)}
    lines = usable_lines(lines, geometry)
    if len(lines) < MIN_GLOBAL_LINES:
        return fallback_result(lines, f"{len(lines)} sky lines matched (min {MIN_GLOBAL_LINES})")

    centreNm, halfRangeNm = _velocity_range(geometry)
    observedNm = lines["observedNm"].to_numpy(dtype=float)
    position = (observedNm - centreNm) / halfRangeNm
    weights = _px_weights(lines, geometry)
    design = np.column_stack([weights * observedNm * position**k for k in range(settings.velocityDeg + 1)])
    residualPx = weights * (lines["catalogueNm"].to_numpy(dtype=float) - observedNm)

    fit = _fit_velocity_with_tilts(lines, design, residualPx, geometry, settings)
    if fit is None:
        return fallback_result(lines, "the velocity model is rank-deficient (too few distinct wavelengths)")
    rmsPx = _kept_rms_px(residualPx - fit.modelPx, fit.kept)
    clipFraction = float(1.0 - fit.kept.mean())
    if rmsPx > MAX_GLOBAL_RMS_PX:
        return fallback_result(lines, f"fit rms {rmsPx:0.2f} px (max {MAX_GLOBAL_RMS_PX})", rmsPx, clipFraction)

    velocity = sky_velocity(centreNm, halfRangeNm, tuple(float(coefficient) for coefficient in fit.coefficients))
    lines = lines.assign(residualPx=residualPx, modelPx=fit.modelPx, clipped=~fit.kept)
    keptCounts = lines.loc[~lines["clipped"], "order"].value_counts()
    tilts = _tilted_velocities(velocity, geometry, lines["order"].to_numpy(), weights * observedNm, fit)
    corrections = {
        int(order): velocity_correction(
            order,
            tilts[order].velocity if order in tilts else velocity,
            orderGeometry,
            nLines=int(keptCounts.get(order, 0)),
            perOrderOffsetPx=tilts[order].offsetPx if order in tilts else 0.0,
            perOrderSlopePx=tilts[order].slopePx if order in tilts else 0.0,
        )
        for order, orderGeometry in geometry.items()
    }
    return sky_refit_result(
        corrections, velocity.coefficients, int(fit.kept.sum()), rmsPx, clipFraction, lines, None, velocity
    )


class _velocity_fit(NamedTuple):
    """The shared velocity's coefficients, the lines kept, the model at each line (px) and each tilted order's terms."""

    coefficients: np.ndarray
    kept: np.ndarray
    modelPx: np.ndarray
    offsets: dict[int, order_offset]
    slopes: dict[int, float]


class _order_tilt(NamedTuple):
    """The velocity of one tilted order, and the offset and slope (px) that its own terms add to the shared one."""

    velocity: sky_velocity
    offsetPx: float
    slopePx: float


def _fit_velocity_with_tilts(
    lines: pd.DataFrame,
    design: np.ndarray,
    residualPx: np.ndarray,
    geometry: Mapping[int, order_geometry],
    settings: sky_tuning_settings,
) -> _velocity_fit | None:
    """*fit the shared velocity, and the offset and slope of each order from ``settings.ownTiltMinOrder`` up (DY-2502)*

    The pixel model's helpers do the work, in px, with its thresholds. The offsets and the velocity are fitted in turn
    (``_fit_with_offsets``), and each order with enough lines keeps the significant part of its offset. The slope of
    each order that spans enough of its range (``slope-min-lines``) is then fitted to what is left, and shrunk toward
    zero. The slope fits re-judge the lines of the tilted orders only, so no other order loses a line to them. With no
    tilted order in the frame the fit is the plain robust fit of the shared velocity.

    **Key Arguments:**

    - ``lines`` -- the usable matched lines, with a new index
    - ``design`` -- the design matrix of the shared velocity, one row per line
    - ``residualPx`` -- the offset of each line from its catalogue wavelength (px)
    - ``geometry`` -- ``{order: order_geometry}`` of the orders with a usable geometry
    - ``settings`` -- the ``sky_tuning_settings``

    **Return:**

    - ``fit`` -- the ``_velocity_fit``, or *None* if the design matrix is rank-deficient
    """
    orders = lines["order"].to_numpy()
    minOrder = settings.ownTiltMinOrder
    isTilted = np.zeros(len(lines), dtype=bool) if minOrder is None else orders >= minOrder
    if not isTilted.any():
        fit = robust_fit(design, residualPx, settings.clipSigma)
        return None if fit is None else _velocity_fit(fit[0], fit[1], design @ fit[0], {}, {})
    fit = _fit_with_offsets(design, residualPx, orders, settings.clipSigma, offsetOrders=set(orders[isTilted]))
    if fit is None:
        return None
    coefficients, kept, offsets = fit
    modelPx = design @ coefficients + _offsets_px(offsets, orders)
    centres = np.array([geometry[o].centreNm for o in orders[isTilted]])
    halves = np.array([geometry[o].halfRangeNm for o in orders[isTilted]])
    t = (lines.loc[isTilted, "observedNm"].to_numpy(dtype=float) - centres) / halves
    leftPx = (residualPx - modelPx)[isTilted]
    slopes, tiltedKept = _fit_order_slopes(lines[isTilted], t, leftPx, kept[isTilted], settings)
    kept = kept.copy()
    kept[isTilted] = tiltedKept
    modelPx = modelPx.copy()
    modelPx[isTilted] += np.array([slopes.get(o, 0.0) for o in orders[isTilted]]) * t
    return _velocity_fit(coefficients, kept, modelPx, offsets, slopes)


def _tilted_velocities(
    velocity: sky_velocity,
    geometry: Mapping[int, order_geometry],
    lineOrders: np.ndarray,
    weightedNm: np.ndarray,
    fit: _velocity_fit,
) -> dict[int, _order_tilt]:
    """*the velocity of each order that has its own offset or slope: the shared one plus the order's own terms*

    A line's offset in px is ``weight * wavelength * velocity``, so an order's offset and slope (px) divide by the mean
    of ``weight * wavelength`` over its lines, which carries the sign of the order's dispersion, to become a change of
    velocity. The slope is a change per unit position ``t`` along the order, ``t = a + b x`` in the ``x`` of the shared
    velocity, so it adds ``slope * a`` to the constant term and ``slope * b`` to the linear one.

    **Key Arguments:**

    - ``velocity`` -- the shared ``sky_velocity``
    - ``geometry`` -- ``{order: order_geometry}``
    - ``lineOrders`` -- the order of each fitted line
    - ``weightedNm`` -- each line's px per unit velocity (``weight * observedNm``)
    - ``fit`` -- the ``_velocity_fit``, whose ``offsets`` and ``slopes`` are used

    **Return:**

    - ``tilts`` -- ``{order: _order_tilt}``, empty when no order has an offset or slope
    """
    tilts = {}
    for order in set(fit.offsets) | set(fit.slopes):
        orderGeometry = geometry[order]
        pxPerVelocity = float(np.mean(weightedNm[lineOrders == order]))
        offsetPx = fit.offsets[order].valuePx if order in fit.offsets else 0.0
        slopePx = float(fit.slopes.get(order, 0.0))
        offsetShift, slopeShift = offsetPx / pxPerVelocity, slopePx / pxPerVelocity
        a = (velocity.centreNm - orderGeometry.centreNm) / orderGeometry.halfRangeNm
        b = velocity.halfRangeNm / orderGeometry.halfRangeNm
        coefficients = list(velocity.coefficients)
        coefficients[0] += offsetShift + slopeShift * a
        if slopeShift:
            coefficients += [0.0] * (2 - len(coefficients))
            coefficients[1] += slopeShift * b
        tilts[int(order)] = _order_tilt(
            sky_velocity(velocity.centreNm, velocity.halfRangeNm, tuple(coefficients)), offsetPx, slopePx
        )
    return tilts


def _fit_velocity_with_iterated_matching(
    orderLines: Mapping[int, nir_order_sky_lines],
    geometry: Mapping[int, order_geometry],
    seedPx: float,
    settings: sky_tuning_settings,
    iterations: int,
    ownSeedsPx: Mapping[int, float],
) -> sky_refit_result:
    """*match the lines of the velocity orders and fit their velocity, matching again about each fit*

    The first match moves the peaks of each order by the rigid seed, or by the order's own seed when that matches more
    of its lines (``seed_matches``). Every order then goes into the fit, with no exception for an order that matched
    few lines about its own seed: a line that the velocity does not follow is clipped. Each later match moves the peaks
    by the previous fit, which brings in the lines of an order that the rigid seed missed.

    **Key Arguments:**

    - ``orderLines`` -- ``{order: nir_order_sky_lines}`` of the velocity orders
    - ``geometry`` -- ``{order: order_geometry}`` of the velocity orders
    - ``seedPx`` -- the rigid detector shift (px) of the first match
    - ``settings`` -- the ``sky_tuning_settings``
    - ``iterations`` -- the number of match-and-fit rounds
    - ``ownSeedsPx`` -- ``{order: shift (px)}`` that each order measured for itself

    **Return:**

    - ``result`` -- the ``sky_refit_result`` of the last round, or of the first one that fell back
    """
    orderLines = {o: lines for o, lines in orderLines.items() if is_usable_geometry(geometry[o])}
    matches = seed_matches(orderLines, geometry, seedPx, ownSeedsPx)
    frames = [match.matched for match in matches.values()]
    result = None
    for _ in range(iterations):
        result = fit_velocity_model(
            pd.concat(frames, ignore_index=True) if frames else empty_lines(), geometry, settings
        )
        if result.fallbackReason is not None:
            return result
        frames = [match_order_lines(lines, result.corrections[order]) for order, lines in orderLines.items()]
    corrections = {
        order: replace(correction, globalSeedLines=matches[order].globalLines, ownSeedLines=matches[order].ownLines)
        if order in matches
        else correction
        for order, correction in result.corrections.items()
    }
    return replace(result, corrections=corrections)


def _kept_rms_px(scatterPx: np.ndarray, kept: np.ndarray) -> float:
    """*the rms (px) of the scatter of the kept lines*

    **Key Arguments:**

    - ``scatterPx`` -- the offset of each line from its model (px)
    - ``kept`` -- the boolean mask of the lines that were not clipped

    **Return:**

    - ``rmsPx`` -- the root mean square of the kept scatter
    """
    return float(np.sqrt(np.mean(scatterPx[kept] ** 2)))


def velocity_fit_rms_px(result: sky_refit_result) -> float | None:
    """*the rms (px) of the kept sky lines of the velocity orders about the velocity (DY-2360)*

    ``result.rmsPx`` of a joined result pools these lines with those of the own-correction orders, which the pixel model
    fitted. The uncertainty of a velocity order's shift is the scatter about the velocity that set it, so it is taken
    from the lines of the velocity orders alone, on each line's own pixel scale as ``rmsPx`` is.

    **Key Arguments:**

    - ``result`` -- the ``sky_refit_result`` of ``fit_nir_sky_corrections``

    **Return:**

    - ``rmsPx`` -- the rms (px), or *None* when no order took the velocity or none of its lines was kept

    **Usage:**

    ```python
    rmsPx = velocity_fit_rms_px(result)
    ```
    """
    velocityOrders = [o for o, correction in result.corrections.items() if correction.velocity is not None]
    lines = result.lines
    if not velocityOrders or not {"residualPx", "modelPx", "clipped"} <= set(lines.columns):
        return None
    isKept = lines["order"].isin(velocityOrders).to_numpy() & ~lines["clipped"].to_numpy(dtype=bool)
    if not isKept.any():
        return None
    rmsPx = _kept_rms_px((lines["residualPx"] - lines["modelPx"]).to_numpy(dtype=float), isKept)
    return rmsPx if math.isfinite(rmsPx) else None


def _joined_result(velocity: sky_refit_result, pixel: sky_refit_result, ownOrders: set[int]) -> sky_refit_result:
    """*the velocity result with the pixel corrections of ``ownOrders`` added, counting the lines of both fits*

    **Key Arguments:**

    - ``velocity`` -- the ``sky_refit_result`` of the velocity fit
    - ``pixel`` -- the ``sky_refit_result`` of the pixel fit
    - ``ownOrders`` -- the orders that keep their pixel correction

    **Return:**

    - ``result`` -- the joined ``sky_refit_result``
    """
    ownCorrections = {o: correction for o, correction in pixel.corrections.items() if o in ownOrders}
    ownLines = pixel.lines[pixel.lines["order"].isin(ownOrders)]
    lines = pd.concat([velocity.lines, ownLines], ignore_index=True)
    kept = ~lines["clipped"].to_numpy(dtype=bool)
    scatterPx = (lines["residualPx"] - lines["modelPx"]).to_numpy(dtype=float)
    return replace(
        velocity,
        corrections={**velocity.corrections, **ownCorrections},
        nLines=int(kept.sum()),
        rmsPx=_kept_rms_px(scatterPx, kept),
        clipFraction=float(1.0 - kept.mean()),
        lines=lines,
    )


def fit_nir_sky_corrections(
    orderLines: Mapping[int, nir_order_sky_lines],
    geometry: Mapping[int, order_geometry],
    seedPx: float | None,
    settings: sky_tuning_settings,
    iterations: int = MATCH_ITERATIONS,
    ownSeedsPx: Mapping[int, float] | None = None,
) -> sky_refit_result:
    """*match the sky lines and fit the NIR correction: one velocity, and pixel models for the own-correction orders*

    The orders named by ``settings.ownCorrectionOrders`` keep the correction of ``fit_with_iterated_matching``: the
    pixel model fitted to the lines of every order, with the order's own offset and slope, unchanged. Every other order
    gets the velocity polynomial that ``fit_velocity_model`` fits to the lines of those orders alone, so the same
    wavelength has the same correction in two overlapping orders.

    There are two fallbacks. When the pixel fit falls back, so does the whole correction, as it did before the velocity
    fit existed. When only the velocity fit falls back (too few lines, a rank-deficient model, too much scatter), every
    order takes the pixel correction, which is the result before the velocity fit existed, and the reason is in
    ``velocityFallbackReason``. The pixel fit runs up front when an own-correction order is in the frame, and only
    after a velocity fallback otherwise.

    **Key Arguments:**

    - ``orderLines`` -- ``{order: nir_order_sky_lines}`` of the orders that may contribute lines
    - ``geometry`` -- ``{order: order_geometry}`` of every order to correct
    - ``seedPx`` -- the rigid detector shift (px) of the first match, or *None* when no order could give one
    - ``settings`` -- the ``sky_tuning_settings``
    - ``iterations`` -- the number of match-and-fit rounds. Default ``MATCH_ITERATIONS``
    - ``ownSeedsPx`` -- ``{order: shift (px)}`` that each order measured for itself (``own_seeds_px``). Default *None*

    **Return:**

    - ``result`` -- the ``sky_refit_result``. Its ``velocity`` and ``coefficients`` are those of the velocity fit, its
      ``nLines``, ``rmsPx``, ``clipFraction`` and ``lines`` count the lines of both fits, and its corrections hold every
      order with a geometry. After a velocity-only fallback it is the pixel fit's result with ``velocity`` *None*

    **Raises:**

    - ``ValueError`` -- if an order with lines has no geometry

    **Usage:**

    ```python
    result = fit_nir_sky_corrections(orderLines, geometry, seedPx, settings, ownSeedsPx=ownSeedsPx)
    ```
    """
    if seedPx is None:
        return fallback_result(empty_lines(), "no order gave a seed shift")
    ownOrders = set(settings.ownCorrectionOrders) & set(geometry)
    ownSeedsPx = {} if ownSeedsPx is None else ownSeedsPx

    def pixel_fit() -> sky_refit_result:
        return nir_sky_refit.fit_with_iterated_matching(
            orderLines, geometry, seedPx, settings, iterations=iterations, ownSeedsPx=ownSeedsPx
        )

    pixel = pixel_fit() if ownOrders else None
    if pixel is not None and pixel.fallbackReason is not None:
        return pixel
    check_lines_have_geometry(orderLines, geometry)
    velocityGeometry = {o: g for o, g in geometry.items() if o not in ownOrders}
    velocityLines = {o: lines for o, lines in orderLines.items() if o in velocityGeometry}
    velocity = _fit_velocity_with_iterated_matching(
        velocityLines, velocityGeometry, seedPx, settings, iterations, ownSeedsPx
    )
    if velocity.fallbackReason is None:
        return velocity if pixel is None else _joined_result(velocity, pixel, ownOrders)
    return replace(pixel if pixel is not None else pixel_fit(), velocityFallbackReason=velocity.fallbackReason)
