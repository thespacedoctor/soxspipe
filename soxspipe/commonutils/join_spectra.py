#!/usr/bin/env python
"""
*Join the UV-VIS and the NIR merged spectrum of one observation into one spectrum*

Both arms keep their own fixed log-wavelength grid (see ``log_wavelength_grid``). The join scales the NIR flux to the
UV-VIS flux and cuts the two arms at one wavelength: UV-VIS bins below the cut, NIR bins above it. The cut sits on a NIR
bin edge, so no bin takes flux from both arms, and nothing is resampled. The scale factor is not put into ``ERR``, so
``ERR`` stays statistical only.

The module holds no recipe state and writes no header: every function takes and returns numbers, arrays and tables. A
recipe reads the settings, picks the arms (``plan_join``), joins them (``join_spectra``), logs the warnings and writes
the ``QC NIR SCALE`` and ``QC NIR SCALE ERR`` keywords from the result.

:Author:
    David Young

:Date Created:
    November 30, 2026
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd

from soxspipe.commonutils.join_settings import join_settings
from soxspipe.commonutils.log_wavelength_grid import SPEED_OF_LIGHT_KMS, grid_wavelength, snap_to_edge_index
from soxspipe.commonutils.phase3 import FLUXCAL_ABSOLUTE
from soxspipe.commonutils.qual_bits import QUAL_COLUMN
from soxspipe.commonutils.spectrum_columns import (
    BACKGROUND_COLUMN,
    ERR_COLUMN,
    ERR_COUNTS_COLUMN,
    FLUX_COLUMN,
)

WAVE_COLUMN = "WAVE"
FLUX_COUNTS_COLUMN = "FLUX_COUNTS"
EXPOSURE_COLUMN = "EXPOSURE"
# THE COLUMNS EACH ARM NEEDS TO BE JOINED
REQUIRED_COLUMNS = (WAVE_COLUMN, FLUX_COLUMN, ERR_COLUMN, QUAL_COLUMN, FLUX_COUNTS_COLUMN, ERR_COUNTS_COLUMN)
# THE RELATIVE ROUNDING NOISE TOLERATED WHEN A BIN EDGE IS COMPARED WITH THE CUT, WHICH IS ITSELF A BIN EDGE
EDGE_TOLERANCE = 1.0e-12
# THE FACTOR THAT TURNS A MEDIAN ABSOLUTE DEVIATION INTO A STANDARD DEVIATION OF NORMAL DATA
MAD_TO_SIGMA = 1.4826


# THE NAMES OF THE ARMS AND THE KINDS OF PRODUCT A JOIN PLAN CAN GIVE
VIS_ARM = "VIS"
NIR_ARM = "NIR"
JOINED = "JOINED"
SINGLE_ARM = "SINGLE_ARM"
NO_PRODUCT = "NO_PRODUCT"


class JoinError(ValueError):
    """*the arms cannot be joined: the recipe fails the join and writes no joined spectrum*"""


@dataclass(frozen=True)
class nir_scale:
    """*the factor that scales the NIR flux to the UV-VIS flux*

    **Key Arguments:**

    - ``value`` -- the factor: the UV-VIS median flux over the NIR median flux in the windows
    - ``error`` -- the standard error of the factor, from the MAD-based standard error of each median. It is a QC
      value only and does not enter ``ERR``
    - ``visBinCount`` -- the number of UV-VIS bins the factor was measured from
    - ``nirBinCount`` -- the number of NIR bins the factor was measured from
    """

    value: float
    error: float
    visBinCount: int
    nirBinCount: int


def _in_ranges(wavelength: np.ndarray, ranges: Sequence[tuple[float, float]]) -> np.ndarray:
    """*flag the wavelengths that lie inside any of the ranges, limits included*

    **Key Arguments:**

    - ``wavelength`` -- the wavelengths (nm)
    - ``ranges`` -- the ``(lower, upper)`` ranges (nm)

    **Return:**

    - ``isInside`` -- boolean array, *True* where a wavelength is inside a range
    """
    isInside = np.zeros(wavelength.shape, dtype=bool)
    for lower, upper in ranges:
        isInside |= (wavelength >= lower) & (wavelength <= upper)
    return isInside


def _clip(values: np.ndarray, sigma: float, iterations: int) -> np.ndarray:
    """*sigma-clip values about their median, using the median absolute deviation as the spread*

    **Key Arguments:**

    - ``values`` -- the values to clip
    - ``sigma`` -- the limit in robust standard deviations
    - ``iterations`` -- the largest number of passes

    **Return:**

    - ``kept`` -- the values that the clip kept
    """
    kept = values
    for _ in range(iterations):
        centre = np.median(kept)
        spread = MAD_TO_SIGMA * np.median(np.abs(kept - centre))
        isKept = np.abs(kept - centre) <= sigma * spread
        if spread == 0 or isKept.all():
            break
        kept = kept[isKept]
    return kept


def _window_flux(spectrum: Any, arm: str, settings: join_settings) -> np.ndarray:
    """*the clipped flux of the good bins of an arm in the scale windows*

    A bin is good when its ``QUAL`` is 0 (this leaves out the bins with bit 1, which hold flux 0), its flux is finite,
    and it lies in no telluric region.

    **Key Arguments:**

    - ``spectrum`` -- the flux-calibrated merged spectrum of the arm
    - ``arm`` -- the name of the arm, for the error message
    - ``settings`` -- the ``join_settings``

    **Return:**

    - ``flux`` -- the flux of the bins that the clip kept

    **Raises:**

    - ``JoinError`` -- if the arm has fewer bins than ``minBins`` in the windows
    """
    wave = np.asarray(spectrum[WAVE_COLUMN], dtype=float)
    flux = np.asarray(spectrum[FLUX_COLUMN], dtype=float)
    qual = np.asarray(spectrum[QUAL_COLUMN], dtype=np.int64)
    isGood = _in_ranges(wave, settings.scaleWindowsNm) & ~_in_ranges(wave, settings.telluricRegionsNm)
    isGood &= (qual == 0) & np.isfinite(flux)
    if isGood.sum() < settings.minBins:
        raise JoinError(
            f"The {arm} arm has {int(isGood.sum())} good bins in the scale windows, and the join needs "
            f"{settings.minBins}, so the NIR scale factor cannot be measured."
        )
    return _clip(flux[isGood], settings.clipSigma, settings.clipIterations)


def _median_with_error(values: np.ndarray, arm: str) -> tuple[float, float]:
    """*the median of clipped flux and its MAD-based standard error*

    **Key Arguments:**

    - ``values`` -- the clipped flux
    - ``arm`` -- the name of the arm, for the error message

    **Return:**

    - ``median``, ``error`` -- the median and its standard error

    **Raises:**

    - ``JoinError`` -- if the median is not positive
    """
    median = float(np.median(values))
    if not median > 0:
        raise JoinError(f"The {arm} median flux in the scale windows is {median:0.4g}. It needs to be positive.")
    return median, MAD_TO_SIGMA * float(np.median(np.abs(values - median))) / np.sqrt(values.size)


def measure_nir_scale(visSpectrum: Any, nirSpectrum: Any, settings: join_settings) -> nir_scale:
    """*measure the factor that scales the NIR flux to the UV-VIS flux*

    The factor is the ratio of the two clipped medians of ``FLUX`` over the scale windows. The arms sit on their own
    grids, so there is no bin-by-bin ratio. The whole of each arm is read, also the bins above the cut.

    **Key Arguments:**

    - ``visSpectrum`` -- the flux-calibrated UV-VIS merged spectrum, with ``WAVE``, ``FLUX`` and ``QUAL``
    - ``nirSpectrum`` -- the flux-calibrated NIR merged spectrum
    - ``settings`` -- the ``join_settings``

    **Return:**

    - ``scale`` -- the ``nir_scale``

    **Raises:**

    - ``JoinError`` -- if an arm has too few good bins in the windows, or a median flux that is not positive
    """
    visFlux = _window_flux(visSpectrum, "UV-VIS", settings)
    nirFlux = _window_flux(nirSpectrum, "NIR", settings)
    visMedian, visError = _median_with_error(visFlux, "UV-VIS")
    nirMedian, nirError = _median_with_error(nirFlux, "NIR")
    value = visMedian / nirMedian
    error = value * float(np.hypot(visError / visMedian, nirError / nirMedian))
    return nir_scale(value=value, error=error, visBinCount=visFlux.size, nirBinCount=nirFlux.size)


@dataclass(frozen=True)
class arm_spectrum:
    """*the merged spectrum of one arm, with what the join needs to know about it*

    **Key Arguments:**

    - ``spectrum`` -- the flux-calibrated merged spectrum (data frame or table) with the columns ``WAVE``, ``FLUX``,
      ``ERR``, ``QUAL``, ``FLUX_COUNTS`` and ``ERR_COUNTS``, and ``BGFLUX`` for a stare spectrum
    - ``stepKms`` -- the step of the log-wavelength grid of the arm (km/s)
    - ``exposureS`` -- the on-target exposure time behind the arm's spectrum (s): the ``EXPTIME`` of the arm
    - ``fluxCal`` -- the ``FLUXCAL`` value of the arm, ``ABSOLUTE`` or ``UNCALIBRATED``
    """

    spectrum: Any
    stepKms: float
    exposureS: float
    fluxCal: str = FLUXCAL_ABSOLUTE


@dataclass(frozen=True)
class joined_spectrum:
    """*the UV-VIS and NIR spectrum joined into one*

    **Key Arguments:**

    - ``table`` -- a data frame of plain float columns, ``WAVE``, ``FLUX``, ``ERR``, ``QUAL``, ``BGFLUX`` (when both
      arms have it), ``FLUX_COUNTS``, ``ERR_COUNTS`` and ``EXPOSURE``. The UV-VIS bins come first
    - ``scale`` -- the ``nir_scale`` that the NIR ``FLUX``, ``ERR`` and ``BGFLUX`` were multiplied by. Record
      ``scale.value`` and ``scale.error`` as ``QC NIR SCALE`` and ``QC NIR SCALE ERR``
    - ``cutWavelengthNm`` -- the wavelength of the cut after it was snapped to a NIR bin edge (nm)
    - ``warnings`` -- the warnings the recipe logs, as text. It holds one when the scale is outside the acceptable range
    """

    table: Any
    scale: nir_scale
    cutWavelengthNm: float
    warnings: tuple[str, ...]


def _check_arm(arm: arm_spectrum, name: str) -> None:
    """*check that an arm can be joined*

    **Key Arguments:**

    - ``arm`` -- the ``arm_spectrum``
    - ``name`` -- the name of the arm, for the error message

    **Raises:**

    - ``JoinError`` -- if the arm is not ``ABSOLUTE``, has no positive finite exposure time, lacks a column, or has a
      ``WAVE`` that is not finite and strictly rising
    """
    if arm.fluxCal != FLUXCAL_ABSOLUTE:
        raise JoinError(f"The {name} arm is {arm.fluxCal}, and only ABSOLUTE arms are joined.")
    if not (np.isfinite(arm.exposureS) and arm.exposureS > 0):
        raise JoinError(f"The {name} arm needs a positive exposure time, found {arm.exposureS!r} s.")
    missing = [column for column in REQUIRED_COLUMNS if column not in arm.spectrum.columns]
    if missing:
        raise JoinError(f"The {name} spectrum lacks the column(s) {', '.join(missing)}.")
    wave = np.asarray(arm.spectrum[WAVE_COLUMN], dtype=float)
    if not (np.isfinite(wave).all() and (np.diff(wave) > 0).all()):
        raise JoinError(f"The wavelength of the {name} spectrum needs to be finite and strictly rising.")


def _bin_range(arm: arm_spectrum, cutNm: float, isNir: bool, name: str) -> np.ndarray:
    """*flag the bins of an arm that lie on its side of the cut*

    A UV-VIS bin is kept when its upper edge is at or below the cut, a NIR bin when its lower edge is at or above it.

    **Key Arguments:**

    - ``arm`` -- the ``arm_spectrum``
    - ``cutNm`` -- the wavelength of the cut (nm)
    - ``isNir`` -- *True* for the NIR arm
    - ``name`` -- the name of the arm, for the error message

    **Return:**

    - ``isKept`` -- boolean array, *True* for each bin to keep

    **Raises:**

    - ``JoinError`` -- if no bin is on the arm's side of the cut
    """
    wave = np.asarray(arm.spectrum[WAVE_COLUMN], dtype=float)
    halfStep = np.exp(0.5 * arm.stepKms / SPEED_OF_LIGHT_KMS)
    if isNir:
        isKept = wave / halfStep >= cutNm * (1 - EDGE_TOLERANCE)
    else:
        isKept = wave * halfStep <= cutNm * (1 + EDGE_TOLERANCE)
    if not isKept.any():
        raise JoinError(f"The {name} spectrum has no bin {'above' if isNir else 'below'} the cut at {cutNm:0.2f} nm.")
    return isKept


def _joined_columns(
    vis: arm_spectrum, nir: arm_spectrum, isVisKept: np.ndarray, isNirKept: np.ndarray, factor: float
) -> dict[str, np.ndarray]:
    """*build the columns of the joined table*

    **Key Arguments:**

    - ``vis`` -- the UV-VIS ``arm_spectrum``
    - ``nir`` -- the NIR ``arm_spectrum``
    - ``isVisKept`` -- the UV-VIS bins on the UV-VIS side of the cut
    - ``isNirKept`` -- the NIR bins on the NIR side of the cut
    - ``factor`` -- the NIR scale factor

    **Return:**

    - ``columns`` -- the columns by name, in the order of the joined table
    """
    hasBackground = BACKGROUND_COLUMN in vis.spectrum.columns and BACKGROUND_COLUMN in nir.spectrum.columns
    scaled = {FLUX_COLUMN, ERR_COLUMN, BACKGROUND_COLUMN}
    names = [WAVE_COLUMN, FLUX_COLUMN, ERR_COLUMN, QUAL_COLUMN]
    names += [BACKGROUND_COLUMN] if hasBackground else []
    names += [FLUX_COUNTS_COLUMN, ERR_COUNTS_COLUMN]
    columns = {}
    for name in names:
        visValues = np.asarray(vis.spectrum[name], dtype=np.int32 if name == QUAL_COLUMN else float)[isVisKept]
        nirValues = np.asarray(nir.spectrum[name], dtype=visValues.dtype)[isNirKept]
        columns[name] = np.concatenate([visValues, nirValues * factor if name in scaled else nirValues])
    columns[EXPOSURE_COLUMN] = np.concatenate(
        [np.full(isVisKept.sum(), vis.exposureS), np.full(isNirKept.sum(), nir.exposureS)]
    )
    return columns


def _scale_warnings(scale: nir_scale, settings: join_settings) -> tuple[str, ...]:
    """*the warnings for a NIR scale factor outside the acceptable range*

    **Key Arguments:**

    - ``scale`` -- the ``nir_scale``
    - ``settings`` -- the ``join_settings``

    **Return:**

    - ``warnings`` -- one text, or none when the factor is inside the range
    """
    lower, upper = settings.acceptableScaleRange
    if lower <= scale.value <= upper:
        return ()
    return (
        f"The NIR scale factor {scale.value:0.3f} is outside the acceptable range {lower} to {upper}. It is applied "
        "anyway. Please check the slit loss and the flux calibration of both arms.",
    )


def join_spectra(visArm: arm_spectrum, nirArm: arm_spectrum, settings: join_settings) -> joined_spectrum:
    """*join the UV-VIS and the NIR merged spectrum into one spectrum*

    The NIR ``FLUX``, ``ERR`` and ``BGFLUX`` are multiplied by the scale factor (``measure_nir_scale``), which is not
    put into the counts. The cut is at ``joinWavelengthNm`` snapped to the nearest NIR bin edge. The UV-VIS bins that
    end at or below it and the NIR bins that start at or above it make the spectrum, each on its own grid. A bin with
    no data (``QUAL`` bit 1) keeps flux 0 and error 0 through the scale. ``EXPOSURE`` is the exposure time of the arm
    that a bin comes from. The inputs are not changed.

    **Key Arguments:**

    - ``visArm`` -- the UV-VIS ``arm_spectrum``
    - ``nirArm`` -- the NIR ``arm_spectrum``
    - ``settings`` -- the ``join_settings``

    **Return:**

    - ``joined`` -- the ``joined_spectrum``

    **Raises:**

    - ``JoinError`` -- if an arm is not ``ABSOLUTE``, lacks a column or an exposure time, has a wavelength that does not
      rise, or has no bin on its side of the cut, or if the scale factor cannot be measured
    """
    _check_arm(visArm, "UV-VIS")
    _check_arm(nirArm, "NIR")
    scale = measure_nir_scale(visArm.spectrum, nirArm.spectrum, settings)
    edgeIndex = snap_to_edge_index(settings.joinWavelengthNm, nirArm.stepKms)
    cutNm = float(grid_wavelength(edgeIndex - 0.5, nirArm.stepKms))
    isVisKept = _bin_range(visArm, cutNm, False, "UV-VIS")
    isNirKept = _bin_range(nirArm, cutNm, True, "NIR")
    columns = _joined_columns(visArm, nirArm, isVisKept, isNirKept, scale.value)
    table = pd.DataFrame()
    for name, values in columns.items():
        table[name] = values
    return joined_spectrum(table=table, scale=scale, cutWavelengthNm=cutNm, warnings=_scale_warnings(scale, settings))


@dataclass(frozen=True)
class join_plan:
    """*the products that the arms of one observation give*

    **Key Arguments:**

    - ``kind`` -- ``JOINED`` (one joined product from both arms), ``SINGLE_ARM`` (one product for each arm in
      ``arms``, no join) or ``NO_PRODUCT`` (no good arm)
    - ``arms`` -- the names of the arms that give a product: ``("VIS", "NIR")`` for a join, and the arms with a
      single-arm product otherwise
    - ``warnings`` -- the warnings the recipe logs, as text
    """

    kind: str
    arms: tuple[str, ...]
    warnings: tuple[str, ...] = ()


def plan_join(visArm: arm_spectrum | None, nirArm: arm_spectrum | None) -> join_plan:
    """*decide which products the arms of one observation give*

    A failed or missing arm is *None*. Two ``ABSOLUTE`` arms are joined. An ``UNCALIBRATED`` arm next to an
    ``ABSOLUTE`` arm is treated as failed, so the joined file never mixes units. Two ``UNCALIBRATED`` arms each give a
    single-arm product and no join.

    **Key Arguments:**

    - ``visArm`` -- the UV-VIS ``arm_spectrum``, or *None* when the arm failed or has no spectrum
    - ``nirArm`` -- the NIR ``arm_spectrum``, or *None*

    **Return:**

    - ``plan`` -- the ``join_plan``
    """
    arms = {name: arm for name, arm in ((VIS_ARM, visArm), (NIR_ARM, nirArm)) if arm is not None}
    isAbsolute = {name: arm.fluxCal == FLUXCAL_ABSOLUTE for name, arm in arms.items()}
    if len(arms) == 2 and all(isAbsolute.values()):
        return join_plan(JOINED, (VIS_ARM, NIR_ARM))
    if len(arms) == 2 and any(isAbsolute.values()):
        dropped = next(name for name, isGood in isAbsolute.items() if not isGood)
        kept = next(name for name, isGood in isAbsolute.items() if isGood)
        warning = (
            f"The {dropped} arm is UNCALIBRATED and the {kept} arm is ABSOLUTE, so the {dropped} arm is treated as "
            f"failed and only the {kept} spectrum is a product."
        )
        return join_plan(SINGLE_ARM, (kept,), (warning,))
    return join_plan(SINGLE_ARM if arms else NO_PRODUCT, tuple(arms))
