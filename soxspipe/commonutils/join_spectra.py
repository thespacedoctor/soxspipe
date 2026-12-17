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
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils.join_settings import join_settings
from soxspipe.commonutils.log_wavelength_grid import bin_edges, covered_bin_range, grid_index, snap_to_edge_index
from soxspipe.commonutils.phase3 import FLUXCAL_ABSOLUTE
from soxspipe.commonutils.qual_bits import QUAL_COLUMN
from soxspipe.commonutils.spectrum_columns import (
    BACKGROUND_COLUMN,
    BACKGROUND_COUNTS_COLUMN,
    ERR_COLUMN,
    ERR_COUNTS_COLUMN,
    EXPOSURE_COLUMN,
    FLUX_BOXCAR_COLUMN,
    FLUX_COLUMN,
    FLUX_COUNTS_COLUMN,
    WAVE_COLUMN,
)

if TYPE_CHECKING:
    import numpy as np

# THE COLUMNS EACH ARM NEEDS TO BE JOINED
REQUIRED_COLUMNS = (WAVE_COLUMN, FLUX_COLUMN, ERR_COLUMN, QUAL_COLUMN, FLUX_COUNTS_COLUMN, ERR_COUNTS_COLUMN)

# THE COLUMNS THAT ARE JOINED ONLY WHEN BOTH ARMS HAVE THEM
OPTIONAL_COLUMNS = (BACKGROUND_COLUMN, FLUX_BOXCAR_COLUMN, BACKGROUND_COUNTS_COLUMN)

# THE COLUMNS THE NIR SCALE IS APPLIED TO. THE COUNTS ARE ON THE BASIS OF FLUX_COUNTS, SO THEY ARE NOT SCALED (DY-2787)
SCALED_COLUMNS = (FLUX_COLUMN, ERR_COLUMN, BACKGROUND_COLUMN, FLUX_BOXCAR_COLUMN)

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


@dataclass(frozen=True)
class arm_spectrum:
    """*the merged spectrum of one arm, with what the join needs to know about it*

    **Key Arguments:**

    - ``spectrum`` -- the flux-calibrated merged spectrum (data frame or table) with the columns ``WAVE``, ``FLUX``,
      ``ERR``, ``QUAL``, ``FLUX_COUNTS`` and ``ERR_COUNTS``, and ``BGFLUX`` and ``BGFLUX_COUNTS`` for a stare spectrum
      and ``FLUX_BOXCAR`` for a spectrum from the robust boxcar extraction (DY-1339)
    - ``arm`` -- the name of the arm, ``VIS`` or ``NIR``. Any other name raises a ``JoinError``
    - ``stepKms`` -- the step of the log-wavelength grid of the arm (km/s)
    - ``exposureS`` -- the on-target exposure time behind the arm's spectrum (s): the ``EXPTIME`` of the arm
    - ``fluxCal`` -- the ``FLUXCAL`` value of the arm, ``ABSOLUTE`` or ``UNCALIBRATED``
    """

    spectrum: Any
    arm: str
    stepKms: float
    exposureS: float
    fluxCal: str = FLUXCAL_ABSOLUTE

    def __post_init__(self) -> None:
        """*refuse an arm name that is not* ``VIS`` *or* ``NIR``"""
        if self.arm not in (VIS_ARM, NIR_ARM):
            raise JoinError(f"The arm of a spectrum needs to be '{VIS_ARM}' or '{NIR_ARM}', found {self.arm!r}.")


def _in_ranges(wavelength: np.ndarray, ranges: Sequence[tuple[float, float]]) -> np.ndarray:
    """*flag the wavelengths that lie inside any of the ranges, limits included*

    **Key Arguments:**

    - ``wavelength`` -- the wavelengths (nm)
    - ``ranges`` -- the ``(lower, upper)`` ranges (nm)

    **Return:**

    - ``isInside`` -- boolean array, *True* where a wavelength is inside a range
    """
    import numpy as np

    isInside = np.zeros(wavelength.shape, dtype=bool)
    for lower, upper in ranges:
        isInside |= (wavelength >= lower) & (wavelength <= upper)
    return isInside


def _check_roles(visArm: arm_spectrum, nirArm: arm_spectrum) -> None:
    """*check that the first arm is the VIS arm and the second the NIR arm*

    **Key Arguments:**

    - ``visArm`` -- the arm given as the UV-VIS arm
    - ``nirArm`` -- the arm given as the NIR arm

    **Raises:**

    - ``JoinError`` -- if the arms are not ``VIS`` then ``NIR``
    """
    for arm, role in ((visArm, VIS_ARM), (nirArm, NIR_ARM)):
        if arm.arm != role:
            raise JoinError(f"The {role} argument needs a '{role}' arm spectrum, found a '{arm.arm}' arm spectrum.")


def _window_flux(arm: arm_spectrum, settings: join_settings) -> np.ndarray:
    """*the clipped flux of the good bins of an arm in the scale windows*

    A bin is good when its ``QUAL`` is 0 (this leaves out the bins with ``QUAL_NO_DATA``, which hold flux 0), its flux
    is finite, and it lies in no telluric region. The flux is sigma-clipped about its median with the MAD-based standard
    deviation.

    **Key Arguments:**

    - ``arm`` -- the ``arm_spectrum``
    - ``settings`` -- the ``join_settings``

    **Return:**

    - ``flux`` -- the flux of the bins that the clip kept, in float64

    **Raises:**

    - ``JoinError`` -- if the arm has fewer bins than ``minBins`` in the windows
    """
    import numpy as np
    from astropy.stats import mad_std, sigma_clip

    wave = np.asarray(arm.spectrum[WAVE_COLUMN], dtype=np.float64)
    flux = np.asarray(arm.spectrum[FLUX_COLUMN], dtype=np.float64)
    qual = np.asarray(arm.spectrum[QUAL_COLUMN], dtype=np.int64)
    isGood = _in_ranges(wave, settings.scaleWindowsNm) & ~_in_ranges(wave, settings.telluricRegionsNm)
    isGood &= (qual == 0) & np.isfinite(flux)
    if isGood.sum() < settings.minBins:
        raise JoinError(
            f"The {arm.arm} arm has {int(isGood.sum())} good bins in the scale windows, and the join needs "
            f"{settings.minBins}, so the NIR scale factor cannot be measured."
        )
    # ASTROPY CLIPS ONCE EVEN FOR maxiters=0, AND KEEPS ONLY THE MEDIAN VALUE WHEN THE MAD IS 0. IN BOTH CASES NO CLIP
    # IS THE WANTED RESULT, SO IT IS ASKED FOR EXPLICITLY
    if settings.clipIterations == 0 or mad_std(flux[isGood]) == 0:
        return flux[isGood]
    clipped = sigma_clip(
        flux[isGood],
        sigma=settings.clipSigma,
        maxiters=settings.clipIterations,
        cenfunc="median",
        stdfunc="mad_std",
    )
    return np.asarray(clipped.compressed(), dtype=np.float64)


def _median_with_error(values: np.ndarray, armName: str) -> tuple[float, float]:
    """*the median of clipped flux and its MAD-based standard error*

    **Key Arguments:**

    - ``values`` -- the clipped flux
    - ``armName`` -- the name of the arm, for the error message

    **Return:**

    - ``median``, ``error`` -- the median and its standard error

    **Raises:**

    - ``JoinError`` -- if the median is not positive
    """
    import numpy as np
    from astropy.stats import mad_std

    median = float(np.median(values))
    if not median > 0:
        raise JoinError(f"The {armName} median flux in the scale windows is {median:0.4g}. It needs to be positive.")
    return median, float(mad_std(values)) / np.sqrt(values.size)


def measure_nir_scale(visArm: arm_spectrum, nirArm: arm_spectrum, settings: join_settings) -> nir_scale:
    """*measure the factor that scales the NIR flux to the UV-VIS flux*

    The factor is the ratio of the two clipped medians of ``FLUX`` over the scale windows. The arms sit on their own
    grids, so there is no bin-by-bin ratio. The whole of each arm is read, also the bins above the cut.

    **Key Arguments:**

    - ``visArm`` -- the UV-VIS ``arm_spectrum``, flux calibrated, with ``WAVE``, ``FLUX`` and ``QUAL``
    - ``nirArm`` -- the NIR ``arm_spectrum``
    - ``settings`` -- the ``join_settings``

    **Return:**

    - ``scale`` -- the ``nir_scale``

    **Raises:**

    - ``JoinError`` -- if the arms are not a ``VIS`` arm then a ``NIR`` arm, an arm has too few good bins in the
      windows, or a median flux is not positive

    **Usage:**

    ```python
    from soxspipe.commonutils.join_spectra import arm_spectrum, measure_nir_scale

    scale = measure_nir_scale(
        arm_spectrum(visSpectrum, "VIS", 17.83, 1800.0), arm_spectrum(nirSpectrum, "NIR", 13.16, 900.0), joinSettings
    )
    print(scale.value, scale.error)
    ```
    """
    import numpy as np

    _check_roles(visArm, nirArm)
    visFlux = _window_flux(visArm, settings)
    nirFlux = _window_flux(nirArm, settings)
    visMedian, visError = _median_with_error(visFlux, visArm.arm)
    nirMedian, nirError = _median_with_error(nirFlux, nirArm.arm)
    value = visMedian / nirMedian
    error = value * float(np.hypot(visError / visMedian, nirError / nirMedian))
    return nir_scale(value=value, error=error, visBinCount=visFlux.size, nirBinCount=nirFlux.size)


@dataclass(frozen=True)
class joined_spectrum:
    """*the UV-VIS and NIR spectrum joined into one*

    **Key Arguments:**

    - ``table`` -- a data frame of plain float columns, ``WAVE``, ``FLUX``, ``ERR``, ``QUAL``, ``BGFLUX`` (when both
      arms have it), ``FLUX_COUNTS``, ``ERR_COUNTS``, ``EXPOSURE``, then ``FLUX_BOXCAR`` and, last, ``BGFLUX_COUNTS``
      (each when both arms have it). The UV-VIS bins come first
    - ``scale`` -- the ``nir_scale`` that the NIR ``FLUX``, ``ERR``, ``BGFLUX`` and ``FLUX_BOXCAR`` were multiplied by,
      and not ``BGFLUX_COUNTS``.
      Record ``scale.value`` and ``scale.error`` as ``QC NIR SCALE`` and ``QC NIR SCALE ERR``
    - ``cutWavelengthNm`` -- the wavelength of the cut after it was snapped to a NIR bin edge (nm)
    - ``warnings`` -- the warnings the recipe logs, as text. It holds one when the scale is outside the acceptable range
    """

    table: Any
    scale: nir_scale
    cutWavelengthNm: float
    warnings: tuple[str, ...]


def _check_arm(arm: arm_spectrum) -> None:
    """*check that an arm can be joined*

    **Key Arguments:**

    - ``arm`` -- the ``arm_spectrum``

    **Raises:**

    - ``JoinError`` -- if the arm is not ``ABSOLUTE``, has no positive finite exposure time, lacks a column, or has a
      ``WAVE`` that is not finite, positive and strictly rising
    """
    import numpy as np

    if arm.fluxCal != FLUXCAL_ABSOLUTE:
        raise JoinError(f"The {arm.arm} arm is {arm.fluxCal}, and only ABSOLUTE arms are joined.")
    if not (np.isfinite(arm.exposureS) and arm.exposureS > 0):
        raise JoinError(f"The {arm.arm} arm needs a positive exposure time, found {arm.exposureS!r} s.")
    missing = [column for column in REQUIRED_COLUMNS if column not in arm.spectrum.columns]
    if missing:
        raise JoinError(f"The {arm.arm} spectrum lacks the column(s) {', '.join(missing)}.")
    wave = np.asarray(arm.spectrum[WAVE_COLUMN], dtype=np.float64)
    if not (np.isfinite(wave).all() and (wave > 0).all() and (np.diff(wave) > 0).all()):
        raise JoinError(f"The wavelength of the {arm.arm} spectrum needs to be finite, positive and strictly rising.")


def _bin_range(arm: arm_spectrum, cutNm: float) -> np.ndarray:
    """*flag the bins of an arm that lie on its side of the cut*

    A UV-VIS bin is kept when it lies wholly below the cut, a NIR bin when it lies wholly above it. The edge indices
    come from ``covered_bin_range``.

    **Key Arguments:**

    - ``arm`` -- the ``arm_spectrum``
    - ``cutNm`` -- the wavelength of the cut (nm)

    **Return:**

    - ``isKept`` -- boolean array, *True* for each bin to keep

    **Raises:**

    - ``JoinError`` -- if no bin is on the arm's side of the cut
    """
    import numpy as np

    wave = np.asarray(arm.spectrum[WAVE_COLUMN], dtype=np.float64)
    index = grid_index(wave, arm.stepKms)
    isNir = arm.arm == NIR_ARM
    if isNir:
        firstIndex, _ = covered_bin_range(cutNm, max(cutNm, wave.max()), arm.stepKms)
        isKept = index >= firstIndex
    else:
        _, lastIndex = covered_bin_range(min(cutNm, wave.min()), cutNm, arm.stepKms)
        isKept = index <= lastIndex
    if not isKept.any():
        raise JoinError(
            f"The {arm.arm} spectrum has no bin {'above' if isNir else 'below'} the cut at {cutNm:0.2f} nm."
        )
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
    import numpy as np

    shared = {name for name in OPTIONAL_COLUMNS if name in vis.spectrum.columns and name in nir.spectrum.columns}
    names = [WAVE_COLUMN, FLUX_COLUMN, ERR_COLUMN, QUAL_COLUMN]
    names += [BACKGROUND_COLUMN] if BACKGROUND_COLUMN in shared else []
    names += [FLUX_COUNTS_COLUMN, ERR_COUNTS_COLUMN]
    columns = {}

    def add(name: str) -> None:
        visValues = np.asarray(vis.spectrum[name], dtype=np.int32 if name == QUAL_COLUMN else float)[isVisKept]
        nirValues = np.asarray(nir.spectrum[name], dtype=visValues.dtype)[isNirKept]
        columns[name] = np.concatenate([visValues, nirValues * factor if name in SCALED_COLUMNS else nirValues])

    for name in names:
        add(name)
    columns[EXPOSURE_COLUMN] = np.concatenate(
        [np.full(isVisKept.sum(), vis.exposureS), np.full(isNirKept.sum(), nir.exposureS)]
    )
    # THE ROBUST BOXCAR FLUX COMES AFTER EVERY OLDER COLUMN, SO THEY KEEP THEIR PLACES (DY-1339)
    if FLUX_BOXCAR_COLUMN in shared:
        add(FLUX_BOXCAR_COLUMN)
    # THE SKY COUNTS COME LAST OF ALL, AND THE NIR SCALE IS NOT APPLIED TO THEM (DY-2787)
    if BACKGROUND_COUNTS_COLUMN in shared:
        add(BACKGROUND_COUNTS_COLUMN)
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

    The NIR ``FLUX``, ``ERR``, ``BGFLUX`` and ``FLUX_BOXCAR`` are multiplied by the scale factor
    (``measure_nir_scale``), which is not put into the counts, ``BGFLUX_COUNTS`` included. The scale is measured from
    ``FLUX`` alone, so the boxcar flux has no effect on it. The cut is at ``joinWavelengthNm`` snapped to the nearest
    NIR bin edge. The UV-VIS bins that end at or below it and the NIR bins that start at or above it make the spectrum,
    each on its own grid. A bin with no data (``QUAL_NO_DATA``) keeps flux 0 and error 0 through the scale. ``EXPOSURE``
    is the exposure time of the arm that a bin comes from. The inputs are not changed.

    **Key Arguments:**

    - ``visArm`` -- the UV-VIS ``arm_spectrum``
    - ``nirArm`` -- the NIR ``arm_spectrum``
    - ``settings`` -- the ``join_settings``

    **Return:**

    - ``joined`` -- the ``joined_spectrum``

    **Raises:**

    - ``JoinError`` -- if the arms are not a ``VIS`` arm then a ``NIR`` arm, an arm is not ``ABSOLUTE``, lacks a column
      or an exposure time, has a wavelength that does not rise, or has no bin on its side of the cut, or if the scale
      factor cannot be measured

    **Usage:**

    ```python
    from soxspipe.commonutils.join_spectra import arm_spectrum, join_spectra

    joined = join_spectra(
        arm_spectrum(visSpectrum, "VIS", 17.83, 1800.0), arm_spectrum(nirSpectrum, "NIR", 13.16, 900.0), joinSettings
    )
    for warning in joined.warnings:
        log.warning(warning)
    ```
    """
    import pandas as pd

    _check_roles(visArm, nirArm)
    _check_arm(visArm)
    _check_arm(nirArm)
    scale = measure_nir_scale(visArm, nirArm, settings)
    edgeIndex = snap_to_edge_index(settings.joinWavelengthNm, nirArm.stepKms)
    cutNm = float(bin_edges(edgeIndex, edgeIndex, nirArm.stepKms)[0])
    isVisKept = _bin_range(visArm, cutNm)
    isNirKept = _bin_range(nirArm, cutNm)
    columns = _joined_columns(visArm, nirArm, isVisKept, isNirKept, scale.value)
    return joined_spectrum(
        table=pd.DataFrame(columns), scale=scale, cutWavelengthNm=cutNm, warnings=_scale_warnings(scale, settings)
    )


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

    **Usage:**

    ```python
    from soxspipe.commonutils.join_spectra import JOINED, plan_join

    plan = plan_join(visArm, nirArm)
    if plan.kind == JOINED:
        joined = join_spectra(visArm, nirArm, joinSettings)
    ```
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
