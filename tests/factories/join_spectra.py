"""Factory for flux-calibrated per-arm merged spectra on a log-wavelength grid (DY-2368)."""

from __future__ import annotations

import functools
from collections.abc import Callable

import numpy as np
import pandas as pd

from soxspipe.commonutils.join_settings import join_settings, read_join_settings
from soxspipe.commonutils.log_wavelength_grid import grid_index, grid_wavelength
from tests.factories.shipped_settings import PACKAGE_DIR, shipped_settings

# THE ROBUST BOXCAR FLUX OF A FACTORY SPECTRUM IS THIS FRACTION OF ITS FLUX (DY-1339)
BOXCAR_FRACTION = 0.8

# THE SKY COUNTS OF A FACTORY SPECTRUM, IN ELECTRONS, THE SAME AT EVERY WAVELENGTH (DY-2787)
BACKGROUND_COUNTS = 36.0

# THE STEPS OF THE UNBINNED SOXS ARM GRIDS (KM/S)
VIS_STEP_KMS = 17.83
NIR_STEP_KMS = 13.16

SHIPPED_SETTINGS_PATH = PACKAGE_DIR / "soxs_default_settings.yaml"


@functools.cache
def shipped_join_settings() -> join_settings:
    """Return the join settings that the shipped SOXS default settings give.

    The result is a frozen dataclass of numbers and tuples, so every caller can share the one cached object.
    """
    return read_join_settings(shipped_settings("soxs_default_settings.yaml"))


def calibrated_arm_spectrum(
    firstNm: float,
    lastNm: float,
    stepKms: float,
    flux: float | Callable[[np.ndarray], np.ndarray] = 100.0,
    *,
    errorFraction: float = 0.1,
    hasBackground: bool = False,
    hasBoxcar: bool = False,
    hasBackgroundCounts: bool = False,
) -> pd.DataFrame:
    """Return a flux-calibrated merged spectrum built like the production flux calibration.

    The grid points are the bins of the fixed log grid from the bin that holds ``firstNm`` to the one that holds
    ``lastNm``. The columns are plain arrays in the order ``_flux_calibrated_columns`` writes them: ``WAVE``,
    ``FLUX``, ``ERR``, ``BGFLUX`` (only with ``hasBackground``), ``FLUX_COUNTS``, ``ERR_COUNTS``, ``SNR``, ``QUAL``,
    then ``FLUX_BOXCAR`` and ``FLUX_BOXCAR_COUNTS`` (only with ``hasBoxcar``), then ``BGFLUX_COUNTS`` (only with
    ``hasBackgroundCounts``), which is ``BACKGROUND_COUNTS`` everywhere. The boxcar
    columns are ``BOXCAR_FRACTION`` of the flux and of the counts.
    ``flux`` is a constant or a function of the wavelength; ``ERR`` is ``errorFraction`` of the flux; the counts are
    the flux divided by 2 (a response of 2), so a scale on ``FLUX`` shows as a change of the ratio to the counts.
    """
    indices = np.arange(grid_index(firstNm, stepKms), grid_index(lastNm, stepKms) + 1)
    wave = np.asarray(grid_wavelength(indices, stepKms), dtype=float)
    fluxValues = flux(wave) if callable(flux) else np.full(wave.shape, float(flux))
    errValues = np.abs(fluxValues) * errorFraction
    columns = {"WAVE": wave, "FLUX": fluxValues, "ERR": errValues}
    if hasBackground:
        columns["BGFLUX"] = np.full(wave.shape, 3.0)
    columns["FLUX_COUNTS"] = fluxValues / 2.0
    columns["ERR_COUNTS"] = errValues / 2.0
    columns["SNR"] = np.full(wave.shape, 1.0 / errorFraction)
    columns["QUAL"] = np.zeros(wave.shape, dtype=np.int32)
    if hasBoxcar:
        columns["FLUX_BOXCAR"] = fluxValues * BOXCAR_FRACTION
        columns["FLUX_BOXCAR_COUNTS"] = fluxValues / 2.0 * BOXCAR_FRACTION
    if hasBackgroundCounts:
        columns["BGFLUX_COUNTS"] = np.full(wave.shape, BACKGROUND_COUNTS)
    return pd.DataFrame(columns)
