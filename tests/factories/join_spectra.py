"""Factory for flux-calibrated per-arm merged spectra on a log-wavelength grid (DY-2368)."""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

import soxspipe
from soxspipe.commonutils.join_settings import join_settings, read_join_settings
from soxspipe.commonutils.log_wavelength_grid import grid_index, grid_wavelength

# THE STEPS OF THE UNBINNED SOXS ARM GRIDS (KM/S)
VIS_STEP_KMS = 17.83
NIR_STEP_KMS = 13.16

SHIPPED_SETTINGS_PATH = Path(soxspipe.__file__).parent / "soxs_default_settings.yaml"


def shipped_join_settings() -> join_settings:
    """Return the join settings that the shipped SOXS default settings give."""
    return read_join_settings(yaml.safe_load(SHIPPED_SETTINGS_PATH.read_text()))


def calibrated_arm_spectrum(
    firstNm: float,
    lastNm: float,
    stepKms: float,
    flux: float | Callable[[np.ndarray], np.ndarray] = 100.0,
    *,
    errorFraction: float = 0.1,
    hasBackground: bool = False,
) -> pd.DataFrame:
    """Return a flux-calibrated merged spectrum built like the production flux calibration.

    The grid points are the bins of the fixed log grid from the bin that holds ``firstNm`` to the one that holds
    ``lastNm``. The columns are plain arrays in the order ``_flux_calibrated_columns`` writes them: ``WAVE``,
    ``FLUX``, ``ERR``, ``BGFLUX`` (only with ``hasBackground``), ``FLUX_COUNTS``, ``ERR_COUNTS``, ``SNR``, ``QUAL``.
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
    spectrum = pd.DataFrame()
    for name, values in columns.items():
        spectrum[name] = values
    return spectrum
