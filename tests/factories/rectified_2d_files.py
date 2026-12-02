"""Factory for the per-arm rectified 2D spectra that the join copies beside its product (DY-2373)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
from astropy.io import fits

from soxspipe.commonutils.fits_headers import set_header_card
from soxspipe.commonutils.log_wavelength_grid import grid_wavelength
from soxspipe.commonutils.qual_bits import QUAL_NO_DATA
from soxspipe.commonutils.rectified_spectrum import RectifiedSpectrum
from soxspipe.commonutils.rectified_spectrum_file import write_rectified_spectrum

FIRST_INDEX = -12000
STEP_KMS = 17.83
SLIT_STEP_ARCSEC = 0.272
SLIT_ROWS = 5
BINS = 8
VIS_FLUX = 100.0
NIR_FLUX = 50.0


def rectified_2d_file(destination: Path, arm: str, isSkySubtracted: bool = True) -> Path:
    """Write a calibrated 2D spectrum of one arm: flux 100 (VIS) or 50 (NIR) and error a tenth of it, one cell empty.

    The file holds the primary header of an arm's merged spectrum, with the arm in ``ESO SEQ ARM`` and the arm's
    ``ESO PRO CATG`` of the 2D spectrum, and the unsubtracted spectrum has half the flux of the subtracted one.
    """
    shape = (SLIT_ROWS, BINS)
    level = (VIS_FLUX if arm == "VIS" else NIR_FLUX) * (1.0 if isSkySubtracted else 0.5)
    flux = np.full(shape, level)
    err = 0.1 * flux
    qual = np.zeros(shape, dtype=np.int32)
    flux[0, 0] = err[0, 0] = 0.0
    qual[0, 0] = QUAL_NO_DATA
    spectrum = RectifiedSpectrum(
        firstIndex=FIRST_INDEX,
        wavelength=grid_wavelength(FIRST_INDEX + np.arange(BINS), STEP_KMS),
        flux=flux,
        err=err,
        qual=qual,
        isCalibrated=True,
        joinWavelengths=(),
    )
    header = fits.Header()
    header["OBJECT"] = "SYNTHETIC TARGET"
    set_header_card(header, "ESO SEQ ARM", arm)
    set_header_card(header, "ESO PRO CATG", f"SCI_SLIT_FLUX_2D{'' if isSkySubtracted else '_NOSKYSUB'}_{arm}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    write_rectified_spectrum(spectrum, header, destination, STEP_KMS, SLIT_STEP_ARCSEC)
    return destination
