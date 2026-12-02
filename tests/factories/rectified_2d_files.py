"""Build a rectified 2D spectrum file with the production writer, as the ancillary file of a Phase 3 product."""

from __future__ import annotations

from pathlib import Path

import numpy as np
from astropy.io import fits

from soxspipe.commonutils.barycentric_correction import barycentric_correction
from soxspipe.commonutils.log_wavelength_grid import grid_wavelength
from soxspipe.commonutils.qual_bits import QUAL_MASKED_PIXEL, QUAL_NO_DATA
from soxspipe.commonutils.rectified_spectrum import RectifiedSpectrum
from soxspipe.commonutils.rectified_spectrum_file import write_rectified_spectrum

FIRST_INDEX = -12000
STEP_KMS = 17.83
SLIT_STEP_ARCSEC = 0.272
SLIT_ROWS = 5
BINS = 8
# THE VELOCITY OF THE SHARED PHASE 3 TEST PRODUCT, WHICH IS BARYCENTRIC AND FLUX CALIBRATED
PRODUCT_CORRECTION = barycentric_correction(barycentricKms=-23.94, heliocentricKms=-23.96, midpointMjd=61000.1)


def rectified_2d_spectrum(isCalibrated: bool = True) -> RectifiedSpectrum:
    """Return a 2D spectrum of 5 slit rows by 8 bins with one cell of bit 1 and one of bit 2."""
    shape = (SLIT_ROWS, BINS)
    qual = np.zeros(shape, dtype=np.int32)
    qual[0, 0] = QUAL_NO_DATA
    qual[1, 1] = QUAL_MASKED_PIXEL
    flux = 1.0e-16 * (1 + np.arange(SLIT_ROWS * BINS, dtype=float).reshape(shape))
    err = 0.1 * flux
    flux[0, 0] = err[0, 0] = 0.0
    return RectifiedSpectrum(
        firstIndex=FIRST_INDEX,
        wavelength=grid_wavelength(FIRST_INDEX + np.arange(BINS), STEP_KMS),
        flux=flux,
        err=err,
        qual=qual,
        isCalibrated=isCalibrated,
        joinWavelengths=(),
    )


def rectified_2d_file(
    destination: Path, *, isCalibrated: bool = True, isBarycentric: bool = True, objectName: str = "SYNTHETIC TARGET"
) -> Path:
    """Write a good 2D spectrum file with the real writer, whose ``ORIGFILE`` is the name of ``destination``.

    ``isCalibrated`` and ``isBarycentric`` set ``FLUXCAL`` and ``SPECSYS``, which the shared Phase 3 test product has as
    ``ABSOLUTE`` and ``BARYCENT``.
    """
    write_rectified_spectrum(
        rectified_2d_spectrum(isCalibrated),
        fits.Header({"OBJECT": objectName}),
        destination,
        STEP_KMS,
        SLIT_STEP_ARCSEC,
        PRODUCT_CORRECTION if isBarycentric else None,
    )
    return destination
