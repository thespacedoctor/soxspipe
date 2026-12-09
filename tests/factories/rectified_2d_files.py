"""Factories for rectified 2D spectrum files: the per-arm files the join copies (DY-2373) and the 2D file of a product.

``rectified_2d_file`` writes the 2D spectrum of one arm, as the join finds it. ``product_2d_file`` writes one 2D
file for the checker tests of a Phase 3 product, with the keywords of the shared Phase 3 test product.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from astropy.io import fits

from soxspipe.commonutils.barycentric_correction import barycentric_correction
from soxspipe.commonutils.fits_headers import set_header_card
from soxspipe.commonutils.log_wavelength_grid import grid_wavelength
from soxspipe.commonutils.qual_bits import QUAL_MASKED_PIXEL, QUAL_NO_DATA
from soxspipe.commonutils.rectified_spectrum import RectifiedSpectrum
from soxspipe.commonutils.rectified_spectrum_file import write_rectified_spectrum

FIRST_INDEX = -12000
STEP_KMS = 17.83
SLIT_STEP_ARCSEC = 0.272
SLIT_ROWS = 5
BINS = 8
VIS_FLUX = 100.0
NIR_FLUX = 50.0
# THE VELOCITY OF THE SHARED PHASE 3 TEST PRODUCT, WHICH IS BARYCENTRIC AND FLUX CALIBRATED
PRODUCT_CORRECTION = barycentric_correction(barycentricKms=-23.94, heliocentricKms=-23.96, midpointMjd=61000.1)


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


def product_2d_spectrum(isCalibrated: bool = True) -> RectifiedSpectrum:
    """Return a 2D spectrum of 5 slit rows by 8 bins, one cell ``QUAL_NO_DATA`` and one ``QUAL_MASKED_PIXEL``."""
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


def product_2d_file(
    destination: Path, *, isCalibrated: bool = True, isBarycentric: bool = True, objectName: str = "SYNTHETIC TARGET"
) -> Path:
    """Write a good 2D spectrum file with the real writer, whose ``ORIGFILE`` is the name of ``destination``.

    ``isCalibrated`` and ``isBarycentric`` set ``FLUXCAL`` and ``SPECSYS``, which the shared Phase 3 test product has as
    ``ABSOLUTE`` and ``BARYCENT``.
    """
    write_rectified_spectrum(
        product_2d_spectrum(isCalibrated),
        fits.Header({"OBJECT": objectName}),
        destination,
        STEP_KMS,
        SLIT_STEP_ARCSEC,
        PRODUCT_CORRECTION if isBarycentric else None,
    )
    return destination
