#!/usr/bin/env python
"""
*Write a rectified 2D spectrum as a FITS file with ``FLUX``, ``ERR`` and ``QUAL`` images and an AWAV-LOG by SLIT WCS*

The file (``write_rectified_spectrum``) has an empty primary HDU and the ``FLUX``, ``ERR`` and ``QUAL`` image
extensions of the ESO ``HDUCLASS`` scheme (``rectified_spectrum`` builds the spectrum). All three share one WCS:
``AWAV-LOG`` (air wavelength, nm, log-spaced as the grid of the arm is) by ``SLIT`` (arcsec from the middle of the slit
rows). A science spectrum scales ``CRVAL1`` and ``CDELT1`` by ``1 + v / c`` with the velocity of its 1D spectrum.
``FLUX`` and ``ERR`` have a ``BUNIT``: ``ct`` (electrons) for a run with no response, and the flux unit of the 1D
spectrum for a calibrated run. ``spectrum_names.rectified_2d_file_name`` names the file.

:Author:
    David Young

:Date Created:
    November 30, 2026
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

import numpy as np

if TYPE_CHECKING:
    import os

    from astropy.io import fits

    from soxspipe.commonutils.barycentric_correction import barycentric_correction
    from soxspipe.commonutils.rectified_spectrum import RectifiedSpectrum

# THE WORLD COORDINATES OF THE IMAGES: AIR WAVELENGTH ON A LOG GRID (WAVE-LOG WOULD MEAN VACUUM, DY-2256) BY THE
# POSITION ALONG THE SLIT, AND THE FIRST COLUMN IS FITS PIXEL 1
WAVELENGTH_CTYPE = "AWAV-LOG"
WAVELENGTH_UNIT = "nm"
SLIT_CTYPE = "SLIT"
SLIT_UNIT = "arcsec"
FIRST_COLUMN_PIXEL = 1.0

# THE IMAGE EXTENSIONS IN THE ESO HDUCLASS SCHEME (STANDARD V8, SECTION 5.10) AND THE ANCILLARY CATEGORY OF THE FILE
FLUX_EXTNAME = "FLUX"
ERR_EXTNAME = "ERR"
QUAL_EXTNAME = "QUAL"
PRODUCT_CATEGORY = "ANCILLARY.2DSPECTRUM"
HDU_CLASS_CARDS = (
    ("HDUCLASS", "ESO", "Class name (ESO format)"),
    ("HDUDOC", "SDP", "ESO Science Data Products standard"),
    ("HDUVERS", "SDP version 8", "Version number"),
    ("HDUCLAS1", "IMAGE", "Data classification"),
)


@dataclass(frozen=True)
class _ImageSpec:
    """*one of the image extensions: its name, ``HDUCLAS2`` and ``HDUCLAS3`` values, and the card that points to it*

    ``attribute`` is the field of ``RectifiedSpectrum`` that holds its data, and ``hasUnit`` is whether it has a
    ``BUNIT``.
    """

    name: str
    kind: str
    subtype: str | None
    pointer: str
    attribute: str
    dtype: type
    hasUnit: bool


# THE IMAGES IN THE ORDER THE STANDARD RECOMMENDS: SCIENCE DATA, ERROR, DATA QUALITY. THE ERROR IS A STANDARD DEVIATION
# (RMSE) AND THE QUALITY IS A SET OF BIT FLAGS
IMAGE_SPECS = (
    _ImageSpec(FLUX_EXTNAME, "DATA", None, "SCIDATA", "flux", np.float64, True),
    _ImageSpec(ERR_EXTNAME, "ERROR", "RMSE", "ERRDATA", "err", np.float64, True),
    _ImageSpec(QUAL_EXTNAME, "QUALITY", "FLAG32BIT", "QUALDATA", "qual", np.int32, False),
)

# THE UNIT OF FLUX AND ERR. AN UNCALIBRATED RUN IS IN ELECTRONS, WRITTEN `ct` BECAUSE `electron` IS NOT A FITS UNIT
# (SEE `response_function`). A CALIBRATED ONE IS IN THE UNIT OF THE 1D FLUX CALIBRATION: COUNTS PER SECOND TIMES THE
# RESPONSE (1E-17 ERG/CM2/ANGSTROM PER COUNT) TIMES 1E-17
CALIBRATED_FLUX_UNIT = "erg/(s cm2 Angstrom)"
COUNTS_UNIT = "ct"
# THE CARDS OF A PRODUCT HEADER THAT THE 2D FILE DOES NOT KEEP: THE ASSOCIATIONS (THE 2D FILE HAS NONE OF ITS OWN,
# DY-2315), THE STRUCTURE AND COLUMN CARDS OF A TABLE, AND THE CARDS OF THE 1D TABLE. THE SPECTRAL COVERAGE (WAVELMIN,
# WAVELMAX) AND THE OBSERVATION CARDS STAY, BECAUSE THE 2D SPECTRUM COVERS THE SAME OBSERVATION
FOREIGN_CARD_PATTERN = re.compile(
    r"ASSO[CNM]\d+|T(TYPE|FORM|UNIT|UCD|UTYP|DMIN|DMAX|LMIN|LMAX|NULL|DISP|SCAL|ZERO|DIM|BCOL|CTYP|CUNI|CRVL)\d+|NAXIS\d+"
)
FOREIGN_CARDS = (
    "XTENSION",
    "BITPIX",
    "NAXIS",
    "PCOUNT",
    "GCOUNT",
    "TFIELDS",
    "THEAP",
    "NELEM",
    "VOCLASS",
    "VOPUB",
    "SPEC_BIN",
)
# HOW CLOSELY THE WAVELENGTHS OF A SPECTRUM MUST MATCH THE LOG GRID OF ITS STEP, AS A FRACTION
GRID_AGREEMENT_TOLERANCE = 1e-9


def _wavelength_frame(correction: barycentric_correction | None) -> str:
    """*the ``SPECSYS`` of a 2D spectrum: barycentric when a correction was applied, else topocentric*"""
    from soxspipe.commonutils.barycentric_correction import BARYCENTRIC_FRAME, TOPOCENTRIC_FRAME

    return TOPOCENTRIC_FRAME if correction is None else BARYCENTRIC_FRAME


def _check_wcs_numbers(stepKms: float, slitRows: int, slitStepArcsec: float) -> None:
    """*raise ``ValueError`` unless the steps are positive finite numbers and there is at least one slit row*"""
    if not (np.isfinite(stepKms) and stepKms > 0):
        raise ValueError(f"The log-wavelength step needs to be a positive, finite number of km/s, got {stepKms!r}.")
    if slitRows < 1:
        raise ValueError(f"The 2D spectrum needs at least 1 slit row, got {slitRows!r} slit rows.")
    if not (np.isfinite(slitStepArcsec) and slitStepArcsec > 0):
        raise ValueError(f"The slit step needs to be a positive, finite number of arcsec, got {slitStepArcsec!r}.")


def rectified_wcs_cards(
    firstIndex: int,
    stepKms: float,
    slitRows: int,
    slitStepArcsec: float,
    correction: barycentric_correction | None = None,
) -> list[tuple[str, Any, str]]:
    """*the WCS cards of the images of a 2D spectrum: an ``AWAV-LOG`` wavelength axis by a ``SLIT`` axis*

    Axis 1 is the log-wavelength grid of the arm. Its first column is FITS pixel 1, at the wavelength of grid point
    ``firstIndex``. With ``CRVAL1`` the wavelength of that point, a FITS ``-LOG`` axis puts pixel ``p`` at
    ``CRVAL1 * exp(CDELT1 / CRVAL1 * (p - 1))``, so ``CDELT1 = CRVAL1 * step / c`` reproduces the grid point
    ``1000 * exp((firstIndex + p - 1) * step / c)``, the definition of ``log_wavelength_grid``.

    Axis 2 is the slit, in arcsec from the middle of the slit rows. The rows are centred on 0 as the full-slit grid of
    ``image_transformer`` is, so the centre of row ``i`` (counting from 0) is ``(i - (rows - 1) / 2) * step``.

    A barycentric correction multiplies every wavelength by ``1 + v / c``, which multiplies ``CRVAL1`` and ``CDELT1``
    by that factor and leaves their ratio, and so the log grid, as it was. Give the correction that was applied to the
    1D spectrum (``apply_barycentric_correction`` returns it). Give none for a spectrum that stays topocentric.

    **Key Arguments:**

    - ``firstIndex`` -- the grid index of the first bin
    - ``stepKms`` -- the step of the log-wavelength grid in km/s, per bin (the binning is already in it)
    - ``slitRows`` -- the number of slit rows
    - ``slitStepArcsec`` -- the width of a slit row in arcsec
    - ``correction`` -- the ``barycentric_correction`` applied to the 1D spectrum. Default *None*

    **Return:**

    - ``cards`` -- ``(keyword, value, comment)`` tuples

    **Usage:**

    ```python
    cards = rectified_wcs_cards(spectrum.firstIndex, stepKms, spectrum.flux.shape[0], slitStepArcsec, correction)
    ```

    **Raises:**

    - ``ValueError`` -- if a step is not a positive finite number or there is no slit row
    """
    from soxspipe.commonutils.barycentric_correction import SPECSYS_CARD
    from soxspipe.commonutils.log_wavelength_grid import grid_wavelength, velocity_fraction

    _check_wcs_numbers(stepKms, slitRows, slitStepArcsec)
    factor = 1.0 if correction is None else correction.wavelengthFactor
    refWavelength = float(grid_wavelength(firstIndex, stepKms)) * factor
    return [
        ("CTYPE1", WAVELENGTH_CTYPE, "Air wavelength, logarithmic"),
        ("CUNIT1", WAVELENGTH_UNIT, "Wavelength unit"),
        ("CRPIX1", FIRST_COLUMN_PIXEL, "Reference pixel: the first column"),
        ("CRVAL1", refWavelength, "[nm] Wavelength of the reference pixel"),
        ("CDELT1", refWavelength * velocity_fraction(stepKms), "[nm] CRVAL1 * log step"),
        ("CTYPE2", SLIT_CTYPE, "Position along the slit"),
        ("CUNIT2", SLIT_UNIT, "Slit position unit"),
        ("CRPIX2", (slitRows + 1) / 2, "Reference pixel: the middle of the rows"),
        ("CRVAL2", 0.0, "[arcsec] Slit position of the reference pixel"),
        ("CDELT2", float(slitStepArcsec), "[arcsec] Width of a slit row"),
        (SPECSYS_CARD, _wavelength_frame(correction), "Reference frame of the wavelengths"),
    ]


def _check_spectrum(spectrum: RectifiedSpectrum, stepKms: float) -> None:
    """*raise ``ValueError`` unless the images agree in shape, hold no NaN and sit on the log grid of the step*

    **Key Arguments:**

    - ``spectrum`` -- the 2D spectrum
    - ``stepKms`` -- the step of the log-wavelength grid in km/s, per bin

    **Raises:**

    - ``ValueError`` -- if ``flux``, ``err`` and ``qual`` are not three images of one shape, the wavelengths are not
      one for each column, a value of ``flux`` or ``err`` is not finite, or the wavelengths are not the grid points
      from ``firstIndex`` with the step
    """
    from soxspipe.commonutils.log_wavelength_grid import grid_wavelength

    shapes = {
        name: np.shape(image)
        for name, image in (("flux", spectrum.flux), ("err", spectrum.err), ("qual", spectrum.qual))
    }
    if np.ndim(spectrum.flux) != 2 or len(set(shapes.values())) != 1:
        raise ValueError(
            f"The flux, err and qual images need the same 2D shape (slit rows, bins), got shapes {shapes}."
        )
    columns = shapes["flux"][1]
    wavelength = np.asarray(spectrum.wavelength, dtype=float)
    if wavelength.shape != (columns,):
        raise ValueError(f"The spectrum has {wavelength.size} wavelengths for {columns} columns.")
    if not (np.all(np.isfinite(spectrum.flux)) and np.all(np.isfinite(spectrum.err))):
        raise ValueError("The flux or err image holds a value that is not finite. A 2D spectrum holds no NaN.")
    grid = grid_wavelength(spectrum.firstIndex + np.arange(columns), stepKms)
    if not np.allclose(wavelength, grid, rtol=GRID_AGREEMENT_TOLERANCE, atol=0):
        raise ValueError(
            f"The wavelengths of the spectrum are not the points of the log-wavelength grid that start at index "
            f"{spectrum.firstIndex} with a step of {stepKms} km/s. Give the step of the grid that made the spectrum."
        )


def _primary_header(
    header: fits.Header, fileName: str, isCalibrated: bool, correction: barycentric_correction | None
) -> fits.Header:
    """*the primary header of the 2D file: the given header on a copy, with the cards of the 2D product*

    **Key Arguments:**

    - ``header`` -- the header to start from, such as that of the Phase 3 product. It is not changed
    - ``fileName`` -- the name of the file, for ``ORIGFILE``
    - ``isCalibrated`` -- whether a response was applied
    - ``correction`` -- the correction applied to the wavelengths, or *None* when they are topocentric

    **Return:**

    - ``primary`` -- the header with ``PRODCATG``, ``ORIGFILE``, ``FLUXCAL`` and ``SPECSYS``, with the velocity cards of
      ``correction`` when there is one, and with no ``EXTNAME``, no association card, and none of the table cards or 1D
      spectrum cards in ``FOREIGN_CARDS`` and ``FOREIGN_CARD_PATTERN``
    """
    import copy

    from soxspipe.commonutils.barycentric_correction import SPECSYS_CARD, SPECSYS_COMMENT, velocity_cards
    from soxspipe.commonutils.fits_headers import set_header_card
    from soxspipe.commonutils.phase3 import fluxcal_value

    primary = copy.deepcopy(header)
    foreign = [card for card in primary if card in FOREIGN_CARDS or FOREIGN_CARD_PATTERN.fullmatch(card)]
    for keyword in ("EXTNAME", *foreign):
        primary.remove(keyword, ignore_missing=True, remove_all=True)
    set_header_card(primary, "PRODCATG", PRODUCT_CATEGORY, "Data product category")
    set_header_card(primary, "ORIGFILE", fileName, "File name of this product")
    set_header_card(primary, "FLUXCAL", fluxcal_value(isCalibrated), "Flux calibration status")
    set_header_card(primary, SPECSYS_CARD, _wavelength_frame(correction), SPECSYS_COMMENT)
    for keyword, value, comment in velocity_cards(correction) if correction is not None else []:
        set_header_card(primary, keyword, value, comment)
    return primary


def _image_hdu(
    spec: _ImageSpec, spectrum: RectifiedSpectrum, unit: str, wcsCards: list[tuple[str, Any, str]]
) -> fits.ImageHDU:
    """*one image extension: its data, ``HDUCLASS`` cards, pointers to the other images, ``BUNIT`` and WCS*

    **Key Arguments:**

    - ``spec`` -- the image to build, one of ``IMAGE_SPECS``
    - ``spectrum`` -- the 2D spectrum that holds its data
    - ``unit`` -- the ``BUNIT`` of the images that have one
    - ``wcsCards`` -- the WCS cards, the same for every image

    **Return:**

    - ``hdu`` -- the image extension
    """
    from astropy.io import fits

    from soxspipe.commonutils.fits_headers import set_header_card

    hdu = fits.ImageHDU(data=np.asarray(getattr(spectrum, spec.attribute), dtype=spec.dtype), name=spec.name)
    for keyword, value, comment in (*HDU_CLASS_CARDS, ("HDUCLAS2", spec.kind, "Content of this extension")):
        set_header_card(hdu.header, keyword, value, comment)
    if spec.subtype is not None:
        set_header_card(hdu.header, "HDUCLAS3", spec.subtype, f"{spec.kind.capitalize()} type")
    # EACH IMAGE POINTS TO THE OTHER TWO, NEVER TO ITSELF
    for other in IMAGE_SPECS:
        if other is not spec:
            set_header_card(hdu.header, other.pointer, other.name, "Pointer to the extension with this content")
    if spec.hasUnit:
        set_header_card(hdu.header, "BUNIT", unit, "Physical unit of the array values")
    for keyword, value, comment in wcsCards:
        set_header_card(hdu.header, keyword, value, comment)
    return hdu


def rectified_hdulist(
    spectrum: RectifiedSpectrum,
    header: fits.Header,
    fileName: str,
    stepKms: float,
    slitStepArcsec: float,
    correction: barycentric_correction | None = None,
) -> fits.HDUList:
    """*the FITS file of a 2D spectrum: an empty primary HDU and the ``FLUX``, ``ERR`` and ``QUAL`` images*

    The images follow the ESO ``HDUCLASS`` scheme and share one WCS (see ``rectified_wcs_cards``). ``FLUX`` and ``ERR``
    have a ``BUNIT``: the flux unit of the calibrated 1D spectrum, or ``ct`` (electrons) for a run with no response.
    ``QUAL`` has none. The primary header is ``header`` with ``PRODCATG = 'ANCILLARY.2DSPECTRUM'``, ``ORIGFILE``,
    ``FLUXCAL``, ``SPECSYS`` and, for a barycentric spectrum, the velocity cards.

    **Key Arguments:**

    - ``spectrum`` -- the ``RectifiedSpectrum``, flux calibrated or in electrons
    - ``header`` -- the header to start the primary header from, such as that of the Phase 3 product. It is not changed
    - ``fileName`` -- the name of the file, for ``ORIGFILE``
    - ``stepKms`` -- the step of the log-wavelength grid of the spectrum in km/s per bin (see ``grid_step_kms``)
    - ``slitStepArcsec`` -- the width of a slit row in arcsec, the step the rows were rectified with
    - ``correction`` -- the barycentric correction applied to the 1D spectrum of the same product, which scales the
      wavelength axis. Default *None*, for a spectrum that stays topocentric: a standard star, or a stare ``_F<n>``
      spectrum, even when it is not stacked

    **Return:**

    - ``hdus`` -- the ``HDUList``

    **Usage:**

    ```python
    hdus = rectified_hdulist(spectrum, header, fileName, stepKms, slitStepArcsec, correction)
    ```

    **Raises:**

    - ``ValueError`` -- if the spectrum is not valid (see ``_check_spectrum``) or a step is not a positive number
    """
    from astropy.io import fits

    _check_spectrum(spectrum, stepKms)
    slitRows = np.shape(spectrum.flux)[0]
    wcsCards = rectified_wcs_cards(spectrum.firstIndex, stepKms, slitRows, slitStepArcsec, correction)
    unit = CALIBRATED_FLUX_UNIT if spectrum.isCalibrated else COUNTS_UNIT
    images = [_image_hdu(spec, spectrum, unit, wcsCards) for spec in IMAGE_SPECS]
    primary = fits.PrimaryHDU(header=_primary_header(header, fileName, spectrum.isCalibrated, correction))
    return fits.HDUList([primary, *images])


def write_rectified_spectrum(
    spectrum: RectifiedSpectrum,
    header: fits.Header,
    filePath: str | os.PathLike[str],
    stepKms: float,
    slitStepArcsec: float,
    correction: barycentric_correction | None = None,
) -> None:
    """*write a 2D spectrum to a FITS file, replacing a file that is already there*

    The write is atomic: a failed write leaves no partial file, and the old file stays. See ``rectified_hdulist`` for
    the layout. The name of the file, from ``spectrum_names.rectified_2d_file_name``, is the ``ORIGFILE``.

    **Key Arguments:**

    - ``spectrum`` -- the ``RectifiedSpectrum``
    - ``header`` -- the header to start the primary header from. It is not changed
    - ``filePath`` -- the path of the file, ``<ph3 stem>_2D.fits`` or ``<ph3 stem>_2D_NOSKYSUB.fits``
    - ``stepKms`` -- the step of the log-wavelength grid of the spectrum in km/s per bin
    - ``slitStepArcsec`` -- the width of a slit row in arcsec
    - ``correction`` -- the barycentric correction applied to the 1D spectrum of the same product. Default *None*

    **Usage:**

    ```python
    write_rectified_spectrum(spectrum, header, filePath, stepKms, slitStepArcsec, correction)
    ```

    **Raises:**

    - ``ValueError`` -- if the spectrum is not valid. No file is written
    """
    import os

    from soxspipe.commonutils.atomic_fits import write_hdulist_atomically

    hdus = rectified_hdulist(spectrum, header, os.path.basename(str(filePath)), stepKms, slitStepArcsec, correction)
    write_hdulist_atomically(hdus, filePath, checksum=True, overwrite=True)
