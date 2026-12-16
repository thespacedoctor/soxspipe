#!/usr/bin/env python
"""
*the checks of a rectified 2D spectrum that a Phase 3 product links as an ancillary file*

``check_ancillary_links`` in ``phase3_check_file`` finds the file that each ``ASSONi`` card names, and calls
``rectified_2d_findings`` for each FITS file. The rules are those of ``rectified_spectrum_file``, which writes the
file (DY-2366): an empty primary HDU, then the ``FLUX``, ``ERR`` and ``QUAL`` images in that order, all of one 2D
shape; no NaN in ``FLUX`` or ``ERR``; an ``ERR`` of 0 or more; ``QUAL`` an integer image with only the bits a 2D
spectrum uses (``QUAL_NO_DATA``, ``QUAL_MASKED_PIXEL``, ``QUAL_CLIP_REJECTED`` and ``QUAL_STACK_REJECTED``); a
``BUNIT`` on ``FLUX`` and ``ERR``; one ``AWAV-LOG`` by ``SLIT`` WCS on every image; and an ``ORIGFILE`` that is the
name of the file, or the name without the ``_FAILED`` that follows ``_ph3`` for a file that the rename of a failed
product hit. A file gets these rules when its ``PRODCATG`` is ``ANCILLARY.2DSPECTRUM`` or ``rectified_2d_file_name``
gives its name, and a file with such a name and another ``PRODCATG`` is a failure. The ``FLUXCAL`` and ``SPECSYS`` of
the file are compared with those of the product, and a difference is a warning. A file that cannot be opened is left
to the link check, and a file that opens but whose data cannot be read is a failure.

Author
: David Young

Date Created
: December 2, 2026
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from soxspipe.commonutils.phase3_check_framework import Finding, Phase3Product, fail, is_number, warn
from soxspipe.commonutils.qual_bits import (
    QUAL_CLIP_REJECTED,
    QUAL_MASKED_PIXEL,
    QUAL_NO_DATA,
    QUAL_STACK_REJECTED,
)
from soxspipe.commonutils.rectified_spectrum_file import (
    ERR_EXTNAME,
    FLUX_EXTNAME,
    PRODUCT_CATEGORY,
    QUAL_EXTNAME,
    SLIT_CTYPE,
    SLIT_UNIT,
    WAVELENGTH_CTYPE,
    WAVELENGTH_UNIT,
)
from soxspipe.commonutils.spectrum_names import FAILED_SUFFIX, is_rectified_2d_file_name, original_file_name

if TYPE_CHECKING:
    from pathlib import Path

    from astropy.io.fits import HDUList

IMAGE_NAMES = [FLUX_EXTNAME, ERR_EXTNAME, QUAL_EXTNAME]
UNIT_IMAGE_NAMES = [FLUX_EXTNAME, ERR_EXTNAME]
DEFINED_QUAL_BITS = QUAL_NO_DATA | QUAL_MASKED_PIXEL | QUAL_STACK_REJECTED | QUAL_CLIP_REJECTED
# THE DEFINED BITS AS THE FAILURE MESSAGE LISTS THEM, LOWEST FIRST
DEFINED_QUAL_BIT_LIST = ", ".join(
    str(1 << n) for n in range(DEFINED_QUAL_BITS.bit_length()) if (DEFINED_QUAL_BITS >> n) & 1
)

# THE WCS CARDS THAT EVERY IMAGE OF THE FILE SHARES, AND THE CARDS THAT MUST HAVE A GIVEN TEXT
WCS_CARDS = ("CTYPE1", "CUNIT1", "CRPIX1", "CRVAL1", "CDELT1", "CTYPE2", "CUNIT2", "CRPIX2", "CRVAL2", "CDELT2")
WCS_TEXT = (
    ("CTYPE1", WAVELENGTH_CTYPE),
    ("CUNIT1", WAVELENGTH_UNIT),
    ("CTYPE2", SLIT_CTYPE),
    ("CUNIT2", SLIT_UNIT),
)
# THE WAVELENGTH AND THE STEPS MUST BE ABOVE 0: THE LOG AXIS HAS NO ZERO, AND THE GRID RUNS TO LONGER WAVELENGTHS
POSITIVE_WCS_CARDS = ("CRVAL1", "CDELT1", "CDELT2")
# CARDS OF THE PRODUCT THAT THE 2D FILE MUST AGREE WITH
PRODUCT_CARDS = ("FLUXCAL", "SPECSYS")


def _structure_findings(prefix: str, hdus: HDUList) -> tuple[list[Finding], bool]:
    """*the findings for the layout of the file, and whether the images can be read as three images of one shape*"""
    findings = []
    if hdus[0].header.get("NAXIS", 0) != 0:
        findings.append(fail(f"{prefix} holds data in the primary HDU, it must be empty"))
    names = [hdu.name for hdu in hdus[1:]]
    if names != IMAGE_NAMES:
        findings.append(fail(f"{prefix} has the extensions {names}, it must have {IMAGE_NAMES} in that order"))
        return findings, False
    shapes = {hdu.name: tuple(hdu.data.shape) if hdu.data is not None else None for hdu in hdus[1:]}
    if len(set(shapes.values())) != 1 or len(next(iter(shapes.values())) or ()) != 2:
        findings.append(fail(f"{prefix} has images that are not of one 2D shape: {shapes}"))
        return findings, False
    return findings, True


def _value_findings(prefix: str, hdus: HDUList) -> list[Finding]:
    """*the findings for the values: no NaN in* ``FLUX`` *and* ``ERR``, ``ERR`` *not negative, ``QUAL`` bits*"""
    import numpy as np

    findings = []
    for name in UNIT_IMAGE_NAMES:
        count = int(np.count_nonzero(~np.isfinite(hdus[name].data)))
        if count:
            findings.append(fail(f"{prefix} has {count} value(s) in {name} that are NaN or infinite"))
    err = np.asarray(hdus[ERR_EXTNAME].data)
    if np.any(err < 0):
        findings.append(fail(f"{prefix} has {int(np.count_nonzero(err < 0))} negative value(s) in ERR"))
    qual = hdus[QUAL_EXTNAME].data
    if not np.issubdtype(qual.dtype, np.integer):
        findings.append(fail(f"{prefix} has a QUAL image of type {qual.dtype}, it must be an integer image"))
    elif np.any(qual.astype(np.int64) & ~DEFINED_QUAL_BITS):
        findings.append(
            fail(f"{prefix} has a QUAL value with a bit that is not defined (the bits are {DEFINED_QUAL_BIT_LIST})")
        )
    return findings


def _wcs_findings(prefix: str, hdus: HDUList) -> list[Finding]:
    """*the findings for the WCS and* ``BUNIT`` *cards: the axes, the positive numbers, and one WCS for all images*"""
    findings = []
    for name in IMAGE_NAMES:
        header = hdus[name].header
        for keyword, expected in WCS_TEXT:
            if header.get(keyword) != expected:
                findings.append(
                    fail(f"{prefix} has {keyword} {header.get(keyword)!r} in {name}, it must be {expected!r}")
                )
        for keyword in POSITIVE_WCS_CARDS:
            value = header.get(keyword)
            if not is_number(value) or value <= 0:
                findings.append(fail(f"{prefix} has {keyword} {value!r} in {name}, it must be a number above 0"))
        if name in UNIT_IMAGE_NAMES and not header.get("BUNIT"):
            findings.append(fail(f"{prefix} has no BUNIT in {name}"))
    first = hdus[FLUX_EXTNAME].header
    findings.extend(
        fail(f"{prefix} has a WCS in {name} that differs from that of {FLUX_EXTNAME} in {keyword}")
        for name in IMAGE_NAMES[1:]
        for keyword in WCS_CARDS
        if hdus[name].header.get(keyword) != first.get(keyword)
    )
    return findings


def _identity_findings(prefix: str, path: Path, hdus: HDUList, product: Phase3Product) -> list[Finding]:
    """*the findings for ``ORIGFILE`` (failure), and for ``FLUXCAL`` and ``SPECSYS`` against the product (warning)*"""
    primary = hdus[0].header
    findings = []
    name = original_file_name(path.name)
    if primary.get("ORIGFILE") != name:
        findings.append(
            fail(
                f"{prefix} has ORIGFILE {primary.get('ORIGFILE')!r}, it must be {name!r}, the file name with no "
                f"{FAILED_SUFFIX} after its _ph3 stem"
            )
        )
    findings.extend(
        warn(f"{prefix} has {keyword} {primary[keyword]!r}, the product has {product.primary[keyword]!r}")
        for keyword in PRODUCT_CARDS
        if keyword in primary and keyword in product.primary and primary[keyword] != product.primary[keyword]
    )
    return findings


def _read_error(hdus: HDUList) -> str | None:
    """*read the data of every image, and return why that failed, or None when every image can be read*

    This is the one place that expects a read error. Astropy reads the data when it is first used, and raises a
    ``TypeError`` when the data of an image is cut short, so the rules that follow never meet a cut file.
    """
    try:
        for hdu in hdus[1:]:
            hdu.data  # noqa: B018
    except (OSError, ValueError, TypeError) as error:
        return str(error)
    return None


def rectified_2d_findings(index: int, path: Path, product: Phase3Product) -> list[Finding]:
    """*check a linked file that is a rectified 2D spectrum, and return nothing for any other file*

    **Key Arguments:**

    - ``index`` -- the number of the ``ASSON`` card that names the file
    - ``path`` -- the path of the linked FITS file
    - ``product`` -- the ``Phase3Product`` that links it, whose ``FLUXCAL`` and ``SPECSYS`` the file is compared with

    **Return:**

    - ``findings`` -- a list of ``Finding`` records, empty for a good 2D file, a file that has neither the
      ``PRODCATG`` nor the name of a 2D file, and a file that cannot be opened (the link check reports that)

    **Usage:**

    ```python
    findings = rectified_2d_findings(2, folder / "SOXS_20260102T030405_STARE_ph3_2D.fits", product)
    ```
    """
    from astropy.io import fits

    prefix = f"ASSON{index}"
    try:
        hdus = fits.open(path)
    except (OSError, ValueError):
        return []
    with hdus:
        prodcatg = hdus[0].header.get("PRODCATG")
        if prodcatg != PRODUCT_CATEGORY and not is_rectified_2d_file_name(path.name):
            return []
        readError = _read_error(hdus)
        if readError is not None:
            return [fail(f"{prefix} cannot be read: {readError}")]
        findings = []
        if prodcatg != PRODUCT_CATEGORY:
            findings.append(
                fail(f"{prefix} is named as a 2D spectrum but its PRODCATG is {prodcatg!r}, not {PRODUCT_CATEGORY}")
            )
        structure, canReadImages = _structure_findings(prefix, hdus)
        findings += structure
        if canReadImages:
            findings += _value_findings(prefix, hdus) + _wcs_findings(prefix, hdus)
        return findings + _identity_findings(prefix, path, hdus, product)
