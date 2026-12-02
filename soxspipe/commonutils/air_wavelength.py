#!/usr/bin/env python
"""
*Mark the wavelength columns of a FITS table as air wavelengths*

All soxspipe wavelengths are in standard dry air (DY-2256). A table product records this on each wavelength column with
``TUCDn = 'em.wl;obs.atmos'``, the UCD that the ESO Science Data Products standard (Req-8) gives for air wavelengths.
The keyword name and the UCD come from the instrument's keywords yaml, through ``keyword_lookup``.

Author
: David Young

Date Created
: December 1, 2026
"""

from __future__ import annotations

from collections.abc import Callable
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from astropy.io import fits

# THE NAMES OF THE WAVELENGTH COLUMNS OF THE PRODUCT TABLES: SPECTRA AND RESPONSE CURVES (WAVE), EXTRACTED ORDERS
# (wavelengthMean, wavelength_shifted) AND THE DISPERSION-SOLUTION LINE TABLES (wavelength)
AIR_WAVELENGTH_COLUMNS = frozenset({"WAVE", "wavelength", "wavelengthMean", "wavelength_shifted"})
AIR_WAVELENGTH_COMMENT = "Air wavelength"


def mark_air_wavelength_columns(hdu: fits.BinTableHDU, kw: Callable[[str], str]) -> None:
    """*set ``TUCDn`` to the air-wavelength UCD on each wavelength column of a binary table HDU*

    A column that already has a ``TUCDn`` keeps it, so a writer that sets its own column cards (the Phase 3
    projection) is not overridden. The HDU's header is changed in place; the data are not touched.

    **Key Arguments:**

    - ``hdu`` -- the ``fits.BinTableHDU`` to mark
    - ``kw`` -- the ``keyword_lookup(...).get`` function of the instrument

    **Usage:**

    ```python
    from soxspipe.commonutils.air_wavelength import mark_air_wavelength_columns
    hdu = fits.table_to_hdu(table)
    mark_air_wavelength_columns(hdu, self.kw)
    ```
    """
    from soxspipe.commonutils.fits_headers import set_header_card

    header = hdu.header
    ucdKeyword = kw("TUCD")
    airUcd = kw("SDP_COLUMN_WAVE_UCD")
    for index, name in enumerate(hdu.columns.names, start=1):
        card = f"{ucdKeyword}{index}"
        if name in AIR_WAVELENGTH_COLUMNS and card not in header:
            set_header_card(header, card, airUcd, AIR_WAVELENGTH_COMMENT)
