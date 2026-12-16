#!/usr/bin/env python
"""
*functions used to make soxs products ESO Phase 3 compliant*

Author
: David Young

Date Created
: June 9, 2026
"""

from __future__ import annotations

import copy
from collections.abc import Callable, Iterable, Sequence
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils.instrument_identifier import instrument_identifier

if TYPE_CHECKING:
    import pandas as pd
    from astropy.io import fits
    from astropy.io.fits import Header
    from astropy.table import Table

PER_ARM_MODE = "per-arm"
JOINED_MODE = "joined"
HEADER_MODES = (PER_ARM_MODE, JOINED_MODE)

# ASTROPY WRITES A CARD COMMENT AFTER " / "; A COMMENT CUT TO FIT LOSES THESE CHARACTERS AT ITS END
COMMENT_SEPARATOR = " / "
COMMENT_PLACEHOLDER = "x"
TRAILING_SEPARATORS = " ,;:/"

# CARDS OF THE UV-VIS ARM THAT A JOINED PRODUCT DROPS, AS ASTROPY NAMES THEM (WITHOUT THE HIERARCH PREFIX)
JOINED_DROPPED_PREFIXES = ("ESO DET ", "ESO INS ", "ESO SEQ ", "ESO QC ")

# THE FUNCTION NAMES CCDPROC WRITES AS CARDS, AND THE SHORT NAMES IT WRITES THEIR ARGUMENTS UNDER
CCDPROC_CARDS = (
    "CCD_PROCESS",
    "CCDPROC",
    "COSMICRAY_LACOSMIC",
    "CREATE_DEVIATION",
    "CREATVAR",
    "FLAT_CORRECT",
    "FLATCOR",
    "GAIN_CORRECT",
    "GAINCOR",
    "REBIN",
    "SUBBIAS",
    "SUBDARK",
    "SUBOSCAN",
    "SUBTRACT_BIAS",
    "SUBTRACT_DARK",
    "SUBTRACT_OVERSCAN",
    "TRANSFORM_IMAGE",
    "TRANIM",
    "TRIM_IMAGE",
    "TRIMIM",
    "WCS_PROJECT",
    "WCSPROJ",
)

# CARDS THAT BELONG ON AN IMAGE AND ARE REJECTED ON A 1D TABLE
TABLE_DROPPED_CARDS = ("BUNIT", "SXSPRE", *CCDPROC_CARDS)

# ESO'S LIMIT ON A STRING VALUE, AND THE LENGTH OF ONE FITS CARD. A LONGER CARD IS WRITTEN AS CONTINUE CARDS
MAX_VALUE_LENGTH = 68
CARD_LENGTH = 80

# THE ESO CARDS THAT `basic_header_scrubbing` REMOVES FROM EVERY PRODUCT (THE DPR CARDS) AND THE ONE IT RENAMES
# (TEL TARG EQUINOX BECOMES EQUINOX), AS ASTROPY NAMES THEM. EVERY OTHER `HIERARCH ESO` CARD STAYS IN A PER-ARM PRODUCT
SCRUBBED_ESO_CARDS = ("ESO DPR TECH", "ESO DPR CATG", "ESO DPR TYPE")
RENAMED_ESO_CARDS = {"ESO TEL TARG EQUINOX": "EQUINOX"}

# THE FIXED IDENTIFICATION VALUES OF A PHASE 3 TABLE PRODUCT, AS THE WRITER SETS THEM AND THE CHECKER LOOKS FOR THEM
ORIGIN_VALUE = "ESO"
PIPE_ID_PREFIX = "soxspipe/v"
SPECTRUM_EXTNAME = "SPECTRUM"

# THE FLUX-CALIBRATION CARDS. NO SLIT-LOSS CORRECTION IS APPLIED, SO TOT_FLUX IS ALWAYS FALSE. FLUXERR IS -1 FOR A
# SPECTRUM IN COUNTS (THE STANDARD), AND FOR AN ABSOLUTE ONE THE MEASURED FLUX-SCALE UNCERTAINTY IN PERCENT (DY-2735),
# OR -2 WHERE IT IS NOT MEASURED (X-SHOOTER)
FLUXCAL_ABSOLUTE = "ABSOLUTE"
FLUXCAL_UNCALIBRATED = "UNCALIBRATED"
FLUXERR_NOT_MEASURED = -2.0
FLUXERR_UNCALIBRATED = -1.0

# THE DETECTOR PARAMETER THAT HOLDS THE MEASURED UNCERTAINTY, AND THE BLOCK OF A JOINED UV-VIS + NIR SPECTRUM
FLUX_SCALE_UNCERTAINTY_KEY = "flux-scale-uncertainty-percent"
JOINED_PARAMETERS = "JOINED"


def fluxcal_value(isCalibrated: bool) -> str:
    """*the* ``FLUXCAL`` *value of a product: ``ABSOLUTE`` when a response was applied, else ``UNCALIBRATED``*"""
    return FLUXCAL_ABSOLUTE if isCalibrated else FLUXCAL_UNCALIBRATED


def absolute_flux_error(product: str, instrument: str) -> float:
    """*the* ``FLUXERR`` *of a flux-calibrated spectrum, in percent, from the detector parameters*

    The value is the uncertainty of the flux scale. It does not include slit losses, and it is the same for every slit.

    **Key Arguments:**

    - ``product`` -- the arm of the spectrum, for example ``NIR``, or ``JOINED_PARAMETERS`` for a joined spectrum
    - ``instrument`` -- the instrument of the spectrum, ``soxs`` or ``xsh``

    **Return:**

    - ``fluxErr`` -- the measured uncertainty in percent, or -2 when the arm has none (X-Shooter)

    **Raises:**

    - ``LookupError`` -- if the detector parameters of the instrument have no such arm

    **Usage:**

    ```python
    from soxspipe.commonutils.phase3 import absolute_flux_error
    fluxErr = absolute_flux_error("NIR", "soxs")
    ```
    """
    from soxspipe.commonutils.detector_lookup import detector_parameters

    parameters = detector_parameters(instrument_identifier(instrument))
    if product.upper() not in parameters:
        raise LookupError(f"the detector parameters of {instrument!r} have no {product!r} block")
    return float(parameters[product.upper()].get(FLUX_SCALE_UNCERTAINTY_KEY, FLUXERR_NOT_MEASURED))


def flux_calibration_cards(isCalibrated: bool, fluxErr: float | None = None) -> list[tuple[str, Any, str]]:
    """*the* ``FLUXCAL``, ``TOT_FLUX`` *and* ``FLUXERR`` *cards of a merged spectrum*

    **Key Arguments:**

    - ``isCalibrated`` -- True when a response was applied to the spectrum, False for a spectrum in counts
    - ``fluxErr`` -- the ``FLUXERR`` of a calibrated spectrum (see ``absolute_flux_error``), which it must have. A
      spectrum in counts needs none and always gets -1. Default *None*

    **Return:**

    - ``cards`` -- ``(keyword, value, comment)`` tuples

    **Raises:**

    - ``ValueError`` -- if the spectrum is calibrated and there is no ``fluxErr``

    **Usage:**

    ```python
    from soxspipe.commonutils.phase3 import absolute_flux_error, flux_calibration_cards
    fluxErr = absolute_flux_error("NIR", "soxs")
    for keyword, value, comment in flux_calibration_cards(isCalibrated=True, fluxErr=fluxErr):
        set_header_card(header, keyword, value, comment)
    ```
    """
    if not isCalibrated:
        fluxErrCard = ("FLUXERR", FLUXERR_UNCALIBRATED, "Spectrum is not calibrated")
    elif fluxErr is None:
        raise ValueError("A flux-calibrated spectrum needs a fluxErr, which absolute_flux_error gives.")
    elif fluxErr == FLUXERR_NOT_MEASURED:
        fluxErrCard = ("FLUXERR", FLUXERR_NOT_MEASURED, "Flux scale uncertainty is not measured")
    else:
        fluxErrCard = ("FLUXERR", fluxErr, "[%] Flux scale uncertainty")
    return [
        ("FLUXCAL", fluxcal_value(isCalibrated), "Flux calibration status"),
        ("TOT_FLUX", False, "No slit-loss correction applied"),
        fluxErrCard,
    ]


def with_flux_calibration_cards(header: Header, isCalibrated: bool, fluxErr: float | None = None) -> Header:
    """*give a header the flux-calibration cards, on a copy*

    **Key Arguments:**

    - ``header`` -- the header to stamp. It is not changed
    - ``isCalibrated`` -- True when a response was applied to the spectrum, False for a spectrum in counts
    - ``fluxErr`` -- the ``FLUXERR`` of a calibrated spectrum (see ``absolute_flux_error``), which it must have.
      Default *None*

    **Return:**

    - ``stamped`` -- a copy of ``header`` with ``FLUXCAL``, ``TOT_FLUX`` and ``FLUXERR``

    **Raises:**

    - ``ValueError`` -- if the spectrum is calibrated and there is no ``fluxErr``

    **Usage:**

    ```python
    from soxspipe.commonutils.phase3 import with_flux_calibration_cards
    header = with_flux_calibration_cards(header, isCalibrated=False)
    ```
    """
    from soxspipe.commonutils.fits_headers import set_header_card

    stamped = copy.deepcopy(header)
    for keyword, value, comment in flux_calibration_cards(isCalibrated, fluxErr):
        set_header_card(stamped, keyword, value, comment)
    return stamped


def basic_header_scrubbing(log, settings, header, mode=PER_ARM_MODE, isTable=False):
    """
    *Clean up header keywords/values/comments to make the header ESO Phase 3 compliant*

    The per-arm mode keeps the ``ESO QC`` cards and every other ``HIERARCH ESO`` card except ``DPR``. The joined mode
    is for a header taken from the UV-VIS arm of a joined product: it also drops the ``DET``, ``INS``, ``SEQ`` and
    ``QC`` cards and keeps the ``OBS``, ``TPL`` and ``TEL`` cards.

    **Key Arguments:**

    - ``log`` -- the logger object
    - ``settings`` -- the settings dictionary
    - ``header`` -- the header to be scrubbed
    - ``mode`` -- ``PER_ARM_MODE`` or ``JOINED_MODE``. Default *PER_ARM_MODE*
    - ``isTable`` -- the header is for a 1D table product, so it also loses ``BUNIT``, ``SXSPRE`` and the ccdproc
      cards. An image header keeps them. Default *False*

    **Usage:**

    ```python
    from soxspipe.commonutils.phase3 import basic_header_scrubbing
    header = basic_header_scrubbing(log, settings, header)
    ```
    """
    log.debug("starting the ``basic_header_scrubbing`` method")
    from soxspipe.commonutils.fits_headers import set_header_card

    if mode not in HEADER_MODES:
        raise ValueError(f"basic_header_scrubbing: mode must be one of {HEADER_MODES}, not {mode!r}")

    for k in SCRUBBED_ESO_CARDS:
        try:
            header.pop(k)
        except KeyError as e:
            log.debug(f"basic_header_scrubbing: `header.pop(k)` failed, continuing: {e}")

    if "NAXIS" in header and header["NAXIS"] != 0 and "INHERIT" in header:
        del header["INHERIT"]

    # KEYWORDS TO DELETE
    deleteKw = ["ARCFILE"]
    for k in deleteKw:
        try:
            header.pop(k)
        except KeyError as e:
            log.debug(f"basic_header_scrubbing: `header.pop(k)` failed, continuing: {e}")

    # KEYWORDS TO RENAME
    renameKw = {"RADECSYS": "RADESYS", **RENAMED_ESO_CARDS}
    for oldKw, newKw in renameKw.items():
        if oldKw not in header:
            continue
        # A CARD THAT IS ALREADY THERE (THE TARGET POSITION SETS EQUINOX AND RADESYS) WINS OVER THE OLD ONE
        if newKw in header:
            header.pop(oldKw)
            continue
        comment = header.comments[oldKw]
        set_header_card(header, newKw, header.pop(oldKw), comment)

    if mode == JOINED_MODE:
        _drop_cards(header, [k for k in header if k.startswith(JOINED_DROPPED_PREFIXES)])
    if isTable:
        _drop_cards(header, TABLE_DROPPED_CARDS)

    log.debug("completed the ``basic_header_scrubbing`` method")
    return header


def _drop_cards(header, keywords):
    """*remove every card of each keyword from a header, whether or not it is there*"""
    for keyword in keywords:
        header.remove(keyword, ignore_missing=True, remove_all=True)


def sort_keywords(log, header):
    """
    *Neatly sort header keywords/values/comments*

    **Key Arguments:**

    - ``header`` -- the header to be sorted

    **Usage:**

    ```python
    from soxspipe.commonutils.phase3 import sort_keywords
    header = sort_keywords(log=log, header=frame.header)
    ```
    """
    from soxspipe.commonutils.fits_headers import set_header_card

    log.debug("starting the ``sort_keywords`` method")

    # NEATLY SORT KEYWORDS
    keywords = [k for k in header if len(k)]
    values = [header[k] for k in header if len(k)]
    comments = [header.comments[k] for k in header if len(k)]
    keywords, values, comments = zip(*sorted(zip(keywords, values, comments)))
    if "COMMENT" not in keywords and "HISTORY" not in keywords:
        header.clear()
        for k, v, c in zip(keywords, values, comments):
            if k == "COMMENT":
                set_header_card(header, k, v)
            else:
                set_header_card(header, k, v, c)

    log.debug("completed the ``sort_keywords`` method")
    return header


def add_qc_to_header(header, qc):
    """*write the QC rows flagged ``to_header`` into a FITS header as ``ESO QC <NAME>`` cards*

    FITS headers cannot hold NaN or infinite floats, so a row with a non-finite value is left out.

    **Key Arguments:**

    - ``header`` -- the astropy FITS header to update in place
    - ``qc`` -- the QC table, with ``qc_name``, ``qc_value``, ``qc_comment`` and ``to_header`` columns

    **Return:**

    - ``header`` -- the updated header
    """
    import numpy as np

    from soxspipe.commonutils.fits_headers import set_header_card

    for n, v, c, h in zip(
        qc["qc_name"].values,
        qc["qc_value"].values,
        qc["qc_comment"].values,
        qc["to_header"].values,
        strict=True,
    ):
        isMissing = isinstance(v, (float, np.floating)) and not np.isfinite(v)
        if h and not isMissing:
            keyword = f"ESO QC {n}".upper()
            set_header_card(header, keyword, v, fit_card_comment(keyword, v, c))
    return header


def fit_card_comment(keyword: str, value: object, comment: str | None) -> str | None:
    """*return the comment cut to the room an 80-character card leaves it, at the last word boundary that fits*

    Astropy cuts a comment that does not fit mid-word when the file is written. This cuts it at a word boundary
    instead, with no trailing separator. A comment that fits is returned unchanged, and ``None`` when no whole word
    fits.

    **Key Arguments:**

    - ``keyword`` -- the header keyword, with or without the ``HIERARCH`` prefix
    - ``value`` -- the card value
    - ``comment`` -- the card comment

    **Return:**

    - ``comment`` -- the comment that fits the card, or ``None``

    **Usage:**

    ```python
    from soxspipe.commonutils.phase3 import fit_card_comment
    comment = fit_card_comment("ESO QC SKY SHIFT O15 PX", -0.034, "Same shift as detector motion along dispersion")
    ```
    """
    import warnings

    from astropy.io import fits
    from astropy.io.fits.verify import VerifyWarning

    from soxspipe.commonutils.fits_headers import hierarch

    if not isinstance(comment, str) or not comment:
        return comment

    # MEASURE WITH A ONE-CHARACTER COMMENT: ASTROPY PADS A SHORT STRING VALUE ONLY WHEN A COMMENT FOLLOWS IT
    with warnings.catch_warnings():
        # A CARD WITH NO ROOM FOR THE PLACEHOLDER IS CUT AND WARNS HERE; THAT ONLY MEANS NO COMMENT FITS
        warnings.simplefilter("ignore", VerifyWarning)
        image = fits.Card(hierarch(keyword), value, COMMENT_PLACEHOLDER).image.rstrip()
    # A CUT PLACEHOLDER, OR A STRING VALUE SPREAD OVER CONTINUE CARDS, LEAVES NO ROOM FOR A COMMENT
    isOneCard = len(image) <= fits.Card.length
    if not isOneCard or not image.endswith(COMMENT_SEPARATOR + COMMENT_PLACEHOLDER):
        return None
    room = fits.Card.length - len(image) + len(COMMENT_PLACEHOLDER)
    if len(comment) <= room:
        return comment

    # CUT AT THE LAST SPACE THAT LEAVES A WHOLE WORD, THEN DROP ANY SEPARATOR LEFT AT THE END
    cut = comment[: room + 1].rfind(" ")
    fitted = comment[:cut].rstrip(TRAILING_SEPARATORS) if cut > 0 else ""
    return fitted or None


def pipe_id():
    """*return the pipeline identification string, as the ``ESO PRO REC1 PIPE ID`` card holds it*

    **Return:**

    - ``pipeId`` -- the string ``soxspipe/v<version>``

    **Usage:**

    ```python
    from soxspipe.commonutils.phase3 import pipe_id
    set_header_card(header, "PROCSOFT", pipe_id())
    ```
    """
    from soxspipe.__version__ import __version__

    return f"{PIPE_ID_PREFIX}{__version__}"


def header_card_faults(header: Header, hduName: str) -> list[str]:
    """*return a message for each card of a header that ESO rejects*

    ESO rejects a string value over 68 characters, and any ``CONTINUE`` card. A card that astropy would write as
    ``CONTINUE`` cards is the same fault. Commentary cards are not values and are not checked.

    **Key Arguments:**

    - ``header`` -- the header to check
    - ``hduName`` -- the name of the HDU, for the messages

    **Return:**

    - ``faults`` -- a list of messages, empty when the header is fine

    **Usage:**

    ```python
    from soxspipe.commonutils.phase3 import header_card_faults
    faults = header_card_faults(header, "primary")
    ```
    """
    faults = []
    for card in header.cards:
        keyword = card.keyword
        if keyword in ("COMMENT", "HISTORY", ""):
            continue
        if keyword == "CONTINUE":
            faults.append(f"The {hduName} header holds a CONTINUE card, which ESO rejects")
        elif isinstance(card.value, str) and len(card.value) > MAX_VALUE_LENGTH:
            faults.append(
                f"The {hduName} header value of {keyword} is {len(card.value)} characters, over the "
                f"{MAX_VALUE_LENGTH} that ESO accepts"
            )
        elif len(card.image) > CARD_LENGTH:
            faults.append(f"The {hduName} header card {keyword} is too long for one card and would need CONTINUE cards")
    return faults


def validate_header_cards(header: Header, hduName: str) -> None:
    """*raise an error when a header holds a card that ESO rejects*

    **Key Arguments:**

    - ``header`` -- the header to check
    - ``hduName`` -- the name of the HDU, for the error message

    **Raises:**

    - `ValueError` for the first card that ``header_card_faults`` finds

    **Usage:**

    ```python
    from soxspipe.commonutils.phase3 import validate_header_cards
    validate_header_cards(header, "primary")
    ```
    """
    faults = header_card_faults(header, hduName)
    if faults:
        raise ValueError(faults[0])


def _set_identification_cards(header, filePath):
    """*set the fixed identification cards of a product and remove the primary header's ``EXTNAME``*"""
    import os

    from soxspipe.commonutils.fits_headers import set_header_card

    header.remove("EXTNAME", ignore_missing=True, remove_all=True)
    set_header_card(header, "ORIGFILE", os.path.basename(str(filePath)), "File name of this product")
    set_header_card(header, "ORIGIN", ORIGIN_VALUE, "Processing system")
    set_header_card(header, "PROCSOFT", pipe_id(), "Data reduction software")
    set_header_card(header, "REFERENC", "", "Reference publication")


def _tables_to_hdus(
    tables: Sequence[Table | pd.DataFrame], kw: Callable[[str], str], dropCards: Iterable[str] = ()
) -> list[fits.BinTableHDU]:
    """*convert tables to FITS binary table HDUs, each without the cards in ``dropCards``, with air-wavelength UCDs*"""
    from astropy.io import fits
    from astropy.table import Table

    from soxspipe.commonutils.air_wavelength import mark_air_wavelength_columns

    hdus = []
    for table in tables:
        if not isinstance(table, Table):
            table = Table.from_pandas(table)
        hdu = fits.table_to_hdu(table)
        _drop_cards(hdu.header, dropCards)
        mark_air_wavelength_columns(hdu, kw)
        hdus.append(hdu)
    return hdus


def write_fits_table_to_disk(log, settings, header, tables, filePath, qc=None, phase3=None, extname=None, strict=False):
    """
    *Write a fits table to disk, with ESO Phase 3 header hygiene when asked*

    A plain call scrubs and sorts the header and writes the table as it always has. With ``phase3`` set, the primary
    header gets ``ORIGFILE`` (the file's own name), ``ORIGIN``, ``PROCSOFT`` and ``REFERENC``, and no ``EXTNAME``, and
    every HDU loses ``BUNIT``, ``SXSPRE`` and the ccdproc cards. With ``strict`` set as well, the write raises a
    ``ValueError``, and writes no file, when a header holds a string value over 68 characters or a ``CONTINUE`` card.
    Only a product sent to ESO needs ``strict``: a merged spectrum has a file name, and so an ``ORIGFILE``, of 84 to
    100 characters. In both modes every wavelength column gets ``TUCDn = 'em.wl;obs.atmos'``, because the
    wavelengths are in air (see ``air_wavelength``).

    **Key Arguments:**

    - ``log`` -- the logger object
    - ``settings`` -- the settings dictionary
    - ``header`` -- the header to be written to disk
    - ``tables`` -- the tables to be written to disk, one extension each
    - ``filePath`` -- the path to the output file
    - ``qc`` -- a dataframe containing QC metrics to be added to the header (default: None)
    - ``phase3`` -- ``PER_ARM_MODE`` or ``JOINED_MODE``, the Phase 3 header carry-over rules; ``None`` writes a plain
      table (default: None)
    - ``extname`` -- the ``EXTNAME`` of the first table, e.g. ``SPECTRUM``; needs ``phase3``
      (default: None, no ``EXTNAME``)
    - ``strict`` -- refuse a value over 68 characters or a ``CONTINUE`` card; needs ``phase3`` (default: False)

    **Usage:**

    ```python
    from soxspipe.commonutils.phase3 import write_fits_table_to_disk
    write_fits_table_to_disk(log=log, settings=settings, header=header, tables=[table], filePath=filePath, qc=qc)
    ```
    """
    log.debug("starting the ``write_fits_table_to_disk`` method")
    from astropy.io import fits

    from soxspipe.commonutils.atomic_fits import write_hdulist_atomically
    from soxspipe.commonutils.keyword_lookup import keyword_lookup

    if phase3 is None and (extname or strict):
        raise ValueError("write_fits_table_to_disk: extname and strict need phase3")

    # ONE KEYWORD LOOKUP PER WRITE, FOR THE AIR-WAVELENGTH UCD OF EVERY TABLE
    kw = keyword_lookup(log=log, settings=settings).get
    if phase3 is not None:
        tableExensions, header = _phase3_parts(log, settings, header, tables, filePath, qc, phase3, extname, strict, kw)
    else:
        if qc is not None:
            # ADD QC METRICS TO HEADER
            add_qc_to_header(header, qc)
        tableExensions = _tables_to_hdus(tables, kw)
        header = basic_header_scrubbing(log, settings, header)
        header = sort_keywords(log, header)

    priHDU = fits.PrimaryHDU(header=header)
    hduList = fits.HDUList([priHDU] + tableExensions)
    hduList.verify("fix")
    write_hdulist_atomically(hduList, filePath, checksum=True, overwrite=True)

    log.debug("completed the ``write_fits_table_to_disk`` method")


def _phase3_parts(log, settings, header, tables, filePath, qc, mode, extname, strict, kw):
    """*build the table HDUs and primary header of a Phase 3 product, validated when ``strict``*

    The caller's QC rows are added after the scrub, so a joined product keeps them while it drops the QC cards that
    came from the arm header.
    """
    tableExensions = _tables_to_hdus(tables, kw, dropCards=TABLE_DROPPED_CARDS)
    if extname and tableExensions:
        tableExensions[0].name = extname

    header = basic_header_scrubbing(log, settings, header, mode=mode, isTable=True)
    if qc is not None:
        add_qc_to_header(header, qc)
    _set_identification_cards(header, filePath)
    header = sort_keywords(log, header)

    if strict:
        validate_header_cards(header, "primary")
        for index, hdu in enumerate(tableExensions, start=1):
            validate_header_cards(hdu.header, f"extension {index}")
    return tableExensions, header
