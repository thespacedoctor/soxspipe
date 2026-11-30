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
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils.qual_bits import QUAL_COLUMN, QUAL_NO_DATA
from soxspipe.commonutils.spectrum_columns import (
    BACKGROUND_COLUMN,
    ERR_COLUMN,
    ERR_COUNTS_COLUMN,
    EXPOSURE_COLUMN,
    FLUX_COLUMN,
    FLUX_COUNTS_COLUMN,
    WAVE_COLUMN,
    require_error_column,
)

if TYPE_CHECKING:
    from astropy.io.fits import Header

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
# SPECTRUM IN COUNTS (THE STANDARD) AND -2 FOR AN ABSOLUTE ONE, WHOSE ERROR IS NOT A SINGLE NUMBER (DY-2393)
FLUXCAL_ABSOLUTE = "ABSOLUTE"
FLUXCAL_UNCALIBRATED = "UNCALIBRATED"
FLUXERR_ABSOLUTE = -2.0
FLUXERR_UNCALIBRATED = -1.0


def flux_calibration_cards(isCalibrated: bool) -> list[tuple[str, Any, str]]:
    """*the* ``FLUXCAL``, ``TOT_FLUX`` *and* ``FLUXERR`` *cards of a merged spectrum*

    **Key Arguments:**

    - ``isCalibrated`` -- True when a response was applied to the spectrum, False for a spectrum in counts

    **Return:**

    - ``cards`` -- ``(keyword, value, comment)`` tuples

    **Usage:**

    ```python
    from soxspipe.commonutils.phase3 import flux_calibration_cards
    for keyword, value, comment in flux_calibration_cards(isCalibrated=True):
        set_header_card(header, keyword, value, comment)
    ```
    """
    fluxCal = FLUXCAL_ABSOLUTE if isCalibrated else FLUXCAL_UNCALIBRATED
    fluxErr = FLUXERR_ABSOLUTE if isCalibrated else FLUXERR_UNCALIBRATED
    return [
        ("FLUXCAL", fluxCal, "Flux calibration status"),
        ("TOT_FLUX", False, "No slit-loss correction applied"),
        ("FLUXERR", fluxErr, "Flux error is not a single value" if isCalibrated else "Spectrum is not calibrated"),
    ]


def with_flux_calibration_cards(header: Header, isCalibrated: bool) -> Header:
    """*give a header the flux-calibration cards, on a copy*

    **Key Arguments:**

    - ``header`` -- the header to stamp. It is not changed
    - ``isCalibrated`` -- True when a response was applied to the spectrum, False for a spectrum in counts

    **Return:**

    - ``stamped`` -- a copy of ``header`` with ``FLUXCAL``, ``TOT_FLUX`` and ``FLUXERR``

    **Usage:**

    ```python
    from soxspipe.commonutils.phase3 import with_flux_calibration_cards
    header = with_flux_calibration_cards(header, isCalibrated=False)
    ```
    """
    from soxspipe.commonutils.fits_headers import set_header_card

    stamped = copy.deepcopy(header)
    for keyword, value, comment in flux_calibration_cards(isCalibrated):
        set_header_card(stamped, keyword, value, comment)
    return stamped


# THE TABLE OF A SPECTRUM PRODUCT: THE DATA MODEL, AND THE UNITS, UCDS AND UTYPES OF ITS COLUMNS (DY-2293)
SPECTRUM_VOCLASS = "SPECTRUM v2.0"
WAVE_UNIT = "nm"
FLUX_UNIT = "erg.cm**(-2).s**(-1).angstrom**(-1)"
COUNT_UNIT = "count"
EXPOSURE_UNIT = "s"
# THE FLUX AND ERROR COLUMNS KEEP THEIR UCDS WHETHER THEY HOLD A PHYSICAL FLUX OR COUNTS, ONLY THE QUANTITY CHANGES
CALIBRATED_QUANTITY = "phot.flux.density;em.wl"
UNCALIBRATED_QUANTITY = "phot.count"
# THE PIXEL TYPES OF THE COLUMNS: DOUBLE FOR THE EXACT WAVELENGTH GRID, A 32-BIT INTEGER FOR QUAL, SINGLE FOR THE REST
SPECTRUM_DTYPES = {WAVE_COLUMN: "float64", QUAL_COLUMN: "int32"}
SINGLE_PRECISION = "float32"
# THE COLUMNS THAT HOLD THE MAIN FLUX AND ITS ERROR. A BIN WHERE ONE OF THEM IS NOT FINITE HAS NO DATA
MAIN_VALUE_COLUMNS = (FLUX_COLUMN, ERR_COLUMN, FLUX_COUNTS_COLUMN, ERR_COUNTS_COLUMN)


@dataclass(frozen=True)
class phase3_spectrum:
    """*a merged spectrum as the one-row ``SPECTRUM v2.0`` table, with the primary header cards that go with it*

    **Key Arguments:**

    - ``table`` -- an astropy table of one row, one array in each cell, with the unit of each column and the ``TUCD``,
      ``TUTYP``, ``TCOMM``, ``TDMIN`` and ``TDMAX`` cards, ``VOCLASS`` and ``NELEM`` in its ``meta``
    - ``cards`` -- the ``(keyword, value, comment)`` cards for the primary header: ``FLUXCAL``, ``TOT_FLUX``,
      ``FLUXERR``, ``WAVELMIN``, ``WAVELMAX``, ``SPEC_BIN`` and ``SNR``
    """

    table: Any
    cards: tuple[tuple[str, Any, str], ...]


def _column_descriptors(isCalibrated: bool) -> dict[str, tuple[str, str, str, str]]:
    """*the ``(unit, TUCD, TUTYP, TCOMM)`` of each column of the table, by name*

    The main flux and error carry ``meta.main``. ``BGFLUX`` has the unit and the UCD of ``FLUX`` without it (Req-7 of
    the standard). ``EXPOSURE`` has an empty UType (Req-10).
    """
    quantity = CALIBRATED_QUANTITY if isCalibrated else UNCALIBRATED_QUANTITY
    fluxUnit = FLUX_UNIT if isCalibrated else COUNT_UNIT
    return {
        WAVE_COLUMN: (WAVE_UNIT, "em.wl;obs.atmos", "spec:Data.SpectralAxis.Value", "Wavelength in air"),
        FLUX_COLUMN: (
            fluxUnit,
            f"{quantity};src.net;meta.main",
            "spec:Data.FluxAxis.Value",
            "Sky-subtracted flux" if isCalibrated else "Sky-subtracted counts",
        ),
        ERR_COLUMN: (
            fluxUnit,
            f"stat.error;{quantity};src.net;meta.main",
            "spec:Data.FluxAxis.Accuracy.StatError",
            "1-sigma statistical error of FLUX",
        ),
        QUAL_COLUMN: ("", "meta.code.qual", "spec:Data.FluxAxis.Accuracy.QualityStatus", "Quality bits, 0 is good"),
        BACKGROUND_COLUMN: (
            fluxUnit,
            f"{quantity};src.net",
            "spec:Data.BackgroundModel.Value",
            "Sky summed over the extraction aperture",
        ),
        FLUX_COUNTS_COLUMN: (COUNT_UNIT, "phot.count;src.net", "eso:Data.FluxAxis.Value", "Extracted counts"),
        ERR_COUNTS_COLUMN: (
            COUNT_UNIT,
            "stat.error;phot.count;src.net",
            "eso:Data.FluxAxis.Accuracy.StatError",
            "1-sigma error of FLUX_COUNTS",
        ),
        EXPOSURE_COLUMN: (EXPOSURE_UNIT, "time.duration;obs.exposure", "", "Exposure time behind each bin"),
    }


def _source_columns(spectrum: Any, isCalibrated: bool, qc: Any) -> dict[str, Any]:
    """*the arrays of the table from a merged spectrum, before they are cleaned, in the order of the table*

    A spectrum in counts has its counts copied into ``FLUX`` and ``ERR``, and no count columns of its own. A stare
    spectrum in counts has ``BGFLUX`` in counts too, from ``SKY_COUNTS`` and the aperture width of ``qc``, so the
    columns share a unit. A calibrated spectrum has the ``BGFLUX`` column that the flux calibration wrote, or none.
    """
    import numpy as np

    from soxspipe.commonutils.background_flux import background_counts

    require_error_column(spectrum.columns, isSoxs=True)
    needed = [WAVE_COLUMN, FLUX_COUNTS_COLUMN] + ([FLUX_COLUMN, ERR_COLUMN] if isCalibrated else [])
    missing = [name for name in needed if name not in spectrum.columns]
    if missing:
        raise ValueError(f"The spectrum lacks the column(s) {', '.join(missing)}, so it cannot be written.")

    def values(name: str) -> Any:
        return np.asarray(spectrum[name], dtype=np.float64)

    columns = {
        WAVE_COLUMN: values(WAVE_COLUMN),
        FLUX_COLUMN: values(FLUX_COLUMN if isCalibrated else FLUX_COUNTS_COLUMN),
        ERR_COLUMN: values(ERR_COLUMN if isCalibrated else ERR_COUNTS_COLUMN),
        QUAL_COLUMN: (
            np.asarray(spectrum[QUAL_COLUMN], dtype=np.int64)
            if QUAL_COLUMN in spectrum.columns
            else np.zeros(len(spectrum), dtype=np.int64)
        ),
    }
    if BACKGROUND_COLUMN in spectrum.columns:
        columns[BACKGROUND_COLUMN] = values(BACKGROUND_COLUMN)
    elif not isCalibrated and (background := background_counts(spectrum, qc)) is not None:
        columns[BACKGROUND_COLUMN] = background
    if isCalibrated:
        columns[FLUX_COUNTS_COLUMN] = values(FLUX_COUNTS_COLUMN)
        columns[ERR_COUNTS_COLUMN] = values(ERR_COUNTS_COLUMN)
    if EXPOSURE_COLUMN in spectrum.columns:
        columns[EXPOSURE_COLUMN] = values(EXPOSURE_COLUMN)
    return columns


def _clean_columns(columns: dict[str, Any]) -> dict[str, Any]:
    """*trim the arrays to the bins that hold data, and zero every bin in them that does not*

    A bin is usable when its flux, error and counts are finite and ``QUAL`` has no ``QUAL_NO_DATA`` bit. The arrays
    start at the first usable bin and end at the last: a response covers a range, and ``FLUX`` is NaN outside it. Every
    other bin is kept and gets all its values set to 0 and ``QUAL_NO_DATA`` added, so the table holds no NaN and no
    infinity. A non-finite ``BGFLUX`` alone is set to 0, with no flag, because ``QUAL`` describes the main flux.
    """
    import numpy as np

    isUsable = (columns[QUAL_COLUMN] & QUAL_NO_DATA) == 0
    for name in MAIN_VALUE_COLUMNS:
        if name in columns:
            isUsable &= np.isfinite(columns[name])
    if not isUsable.any():
        raise ValueError("The spectrum has no bin with data, so there is no spectrum to write.")
    usable = np.flatnonzero(isUsable)
    kept = slice(usable[0], usable[-1] + 1)
    isBad = ~isUsable[kept]
    cleaned = {name: values[kept].copy() for name, values in columns.items()}
    for name in (*MAIN_VALUE_COLUMNS, BACKGROUND_COLUMN):
        if name in cleaned:
            cleaned[name][isBad | ~np.isfinite(cleaned[name])] = 0.0
    cleaned[QUAL_COLUMN][isBad] |= QUAL_NO_DATA
    return cleaned


def _check_axes(columns: dict[str, Any]) -> None:
    """*raise when ``WAVE`` is not finite and strictly rising, or ``EXPOSURE`` is not finite and above 0*"""
    import numpy as np

    wave = columns[WAVE_COLUMN]
    if not (np.isfinite(wave).all() and (np.diff(wave) > 0).all()):
        raise ValueError("The wavelength of the spectrum needs to be finite and strictly rising.")
    exposure = columns.get(EXPOSURE_COLUMN)
    if exposure is not None and not (np.isfinite(exposure).all() and (exposure > 0).all()):
        raise ValueError("The exposure time of every bin needs to be finite and above 0 s.")


def _spectrum_table(columns: dict[str, Any], isCalibrated: bool) -> Any:
    """*build the one-row table from the cleaned arrays, with the column cards in its ``meta``*"""
    import numpy as np
    from astropy import units as u
    from astropy.table import Column, Table

    descriptors = _column_descriptors(isCalibrated)
    table = Table()
    for index, (name, values) in enumerate(columns.items(), start=1):
        unit, ucd, utype, comment = descriptors[name]
        dtype = SPECTRUM_DTYPES.get(name, SINGLE_PRECISION)
        # AN UNRECOGNISED UNIT IS WRITTEN AS GIVEN, SO THE TUNIT STRINGS ARE THE ONES THE STANDARD AND DY-2293 USE
        table[name] = Column([np.asarray(values, dtype=dtype)], unit=u.UnrecognizedUnit(unit) if unit else "")
        table.meta.update({f"TUCD{index}": ucd, f"TUTYP{index}": utype, f"TCOMM{index}": comment})
    wave = columns[WAVE_COLUMN]
    table.meta.update({"TDMIN1": float(wave.min()), "TDMAX1": float(wave.max())})
    table.meta.update({"VOCLASS": SPECTRUM_VOCLASS, "NELEM": int(wave.size)})
    return table


def _range_cards(table: Any) -> list[tuple[str, Any, str]]:
    """*the ``WAVELMIN``, ``WAVELMAX``, ``SPEC_BIN`` and ``SNR`` cards of the values in the table*

    They are computed from the arrays as the table holds them, single precision included, so the file and its cards
    agree. ``SNR`` is the median of ``FLUX / ERR`` over the bins with ``QUAL`` 0, as the standard defines it.
    """
    import numpy as np

    wave = np.asarray(table[WAVE_COLUMN][0], dtype=np.float64)
    if wave.size < 2:
        raise ValueError("The spectrum needs at least 2 bins to give a wavelength range and a bin size.")
    flux = np.asarray(table[FLUX_COLUMN][0], dtype=np.float64)
    err = np.asarray(table[ERR_COLUMN][0], dtype=np.float64)
    isGood = (np.asarray(table[QUAL_COLUMN][0]) == 0) & (err > 0)
    if not isGood.any():
        raise ValueError("Every bin of the spectrum has a quality flag or no error, so its SNR cannot be measured.")
    return [
        ("WAVELMIN", float(wave[0]), "[nm] Minimum wavelength, air"),
        ("WAVELMAX", float(wave[-1]), "[nm] Maximum wavelength, air"),
        ("SPEC_BIN", float(np.median(np.diff(wave))), "[nm] Median wavelength step"),
        ("SNR", float(np.median(flux[isGood] / err[isGood])), "Median signal-to-noise per bin"),
    ]


def phase3_spectrum_projection(spectrum: Any, isCalibrated: bool, qc: Any = None) -> phase3_spectrum:
    """*project a merged spectrum onto the one-row ``SPECTRUM v2.0`` table that ESO expects*

    The columns are ``WAVE``, ``FLUX``, ``ERR``, ``QUAL``, ``BGFLUX`` (a stare spectrum only), ``FLUX_COUNTS``,
    ``ERR_COUNTS`` and ``EXPOSURE`` (a joined spectrum only), each with its unit, UCD and UType (DY-2293). The arrays
    are trimmed to the range the response covers, the leading and trailing bins that have no usable value, and hold
    no NaN or infinity: a bin with a non-finite value gets 0 and ``QUAL_NO_DATA``. A spectrum in counts has the counts
    copied into ``FLUX`` and ``ERR`` and no count columns. ``WAVE`` is in air and keeps full precision, and the other
    columns are written in single precision, with no rounding. The spectrum is not changed.

    **Key Arguments:**

    - ``spectrum`` -- the merged spectrum (data frame or table) of a SOXS arm, or the ``table`` of a joined spectrum.
      It needs ``WAVE``, ``FLUX_COUNTS`` and ``ERR_COUNTS``, and, when calibrated, ``FLUX`` and ``ERR``. It may have
      ``QUAL``, ``BGFLUX``, ``SKY_COUNTS`` and ``EXPOSURE``. Any other column, ``SNR`` included, is left out
    - ``isCalibrated`` -- *True* when a response was applied, *False* for a spectrum in counts
    - ``qc`` -- the QC table that holds the ``EXTRACT APERTURE WIDTH`` row. It gives a spectrum in counts its
      ``BGFLUX``. Default *None*

    **Return:**

    - ``projection`` -- the ``phase3_spectrum``: the table, and the ``FLUXCAL``, ``TOT_FLUX``, ``FLUXERR``,
      ``WAVELMIN``, ``WAVELMAX``, ``SPEC_BIN`` and ``SNR`` cards for the primary header

    **Raises:**

    - ``ValueError`` -- if the spectrum lacks a column, holds the pre-DY-2350 ``VARIANCE`` column, has a ``WAVE`` that
      is not finite and strictly rising, has no bin with data, has fewer than 2 bins, has no bin with ``QUAL`` 0 to
      measure the SNR from, or has an ``EXPOSURE`` that is not finite and above 0

    **Usage:**

    ```python
    from soxspipe.commonutils.phase3 import phase3_spectrum_projection, write_fits_table_to_disk

    projection = phase3_spectrum_projection(mergedSpectrum, isCalibrated=True)
    for keyword, value, comment in projection.cards:
        set_header_card(header, keyword, value, comment)
    write_fits_table_to_disk(
        log, settings, header, [projection.table], filePath, phase3=PER_ARM_MODE, extname="SPECTRUM", strict=True
    )
    ```
    """
    columns = _source_columns(spectrum, isCalibrated, qc)
    _check_axes(columns)
    table = _spectrum_table(_clean_columns(columns), isCalibrated)
    return phase3_spectrum(table=table, cards=(*flux_calibration_cards(isCalibrated), *_range_cards(table)))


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


def _tables_to_hdus(tables, dropCards=()):
    """*convert tables to FITS binary table HDUs, each without the cards in ``dropCards``*"""
    from astropy.io import fits
    from astropy.table import Table

    hdus = []
    for table in tables:
        if not isinstance(table, Table):
            table = Table.from_pandas(table)
        hdu = fits.table_to_hdu(table)
        _drop_cards(hdu.header, dropCards)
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
    100 characters.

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

    if phase3 is None and (extname or strict):
        raise ValueError("write_fits_table_to_disk: extname and strict need phase3")

    if phase3 is not None:
        tableExensions, header = _phase3_parts(log, settings, header, tables, filePath, qc, phase3, extname, strict)
    else:
        if qc is not None:
            # ADD QC METRICS TO HEADER
            add_qc_to_header(header, qc)
        tableExensions = _tables_to_hdus(tables)
        header = basic_header_scrubbing(log, settings, header)
        header = sort_keywords(log, header)

    priHDU = fits.PrimaryHDU(header=header)
    hduList = fits.HDUList([priHDU] + tableExensions)
    hduList.verify("fix")
    write_hdulist_atomically(hduList, filePath, checksum=True, overwrite=True)

    log.debug("completed the ``write_fits_table_to_disk`` method")


def _phase3_parts(log, settings, header, tables, filePath, qc, mode, extname, strict):
    """*build the table HDUs and primary header of a Phase 3 product, validated when ``strict``*

    The caller's QC rows are added after the scrub, so a joined product keeps them while it drops the QC cards that
    came from the arm header.
    """
    tableExensions = _tables_to_hdus(tables, dropCards=TABLE_DROPPED_CARDS)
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
