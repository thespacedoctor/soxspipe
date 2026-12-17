#!/usr/bin/env python
"""
*project a merged spectrum onto the one-row* ``SPECTRUM v2.0`` *table of an ESO Phase 3 product*

The columns, their units, UCDs, UTypes and formats are the ones DY-2293 settled. The unit strings are public constants
here, so every writer of a Phase 3 table (the 1D projection, the 2D spectrum) uses the same ones. The checker
(``phase3_check_spectrum_columns``) writes its expected values out on its own, so a wrong writer cannot pass its check.

Author
: David Young

Date Created
: November 30, 2026
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils.phase3 import flux_calibration_cards
from soxspipe.commonutils.qual_bits import QUAL_COLUMN, QUAL_NO_DATA, no_data_mask
from soxspipe.commonutils.spectrum_columns import (
    BACKGROUND_COLUMN,
    BACKGROUND_COUNTS_COLUMN,
    ERR_COLUMN,
    ERR_COUNTS_COLUMN,
    EXPOSURE_COLUMN,
    FLUX_BOXCAR_COLUMN,
    FLUX_BOXCAR_COUNTS_COLUMN,
    FLUX_COLUMN,
    FLUX_COUNTS_COLUMN,
    WAVE_COLUMN,
    require_error_column,
)

if TYPE_CHECKING:
    from astropy.table import Table

# THE TABLE OF A SPECTRUM PRODUCT: THE DATA MODEL, AND THE UNITS, UCDS AND UTYPES OF ITS COLUMNS (DY-2293)
SPECTRUM_VOCLASS = "SPECTRUM v2.0"
WAVE_UNIT = "nm"
# THE MEDIUM OF THE WAVELENGTHS: SOXS LINE LISTS AND WAVELENGTH SOLUTIONS ARE IN AIR (DY-2256)
WAVE_MEDIUM = "air"
CALIBRATED_FLUX_UNIT = "erg.cm**(-2).s**(-1).angstrom**(-1)"
COUNTS_UNIT = "count"
EXPOSURE_UNIT = "s"
# THE FLUX AND ERROR COLUMNS KEEP THEIR UCDS WHETHER THEY HOLD A PHYSICAL FLUX OR COUNTS, ONLY THE QUANTITY CHANGES
CALIBRATED_QUANTITY = "phot.flux.density;em.wl"
UNCALIBRATED_QUANTITY = "phot.count"
# THE PIXEL TYPES OF THE COLUMNS: DOUBLE FOR THE EXACT WAVELENGTH GRID, A 32-BIT INTEGER FOR QUAL, SINGLE FOR THE REST
SPECTRUM_DTYPES = {WAVE_COLUMN: "float64", QUAL_COLUMN: "int32"}
SINGLE_PRECISION = "float32"
# THE COLUMNS THAT HOLD THE MAIN FLUX AND ITS ERROR. A BIN WHERE ONE OF THEM IS NOT FINITE HAS NO DATA
MAIN_VALUE_COLUMNS = (FLUX_COLUMN, ERR_COLUMN, FLUX_COUNTS_COLUMN, ERR_COUNTS_COLUMN)
# THE COLUMNS THAT HOLD A FLUX THAT DEPENDS ON THE MAIN ONE BUT DOES NOT SET IT. A NON-FINITE VALUE IN ONE OF THEM IS 0
# AND RAISES NO FLAG, BECAUSE QUAL DESCRIBES THE MAIN FLUX
SIDE_VALUE_COLUMNS = (BACKGROUND_COLUMN, FLUX_BOXCAR_COLUMN, BACKGROUND_COUNTS_COLUMN)


class Phase3SpectrumError(ValueError):
    """*the spectrum cannot be projected onto the one-row Phase 3 table, because of its data*"""


@dataclass(frozen=True)
class phase3_spectrum:
    """*a merged spectrum as the one-row ``SPECTRUM v2.0`` table, with the primary header cards that go with it*

    **Key Arguments:**

    - ``table`` -- an astropy table of one row, one array in each cell, with the unit of each column and the ``TUCD``,
      ``TUTYP``, ``TCOMM``, ``TDMIN`` and ``TDMAX`` cards, ``VOCLASS`` and ``NELEM`` in its ``meta``
    - ``cards`` -- the ``(keyword, value, comment)`` cards for the primary header: ``FLUXCAL``, ``TOT_FLUX``,
      ``FLUXERR``, ``WAVELMIN``, ``WAVELMAX``, ``SPEC_BIN`` and ``SNR``
    """

    table: Table
    cards: tuple[tuple[str, Any, str], ...]

    def card_value(self, keyword: str) -> Any:
        """*the value of one of the primary header cards of the projection*

        **Key Arguments:**

        - ``keyword`` -- the card keyword, for example ``FLUXCAL``

        **Return:**

        - ``value`` -- the value of the card

        **Raises:**

        - ``KeyError`` -- if the projection has no such card

        **Usage:**

        ```python
        isAbsolute = projection.card_value("FLUXCAL") == FLUXCAL_ABSOLUTE
        ```
        """
        for cardKeyword, value, _ in self.cards:
            if cardKeyword == keyword:
                return value
        raise KeyError(f"The projection has no {keyword} card.")


def _column_descriptors(isCalibrated: bool) -> dict[str, tuple[str, str, str, str]]:
    """*the ``(unit, TUCD, TUTYP, TCOMM)`` of each column of the table, by name*

    The main flux and error carry ``meta.main``. ``BGFLUX`` has the unit and the UCD of ``FLUX`` without it (Req-7 of
    the standard). ``FLUX_BOXCAR`` has the unit of ``FLUX`` and its UCD without ``src.net`` and ``meta.main``.
    ``EXPOSURE`` has an empty UType (Req-10). ``BGFLUX_COUNTS`` has the unit and the UCD of ``FLUX_COUNTS``, and an
    ``eso:`` UType, because ``BGFLUX`` holds the ``spec:`` one (section 5 of the standard, DY-2787).
    """
    quantity = CALIBRATED_QUANTITY if isCalibrated else UNCALIBRATED_QUANTITY
    fluxUnit = CALIBRATED_FLUX_UNIT if isCalibrated else COUNTS_UNIT
    return {
        WAVE_COLUMN: (WAVE_UNIT, "em.wl;obs.atmos", "spec:Data.SpectralAxis.Value", f"Wavelength in {WAVE_MEDIUM}"),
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
        FLUX_COUNTS_COLUMN: (COUNTS_UNIT, "phot.count;src.net", "eso:Data.FluxAxis.Value", "Extracted counts"),
        ERR_COUNTS_COLUMN: (
            COUNTS_UNIT,
            "stat.error;phot.count;src.net",
            "eso:Data.FluxAxis.Accuracy.StatError",
            "1-sigma error of FLUX_COUNTS",
        ),
        EXPOSURE_COLUMN: (EXPOSURE_UNIT, "time.duration;obs.exposure", "", "Exposure time behind each bin"),
        # NO meta.main (IT STAYS ON FLUX), NO src.net AND AN EMPTY UTYPE, AS NO UTYPE OF THE STANDARD FITS (DY-1339)
        FLUX_BOXCAR_COLUMN: (fluxUnit, quantity, "", "robust boxcar extraction"),
        BACKGROUND_COUNTS_COLUMN: (
            COUNTS_UNIT,
            "phot.count;src.net",
            "eso:Data.BackgroundModel.Value",
            "Sky counts summed over the extraction aperture",
        ),
    }


def _require_source_columns(spectrum: Any, isCalibrated: bool) -> None:
    """*raise ``Phase3SpectrumError`` when the spectrum lacks the SOXS error column or a column it needs*"""
    try:
        require_error_column(spectrum.columns, isSoxs=True)
    except ValueError as error:
        raise Phase3SpectrumError(str(error)) from error
    needed = [WAVE_COLUMN, FLUX_COUNTS_COLUMN] + ([FLUX_COLUMN, ERR_COLUMN] if isCalibrated else [])
    missing = [name for name in needed if name not in spectrum.columns]
    if missing:
        raise Phase3SpectrumError(f"The spectrum lacks the column(s) {', '.join(missing)}, so it cannot be written.")


def _background_array(spectrum: Any, isCalibrated: bool, qc: Any) -> Any:
    """*the ``BGFLUX`` array of the spectrum, or None when it has none*

    A calibrated spectrum has the ``BGFLUX`` column that the flux calibration wrote, or none. A stare spectrum in counts
    gets it from ``SKY_COUNTS`` and the aperture width of ``qc``.
    """
    import numpy as np

    from soxspipe.commonutils.background_flux import background_counts

    if BACKGROUND_COLUMN in spectrum.columns:
        return np.asarray(spectrum[BACKGROUND_COLUMN], dtype=np.float64)
    if isCalibrated:
        return None
    try:
        return background_counts(spectrum, qc)
    except ValueError as error:
        raise Phase3SpectrumError(str(error)) from error


def _source_columns(spectrum: Any, isCalibrated: bool, qc: Any) -> dict[str, Any]:
    """*the arrays of the table from a merged spectrum, before they are cleaned, in the order of the table*

    A spectrum in counts has its counts copied into ``FLUX`` and ``ERR``, and no count columns of its own. A stare
    spectrum in counts has ``BGFLUX`` in counts too, so the columns share a unit (see ``_background_array``). The robust
    boxcar ``FLUX_BOXCAR`` comes after every older column, ``EXPOSURE`` included, so they keep their places (DY-1339).
    ``BGFLUX_COUNTS`` comes last of all, and only for a calibrated spectrum that has it and ``BGFLUX`` (DY-2787): an
    earlier spectrum lacks it, and a spectrum in counts has its sky counts in ``BGFLUX`` already.
    """
    import numpy as np

    _require_source_columns(spectrum, isCalibrated)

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
    background = _background_array(spectrum, isCalibrated, qc)
    if background is not None:
        columns[BACKGROUND_COLUMN] = background
    if isCalibrated:
        columns[FLUX_COUNTS_COLUMN] = values(FLUX_COUNTS_COLUMN)
        columns[ERR_COUNTS_COLUMN] = values(ERR_COUNTS_COLUMN)
    if EXPOSURE_COLUMN in spectrum.columns:
        columns[EXPOSURE_COLUMN] = values(EXPOSURE_COLUMN)
    boxcarName = FLUX_BOXCAR_COLUMN if isCalibrated else FLUX_BOXCAR_COUNTS_COLUMN
    if boxcarName in spectrum.columns:
        columns[FLUX_BOXCAR_COLUMN] = values(boxcarName)
    if isCalibrated and background is not None and BACKGROUND_COUNTS_COLUMN in spectrum.columns:
        columns[BACKGROUND_COUNTS_COLUMN] = values(BACKGROUND_COUNTS_COLUMN)
    return columns


def _clean_columns(columns: dict[str, Any], isNoData: Any) -> dict[str, Any]:
    """*trim the arrays to the bins that hold data, and zero every bin in them that does not*

    A bin is usable when its flux, error and counts are finite and ``isNoData`` (from ``QUAL``) is false. The arrays
    start at the first usable bin and end at the last: a response covers a range, and ``FLUX`` is NaN outside it. Every
    other bin is kept and gets all its values set to 0 and ``QUAL_NO_DATA`` added, so the table holds no NaN and no
    infinity. A non-finite ``BGFLUX``, ``FLUX_BOXCAR`` or ``BGFLUX_COUNTS`` alone is set to 0, with no flag, because
    ``QUAL`` describes the main flux.
    """
    import numpy as np

    isUsable = ~isNoData
    for name in MAIN_VALUE_COLUMNS:
        if name in columns:
            isUsable &= np.isfinite(columns[name])
    if not isUsable.any():
        raise Phase3SpectrumError("The spectrum has no bin with data, so there is no spectrum to write.")
    usable = np.flatnonzero(isUsable)
    kept = slice(usable[0], usable[-1] + 1)
    isBad = ~isUsable[kept]
    cleaned = {name: values[kept].copy() for name, values in columns.items()}
    for name in (*MAIN_VALUE_COLUMNS, *SIDE_VALUE_COLUMNS):
        if name in cleaned:
            cleaned[name][isBad | ~np.isfinite(cleaned[name])] = 0.0
    cleaned[QUAL_COLUMN][isBad] |= QUAL_NO_DATA
    return cleaned


def _check_axes(columns: dict[str, Any]) -> None:
    """*raise when ``WAVE`` is not finite and strictly rising, or ``EXPOSURE`` is not finite and above 0*"""
    import numpy as np

    wave = columns[WAVE_COLUMN]
    if not (np.isfinite(wave).all() and (np.diff(wave) > 0).all()):
        raise Phase3SpectrumError("The wavelength of the spectrum needs to be finite and strictly rising.")
    exposure = columns.get(EXPOSURE_COLUMN)
    if exposure is not None and not (np.isfinite(exposure).all() and (exposure > 0).all()):
        raise Phase3SpectrumError("The exposure time of every bin needs to be finite and above 0 s.")


def _spectrum_table(columns: dict[str, Any], isCalibrated: bool) -> Table:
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


def median_snr(flux: Any, err: Any, qual: Any) -> float:
    """*the median of* ``FLUX / ERR`` *over the good bins, never below 0*

    A good bin has ``QUAL`` 0 and a finite flux and a positive, finite error, as the standard defines ``SNR`` ("computed
    on all 'good' data elements, i.e. excluding any QUAL!=0 data"). A faint target can give a negative median; it is
    written as 0 (Dave, 2026-12-01), so the house rule ``SNR >= 0`` holds.

    **Key Arguments:**

    - ``flux`` -- the flux of each bin
    - ``err`` -- the error of each bin
    - ``qual`` -- the ``QUAL`` bits of each bin

    **Return:**

    - ``snr`` -- the median signal-to-noise ratio of the good bins, 0 when that median is negative

    **Raises:**

    - ``Phase3SpectrumError`` -- if no bin is good, so the SNR cannot be measured

    **Usage:**

    ```python
    snr = median_snr(table["FLUX"][0], table["ERR"][0], table["QUAL"][0])
    ```
    """
    import numpy as np

    flux = np.asarray(flux, dtype=np.float64)
    err = np.asarray(err, dtype=np.float64)
    isGood = (np.asarray(qual) == 0) & np.isfinite(flux) & np.isfinite(err) & (err > 0)
    if not isGood.any():
        raise Phase3SpectrumError(
            "Every bin of the spectrum has a quality flag or no error, so its SNR cannot be measured."
        )
    return max(float(np.median(flux[isGood] / err[isGood])), 0.0)


def _range_cards(table: Table) -> list[tuple[str, Any, str]]:
    """*the ``WAVELMIN``, ``WAVELMAX``, ``SPEC_BIN`` and ``SNR`` cards of the values in the table*

    They are computed from the arrays as the table holds them, single precision included, so the file and its cards
    agree. ``SNR`` comes from ``median_snr``.
    """
    import numpy as np

    wave = np.asarray(table[WAVE_COLUMN][0], dtype=np.float64)
    if wave.size < 2:
        raise Phase3SpectrumError("The spectrum needs at least 2 bins to give a wavelength range and a bin size.")
    snr = median_snr(table[FLUX_COLUMN][0], table[ERR_COLUMN][0], table[QUAL_COLUMN][0])
    return [
        ("WAVELMIN", float(wave[0]), "[nm] Minimum wavelength, air"),
        ("WAVELMAX", float(wave[-1]), "[nm] Maximum wavelength, air"),
        ("SPEC_BIN", float(np.median(np.diff(wave))), "[nm] Median wavelength step"),
        ("SNR", snr, "Median signal-to-noise per bin"),
    ]


def phase3_spectrum_projection(
    spectrum: Any, isCalibrated: bool, qc: Any = None, fluxErr: float | None = None
) -> phase3_spectrum:
    """*project a merged spectrum onto the one-row ``SPECTRUM v2.0`` table that ESO expects*

    The columns are ``WAVE``, ``FLUX``, ``ERR``, ``QUAL``, ``BGFLUX`` (a stare spectrum only), ``FLUX_COUNTS``,
    ``ERR_COUNTS``, ``EXPOSURE`` (a joined spectrum only), ``FLUX_BOXCAR`` (when the spectrum has the robust boxcar
    extraction, DY-1339) and, last, ``BGFLUX_COUNTS`` (a calibrated stare spectrum only, DY-2787), each with its unit,
    UCD and UType (DY-2293). The arrays are trimmed to the range the response covers, the leading and trailing bins that
    have no usable value, and hold no NaN or infinity: a bin with a non-finite value gets 0 and ``QUAL_NO_DATA``. A
    spectrum in counts has the counts copied into ``FLUX`` and ``ERR`` (and ``FLUX_BOXCAR_COUNTS`` into
    ``FLUX_BOXCAR``) and no count columns. ``WAVE`` is in air and keeps full precision, and the other columns are
    written in single precision, with no rounding. The spectrum is not changed.

    **Key Arguments:**

    - ``spectrum`` -- the merged spectrum (data frame or table) of a SOXS arm, or the ``table`` of a joined spectrum.
      It needs ``WAVE``, ``FLUX_COUNTS`` and ``ERR_COUNTS``, and, when calibrated, ``FLUX`` and ``ERR``. It may have
      ``QUAL``, ``BGFLUX``, ``BGFLUX_COUNTS`` (calibrated only), ``FLUX_BOXCAR`` (``FLUX_BOXCAR_COUNTS`` when in
      counts), ``SKY_COUNTS`` and ``EXPOSURE``. Any other column, ``SNR`` included, is left out
    - ``isCalibrated`` -- *True* when a response was applied, *False* for a spectrum in counts
    - ``qc`` -- the QC table that holds the ``EXTRACT APERTURE WIDTH`` row. It gives a spectrum in counts its
      ``BGFLUX``. Default *None*
    - ``fluxErr`` -- the ``FLUXERR`` of a calibrated spectrum in percent (see ``phase3.absolute_flux_error``),
      which it must have. A spectrum in counts needs none. Default *None*

    **Return:**

    - ``projection`` -- the ``phase3_spectrum``: the table, and the ``FLUXCAL``, ``TOT_FLUX``, ``FLUXERR``,
      ``WAVELMIN``, ``WAVELMAX``, ``SPEC_BIN`` and ``SNR`` cards for the primary header

    **Raises:**

    - ``Phase3SpectrumError`` -- if the spectrum lacks a column (including the ``ERR_COUNTS`` error column), has QC rows
      with different ``EXTRACT APERTURE WIDTH`` values, has a ``WAVE`` that is not finite and strictly rising, has no
      bin with data, has fewer than 2 bins, has no bin with ``QUAL`` 0 to measure the SNR from, or has an ``EXPOSURE``
      that is not finite and above 0
    - ``ValueError`` -- if the spectrum is calibrated and there is no ``fluxErr``

    **Usage:**

    ```python
    from soxspipe.commonutils.fits_headers import set_header_card
    from soxspipe.commonutils.phase3 import PER_ARM_MODE, absolute_flux_error, write_fits_table_to_disk
    from soxspipe.commonutils.phase3_spectrum import phase3_spectrum_projection

    fluxErr = absolute_flux_error("NIR", "soxs")
    projection = phase3_spectrum_projection(mergedSpectrum, isCalibrated=True, fluxErr=fluxErr)
    for keyword, value, comment in projection.cards:
        set_header_card(header, keyword, value, comment)
    write_fits_table_to_disk(
        log, settings, header, [projection.table], filePath, phase3=PER_ARM_MODE, extname="SPECTRUM", strict=True
    )
    ```
    """
    columns = _source_columns(spectrum, isCalibrated, qc)
    _check_axes(columns)
    table = _spectrum_table(_clean_columns(columns, no_data_mask(spectrum)), isCalibrated)
    return phase3_spectrum(table=table, cards=(*flux_calibration_cards(isCalibrated, fluxErr), *_range_cards(table)))
