#!/usr/bin/env python
"""
*the checks of the spectrum columns that the SOXS layout adds to the standard, and of the keywords that describe them*

The standard fixes ``WAVE``, ``FLUX`` and ``ERR`` and leaves the other columns to the data provider. A SOXS spectrum has
the layout that DY-2293 settled: ``QUAL``, ``BGFLUX`` (stare), ``FLUX_COUNTS``, ``ERR_COUNTS``, ``EXPOSURE`` (joined),
``FLUX_BOXCAR`` and, last, ``BGFLUX_COUNTS`` (a calibrated stare spectrum, DY-2787), each with a unit, a UCD, a UType
and a format, and a flux in physical units or, with ``FLUXCAL`` set to ``UNCALIBRATED``, in counts. The expected values
below are written out here and not read from the writer, so a wrong writer cannot pass its own check. The enum values
of the standard that the package already names, such as ``FLUXCAL_ABSOLUTE`` and ``FLUXCAL_UNCALIBRATED``, are the
exception: they are imported. The checks of the range keywords compare each with the table it describes.

Author
: David Young

Date Created
: November 30, 2026
"""

from __future__ import annotations

import math
from typing import TYPE_CHECKING, NamedTuple

from soxspipe.commonutils.phase3 import FLUXCAL_ABSOLUTE, FLUXCAL_UNCALIBRATED
from soxspipe.commonutils.phase3_check_framework import (
    Finding,
    Phase3Product,
    fail,
    is_phase3_product,
    register_check,
    table_columns,
    warn,
)
from soxspipe.commonutils.phase3_check_table import MAIN_UCD_TAG, column_indexes
from soxspipe.commonutils.qual_bits import QUAL_NO_DATA

if TYPE_CHECKING:
    import numpy as np
    from astropy.io.fits import Header

LAYOUT_RULE = "house rule, DY-2293"
CALIBRATED_FLUX_UNIT = "erg.cm**(-2).s**(-1).angstrom**(-1)"
COUNT_UNIT = "count"
AIR_WAVE_UCD = "em.wl;obs.atmos"
AIR_RULE = "house rule, DY-2256"

# THE TOKENS THE UCD OF THE MAIN FLUX AND ERROR MUST HOLD, BY FLUXCAL. THE ERROR ALSO HOLDS stat.error
MAIN_FLUX_TOKENS = {
    FLUXCAL_ABSOLUTE: ("phot.flux.density", "em.wl", "src.net", MAIN_UCD_TAG),
    FLUXCAL_UNCALIBRATED: ("phot.count", "src.net", MAIN_UCD_TAG),
}
ERROR_TOKEN = "stat.error"  # noqa: S105

BOXCAR_RULE = "house rule, DY-1339"
BOXCAR_COMMENT = "robust boxcar extraction"


class FluxColumnRule(NamedTuple):
    """*what the descriptors of a flux or error column must be*

    ``tokens`` are the UCD tokens the column must hold, by ``FLUXCAL``. ``forbidden`` are UCD tokens it must not hold.
    ``utype`` and ``comment`` are the exact ``TUTYP`` (empty allowed) and ``TCOMM`` of the column, or *None* when the
    rule leaves them to other checks. ``source`` names the rule in the findings.
    """

    tokens: dict[str, tuple[str, ...]]
    source: str
    forbidden: tuple[str, ...] = ()
    utype: str | None = None
    comment: str | None = None


# THE UCD OF THE ROBUST BOXCAR FLUX IS THE MAIN FLUX'S WITHOUT src.net AND meta.main, WHICH STAYS ON FLUX (DY-1339)
FLUX_COLUMN_RULES = {
    "FLUX": FluxColumnRule(MAIN_FLUX_TOKENS, LAYOUT_RULE),
    "ERR": FluxColumnRule(
        {fluxCal: (*tokens, ERROR_TOKEN) for fluxCal, tokens in MAIN_FLUX_TOKENS.items()}, LAYOUT_RULE
    ),
    "FLUX_BOXCAR": FluxColumnRule(
        {FLUXCAL_ABSOLUTE: ("phot.flux.density", "em.wl"), FLUXCAL_UNCALIBRATED: ("phot.count",)},
        BOXCAR_RULE,
        forbidden=(MAIN_UCD_TAG,),
        utype="",
        comment=BOXCAR_COMMENT,
    ),
}

# THE (UNIT, UCD, UTYPE) OF THE COLUMNS THAT DO NOT DEPEND ON FLUXCAL. None LEAVES A VALUE TO ANOTHER CHECK
FIXED_DESCRIPTORS = {
    "QUAL": ("", "meta.code.qual", "spec:Data.FluxAxis.Accuracy.QualityStatus"),
    "BGFLUX": (None, None, "spec:Data.BackgroundModel.Value"),
    "FLUX_COUNTS": (COUNT_UNIT, "phot.count;src.net", "eso:Data.FluxAxis.Value"),
    "ERR_COUNTS": (COUNT_UNIT, "stat.error;phot.count;src.net", "eso:Data.FluxAxis.Accuracy.StatError"),
    "EXPOSURE": ("s", None, None),
    "BGFLUX_COUNTS": (COUNT_UNIT, "phot.count;src.net", "eso:Data.BackgroundModel.Value"),
}

# THE TYPE LETTER OF THE TFORM OF EACH COLUMN: DOUBLE FOR THE EXACT WAVELENGTHS, A 32-BIT INTEGER FOR QUAL, SINGLE FOR
# THE REST
COLUMN_FORMATS = {
    "WAVE": "D",
    "FLUX": "E",
    "ERR": "E",
    "QUAL": "J",
    "BGFLUX": "E",
    "FLUX_BOXCAR": "E",
    "FLUX_COUNTS": "E",
    "ERR_COUNTS": "E",
    "EXPOSURE": "E",
    "BGFLUX_COUNTS": "E",
}

# THE COLUMNS THAT HOLD A VALUE OF THE MAIN FLUX, WHICH A BIN WITH NO DATA SETS TO 0
ZEROED_AT_NO_DATA = ("FLUX", "ERR", "BGFLUX", "FLUX_BOXCAR", "FLUX_COUNTS", "ERR_COUNTS", "BGFLUX_COUNTS")
# THE KEYWORDS THAT THE WRITER COMPUTES FROM THE ARRAYS ARE MATCHED TO THIS PRECISION. THE ABSOLUTE PART ONLY MATTERS
# FOR A SNR NEAR 0
RELATIVE_TOLERANCE = 1e-6
ABSOLUTE_TOLERANCE = 1e-12


def _is_unit(unit: str, expected: str) -> bool:
    """*return True when a unit string is the expected unit, in any spelling that astropy reads (``a.b``, ``a b``)*"""
    from astropy import units as u

    return u.Unit(unit, parse_strict="silent") == u.Unit(expected)


def _flux_findings(header: Header, name: str, index: int, fluxCal: str) -> list[Finding]:
    """*return the findings for the descriptors of a flux or error column, by what ``FLUXCAL`` says it holds*

    ``FLUX_COLUMN_RULES`` gives the rule of each column. The unit and the UCD tokens depend on ``FLUXCAL``. A rule can
    also forbid UCD tokens and fix the UType and the comment (``TCOMM``) of the column.
    """
    rule = FLUX_COLUMN_RULES[name]
    expectedUnit = CALIBRATED_FLUX_UNIT if fluxCal == FLUXCAL_ABSOLUTE else COUNT_UNIT
    findings = []
    unit = header.get(f"TUNIT{index}")
    if unit is not None and not _is_unit(str(unit), expectedUnit):
        findings.append(
            fail(
                f"TUNIT{index} of {name} is {unit!r}, FLUXCAL is '{fluxCal}', so it must be {expectedUnit!r} "
                f"({rule.source})"
            )
        )
    ucd = header.get(f"TUCD{index}")
    if ucd is not None:
        present = set(str(ucd).split(";"))
        findings.extend(
            fail(f"TUCD{index} of {name} is {ucd!r}, it must not hold {token} ({rule.source})")
            for token in rule.forbidden
            if token in present
        )
        tokens = rule.tokens[fluxCal]
        if not set(tokens) <= present:
            message = f"TUCD{index} of {name} is {ucd!r}, FLUXCAL is '{fluxCal}', so it must hold {tokens}"
            findings.append(fail(f"{message} ({rule.source})"))
    utype = header.get(f"TUTYP{index}")
    if rule.utype is not None and utype is not None and utype != rule.utype:
        expected = repr(rule.utype) if rule.utype else "empty"
        findings.append(fail(f"TUTYP{index} of {name} is {utype!r}, it must be {expected} ({rule.source})"))
    comment = header.get(f"TCOMM{index}")
    if rule.comment is not None and comment != rule.comment:
        findings.append(fail(f"TCOMM{index} of {name} is {comment!r}, it must be {rule.comment!r} ({rule.source})"))
    return findings


def _fixed_findings(header: Header, name: str, index: int) -> list[Finding]:
    """*return the findings for the unit, UCD and UType of a column that does not depend on ``FLUXCAL``*"""
    findings = []
    for prefix, expected in zip(("TUNIT", "TUCD", "TUTYP"), FIXED_DESCRIPTORS[name], strict=True):
        value = header.get(f"{prefix}{index}")
        if expected is not None and value is not None and value != expected:
            findings.append(fail(f"{prefix}{index} of {name} is {value!r}, it must be {expected!r} ({LAYOUT_RULE})"))
    return findings


@register_check(needsTableHeader=True)
def check_spectrum_column_descriptors(product: Phase3Product) -> list[Finding]:
    """*report a flux, error or other column whose unit, UCD, UType or format is not the one of the SOXS layout*

    The flux and the error are in physical units when ``FLUXCAL`` is ``ABSOLUTE`` and in counts when it is
    ``UNCALIBRATED``. The other columns have one value each. Every known column has a fixed type letter in its
    ``TFORM``. A file that is not named as a ``_ph3`` product is skipped: the internal merged spectrum has its own
    layout.

    **Key Arguments:**

    - ``product`` -- the ``Phase3Product`` to check

    **Return:**

    - ``findings`` -- a list of ``Finding`` records, empty when the product is fine

    **Usage:**

    ```python
    findings = check_spectrum_column_descriptors(product)
    ```
    """
    if not is_phase3_product(product):
        return []
    header = product.extension
    indexes = column_indexes(header)
    fluxCal = product.primary.get("FLUXCAL")
    findings = []
    for name, index in indexes.items():
        if fluxCal in MAIN_FLUX_TOKENS and name in FLUX_COLUMN_RULES:
            findings.extend(_flux_findings(header, name, index, fluxCal))
        if name in FIXED_DESCRIPTORS:
            findings.extend(_fixed_findings(header, name, index))
    for index, name, tform in table_columns(header):
        expected = COLUMN_FORMATS.get(name)
        if expected is not None and tform.lstrip("0123456789") != expected:
            findings.append(fail(f"TFORM{index} of {name} is {tform!r}, its type must be '{expected}' ({LAYOUT_RULE})"))
    return findings


@register_check(needsTableHeader=True)
def check_wave_is_in_air(product: Phase3Product) -> list[Finding]:
    """*report a ``WAVE`` column of a ``_ph3`` product whose UCD does not say the wavelengths are in air*

    soxspipe wavelengths are in air (DY-2256), so ``TUCD`` of ``WAVE`` is ``em.wl;obs.atmos``. The standard also allows
    ``em.wl`` for vacuum, which another product could use, so a file that is not named as a ``_ph3`` product is skipped.

    **Key Arguments:**

    - ``product`` -- the ``Phase3Product`` to check

    **Return:**

    - ``findings`` -- a list of ``Finding`` records, empty when the product is fine

    **Usage:**

    ```python
    findings = check_wave_is_in_air(product)
    ```
    """
    if not is_phase3_product(product):
        return []
    index = column_indexes(product.extension).get("WAVE")
    ucd = product.extension.get(f"TUCD{index}") if index else None
    if ucd is None or ucd == AIR_WAVE_UCD:
        return []
    return [
        fail(f"TUCD{index} of WAVE is {ucd!r}, the wavelengths are in air, so it must be {AIR_WAVE_UCD!r} ({AIR_RULE})")
    ]


@register_check(needsTableHeader=True)
def check_spectrum_column_set(product: Phase3Product) -> list[Finding]:
    """*report a missing QUAL, count columns that do not follow ``FLUXCAL``, and a column outside the layout*

    ``QUAL`` is always there. An ``ABSOLUTE`` spectrum has both ``FLUX_COUNTS`` and ``ERR_COUNTS``. An ``UNCALIBRATED``
    spectrum has neither, because its ``FLUX`` and ``ERR`` already hold the counts. An ``UNCALIBRATED`` spectrum has no
    ``BGFLUX_COUNTS`` either, because its ``BGFLUX`` already holds counts. An ``ABSOLUTE`` spectrum is not required to
    have it, because a product from before DY-2787 lacks it, but one that has it also has ``BGFLUX``. A column outside
    the layout is a warning. A file that is not named as a ``_ph3`` product is skipped.

    **Key Arguments:**

    - ``product`` -- the ``Phase3Product`` to check

    **Return:**

    - ``findings`` -- a list of ``Finding`` records, empty when the product is fine

    **Usage:**

    ```python
    findings = check_spectrum_column_set(product)
    ```
    """
    if not is_phase3_product(product):
        return []
    names = set(column_indexes(product.extension))
    fluxCal = product.primary.get("FLUXCAL")
    counts = {"FLUX_COUNTS", "ERR_COUNTS"}
    findings = []
    if "QUAL" not in names:
        findings.append(fail(f"the QUAL column is missing ({LAYOUT_RULE})"))
    if fluxCal == FLUXCAL_ABSOLUTE and not counts <= names:
        findings.append(
            fail(f"FLUX_COUNTS and ERR_COUNTS must both be present when FLUXCAL is 'ABSOLUTE' ({LAYOUT_RULE})")
        )
    if fluxCal == FLUXCAL_UNCALIBRATED and names & counts:
        findings.append(
            fail(
                f"FLUX_COUNTS and ERR_COUNTS must be left out when FLUXCAL is 'UNCALIBRATED', because FLUX and ERR "
                f"hold the counts ({LAYOUT_RULE})"
            )
        )
    if fluxCal == FLUXCAL_UNCALIBRATED and "BGFLUX_COUNTS" in names:
        findings.append(
            fail(
                f"BGFLUX_COUNTS must be left out when FLUXCAL is 'UNCALIBRATED', because BGFLUX holds the counts "
                f"({LAYOUT_RULE})"
            )
        )
    if "BGFLUX_COUNTS" in names and "BGFLUX" not in names:
        findings.append(fail(f"BGFLUX_COUNTS is present, but the table has no BGFLUX column ({LAYOUT_RULE})"))
    findings.extend(
        warn(f"the column {name} is not one of the SOXS spectrum columns ({LAYOUT_RULE})")
        for name in sorted(names - set(COLUMN_FORMATS))
    )
    return findings


def _row(product: Phase3Product, name: str) -> np.ndarray | None:
    """*return the array of a column in the table's row, or None when the table has no such column*"""
    import numpy as np

    return np.atleast_1d(product.table[name][0]) if name in product.table.names else None


@register_check(needsTable=True)
def check_no_data_bins_are_zero(product: Phase3Product) -> list[Finding]:
    """*report a flux, error, background or count that is not 0 in a bin where ``QUAL`` has the no-data bit*

    **Key Arguments:**

    - ``product`` -- the ``Phase3Product`` to check

    **Return:**

    - ``findings`` -- a list of ``Finding`` records, empty when the product is fine

    **Usage:**

    ```python
    findings = check_no_data_bins_are_zero(product)
    ```
    """
    import numpy as np

    if len(product.table) == 0 or "QUAL" not in product.table.names:
        return []
    qual = _row(product, "QUAL")
    isNoData = (qual.astype(np.int64) & QUAL_NO_DATA) != 0
    findings = []
    for name in ZEROED_AT_NO_DATA:
        values = _row(product, name)
        if values is not None and values.size == qual.size and (values[isNoData] != 0).any():
            findings.append(
                fail(f"{name} is not 0 in a bin where QUAL has bit {QUAL_NO_DATA} (no data) ({LAYOUT_RULE})")
            )
    return findings


@register_check(needsTable=True)
def check_exposure_is_positive(product: Phase3Product) -> list[Finding]:
    """*report an ``EXPOSURE`` column that holds a value that is not above 0*

    **Key Arguments:**

    - ``product`` -- the ``Phase3Product`` to check

    **Return:**

    - ``findings`` -- a list of ``Finding`` records, empty when the product is fine

    **Usage:**

    ```python
    findings = check_exposure_is_positive(product)
    ```
    """
    exposure = _row(product, "EXPOSURE") if len(product.table) else None
    if exposure is not None and not (exposure > 0).all():
        return [fail("EXPOSURE holds a value that is not above 0")]
    return []


def _is_number(value: object) -> bool:
    """*return True for an int or float that is not a bool and is finite*"""
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


@register_check(needsTable=True)
def check_range_keywords_match_the_table(product: Phase3Product) -> list[Finding]:
    """*report a ``WAVELMIN``, ``WAVELMAX``, ``SPEC_BIN`` or ``SNR`` that the table does not agree with*

    ``WAVELMIN`` and ``WAVELMAX`` lie inside the ``WAVE`` array. ``SPEC_BIN`` is the median of ``diff(WAVE)``. ``SNR``
    is the median of ``FLUX / ERR`` over the bins with ``QUAL`` 0, a finite flux and a finite error above 0, as the
    standard defines it, and is 0 when that median is negative.

    **Key Arguments:**

    - ``product`` -- the ``Phase3Product`` to check

    **Return:**

    - ``findings`` -- a list of ``Finding`` records, empty when the product is fine

    **Usage:**

    ```python
    findings = check_range_keywords_match_the_table(product)
    ```
    """
    import numpy as np

    wave = _row(product, "WAVE")
    if wave is None or wave.size < 2:
        return []
    primary = product.primary
    findings = []
    wavelmin, wavelmax = primary.get("WAVELMIN"), primary.get("WAVELMAX")
    if _is_number(wavelmin) and wavelmin < wave[0]:
        findings.append(fail(f"WAVELMIN ({wavelmin}) is below the first WAVE value ({wave[0]})"))
    if _is_number(wavelmax) and wavelmax > wave[-1]:
        findings.append(fail(f"WAVELMAX ({wavelmax}) is above the last WAVE value ({wave[-1]})"))
    specBin = primary.get("SPEC_BIN")
    median = float(np.median(np.diff(wave)))
    if _is_number(specBin) and not math.isclose(specBin, median, rel_tol=RELATIVE_TOLERANCE):
        findings.append(fail(f"SPEC_BIN is {specBin}, the median of the WAVE steps is {median}"))
    flux, err, qual = (_row(product, name) for name in ("FLUX", "ERR", "QUAL"))
    snr = primary.get("SNR")
    if flux is None or err is None or qual is None or not _is_number(snr):
        return findings
    isGood = (qual == 0) & np.isfinite(flux) & np.isfinite(err) & (err > 0)
    if isGood.any():
        # A NEGATIVE MEDIAN IS WRITTEN AS 0 (DAVE, 2026-12-01)
        expected = max(float(np.median(flux[isGood].astype(np.float64) / err[isGood])), 0.0)
        if not math.isclose(snr, expected, rel_tol=RELATIVE_TOLERANCE, abs_tol=ABSOLUTE_TOLERANCE):
            findings.append(
                fail(f"SNR is {snr}, the median of FLUX / ERR over the good bins, never below 0, is {expected}")
            )
    return findings
