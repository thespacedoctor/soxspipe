#!/usr/bin/env python
"""
*the checks of the joined UV-VIS + NIR spectrum, alone and against the two arms it was made from*

Only a joined product has an ``EXPOSURE`` column and the join's own ``ESO QC`` cards, and the checks of one file take a
product for a joined one when it has both: the column alone is a rule of the table projection, and a per-arm product
may carry it in a test. ``check_joined_against_arms`` is asked about a joined product, so it needs neither sign. The
checks of one file look for the cards the join writes (``ESO QC NIR SCALE``, ``ESO QC NIR SCALE ERR`` and
``ESO QC NIR APERTURE``), the cards of an arm that the joined writer drops (``ESO DET``, ``INS``, ``SEQ`` and the
``ESO QC`` cards of an arm), and the cards it keeps (``ESO OBS``, ``TPL`` and ``TEL``).

``check_joined_against_arms`` reads the joined product and the merged spectra of its arms. It applies the rules of the
spec (DY-2393) to the arm cards, with its own arithmetic, and reports each joined card that differs: ``EXPTIME`` is the
median of the arms and ``TEXPTIME`` the maximum, ``MJD-OBS`` the earliest and ``MJD-END`` the latest, ``NCOMBINE`` and
``LAMNLIN`` the sums, ``SPEC_RES`` and the two velocities the means, ``LAMRMS`` pooled, ``SPEC_SYE`` the maximum, and
``PROVi`` the frames of both arms. It also checks that the ``OBS``, ``TPL`` and ``TEL`` cards are the UV-VIS arm's and
that the two arms are of one observation. It needs three files, so it is a function of its own and not a registered
check.

Author
: David Young

Date Created
: November 30, 2026
"""

from __future__ import annotations

import math
import re
import statistics
from collections.abc import Callable
from dataclasses import replace
from pathlib import Path
from typing import TYPE_CHECKING

from soxspipe.commonutils.joined_keywords import IDENTITY_CARDS, identity_mismatches
from soxspipe.commonutils.phase3_check_framework import (
    PRIMARY,
    Finding,
    Phase3Product,
    fail,
    register_check,
    table_columns,
)

if TYPE_CHECKING:
    from astropy.io.fits import Header

JOINED_RULE = "house rule, DY-2369"
CROSS_CHECK_NAME = "check_joined_against_arms"

# THE COLUMN THAT ONLY A JOINED PRODUCT HAS
JOINED_COLUMN = "EXPOSURE"

NIR_SCALE_CARD = "ESO QC NIR SCALE"
NIR_SCALE_ERR_CARD = "ESO QC NIR SCALE ERR"
NIR_APERTURE_CARD = "ESO QC NIR APERTURE"
BARYCOR_CARD = "ESO QC VRAD BARYCOR"
HELICOR_CARD = "ESO QC VRAD HELICOR"

# THE ESO QC CARDS THE JOIN WRITES, AND THOSE A JOINED PRODUCT HOLDS: THE JOIN'S OWN AND THE MEAN VELOCITIES OF THE ARMS
JOIN_QC_CARDS = (NIR_SCALE_CARD, NIR_SCALE_ERR_CARD, NIR_APERTURE_CARD)
JOINED_QC_CARDS = (*JOIN_QC_CARDS, BARYCOR_CARD, HELICOR_CARD)
QC_PREFIX = "ESO QC "

# THE ESO CARDS OF AN ARM THAT THE JOINED WRITER DROPS, AND THE GROUPS IT KEEPS FROM THE UV-VIS ARM
DROPPED_PREFIXES = ("ESO DET ", "ESO INS ", "ESO SEQ ")
KEPT_PREFIXES = ("ESO OBS ", "ESO TPL ", "ESO TEL ")

# THE FIRST CARDS NAMED IN A MESSAGE THAT LISTS MANY
MAX_LISTED = 3

EXPOSURE_TOLERANCE_S = 1e-3
VALUE_TOLERANCE = 1e-9
PROVENANCE_PATTERN = re.compile(r"PROV(\d+)")


def _is_number(value: object) -> bool:
    """*return True for a finite int or float, a bool never passing as a number*"""
    return isinstance(value, int | float) and not isinstance(value, bool) and math.isfinite(value)


def _has_exposure_column(product: Phase3Product) -> bool:
    """*return True when the first extension of a product has an* ``EXPOSURE`` *column*"""
    if not product.isBinTable or product.extension is None:
        return False
    return any(name == JOINED_COLUMN for _, name, _ in table_columns(product.extension))


def is_joined_product(product: Phase3Product) -> bool:
    """*return True when a product has an* ``EXPOSURE`` *column and a card that the join writes*

    **Key Arguments:**

    - ``product`` -- the ``Phase3Product`` to look at

    **Return:**

    - ``isJoined`` -- True for a joined product

    **Usage:**

    ```python
    if is_joined_product(product):
        findings += check_the_nir_scale(product)
    ```
    """
    return _has_exposure_column(product) and any(card in product.primary for card in JOIN_QC_CARDS)


def _listed(keywords: list[str]) -> str:
    """*the first few keywords for a message, with the number left out*"""
    shown = ", ".join(keywords[:MAX_LISTED])
    return shown if len(keywords) <= MAX_LISTED else f"{shown} and {len(keywords) - MAX_LISTED} more"


def _card_range_finding(
    header: Header, keyword: str, isValid: Callable[[float], bool], text: str, isRequired: bool
) -> list[Finding]:
    """*a failure for a card that is missing (when required), is not a number, or is outside its range*"""
    if keyword not in header:
        return [fail(f"{keyword} is missing, a joined product records it ({JOINED_RULE})")] if isRequired else []
    value = header[keyword]
    if _is_number(value) and isValid(value):
        return []
    return [fail(f"{keyword} is {value!r}, it must be a number {text} ({JOINED_RULE})")]


@register_check(needsTableHeader=True)
def check_joined_product_records_the_nir_scale(product: Phase3Product) -> list[Finding]:
    """*report a joined product with no* ``ESO QC NIR SCALE``, *a scale that is not above 0, or a bad error*

    The error is the standard error of the scale factor, so 0 or more.

    **Key Arguments:**

    - ``product`` -- the ``Phase3Product`` to check

    **Return:**

    - ``findings`` -- a list of ``Finding`` records, empty when the product is fine

    **Usage:**

    ```python
    findings = check_joined_product_records_the_nir_scale(product)
    ```
    """
    if not is_joined_product(product):
        return []
    header = product.header(PRIMARY)
    return _card_range_finding(header, NIR_SCALE_CARD, lambda value: value > 0, "above 0", True) + _card_range_finding(
        header, NIR_SCALE_ERR_CARD, lambda value: value >= 0, "of 0 or more", True
    )


@register_check(needsTableHeader=True)
def check_joined_product_records_the_apertures(product: Phase3Product) -> list[Finding]:
    """*report a joined product with no* ``ESO QC NIR APERTURE``, *or an aperture that is not above 0*

    ``APERTURE`` is the UV-VIS slit width. It is mandatory in the extension header, so the presence check reports it
    missing. This check reads the value from the extension header, and from the primary header when that is where it
    is.

    **Key Arguments:**

    - ``product`` -- the ``Phase3Product`` to check

    **Return:**

    - ``findings`` -- a list of ``Finding`` records, empty when the product is fine

    **Usage:**

    ```python
    findings = check_joined_product_records_the_apertures(product)
    ```
    """
    if not is_joined_product(product):
        return []
    findings = _card_range_finding(product.primary, NIR_APERTURE_CARD, lambda value: value > 0, "above 0", True)
    for header in (product.primary, product.extension):
        findings += _card_range_finding(header, "APERTURE", lambda value: value > 0, "above 0", False)
    return findings


@register_check(needsTableHeader=True)
def check_joined_product_drops_the_cards_of_an_arm(product: Phase3Product) -> list[Finding]:
    """*report a joined product that keeps an* ``ESO DET``, ``INS`` *or* ``SEQ`` *card, or an arm's* ``ESO QC`` *card*

    **Key Arguments:**

    - ``product`` -- the ``Phase3Product`` to check

    **Return:**

    - ``findings`` -- a list of ``Finding`` records, empty when the product is fine

    **Usage:**

    ```python
    findings = check_joined_product_drops_the_cards_of_an_arm(product)
    ```
    """
    if not is_joined_product(product):
        return []
    kept = [key for key in product.primary if key.startswith(DROPPED_PREFIXES)]
    kept += [key for key in product.primary if key.startswith(QC_PREFIX) and key not in JOINED_QC_CARDS]
    if not kept:
        return []
    return [
        fail(
            f"the joined header keeps {len(kept)} card(s) of an arm ({_listed(kept)}), which the joined product "
            f"drops ({JOINED_RULE})"
        )
    ]


@register_check(needsTableHeader=True)
def check_joined_product_keeps_the_obs_tpl_and_tel_cards(product: Phase3Product) -> list[Finding]:
    """*report a joined product that has no* ``ESO OBS``, ``TPL`` *or* ``TEL`` *card*

    **Key Arguments:**

    - ``product`` -- the ``Phase3Product`` to check

    **Return:**

    - ``findings`` -- a list of ``Finding`` records, empty when the product is fine

    **Usage:**

    ```python
    findings = check_joined_product_keeps_the_obs_tpl_and_tel_cards(product)
    ```
    """
    if not is_joined_product(product):
        return []
    return [
        fail(f"the joined header has no {prefix}card, it keeps them from the UV-VIS arm ({JOINED_RULE})")
        for prefix in KEPT_PREFIXES
        if not any(key.startswith(prefix) for key in product.primary)
    ]


@register_check(needsTableHeader=True)
def check_joined_product_is_a_soxs_product(product: Phase3Product) -> list[Finding]:
    """*report a joined product whose* ``INSTRUME`` *is not* ``SOXS``, *and an* ``EXPTIME`` *above* ``TEXPTIME``

    The joined ``EXPTIME`` is the median of the two arms and ``TEXPTIME`` the maximum, so ``EXPTIME`` is never above
    ``TEXPTIME``. They may differ, unlike in a per-arm product. ``MULTI`` for ``INSTRUME`` is for more than one
    instrument, and the two arms are one.

    **Key Arguments:**

    - ``product`` -- the ``Phase3Product`` to check

    **Return:**

    - ``findings`` -- a list of ``Finding`` records, empty when the product is fine

    **Usage:**

    ```python
    findings = check_joined_product_is_a_soxs_product(product)
    ```
    """
    if not is_joined_product(product):
        return []
    header = product.primary
    findings = []
    if "INSTRUME" in header and header["INSTRUME"] != "SOXS":
        findings.append(fail(f"INSTRUME is {header['INSTRUME']!r}, a joined product is 'SOXS' ({JOINED_RULE})"))
    exptime, texptime = header.get("EXPTIME"), header.get("TEXPTIME")
    if _is_number(exptime) and _is_number(texptime) and exptime > texptime + EXPOSURE_TOLERANCE_S:
        findings.append(
            fail(
                f"EXPTIME ({exptime} s) is above TEXPTIME ({texptime} s), but the median of the arms is not above the "
                "longest"
            )
        )
    return findings


def _header_or_none(path: str | Path) -> tuple[Header | None, str]:
    """*read the primary header of a file, or return None and the reason it cannot be read*"""
    from astropy.io import fits

    try:
        return fits.getheader(path, 0), ""
    except (OSError, ValueError) as error:
        return None, str(error)


def _compare(joined: Header, keyword: str, expected: float | None, rule: str) -> list[Finding]:
    """*a failure when the joined card is not the expected value, or is missing while the arms give one*"""
    if expected is None:
        return []
    value = joined.get(keyword)
    if value is None:
        return [fail(f"{keyword} is missing, the arms give {expected:.10g} ({rule})")]
    if _is_number(value) and math.isclose(value, expected, rel_tol=VALUE_TOLERANCE, abs_tol=VALUE_TOLERANCE):
        return []
    return [fail(f"{keyword} is {value!r}, the {rule} of the arms is {expected:.10g}")]


def _pair(vis: Header, nir: Header, keyword: str) -> tuple[float, float] | None:
    """*the numbers of a card in the two arms, or None when either arm lacks it*"""
    values = (vis.get(keyword), nir.get(keyword))
    return (values[0], values[1]) if all(_is_number(value) for value in values) else None


def _combined(vis: Header, nir: Header, keyword: str, rule: Callable[[tuple[float, float]], float]) -> float | None:
    """*the rule applied to the two arms' numbers of a card, or None when either arm lacks it*"""
    values = _pair(vis, nir, keyword)
    return None if values is None else rule(values)


def _pooled_rms(vis: Header, nir: Header) -> float | None:
    """*the RMS of the two wavelength solutions pooled over their lines, or None when an arm lacks a value*"""
    rms, lines = _pair(vis, nir, "LAMRMS"), _pair(vis, nir, "LAMNLIN")
    if rms is None or lines is None or sum(lines) < 1:
        return None
    return math.sqrt(sum(count * value**2 for count, value in zip(lines, rms, strict=True)) / sum(lines))


def _rule_findings(joined: Header, vis: Header, nir: Header) -> list[Finding]:
    """*the findings for the cards of the joined product that are a rule applied to the cards of the arms*"""
    rules = (
        ("EXPTIME", _combined(vis, nir, "EXPTIME", statistics.median), "median"),
        ("TEXPTIME", _combined(vis, nir, "TEXPTIME", max), "maximum"),
        ("MJD-OBS", _combined(vis, nir, "MJD-OBS", min), "earliest"),
        ("MJD-END", _combined(vis, nir, "MJD-END", max), "latest"),
        ("NCOMBINE", _combined(vis, nir, "NCOMBINE", sum), "sum"),
        ("LAMNLIN", _combined(vis, nir, "LAMNLIN", sum), "sum"),
        ("LAMRMS", _pooled_rms(vis, nir), "pooled value"),
        ("SPEC_RES", _combined(vis, nir, "SPEC_RES", statistics.fmean), "mean"),
        ("SPEC_SYE", _combined(vis, nir, "SPEC_SYE", max), "maximum"),
        (BARYCOR_CARD, _combined(vis, nir, BARYCOR_CARD, statistics.fmean), "mean"),
        (HELICOR_CARD, _combined(vis, nir, HELICOR_CARD, statistics.fmean), "mean"),
    )
    return [finding for keyword, expected, rule in rules for finding in _compare(joined, keyword, expected, rule)]


def _frames(header: Header) -> list[object]:
    """*the values of the* ``PROVi`` *cards of a header, in order of* ``i``"""
    numbered = [(int(match.group(1)), key) for key in header if (match := PROVENANCE_PATTERN.fullmatch(key))]
    return [header[key] for _, key in sorted(numbered)]


def _join_card_findings(joined: Header, joinedPath: str | Path) -> list[Finding]:
    """*the findings for the cards and the column that a joined product must have, whatever the file looks like*"""
    from astropy.io import fits

    findings = [
        fail(f"{card} is missing, a joined product records it ({JOINED_RULE})")
        for card in JOIN_QC_CARDS
        if card not in joined
    ]
    with fits.open(joinedPath) as hdus:
        columns = hdus[1].columns.names if len(hdus) > 1 and isinstance(hdus[1], fits.BinTableHDU) else []
    if JOINED_COLUMN not in columns:
        findings.append(fail(f"the table has no {JOINED_COLUMN} column, a joined product has one ({JOINED_RULE})"))
    return findings


def _carried_card_findings(joined: Header, vis: Header, nir: Header) -> list[Finding]:
    """*the findings for provenance, carried cards, and arms that are not of one observation*"""
    findings = []
    expected = _frames(vis) + _frames(nir)
    if _frames(joined) != expected:
        findings.append(fail(f"the PROVi cards are {_frames(joined)}, the raw frames of the two arms are {expected}"))
    for keyword in (key for key in joined if key.startswith(KEPT_PREFIXES)):
        if keyword not in vis:
            findings.append(fail(f"{keyword} is in the joined header but not in the UV-VIS arm"))
        elif joined[keyword] != vis[keyword]:
            findings.append(
                fail(
                    f"{keyword} is {joined[keyword]!r} but the UV-VIS arm has {vis[keyword]!r}, and the joined "
                    "header keeps the UV-VIS card"
                )
            )
    findings.extend(
        fail(f"the two arms are not of one observation: {mismatch} (cards checked: {', '.join(IDENTITY_CARDS)})")
        for mismatch in identity_mismatches(vis, nir)
    )
    return findings


def check_joined_against_arms(joinedPath: str | Path, visPath: str | Path, nirPath: str | Path) -> list[Finding]:
    """*check the keywords of a joined product against the merged spectra of its two arms*

    **Key Arguments:**

    - ``joinedPath`` -- the path to the joined product
    - ``visPath`` -- the path to the merged spectrum of the UV-VIS arm
    - ``nirPath`` -- the path to the merged spectrum of the NIR arm

    **Return:**

    - ``findings`` -- a list of ``Finding`` records, empty when every joined card follows from the arms. A file that
      cannot be opened gives one failure and stops the check

    **Usage:**

    ```python
    from soxspipe.commonutils.phase3_check_joined import check_joined_against_arms
    findings = check_joined_against_arms("SOXS_20260102T030405_STARE_ph3.fits", visPath, nirPath)
    ```
    """
    headers = {}
    for label, path in (("joined", joinedPath), ("UV-VIS", visPath), ("NIR", nirPath)):
        header, reason = _header_or_none(path)
        if header is None:
            return [
                replace(fail(f"the {label} file {path} cannot be opened as FITS: {reason}"), check=CROSS_CHECK_NAME)
            ]
        headers[label] = header
    findings = _join_card_findings(headers["joined"], joinedPath)
    findings += _rule_findings(headers["joined"], headers["UV-VIS"], headers["NIR"])
    findings += _carried_card_findings(headers["joined"], headers["UV-VIS"], headers["NIR"])
    return [replace(finding, check=CROSS_CHECK_NAME) for finding in findings]
