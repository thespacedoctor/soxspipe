#!/usr/bin/env python
"""
*the checks of the joined UV-VIS + NIR spectrum, alone and against the two arms it was made from*

Only a joined product has an ``EXPOSURE`` column and the join's own ``ESO QC`` cards, and the checks of one file take a
product for a joined one when it has both: the column alone is a rule of the table projection, and a per-arm product
may carry it in a test. A file name cannot tell the two apart yet: the shared test products have a name with no arm
field, which is the name of a joined product (DY-2328), and the recipe that names real products does not exist yet
(DY-2372). ``check_joined_against_arms`` is asked about a joined product, so it needs neither sign. The checks of one
file look for the cards the join writes (``ESO QC NIR SCALE``, ``NIR SCALE ERR`` and ``NIR APERTURE``, and
``APERTURE`` in the table header), the cards of an arm that the joined writer drops (``ESO DET``, ``INS``, ``SEQ`` and
the ``ESO QC`` cards of an arm), and the cards it keeps (``ESO OBS``, ``TPL`` and ``TEL``).

``check_joined_against_arms`` reads the joined product and the merged spectra of its arms. It applies the rules of the
spec (DY-2393) to the arm cards, with its own arithmetic, and reports each joined card that differs: ``EXPTIME`` is the
median of the arms and ``TEXPTIME`` the maximum, ``MJD-OBS`` the earliest and ``MJD-END`` the latest (with ``TELAPSE``
and ``TMID`` following from them), ``NCOMBINE`` and ``LAMNLIN`` the sums, ``SPEC_RES`` and the two velocities the
means, ``LAMRMS`` pooled with ``SPEC_ERR`` from it, ``SPEC_SYE`` the maximum, ``PROVi`` the frames of both arms,
``OBIDi`` and the programme IDs the distinct values, and ``WAVELMIN``, ``WAVELMAX`` and ``SNR`` those of the joined
table. It also checks that the ``OBS``, ``TPL`` and ``TEL`` cards are the UV-VIS arm's. Arms of different observations
are a failure. Arms with different target positions are a warning, a recommendation that awaits Dave's ruling. It
needs three files, so it is a function of its own and not a registered check: ``soxs-join`` (DY-2372) calls it.

Author
: David Young

Date Created
: November 30, 2026
"""

from __future__ import annotations

import math
import statistics
from collections.abc import Callable
from dataclasses import replace
from pathlib import Path
from typing import TYPE_CHECKING

from soxspipe.commonutils.barycentric_correction import BARYCOR_CARD, HELICOR_CARD
from soxspipe.commonutils.joined_keywords import (
    APERTURE_CARD,
    INSTRUME_CARD,
    INSTRUME_VALUE,
    OBSERVATION_BLOCK_PATTERN,
    PROGRAMME_PATTERN,
    QC_PREFIX,
    SECONDS_PER_DAY,
    SNR_CARD,
    TELAPSE_CARD,
    TMID_CARD,
    WAVELMAX_CARD,
    WAVELMIN_CARD,
    identity_mismatches,
    target_mismatches,
)
from soxspipe.commonutils.on_target_frames import (
    EXPTIME_CARD,
    MJD_END_CARD,
    MJD_OBS_CARD,
    MULTI_PROGRAMME,
    NCOMBINE_CARD,
    PROG_ID_CARD,
    TEXPTIME_CARD,
)
from soxspipe.commonutils.phase3 import JOINED_DROPPED_PREFIXES
from soxspipe.commonutils.phase3_check_framework import (
    EXTENSION,
    PRIMARY,
    Finding,
    Phase3Product,
    fail,
    is_number,
    register_check,
    table_columns,
    warn,
)
from soxspipe.commonutils.phase3_check_provenance import PROVENANCE_PATTERN
from soxspipe.commonutils.qual_bits import QUAL_COLUMN
from soxspipe.commonutils.spectrum_columns import ERR_COLUMN, EXPOSURE_COLUMN, FLUX_COLUMN, WAVE_COLUMN
from soxspipe.commonutils.wavelength_keywords import (
    LAMNLIN_CARD,
    LAMRMS_CARD,
    SPEC_ERR_CARD,
    SPEC_RES_CARD,
    SPEC_SYE_CARD,
)

if TYPE_CHECKING:
    import re

    from astropy.io.fits import Header

JOINED_RULE = "house rule, DY-2369"
CROSS_CHECK_NAME = "check_joined_against_arms"

NIR_SCALE_CARD = f"{QC_PREFIX}NIR SCALE"
NIR_SCALE_ERR_CARD = f"{QC_PREFIX}NIR SCALE ERR"
NIR_APERTURE_CARD = f"{QC_PREFIX}NIR APERTURE"

# THE ESO QC CARDS THE JOIN WRITES, AND THOSE A JOINED PRODUCT HOLDS: THE JOIN'S OWN AND THE MEAN VELOCITIES OF THE ARMS
JOIN_QC_CARDS = (NIR_SCALE_CARD, NIR_SCALE_ERR_CARD, NIR_APERTURE_CARD)
JOINED_QC_CARDS = (*JOIN_QC_CARDS, BARYCOR_CARD, HELICOR_CARD)

# THE GROUPS OF CARDS THE JOINED HEADER KEEPS FROM THE UV-VIS ARM
KEPT_PREFIXES = ("ESO OBS ", "ESO TPL ", "ESO TEL ")

# THE FIRST CARDS NAMED IN A MESSAGE THAT LISTS MANY
MAX_LISTED = 3

EXPOSURE_TOLERANCE_S = 1e-3
VALUE_TOLERANCE = 1e-9


def _has_exposure_column(product: Phase3Product) -> bool:
    """*return True when the first extension of a product has an* ``EXPOSURE`` *column*"""
    if not product.isBinTable or product.extension is None:
        return False
    return any(name == EXPOSURE_COLUMN for _, name, _ in table_columns(product.extension))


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
    header: Header | None,
    hduName: str,
    keyword: str,
    isValid: Callable[[float], bool],
    text: str,
    isRequired: bool,
) -> list[Finding]:
    """*a failure for a card that is missing (when required), is not a number, or is outside its range*"""
    if header is None or keyword not in header:
        if not isRequired:
            return []
        return [fail(f"{keyword} is missing from the {hduName} header, a joined product has it ({JOINED_RULE})")]
    value = header[keyword]
    if is_number(value) and isValid(value):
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
    return _card_range_finding(
        header, PRIMARY, NIR_SCALE_CARD, lambda value: value > 0, "above 0", True
    ) + _card_range_finding(header, PRIMARY, NIR_SCALE_ERR_CARD, lambda value: value >= 0, "of 0 or more", True)


@register_check(needsTableHeader=True)
def check_joined_product_records_the_apertures(product: Phase3Product) -> list[Finding]:
    """*report a joined product with no* ``ESO QC NIR APERTURE`` *or no table-header* ``APERTURE``, *or one not above 0*

    ``APERTURE`` is the UV-VIS slit width, and the standard keeps it in the header of the table.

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
    return _card_range_finding(
        product.primary, PRIMARY, NIR_APERTURE_CARD, lambda value: value > 0, "above 0", True
    ) + _card_range_finding(product.extension, EXTENSION, APERTURE_CARD, lambda value: value > 0, "above 0", True)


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
    kept = [key for key in product.primary if key.startswith(JOINED_DROPPED_PREFIXES) and key not in JOINED_QC_CARDS]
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
    if INSTRUME_CARD in header and header[INSTRUME_CARD] != INSTRUME_VALUE:
        findings.append(
            fail(
                f"{INSTRUME_CARD} is {header[INSTRUME_CARD]!r}, a joined product is {INSTRUME_VALUE!r} ({JOINED_RULE})"
            )
        )
    exptime, texptime = header.get(EXPTIME_CARD), header.get(TEXPTIME_CARD)
    if is_number(exptime) and is_number(texptime) and exptime > texptime + EXPOSURE_TOLERANCE_S:
        findings.append(
            fail(
                f"{EXPTIME_CARD} ({exptime} s) is above {TEXPTIME_CARD} ({texptime} s), but the median of the arms "
                "is not above the longest"
            )
        )
    return findings


def _header_or_none(path: str | Path, index: int = 0) -> tuple[Header | None, str]:
    """*read a header of a file, or return None and the reason it cannot be read*"""
    from astropy.io import fits

    try:
        return fits.getheader(path, index), ""
    except (OSError, ValueError, IndexError) as error:
        return None, str(error)


def _compare(joined: Header, keyword: str, expected: float | None, rule: str) -> list[Finding]:
    """*a failure when the joined card is not the expected value, or is missing while the arms give one*"""
    if expected is None:
        return []
    value = joined.get(keyword)
    if value is None:
        return [fail(f"{keyword} is missing, the arms give {expected:.10g} ({rule})")]
    if is_number(value) and math.isclose(value, expected, rel_tol=VALUE_TOLERANCE, abs_tol=VALUE_TOLERANCE):
        return []
    return [fail(f"{keyword} is {value!r}, the {rule} of the arms is {expected:.10g}")]


def _pair(vis: Header, nir: Header, keyword: str) -> tuple[float, float] | None:
    """*the numbers of a card in the two arms, or None when either arm lacks it*"""
    values = (vis.get(keyword), nir.get(keyword))
    return (values[0], values[1]) if all(is_number(value) for value in values) else None


def _combined(vis: Header, nir: Header, keyword: str, rule: Callable[[tuple[float, float]], float]) -> float | None:
    """*the rule applied to the two arms' numbers of a card, or None when either arm lacks it*"""
    values = _pair(vis, nir, keyword)
    return None if values is None else rule(values)


def _pooled_rms(vis: Header, nir: Header) -> float | None:
    """*the RMS of the two wavelength solutions pooled over their lines, or None when an arm lacks a value*"""
    rms, lines = _pair(vis, nir, LAMRMS_CARD), _pair(vis, nir, LAMNLIN_CARD)
    if rms is None or lines is None or sum(lines) < 1:
        return None
    return math.sqrt(sum(count * value**2 for count, value in zip(lines, rms, strict=True)) / sum(lines))


def _spec_err(vis: Header, nir: Header) -> float | None:
    """*the pooled RMS over the root of the summed line count, or None when the arms give no pooled RMS*"""
    rms, lines = _pooled_rms(vis, nir), _pair(vis, nir, LAMNLIN_CARD)
    return None if rms is None or lines is None else rms / math.sqrt(sum(lines))


def _rule_findings(joined: Header, vis: Header, nir: Header) -> list[Finding]:
    """*the findings for the cards of the joined product that are a rule applied to the cards of the arms*"""
    rules = (
        (EXPTIME_CARD, _combined(vis, nir, EXPTIME_CARD, statistics.median), "median"),
        (TEXPTIME_CARD, _combined(vis, nir, TEXPTIME_CARD, max), "maximum"),
        (MJD_OBS_CARD, _combined(vis, nir, MJD_OBS_CARD, min), "earliest"),
        (MJD_END_CARD, _combined(vis, nir, MJD_END_CARD, max), "latest"),
        (NCOMBINE_CARD, _combined(vis, nir, NCOMBINE_CARD, sum), "sum"),
        (LAMNLIN_CARD, _combined(vis, nir, LAMNLIN_CARD, sum), "sum"),
        (LAMRMS_CARD, _pooled_rms(vis, nir), "pooled value"),
        (SPEC_ERR_CARD, _spec_err(vis, nir), "pooled error"),
        (SPEC_RES_CARD, _combined(vis, nir, SPEC_RES_CARD, statistics.fmean), "mean"),
        (SPEC_SYE_CARD, _combined(vis, nir, SPEC_SYE_CARD, max), "maximum"),
        (BARYCOR_CARD, _combined(vis, nir, BARYCOR_CARD, statistics.fmean), "mean"),
        (HELICOR_CARD, _combined(vis, nir, HELICOR_CARD, statistics.fmean), "mean"),
    )
    return [finding for keyword, expected, rule in rules for finding in _compare(joined, keyword, expected, rule)]


def _extension_time_findings(joinedExtension: Header | None, vis: Header, nir: Header) -> list[Finding]:
    """*the findings for* ``TELAPSE`` *and* ``TMID``, *which follow from the earliest start and the latest end*"""
    starts, ends = _pair(vis, nir, MJD_OBS_CARD), _pair(vis, nir, MJD_END_CARD)
    if joinedExtension is None or starts is None or ends is None:
        return []
    start, end = min(starts), max(ends)
    return _compare(joinedExtension, TELAPSE_CARD, (end - start) * SECONDS_PER_DAY, "elapsed time") + _compare(
        joinedExtension, TMID_CARD, (start + end) / 2, "mid time"
    )


def _numbered(header: Header, pattern: re.Pattern[str]) -> list[object]:
    """*the values of the numbered cards that match a pattern, in order of their numbers*"""
    numbered = [(int(match.group(1)), key) for key in header if (match := pattern.fullmatch(key))]
    return [header[key] for _, key in sorted(numbered)]


def _programmes(header: Header) -> list[object]:
    """*the programme IDs of a header: its* ``PROGIDi`` *cards when it has several, else its* ``PROG_ID``"""
    programme = header.get(PROG_ID_CARD)
    if programme == MULTI_PROGRAMME:
        return _numbered(header, PROGRAMME_PATTERN)
    return [] if programme is None else [programme]


def _list_findings(joined: Header, vis: Header, nir: Header) -> list[Finding]:
    """*the findings for the frames, observation blocks and programmes of the joined product*"""
    findings = []
    frames = _numbered(vis, PROVENANCE_PATTERN) + _numbered(nir, PROVENANCE_PATTERN)
    if _numbered(joined, PROVENANCE_PATTERN) != frames:
        findings.append(fail(f"the PROVi cards are {_numbered(joined, PROVENANCE_PATTERN)}, the frames are {frames}"))
    blocks = list(dict.fromkeys(_numbered(vis, OBSERVATION_BLOCK_PATTERN) + _numbered(nir, OBSERVATION_BLOCK_PATTERN)))
    if _numbered(joined, OBSERVATION_BLOCK_PATTERN) != blocks:
        found = _numbered(joined, OBSERVATION_BLOCK_PATTERN)
        findings.append(fail(f"the OBIDi cards are {found}, the distinct IDs of the arms are {blocks}"))
    programmes = list(dict.fromkeys(_programmes(vis) + _programmes(nir)))
    expectedId = programmes[0] if len(programmes) == 1 else MULTI_PROGRAMME
    if programmes and joined.get(PROG_ID_CARD) != expectedId:
        findings.append(fail(f"{PROG_ID_CARD} is {joined.get(PROG_ID_CARD)!r}, the arms give {expectedId!r}"))
    expectedList = programmes if len(programmes) > 1 else []
    if _numbered(joined, PROGRAMME_PATTERN) != expectedList:
        found = _numbered(joined, PROGRAMME_PATTERN)
        findings.append(fail(f"the PROGIDi cards are {found}, the programmes of the arms are {expectedList}"))
    return findings


def _table_findings(joinedPath: str | Path, joined: Header) -> list[Finding]:
    """*the findings for the* ``EXPOSURE`` *column, and for the array cards against the table*"""
    import numpy as np
    from astropy.io import fits

    with fits.open(joinedPath) as hdus:
        isTable = len(hdus) > 1 and isinstance(hdus[1], fits.BinTableHDU)
        data = hdus[1].data if isTable else None
        names = list(hdus[1].columns.names) if isTable else []
        columns = {name: np.asarray(data[name], dtype=float).ravel() for name in names if name != EXPOSURE_COLUMN}
    findings = []
    if EXPOSURE_COLUMN not in names:
        findings.append(fail(f"the table has no {EXPOSURE_COLUMN} column, a joined product has one ({JOINED_RULE})"))
    if WAVE_COLUMN in columns:
        wave = columns[WAVE_COLUMN]
        findings += _compare(joined, WAVELMIN_CARD, float(wave.min()), "smallest WAVE")
        findings += _compare(joined, WAVELMAX_CARD, float(wave.max()), "largest WAVE")
    if {FLUX_COLUMN, ERR_COLUMN, QUAL_COLUMN} <= columns.keys():
        flux, err, qual = columns[FLUX_COLUMN], columns[ERR_COLUMN], columns[QUAL_COLUMN]
        isGood = (qual == 0) & np.isfinite(flux) & np.isfinite(err) & (err > 0)
        if isGood.any():
            findings += _compare(joined, SNR_CARD, float(np.median(flux[isGood] / err[isGood])), "median of FLUX / ERR")
    return findings


def _join_card_findings(joined: Header) -> list[Finding]:
    """*the findings for the join's own QC cards, whatever the file looks like*"""
    return [
        fail(f"{card} is missing, a joined product records it ({JOINED_RULE})")
        for card in JOIN_QC_CARDS
        if card not in joined
    ]


def _carried_card_findings(joined: Header, vis: Header, nir: Header) -> list[Finding]:
    """*the findings for the cards kept from the UV-VIS arm, and for arms that are not of one observation*"""
    findings = []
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
    findings.extend(fail(f"the two arms are not of one observation: {text}") for text in identity_mismatches(vis, nir))
    findings.extend(
        warn(f"the two arms have different target positions: {text}") for text in target_mismatches(vis, nir)
    )
    return findings


def check_joined_against_arms(joinedPath: str | Path, visPath: str | Path, nirPath: str | Path) -> list[Finding]:
    """*check the keywords of a joined product against the merged spectra of its two arms*

    This is not a registered check, because it needs the paths of the two arm files. ``soxs-join`` (DY-2372) calls it.

    **Key Arguments:**

    - ``joinedPath`` -- the path to the joined product
    - ``visPath`` -- the path to the merged spectrum of the UV-VIS arm
    - ``nirPath`` -- the path to the merged spectrum of the NIR arm

    **Return:**

    - ``findings`` -- a list of ``Finding`` records, empty when every joined card follows from the arms. Arms with
      different target positions give a warning. A file that cannot be opened gives one failure and stops the check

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
    joined, vis, nir = headers["joined"], headers["UV-VIS"], headers["NIR"]
    joinedExtension, _ = _header_or_none(joinedPath, 1)
    findings = _join_card_findings(joined) + _table_findings(joinedPath, joined)
    findings += _rule_findings(joined, vis, nir) + _extension_time_findings(joinedExtension, vis, nir)
    findings += _list_findings(joined, vis, nir) + _carried_card_findings(joined, vis, nir)
    return [replace(finding, check=CROSS_CHECK_NAME) for finding in findings]
