#!/usr/bin/env python
"""
*The keywords of the joined UV-VIS + NIR spectrum, made from the keywords of the two arms*

Each arm leaves a merged spectrum whose header holds the frame accounting, the wavelength-quality cards and the velocity
of its own on-target frames. The joined spectrum is one product, so its header takes the UV-VIS header, replaces the
cards that count or measure the observation with the values the two arms give together, and records the NIR scale
factor, the NIR slit and the mean velocity as ``ESO QC`` cards (DY-2393, DY-2328).

The module is pure: it reads two headers and a ``joined_spectrum`` and returns a header, the cards of the table
(extension) header and a table of QC rows. It writes no file. ``write_fits_table_to_disk(..., phase3=JOINED_MODE,
qc=keywords.qc)`` drops the ``DET``, ``INS``, ``SEQ`` and ``QC`` cards of the arm header and adds the QC rows after.
``SPEC_VAL``, ``SPEC_BW``, ``TDMIN``, ``TDMAX``, ``SPEC_BIN`` and the one-row table belong to the projection of the
Phase 3 table (DY-2362), not to this module.

Author
: David Young

Date Created
: November 30, 2026
"""

from __future__ import annotations

import copy
import math
import re
import statistics
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils.barycentric_correction import BARYCOR_CARD, HELICOR_CARD, SPECSYS_CARD
from soxspipe.commonutils.fits_headers import set_header_card
from soxspipe.commonutils.on_target_frames import (
    EXPTIME_CARD,
    MJD_END_CARD,
    MJD_OBS_CARD,
    MULTI_PROGRAMME,
    NCOMBINE_CARD,
    PROG_ID_CARD,
    PROVENANCE_PATTERN,
    STALE_CARD_PATTERN,
    TEXPTIME_CARD,
    KeywordLookup,
    programme_cards,
)
from soxspipe.commonutils.phase3_check_framework import is_number
from soxspipe.commonutils.qual_bits import QUAL_COLUMN
from soxspipe.commonutils.spectrum_columns import ERR_COLUMN, FLUX_COLUMN, WAVE_COLUMN
from soxspipe.commonutils.wavelength_keywords import (
    ACCURACY_CARDS,
    LAMNLIN_CARD,
    LAMRMS_CARD,
    SPEC_ERR_CARD,
    SPEC_RES_CARD,
    SPEC_SYE_CARD,
    slit_width_arcsec,
)

if TYPE_CHECKING:
    from astropy.io.fits import Header
    from pandas import DataFrame

    from soxspipe.commonutils.join_spectra import joined_spectrum

VIS_ARM = "VIS"
NIR_ARM = "NIR"

# THE RAW-FRAME CARDS OF THE RECIPE THAT MADE A MERGED SPECTRUM: `ESO PRO REC1 RAW<i> NAME` AND `... CATG`
RAW_FRAME_NAME_CARD = "ESO PRO REC1 RAW{index} NAME"
RAW_FRAME_CATEGORY_CARD = "ESO PRO REC1 RAW{index} CATG"
RAW_NAME_PATTERN = re.compile(r"ESO PRO REC1 RAW(\d+) NAME")
RAW_CATEGORY_PATTERN = re.compile(r"ESO PRO REC1 RAW(\d+) CATG")
OBSERVATION_BLOCK_PATTERN = re.compile(r"OBID(\d+)")
PROGRAMME_PATTERN = re.compile(r"PROGID(\d+)")

ARCSEC_PER_DEGREE = 3600.0

# THE CARDS OF THE JOINED SPECTRUM THAT HAVE A FIXED VALUE OR COME FROM THE JOINED ARRAY
INSTRUME_CARD = "INSTRUME"
INSTRUME_VALUE = "SOXS"
APERTURE_CARD = "APERTURE"
TELAPSE_CARD = "TELAPSE"
TMID_CARD = "TMID"
WAVELMIN_CARD = "WAVELMIN"
WAVELMAX_CARD = "WAVELMAX"
SNR_CARD = "SNR"

# THE QC ROWS OF THE JOINED SPECTRUM, WITHOUT THE `ESO QC ` THAT THE WRITER ADDS
QC_PREFIX = "ESO QC "
QC_COLUMNS = ["qc_name", "qc_value", "qc_comment", "to_header"]
# THE QC ROW OF THE FACTOR THAT MULTIPLIED THE NIR FLUX, WHICH MULTIPLIES THE NIR 2D FILES TOO (DY-2373)
NIR_SCALE_QC = "NIR SCALE"

# HEADER TIMES ARE ROUNDED, SO TEXPTIME MAY EXCEED THE ELAPSED TIME BY THIS MANY SECONDS WITHOUT BEING A FAULT
TIME_TOLERANCE_S = 1e-3
SECONDS_PER_DAY = 86400.0

# TELAPSE IS WRITTEN TO THIS MANY DECIMALS OF A SECOND, THE PRECISION OF THE TIMES IT IS MADE FROM
TELAPSE_DECIMALS = 3

# THE OBS AND TPL CARDS THAT TWO ARMS OF ONE OBSERVATION MUST SHARE, AND THE TEL CARDS THAT GIVE THE TARGET, WHICH A
# MOVING TARGET MAY TAKE FROM EACH ARM'S OWN FRAMES. THE OTHER CARDS OF THOSE GROUPS (AIRMASS, TIMES OF EACH ARM'S OWN
# EXPOSURE) DIFFER BETWEEN THE ARMS
IDENTITY_CARDS = ("ESO OBS ID", "ESO TPL START")
TARGET_CARDS = ("ESO TEL TARG ALPHA", "ESO TEL TARG DELTA")

Cards = list[tuple[str, Any, str | None]]


class JoinedKeywordError(ValueError):
    """*the keywords of the joined spectrum cannot be made: an arm lacks a mandatory card, or the arms disagree*

    **Key Arguments:**

    - ``message`` -- what is missing or does not agree
    - ``arm`` -- the arm that lacks the card (``VIS`` or ``NIR``), or *None* when the arms disagree or the joined
      spectrum has no value to give. A recipe treats an arm as a failed arm (DY-2336) and plans the join again
    """

    def __init__(self, message: str, arm: str | None = None) -> None:
        super().__init__(message)
        self.arm = arm


@dataclass(frozen=True)
class joined_keywords:
    """*the header, table-header cards and QC rows of a joined spectrum*

    **Key Arguments:**

    - ``header`` -- the primary header of the joined product, a copy of the UV-VIS header with the joined cards
    - ``extension`` -- the ``(keyword, value, comment)`` cards for the header of the table (``APERTURE``, ``TELAPSE``
      and ``TMID``), which the standard keeps out of the primary header
    - ``qc`` -- the QC rows (``qc_name``, ``qc_value``, ``qc_comment``, ``to_header``) to pass to the writer as ``qc``
    - ``warnings`` -- the warnings the recipe logs, as text
    """

    header: Header
    extension: tuple[tuple[str, Any, str | None], ...]
    qc: DataFrame
    warnings: tuple[str, ...]


def _required_number(header: Header, keyword: str, arm: str) -> float:
    """*read a number that the arm must have, or raise a* ``JoinedKeywordError`` *that names the arm*"""
    value = header.get(keyword)
    if not is_number(value):
        raise JoinedKeywordError(f"The {arm} spectrum has no finite number in {keyword} (found {value!r}).", arm)
    return value


def _both(visHeader: Header, nirHeader: Header, keyword: str) -> tuple[float, float]:
    """*read a number that both arms must have*"""
    return _required_number(visHeader, keyword, VIS_ARM), _required_number(nirHeader, keyword, NIR_ARM)


def indexed_values(header: Header, pattern: re.Pattern[str]) -> list[Any]:
    """*the values of the numbered cards that match a pattern, in the order of their numbers*

    **Key Arguments:**

    - ``header`` -- the header to read
    - ``pattern`` -- a pattern whose first group is the number, for example ``PROVENANCE_PATTERN``

    **Return:**

    - ``values`` -- the values of the matching cards, ordered by number

    **Usage:**

    ```python
    frames = indexed_values(header, PROVENANCE_PATTERN)
    ```
    """
    matches = [(int(match.group(1)), key) for key in header if (match := pattern.fullmatch(key))]
    return [header[key] for _, key in sorted(matches)]


def _distinct(values: list[Any]) -> list[Any]:
    """*the values once each, in order of first appearance*"""
    return list(dict.fromkeys(values))


def programmes(header: Header) -> list[str]:
    """*the programme IDs of an arm: its* ``PROGIDi`` *cards when it has several, otherwise its* ``PROG_ID``

    **Key Arguments:**

    - ``header`` -- the header of the arm

    **Return:**

    - ``programmes`` -- the programme IDs, empty when the header has no ``PROG_ID``

    **Usage:**

    ```python
    ids = programmes(visHeader) + programmes(nirHeader)
    ```
    """
    programme = header.get(PROG_ID_CARD)
    if programme == MULTI_PROGRAMME:
        return indexed_values(header, PROGRAMME_PATTERN)
    return [programme] if programme else []


def _time_cards(visHeader: Header, nirHeader: Header) -> Cards:
    """*the exposure, time and frame-count cards of the two arms together*"""
    exptimes = _both(visHeader, nirHeader, EXPTIME_CARD)
    texptimes = _both(visHeader, nirHeader, TEXPTIME_CARD)
    starts = _both(visHeader, nirHeader, MJD_OBS_CARD)
    ends = _both(visHeader, nirHeader, MJD_END_CARD)
    counts = _both(visHeader, nirHeader, NCOMBINE_CARD)
    return [
        (EXPTIME_CARD, float(statistics.median(exptimes)), "[s] Median exposure time of the arms"),
        (TEXPTIME_CARD, float(max(texptimes)), "[s] Longest total exposure time of the arms"),
        (MJD_OBS_CARD, float(min(starts)), "[d] Start of the first frame of either arm"),
        (MJD_END_CARD, float(max(ends)), "[d] End of the last frame of either arm"),
        (NCOMBINE_CARD, int(sum(counts)), "Number of frames combined, both arms"),
    ]


def _extension_cards(timeCards: Cards, apertureDeg: float) -> Cards:
    """*the table-header cards: the UV-VIS slit width, and the elapsed time and mid time of the joined times*"""
    values = {keyword: value for keyword, value, _ in timeCards}
    start, end = values[MJD_OBS_CARD], values[MJD_END_CARD]
    return [
        (APERTURE_CARD, apertureDeg, "[deg] Width of the UV-VIS slit"),
        (
            TELAPSE_CARD,
            round((end - start) * SECONDS_PER_DAY, TELAPSE_DECIMALS),
            "[s] Elapsed time from MJD-OBS to MJD-END",
        ),
        (TMID_CARD, (start + end) / 2, "[d] Mid time of the observation"),
    ]


def _optional_pair(visHeader: Header, nirHeader: Header, keywords: tuple[str, ...], warnings: list[str]) -> bool:
    """*check that both arms have every card of an optional group, or warn once for each arm that lacks one*"""
    isComplete = True
    for arm, header in ((VIS_ARM, visHeader), (NIR_ARM, nirHeader)):
        missing = [keyword for keyword in keywords if not is_number(header.get(keyword))]
        if missing:
            isComplete = False
            warnings.append(
                f"The {arm} spectrum has no number in {', '.join(missing)}, so the joined spectrum has no "
                f"{', '.join(keywords)}."
            )
    return isComplete


def _pooled_rms(rms: tuple[float, float], lines: tuple[float, float]) -> tuple[float, int]:
    """*the RMS of two wavelength solutions pooled over their lines, and the total line count*"""
    lineCount = int(sum(lines))
    return math.sqrt(sum(count * value**2 for count, value in zip(lines, rms, strict=True)) / lineCount), lineCount


def _accuracy_cards(visHeader: Header, nirHeader: Header, warnings: list[str]) -> Cards:
    """*the* ``LAMRMS``, ``LAMNLIN`` *and* ``SPEC_ERR`` *cards, or none with a warning when a value is not there*"""
    if not _optional_pair(visHeader, nirHeader, (LAMRMS_CARD, LAMNLIN_CARD), warnings):
        return []
    lines = _both(visHeader, nirHeader, LAMNLIN_CARD)
    if sum(lines) < 1:
        warnings.append(
            f"The arms have {LAMNLIN_CARD} {lines[0]:g} and {lines[1]:g}, so the joined spectrum has no "
            f"{LAMRMS_CARD}, {LAMNLIN_CARD} and {SPEC_ERR_CARD}."
        )
        return []
    rms, lineCount = _pooled_rms(_both(visHeader, nirHeader, LAMRMS_CARD), lines)
    return [
        (LAMRMS_CARD, rms, "[nm] RMS of the wavelength solutions, pooled"),
        (LAMNLIN_CARD, lineCount, "Number of lines in the wavelength solutions"),
        (SPEC_ERR_CARD, rms / math.sqrt(lineCount), "[nm] Statistical error of wavelengths"),
    ]


def _resolution_cards(visHeader: Header, nirHeader: Header, warnings: list[str]) -> Cards:
    """*the* ``SPEC_RES``, ``LAMRMS``, ``LAMNLIN``, ``SPEC_ERR`` *and* ``SPEC_SYE`` *cards of the two arms together*

    ``SPEC_RES`` is mandatory, so an arm without it is a failed arm. The other cards are optional or recommended, so
    they are left out, with a warning, when either arm lacks one of their inputs: a value from one arm alone would
    pass for the value of the joined spectrum.
    """
    resolutions = _both(visHeader, nirHeader, SPEC_RES_CARD)
    cards: Cards = [(SPEC_RES_CARD, float(statistics.fmean(resolutions)), "Mean nominal resolving power of the arms")]
    cards += _accuracy_cards(visHeader, nirHeader, warnings)
    if _optional_pair(visHeader, nirHeader, (SPEC_SYE_CARD,), warnings):
        cards.append(
            (SPEC_SYE_CARD, max(_both(visHeader, nirHeader, SPEC_SYE_CARD)), "[nm] Systematic error, larger arm")
        )
    return cards


def _provenance_cards(visHeader: Header, nirHeader: Header) -> Cards:
    """*the* ``OBIDi``, ``PROG_ID``, ``PROGIDi`` *and* ``PROVi`` *cards of the two arms together*"""
    cards: Cards = []
    blocks = _distinct(
        indexed_values(visHeader, OBSERVATION_BLOCK_PATTERN) + indexed_values(nirHeader, OBSERVATION_BLOCK_PATTERN)
    )
    cards += [(f"OBID{index}", obsId, "Observation block ID") for index, obsId in enumerate(blocks, start=1)]
    cards += programme_cards(_distinct(programmes(visHeader) + programmes(nirHeader)))
    frames = indexed_values(visHeader, PROVENANCE_PATTERN) + indexed_values(nirHeader, PROVENANCE_PATTERN)
    cards += [(f"PROV{index}", name, "Originating raw frame") for index, name in enumerate(frames, start=1)]
    return cards


def _raw_frame_cards(visHeader: Header, nirHeader: Header) -> Cards:
    """*the* ``ESO PRO REC1 RAW<i> NAME`` *and* ``CATG`` *cards of the raw frames of both arms, numbered from 1*"""
    cards: Cards = []
    index = 0
    for header in (visHeader, nirHeader):
        categories = indexed_values(header, RAW_CATEGORY_PATTERN)
        for position, name in enumerate(indexed_values(header, RAW_NAME_PATTERN)):
            index += 1
            cards.append((RAW_FRAME_NAME_CARD.format(index=index), name, None))
            if position < len(categories):
                cards.append((RAW_FRAME_CATEGORY_CARD.format(index=index), categories[position], None))
    return cards


def slit_width_deg(header: Header, kw: KeywordLookup, arm: str) -> float:
    """*the slit width of an arm in degrees, from its slit name, or raise a* ``JoinedKeywordError`` *for the arm*"""
    name = header.get(kw(f"SLIT_{arm}"))
    widthArcsec = slit_width_arcsec(name)
    if widthArcsec is None:
        raise JoinedKeywordError(f"The {arm} slit name {name!r} gives no slit width, so APERTURE cannot be set.", arm)
    return widthArcsec / ARCSEC_PER_DEGREE


def median_snr(joined: joined_spectrum) -> float | None:
    """*the* ``SNR`` *of the joined array, by the same rule as each arm* (``phase3_spectrum.median_snr``)

    The median of ``FLUX / ERR`` over the good bins (``QUAL`` 0, a finite flux and a finite error above 0), never below
    0 (Dave, 2026-12-01).

    **Key Arguments:**

    - ``joined`` -- the ``joined_spectrum``

    **Return:**

    - ``snr`` -- the median signal-to-noise ratio of the good bins, or *None* when no bin is good

    **Usage:**

    ```python
    snr = median_snr(joined)
    ```
    """
    from soxspipe.commonutils import phase3_spectrum

    table = joined.table
    try:
        return phase3_spectrum.median_snr(table[FLUX_COLUMN], table[ERR_COLUMN], table[QUAL_COLUMN])
    except ValueError:
        return None


def _array_cards(joined: joined_spectrum) -> Cards:
    """*the* ``WAVELMIN``, ``WAVELMAX`` *and* ``SNR`` *cards of the joined array*

    **Raises:**

    - ``JoinedKeywordError`` -- if no bin is good, so ``SNR``, which is mandatory, has no value
    """
    wave = joined.table[WAVE_COLUMN]
    snr = median_snr(joined)
    if snr is None:
        raise JoinedKeywordError("The joined spectrum has no good bin (QUAL 0, ERR above 0), so SNR has no value.")
    return [
        (WAVELMIN_CARD, float(wave.min()), "[nm] Minimum wavelength in air"),
        (WAVELMAX_CARD, float(wave.max()), "[nm] Maximum wavelength in air"),
        (SNR_CARD, snr, "Median signal-to-noise ratio of the good bins"),
    ]


def _differences(visHeader: Header, nirHeader: Header, cards: tuple[str, ...]) -> list[str]:
    """*the cards of a group that both arms have with different values*"""
    return [
        f"{card} is {visHeader[card]!r} for the {VIS_ARM} arm and {nirHeader[card]!r} for the {NIR_ARM} arm"
        for card in cards
        if card in visHeader and card in nirHeader and visHeader[card] != nirHeader[card]
    ]


def identity_mismatches(visHeader: Header, nirHeader: Header) -> list[str]:
    """*the observation cards (``ESO OBS ID`` and ``ESO TPL START``) that the two arms both have and that differ*

    Arms with different values are not the arms of one observation, so they cannot be joined.

    **Key Arguments:**

    - ``visHeader`` -- the header of the UV-VIS arm
    - ``nirHeader`` -- the header of the NIR arm

    **Return:**

    - ``mismatches`` -- one text for each card of ``IDENTITY_CARDS`` that both headers hold with different values.
      Empty when the headers agree, or share no identity card

    **Usage:**

    ```python
    for mismatch in identity_mismatches(visHeader, nirHeader):
        print(mismatch)
    ```
    """
    return _differences(visHeader, nirHeader, IDENTITY_CARDS)


def target_mismatches(visHeader: Header, nirHeader: Header) -> list[str]:
    """*the target cards (``ESO TEL TARG ALPHA`` and ``DELTA``) that the two arms both have and that differ*

    A moving target takes its position from the frames of each arm (DY-2393), so a difference is a warning and not a
    reason to refuse the join. This is a recommendation that awaits Dave's ruling.

    **Key Arguments:**

    - ``visHeader`` -- the header of the UV-VIS arm
    - ``nirHeader`` -- the header of the NIR arm

    **Return:**

    - ``mismatches`` -- one text for each card of ``TARGET_CARDS`` that both headers hold with different values

    **Usage:**

    ```python
    warnings = target_mismatches(visHeader, nirHeader)
    ```
    """
    return _differences(visHeader, nirHeader, TARGET_CARDS)


def check_same_observation(visHeader: Header, nirHeader: Header) -> None:
    """*raise a* ``JoinedKeywordError`` *when the arms are not the arms of one observation*

    **Key Arguments:**

    - ``visHeader`` -- the header of the UV-VIS arm
    - ``nirHeader`` -- the header of the NIR arm

    **Raises:**

    - ``JoinedKeywordError`` -- if ``ESO OBS ID`` or ``ESO TPL START`` differ (``arm`` is *None*)

    **Usage:**

    ```python
    check_same_observation(visArm.header, nirArm.header)
    ```
    """
    mismatches = identity_mismatches(visHeader, nirHeader)
    if mismatches:
        raise JoinedKeywordError(
            f"The {VIS_ARM} and {NIR_ARM} spectra are not of one observation: {'; '.join(mismatches)}."
        )


def _frame_card(visHeader: Header, nirHeader: Header) -> Cards:
    """*the* ``SPECSYS`` *card, which the two arms must share*"""
    frames = (visHeader.get(SPECSYS_CARD), nirHeader.get(SPECSYS_CARD))
    if frames[0] != frames[1]:
        raise JoinedKeywordError(
            f"The arms are in different wavelength frames, {SPECSYS_CARD} is {frames[0]!r} for the {VIS_ARM} arm and "
            f"{frames[1]!r} for the {NIR_ARM} arm."
        )
    return [] if frames[0] is None else [(SPECSYS_CARD, frames[0], "Reference frame of the wavelengths")]


def _timing_warnings(timeCards: Cards, extension: Cards) -> list[str]:
    """*a warning when the joined* ``TEXPTIME`` *is longer than the joined* ``TELAPSE``"""
    texptime = {keyword: value for keyword, value, _ in timeCards}[TEXPTIME_CARD]
    telapse = {keyword: value for keyword, value, _ in extension}[TELAPSE_CARD]
    if texptime <= telapse + TIME_TOLERANCE_S:
        return []
    return [
        f"TEXPTIME ({texptime:0.3f} s) is longer than TELAPSE ({telapse:0.3f} s), the time from MJD-OBS to MJD-END, "
        "so the Phase 3 check fails the product."
    ]


def _qc_rows(
    joined: joined_spectrum, nirApertureDeg: float, visHeader: Header, nirHeader: Header, warnings: list[str]
) -> list[tuple[str, float, str]]:
    """*the QC rows: the NIR scale and its error, the NIR slit, and the mean velocities of the arms*"""
    rows = [
        (NIR_SCALE_QC, joined.scale.value, "Factor that scales the NIR flux to the UV-VIS flux"),
        ("NIR SCALE ERR", joined.scale.error, "Standard error of the NIR scale factor"),
        ("NIR APERTURE", nirApertureDeg, "[deg] Width of the NIR slit"),
    ]
    for card, comment in (
        (BARYCOR_CARD, "[km/s] Mean barycentric correction"),
        (HELICOR_CARD, "[km/s] Mean heliocentric correction"),
    ):
        if _optional_pair(visHeader, nirHeader, (card,), warnings):
            rows.append((card.removeprefix(QC_PREFIX), statistics.fmean(_both(visHeader, nirHeader, card)), comment))
    return rows


def _stripped(header: Header) -> Header:
    """*a copy of the UV-VIS header without the cards that the joined spectrum replaces*"""
    stripped = copy.deepcopy(header)
    stale = [
        key
        for key in stripped
        if STALE_CARD_PATTERN.fullmatch(key) or RAW_NAME_PATTERN.fullmatch(key) or RAW_CATEGORY_PATTERN.fullmatch(key)
    ]
    stale += [SPEC_RES_CARD, SPEC_SYE_CARD, *ACCURACY_CARDS, APERTURE_CARD]
    for keyword in stale:
        stripped.remove(keyword, ignore_missing=True, remove_all=True)
    return stripped


def build_joined_keywords(
    visHeader: Header, nirHeader: Header, joined: joined_spectrum, kw: KeywordLookup
) -> joined_keywords:
    """*make the header, table-header cards and QC rows of the joined spectrum from the headers of its two arms*

    The primary header is a copy of the UV-VIS header with these cards set: ``EXPTIME`` (median of the arms),
    ``TEXPTIME`` (maximum), ``MJD-OBS`` (earliest), ``MJD-END`` (latest), ``NCOMBINE`` (sum), ``OBIDi``, ``PROG_ID``,
    ``PROGIDi``, ``PROVi`` and ``ESO PRO REC1 RAWi`` (both arms), ``SPEC_RES`` (mean), ``LAMRMS`` (pooled), ``LAMNLIN``
    (sum), ``SPEC_ERR``, ``SPEC_SYE`` (maximum), ``SPECSYS``, ``WAVELMIN``, ``WAVELMAX``, ``SNR`` and ``INSTRUME``
    (``SOXS``). The table-header cards are ``APERTURE`` (the UV-VIS slit, in degrees), ``TELAPSE`` and ``TMID``. A card
    of the optional group ``LAMRMS``, ``LAMNLIN``, ``SPEC_ERR`` or of ``SPEC_SYE`` that either arm lacks, or a
    ``LAMNLIN`` of 0 in both, leaves the card out with a warning. The QC rows are ``NIR SCALE``, ``NIR SCALE ERR``,
    ``NIR APERTURE`` (degrees) and the mean ``VRAD BARYCOR`` and ``VRAD HELICOR``. The writer in the joined mode drops
    the ``ESO DET``, ``INS``, ``SEQ`` and ``QC`` cards of the arm header and adds the QC rows.

    A different ``ESO TEL TARG ALPHA`` or ``DELTA`` in the two arms gives a warning, because a moving target takes its
    position from the frames of each arm. A different ``ESO OBS ID`` or ``ESO TPL START`` raises an error.

    **Key Arguments:**

    - ``visHeader`` -- the primary header of the UV-VIS merged spectrum. It is not changed
    - ``nirHeader`` -- the primary header of the NIR merged spectrum. It is not changed
    - ``joined`` -- the ``joined_spectrum`` of the two arms
    - ``kw`` -- the keyword lookup (``keyword_lookup(...).get``), which names the slit card of each arm

    **Return:**

    - ``keywords`` -- the ``joined_keywords``

    **Raises:**

    - ``JoinedKeywordError`` -- if an arm lacks a mandatory card (``arm`` names it), a slit name gives no width, the
      arms are not of one observation or not in one wavelength frame, or the joined spectrum has no good bin for
      ``SNR`` (``arm`` is *None*)

    **Usage:**

    ```python
    from soxspipe.commonutils.joined_keywords import build_joined_keywords

    keywords = build_joined_keywords(visHeader, nirHeader, joined, self.kw)
    joinedTable.meta.update({keyword: value for keyword, value, _ in keywords.extension})
    write_fits_table_to_disk(
        log, settings, keywords.header, [joinedTable], filePath, qc=keywords.qc, phase3=JOINED_MODE, extname="SPECTRUM"
    )
    ```
    """
    import pandas as pd

    check_same_observation(visHeader, nirHeader)
    warnings = target_mismatches(visHeader, nirHeader)
    visApertureDeg = slit_width_deg(visHeader, kw, VIS_ARM)
    nirApertureDeg = slit_width_deg(nirHeader, kw, NIR_ARM)
    timeCards = _time_cards(visHeader, nirHeader)
    extension = _extension_cards(timeCards, visApertureDeg)
    cards = timeCards + _provenance_cards(visHeader, nirHeader) + _raw_frame_cards(visHeader, nirHeader)
    cards += _resolution_cards(visHeader, nirHeader, warnings) + _frame_card(visHeader, nirHeader)
    cards += _array_cards(joined) + [(INSTRUME_CARD, INSTRUME_VALUE, "Instrument")]
    header = _stripped(visHeader)
    for keyword, value, comment in cards:
        set_header_card(header, keyword, value, comment)
    rows = _qc_rows(joined, nirApertureDeg, visHeader, nirHeader, warnings)
    return joined_keywords(
        header=header,
        extension=tuple(extension),
        qc=pd.DataFrame([(name, value, comment, True) for name, value, comment in rows], columns=QC_COLUMNS),
        warnings=tuple(warnings + _timing_warnings(timeCards, extension)),
    )
