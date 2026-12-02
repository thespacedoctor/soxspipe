#!/usr/bin/env python
"""
*The header cards that make a merged spectrum a Phase 3 product*

The per-arm merged spectrum, the projection (``phase3_spectrum``) and the joined keywords (``joined_keywords``) set most
cards of a ``SCIENCE.SPECTRUM`` product. This module sets the rest: the product category, the observing technique and
``CONTNORM`` of the primary header, and the target, publisher, title and spectral range of the table header. A product
of one arm also needs the slit width, elapsed time and mid time that a joined product gets from its two arms.

Author
: David Young

Date Created
: December 1, 2026
"""

from __future__ import annotations

from datetime import datetime
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils.join_sofs import MODE_TECHNIQUES
from soxspipe.commonutils.joined_keywords import (
    APERTURE_CARD,
    SECONDS_PER_DAY,
    TELAPSE_CARD,
    TELAPSE_DECIMALS,
    TMID_CARD,
    slit_width_deg,
)
from soxspipe.commonutils.spectrum_names import STAMP_FORMAT

if TYPE_CHECKING:
    from collections.abc import Callable

    from astropy.io.fits import Header

    from soxspipe.commonutils.phase3_spectrum import phase3_spectrum

Cards = list[tuple[str, Any, str | None]]

PRODUCT_CATEGORY = "SCIENCE.SPECTRUM"
PUBLISHER = "ESO/SAF"
TITLE_FORMAT = "{object} SOXS {arms} spectrum {time}"


def primary_cards(mode: str) -> Cards:
    """*the primary-header cards of a Phase 3 spectrum that no earlier step sets*

    **Key Arguments:**

    - ``mode`` -- ``STARE``, ``NOD`` or ``OFFSET``, which gives the observing technique the raw frames of the
      observation carry (``ESO DPR TECH``)

    **Return:**

    - ``cards`` -- ``PRODCATG``, ``OBSTECH`` and ``CONTNORM`` as ``(keyword, value, comment)``

    **Raises:**

    - ``KeyError`` -- if ``mode`` is not an observing mode

    **Usage:**

    ```python
    for keyword, value, comment in primary_cards("STARE"):
        set_header_card(header, keyword, value, comment)
    ```
    """
    return [
        ("PRODCATG", PRODUCT_CATEGORY, "Data product category"),
        ("OBSTECH", MODE_TECHNIQUES[mode], "Technique of the observation"),
        ("CONTNORM", False, "The spectrum is not normalised to the continuum"),
    ]


def extension_cards(header: Header, projection: phase3_spectrum, title: str) -> Cards:
    """*the table-header cards that repeat the target and describe the spectral range*

    **Key Arguments:**

    - ``header`` -- the primary header of the product, which gives ``OBJECT``, ``RA`` and ``DEC``
    - ``projection`` -- the ``phase3_spectrum`` of the product, whose ``WAVELMIN`` and ``WAVELMAX`` give the range
    - ``title`` -- the title of the dataset (see ``product_title``)

    **Return:**

    - ``cards`` -- ``OBJECT``, ``RA``, ``DEC``, ``VOPUB``, ``TITLE``, ``SPEC_VAL`` (the middle of the range) and
      ``SPEC_BW`` (its width, nm)

    **Raises:**

    - ``KeyError`` -- if the header has no ``OBJECT``, ``RA`` or ``DEC``

    **Usage:**

    ```python
    table.meta.update({keyword: value for keyword, value, _ in extension_cards(header, projection, title)})
    ```
    """
    range_ = {keyword: value for keyword, value, _ in projection.cards}
    wavelmin, wavelmax = range_["WAVELMIN"], range_["WAVELMAX"]
    return [
        ("OBJECT", header["OBJECT"], "Original target"),
        ("RA", header["RA"], "[deg] Spectroscopic target position (J2000)"),
        ("DEC", header["DEC"], "[deg] Spectroscopic target position (J2000)"),
        ("VOPUB", PUBLISHER, "Publisher"),
        ("TITLE", title, "Title of the dataset"),
        ("SPEC_VAL", (wavelmin + wavelmax) / 2, "[nm] Central wavelength"),
        ("SPEC_BW", wavelmax - wavelmin, "[nm] Width of the wavelength range"),
    ]


def single_arm_cards(header: Header, kw: Callable[[str], str], arm: str) -> Cards:
    """*the table-header cards of a product of one arm: the slit width, the elapsed time and the mid time*

    **Key Arguments:**

    - ``header`` -- the primary header of the arm's merged spectrum
    - ``kw`` -- the keyword lookup (``keyword_lookup(...).get``), which names the slit card of the arm
    - ``arm`` -- ``VIS`` or ``NIR``

    **Return:**

    - ``cards`` -- ``APERTURE`` (the slit width in degrees), ``TELAPSE`` (from ``MJD-OBS`` to ``MJD-END``, s) and
      ``TMID`` (the middle of the two, d)

    **Raises:**

    - ``JoinedKeywordError`` -- if the slit name gives no width
    - ``KeyError`` -- if the header has no ``MJD-OBS`` or ``MJD-END``

    **Usage:**

    ```python
    table.meta.update({keyword: value for keyword, value, _ in single_arm_cards(header, self.kw, "NIR")})
    ```
    """
    start, end = header["MJD-OBS"], header["MJD-END"]
    return [
        (APERTURE_CARD, slit_width_deg(header, kw, arm), f"[deg] Width of the {arm} slit"),
        (
            TELAPSE_CARD,
            round((end - start) * SECONDS_PER_DAY, TELAPSE_DECIMALS),
            "[s] Elapsed time from MJD-OBS to MJD-END",
        ),
        (TMID_CARD, (start + end) / 2, "[d] Mid time of the observation"),
    ]


def product_title(objectName: str, arms: str, stamp: str) -> str:
    """*the title of a Phase 3 dataset*

    **Key Arguments:**

    - ``objectName`` -- the ``OBJECT`` of the product, which the standard needs in the title
    - ``arms`` -- ``UV-VIS+NIR``, ``UV-VIS`` or ``NIR``
    - ``stamp`` -- the start of the first frame as ``YYYYMMDDTHHMMSS``, which keeps the title unique in a collection

    **Return:**

    - ``title`` -- for example ``V V818 Sco SOXS UV-VIS+NIR spectrum 2025-05-13T04:08:15``

    **Usage:**

    ```python
    title = product_title("V V818 Sco", "UV-VIS+NIR", "20250513T040815")
    ```
    """
    time = datetime.strptime(stamp, STAMP_FORMAT).isoformat()
    return TITLE_FORMAT.format(object=objectName, arms=arms, time=time)
