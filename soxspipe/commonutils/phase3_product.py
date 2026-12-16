#!/usr/bin/env python
"""
*Build a Phase 3 product from the merged spectra of one or two arms, before it is written*

A joined product (both arms good) and a single-arm product (one good arm) are the two products of ``soxs-join``. This
module makes the header, the one-row table and the QC rows of either, from the pieces that earlier tickets built: the
join (``join_spectra``), the joined keywords (``joined_keywords``), the one-row projection (``phase3_spectrum``) and the
cards of ``phase3_product_cards``. Nothing is written here and no file is read.

Author
: David Young

Date Created
: December 1, 2026
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils.fits_headers import set_header_card
from soxspipe.commonutils.instrument_identifier import SOXS_INSTRUMENT
from soxspipe.commonutils.join_spectra import NIR_ARM, VIS_ARM, join_spectra
from soxspipe.commonutils.joined_keywords import build_joined_keywords
from soxspipe.commonutils.phase3 import (
    FLUXCAL_ABSOLUTE,
    JOINED_MODE,
    JOINED_PARAMETERS,
    PER_ARM_MODE,
    absolute_flux_error,
)
from soxspipe.commonutils.phase3_product_cards import extension_cards, primary_cards, product_title, single_arm_cards
from soxspipe.commonutils.phase3_spectrum import phase3_spectrum_projection
from soxspipe.commonutils.spectrum_names import phase3_product_file_name, template_start_stamp

if TYPE_CHECKING:
    from collections.abc import Callable

    from astropy.io.fits import Header
    from astropy.table import Table
    from pandas import DataFrame

    from soxspipe.commonutils.join_inputs import loaded_arm
    from soxspipe.commonutils.join_settings import join_settings
    from soxspipe.commonutils.phase3_spectrum import phase3_spectrum

# THE ARMS AS THEY ARE NAMED IN THE TITLE OF A PRODUCT
ARM_LABELS = {VIS_ARM: "UV-VIS", NIR_ARM: "NIR"}
JOINED_LABEL = "UV-VIS+NIR"


@dataclass(frozen=True)
class phase3_product:
    """*a Phase 3 product that is built and not yet written*

    **Key Arguments:**

    - ``name`` -- the file name, ``SOXS_[<ARM>_]<ESO TPL START stamp>_<mode>_ph3.fits``
    - ``header`` -- the primary header, without the ``ASSON``, ``ASSOC`` and ``ASSOM`` cards of the preview
    - ``table`` -- the one-row table, with the cards of the table header in ``meta``
    - ``projection`` -- the ``phase3_spectrum`` of the product, which the preview is drawn from
    - ``qc`` -- the QC rows for the writer, or *None*
    - ``writerMode`` -- ``PER_ARM_MODE`` or ``JOINED_MODE``
    - ``arms`` -- the arms in the product
    - ``warnings`` -- the warnings the recipe logs, as text
    """

    name: str
    header: Header
    table: Table
    projection: phase3_spectrum
    qc: DataFrame | None
    writerMode: str
    arms: tuple[str, ...]
    warnings: tuple[str, ...] = ()


def _complete(
    header: Header, projection: phase3_spectrum, mode: str, arms: tuple[str, ...], extension: list[Any]
) -> tuple[Header, Table, str]:
    """*set the cards of the projection and the product on the header, and put the table-header cards in the table*"""
    stamp = template_start_stamp(header["ESO TPL START"])
    for keyword, value, comment in (*projection.cards, *primary_cards(mode)):
        set_header_card(header, keyword, value, comment)
    label = JOINED_LABEL if len(arms) > 1 else ARM_LABELS[arms[0]]
    title = product_title(header["OBJECT"], label, stamp)
    table = projection.table.copy()
    table.meta.update(
        {keyword: value for keyword, value, _ in (*extension, *extension_cards(header, projection, title))}
    )
    return header, table, stamp


def build_single_arm_product(
    arm: loaded_arm, mode: str, kw: Callable[[str], str], qc: DataFrame | None = None
) -> phase3_product:
    """*build the Phase 3 product of one good arm*

    **Key Arguments:**

    - ``arm`` -- the ``loaded_arm`` of the good arm
    - ``mode`` -- ``STARE``, ``NOD`` or ``OFFSET``
    - ``kw`` -- the keyword lookup (``keyword_lookup(...).get``)
    - ``qc`` -- the QC table of the arm's SOF, which gives an uncalibrated stare spectrum its ``BGFLUX``. Default *None*

    **Return:**

    - ``product`` -- the ``phase3_product``

    **Raises:**

    - ``JoinedKeywordError`` -- if the slit name gives no width (``arm`` names the arm)
    - ``Phase3SpectrumError`` -- if the spectrum cannot be projected onto the one-row table
    - ``Phase3NameError`` -- if the ``ESO TPL START`` of the arm is not a time, so the product cannot be named

    **Usage:**

    ```python
    product = build_single_arm_product(arms[0], "STARE", self.kw)
    ```
    """
    isCalibrated = arm.spectrum.fluxCal == FLUXCAL_ABSOLUTE
    fluxErr = absolute_flux_error(arm.arm, SOXS_INSTRUMENT) if isCalibrated else None
    projection = phase3_spectrum_projection(arm.spectrum.spectrum, isCalibrated, qc, fluxErr)
    extension = single_arm_cards(arm.header, kw, arm.arm)
    header, table, stamp = _complete(arm.header.copy(), projection, mode, (arm.arm,), extension)
    return phase3_product(
        name=phase3_product_file_name(stamp, mode, arm=arm.arm),
        header=header,
        table=table,
        projection=projection,
        qc=None,
        writerMode=PER_ARM_MODE,
        arms=(arm.arm,),
    )


def build_joined_product(
    visArm: loaded_arm, nirArm: loaded_arm, settings: join_settings, mode: str, kw: Callable[[str], str]
) -> phase3_product:
    """*build the joined UV-VIS + NIR Phase 3 product of two good arms*

    **Key Arguments:**

    - ``visArm`` -- the ``loaded_arm`` of the UV-VIS arm
    - ``nirArm`` -- the ``loaded_arm`` of the NIR arm
    - ``settings`` -- the ``join_settings``
    - ``mode`` -- ``STARE``, ``NOD`` or ``OFFSET``
    - ``kw`` -- the keyword lookup (``keyword_lookup(...).get``)

    **Return:**

    - ``product`` -- the ``phase3_product``

    **Raises:**

    - ``JoinError`` -- if the arms cannot be joined
    - ``JoinedKeywordError`` -- if an arm lacks a card (``arm`` names it), or the arms are not of one observation
    - ``Phase3SpectrumError`` -- if the joined spectrum cannot be projected onto the one-row table
    - ``Phase3NameError`` -- if the ``ESO TPL START`` of the arms is not a time, so the product cannot be named

    **Usage:**

    ```python
    product = build_joined_product(vis, nir, self.joinSettings, "STARE", self.kw)
    ```
    """
    joined = join_spectra(visArm.spectrum, nirArm.spectrum, settings)
    keywords = build_joined_keywords(visArm.header, nirArm.header, joined, kw)
    fluxErr = absolute_flux_error(JOINED_PARAMETERS, SOXS_INSTRUMENT)
    projection = phase3_spectrum_projection(joined.table, True, fluxErr=fluxErr)
    header, table, stamp = _complete(keywords.header, projection, mode, (VIS_ARM, NIR_ARM), list(keywords.extension))
    return phase3_product(
        name=phase3_product_file_name(stamp, mode),
        header=header,
        table=table,
        projection=projection,
        qc=keywords.qc,
        writerMode=JOINED_MODE,
        arms=(VIS_ARM, NIR_ARM),
        warnings=joined.warnings + keywords.warnings,
    )
