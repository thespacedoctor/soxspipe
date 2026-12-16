#!/usr/bin/env python
"""
*the checks of the target position and flux-calibration keywords of a Phase 3 spectrum*

The standard already makes these keywords mandatory, and ``phase3_check_headers`` checks their types, ``RADESYS``,
``EQUINOX``, and ``FLUXERR`` of an uncalibrated spectrum. These checks add the house rules of the spec (DY-2393): an
absolute spectrum has a measured ``FLUXERR``, a percentage from 0 to 100 (DY-2735), ``TOT_FLUX`` is always false because
no slit-loss correction is applied, and the target position is on the sky.

Author
: David Young

Date Created
: November 24, 2026
"""

from __future__ import annotations

from soxspipe.commonutils.phase3 import FLUXCAL_ABSOLUTE
from soxspipe.commonutils.phase3_check_framework import (
    EXTENSION,
    PRIMARY,
    Finding,
    Phase3Product,
    fail,
    is_number,
    register_check,
)
from soxspipe.commonutils.phase3_check_headers import HOUSE_RULE

RA_RANGE = (0.0, 360.0)
DEC_RANGE = (-90.0, 90.0)
# THE RANGE THE STANDARD (VERSION 8) GIVES A MEASURED FLUXERR, IN PERCENT. THE STANDARD ALSO ALLOWS -2 (NOT
# DETERMINED), BUT SOXS HAS A MEASURED VALUE FOR EVERY PRODUCT
FLUXERR_RANGE = (0.0, 100.0)
FLUXERR_RULE = "house rule, DY-2735"


@register_check
def check_absolute_spectrum_has_a_measured_flux_error(product: Phase3Product) -> list[Finding]:
    """*report an absolute spectrum whose FLUXERR is not a percentage from 0 to 100*

    The Phase 3 build covers SOXS only. An X-Shooter absolute spectrum has a ``FLUXERR`` of -2 (not measured), so it
    fails this check until its flux-scale uncertainty is measured.

    **Key Arguments:**

    - ``product`` -- the ``Phase3Product`` to check

    **Return:**

    - ``findings`` -- a list of ``Finding`` records, empty when the product is fine

    **Usage:**

    ```python
    findings = check_absolute_spectrum_has_a_measured_flux_error(product)
    ```
    """
    primary = product.primary
    if primary.get("FLUXCAL") != FLUXCAL_ABSOLUTE or "FLUXERR" not in primary:
        return []
    fluxerr = primary["FLUXERR"]
    low, high = FLUXERR_RANGE
    if is_number(fluxerr) and low <= fluxerr <= high:
        return []
    return [
        fail(
            f"FLUXERR is {fluxerr}, it must be a percentage from {low:g} to {high:g} when FLUXCAL is "
            f"'{FLUXCAL_ABSOLUTE}' ({FLUXERR_RULE})"
        )
    ]


@register_check
def check_total_flux_is_false(product: Phase3Product) -> list[Finding]:
    """*report a TOT_FLUX that is true on an absolute spectrum, because no slit-loss correction is applied*

    On any other spectrum a true ``TOT_FLUX`` already fails ``check_standard_value_domains``, so it is not reported
    twice.

    **Key Arguments:**

    - ``product`` -- the ``Phase3Product`` to check

    **Return:**

    - ``findings`` -- a list of ``Finding`` records, empty when the product is fine

    **Usage:**

    ```python
    findings = check_total_flux_is_false(product)
    ```
    """
    if product.primary.get("TOT_FLUX") is True and product.primary.get("FLUXCAL") == FLUXCAL_ABSOLUTE:
        return [fail(f"TOT_FLUX is True, it must be False: the spectrum has no slit-loss correction ({HOUSE_RULE})")]
    return []


@register_check
def check_target_position_is_on_the_sky(product: Phase3Product) -> list[Finding]:
    """*report an RA outside 0 to 360 deg, or a DEC outside -90 to 90 deg, in the primary or extension header*

    A value that is not a number is left to ``check_keyword_value_types``.

    **Key Arguments:**

    - ``product`` -- the ``Phase3Product`` to check

    **Return:**

    - ``findings`` -- a list of ``Finding`` records, empty when the product is fine

    **Usage:**

    ```python
    findings = check_target_position_is_on_the_sky(product)
    ```
    """
    findings = []
    for hduName in (PRIMARY, EXTENSION):
        header = product.header(hduName)
        if header is None:
            continue
        for keyword, (low, high), isHighIncluded in (("RA", RA_RANGE, False), ("DEC", DEC_RANGE, True)):
            value = header.get(keyword)
            if not is_number(value):
                continue
            if value < low or value > high or (value == high and not isHighIncluded):
                closing = "]" if isHighIncluded else ")"
                findings.append(
                    fail(
                        f"{keyword} is {value} in the {hduName} header, outside its allowed range (house rule): "
                        f"it must be in [{low:g}, {high:g}{closing} deg"
                    )
                )
    return findings
