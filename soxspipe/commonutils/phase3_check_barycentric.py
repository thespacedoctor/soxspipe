#!/usr/bin/env python
"""
*the checks of the barycentric wavelengths of a Phase 3 spectrum*

The standard makes ``SPECSYS`` mandatory and allows several frames. These checks add the house rules of the spec
(DY-2393, DY-2361): the final science spectrum that goes to ESO has barycentric wavelengths (ADR 0001), and the
``ESO QC VRAD BARYCOR`` and ``ESO QC VRAD HELICOR`` velocities recorded for it are numbers within the range of the
Earth's motion. Standards, ``_F<n>`` and ``_CYCLES`` spectra stay topocentric, but they are never sent to ESO, so the
frame rule applies to a file named as a Phase 3 product only.

A barycentric product with no ``ESO QC VRAD BARYCOR`` fails when it is named as a Phase 3 product, because the joined
product writes ``VRAD`` as the mean of its arms (DY-2369). Any other file, an internal merged spectrum, gets a warning.

Author
: David Young

Date Created
: November 29, 2026
"""

from __future__ import annotations

import math

from soxspipe.commonutils.barycentric_correction import BARYCENTRIC_FRAME, BARYCOR_CARD, HELICOR_CARD, SPECSYS_CARD
from soxspipe.commonutils.phase3_check_framework import (
    PRIMARY,
    Finding,
    Phase3Product,
    fail,
    is_phase3_product,
    register_check,
    warn,
)

BARYCENTRIC_RULE = "house rule, DY-2361"

# THE EARTH MOVES AT UP TO ABOUT 30.3 KM/S ABOUT THE BARYCENTRE, AND ITS ROTATION ADDS UP TO 0.5 KM/S AT LA SILLA
MAX_VELOCITY_KMS = 31.0


def _is_number(value: object) -> bool:
    """*return True for a finite int or float, a bool never passing as a number*"""
    return isinstance(value, int | float) and not isinstance(value, bool) and math.isfinite(value)


@register_check
def check_phase_3_spectrum_is_barycentric(product: Phase3Product) -> list[Finding]:
    """*report a Phase 3 product whose* ``SPECSYS`` *is not* ``BARYCENT``

    A file that is not named as a Phase 3 product is not checked, and a missing ``SPECSYS`` is left to the presence
    check.

    **Key Arguments:**

    - ``product`` -- the ``Phase3Product`` to check

    **Return:**

    - ``findings`` -- a list of ``Finding`` records, empty when the product is fine

    **Usage:**

    ```python
    findings = check_phase_3_spectrum_is_barycentric(product)
    ```
    """
    value = product.primary.get(SPECSYS_CARD)
    if not is_phase3_product(product) or value is None or value == BARYCENTRIC_FRAME:
        return []
    return [
        fail(
            f"{SPECSYS_CARD} is {value!r}, a Phase 3 science spectrum must be '{BARYCENTRIC_FRAME}' "
            f"({BARYCENTRIC_RULE})"
        )
    ]


@register_check
def check_velocity_cards_are_within_the_earths_motion(product: Phase3Product) -> list[Finding]:
    """*report a barycentric or heliocentric correction that is not a number, or is over 31 km/s in size*

    **Key Arguments:**

    - ``product`` -- the ``Phase3Product`` to check

    **Return:**

    - ``findings`` -- a list of ``Finding`` records, empty when the product is fine

    **Usage:**

    ```python
    findings = check_velocity_cards_are_within_the_earths_motion(product)
    ```
    """
    header = product.header(PRIMARY)
    findings = []
    for keyword in (BARYCOR_CARD, HELICOR_CARD):
        if keyword not in header:
            continue
        value = header[keyword]
        if not _is_number(value):
            findings.append(fail(f"{keyword} is {value!r}, it must be a number ({BARYCENTRIC_RULE})"))
        elif abs(value) > MAX_VELOCITY_KMS:
            findings.append(
                fail(
                    f"{keyword} is {value} km/s, outside the {MAX_VELOCITY_KMS:g} km/s the Earth's motion allows "
                    f"({BARYCENTRIC_RULE})"
                )
            )
    return findings


@register_check
def check_barycentric_spectrum_records_its_velocity(product: Phase3Product) -> list[Finding]:
    """*report a barycentric spectrum that has no* ``ESO QC VRAD BARYCOR``

    Without it a user cannot check or undo the correction. A product named as a Phase 3 product fails. Any other file,
    an internal merged spectrum, gets a warning.

    **Key Arguments:**

    - ``product`` -- the ``Phase3Product`` to check

    **Return:**

    - ``findings`` -- a list of ``Finding`` records, empty when the product is fine

    **Usage:**

    ```python
    findings = check_barycentric_spectrum_records_its_velocity(product)
    ```
    """
    header = product.header(PRIMARY)
    if header.get(SPECSYS_CARD) != BARYCENTRIC_FRAME or BARYCOR_CARD in header:
        return []
    message = f"{BARYCOR_CARD} is missing, so the barycentric correction cannot be checked or undone"
    return [fail(f"{message} ({BARYCENTRIC_RULE})") if is_phase3_product(product) else warn(message)]
