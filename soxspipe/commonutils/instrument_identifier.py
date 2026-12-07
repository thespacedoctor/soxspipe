"""*the instrument identifier: the one name, ``soxs`` or ``xsh``, that every instrument branch tests*

The ``INSTRUME`` header card names the instrument as ``SOXS``, ``XSHOOTER`` or ``SHOOT`` (2009 commissioning data).
``instrument_identifier`` maps that value to the identifier once, where the instrument is first read. Code after that
point tests the identifier, never a header value. A product header keeps the real ``INSTRUME`` value.
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

SOXS_INSTRUMENT = "soxs"
XSH_INSTRUMENT = "xsh"

# THE INSTRUME HEADER VALUES (UPPER CASE) AND THE IDENTIFIER EACH ONE NAMES
_HEADER_VALUE_TO_IDENTIFIER = {
    "SOXS": SOXS_INSTRUMENT,
    "XSHOOTER": XSH_INSTRUMENT,
    "SHOOT": XSH_INSTRUMENT,
    SOXS_INSTRUMENT.upper(): SOXS_INSTRUMENT,
    XSH_INSTRUMENT.upper(): XSH_INSTRUMENT,
}


def instrument_identifier(rawValue: Any) -> str:
    """*map an ``INSTRUME`` header value to the instrument identifier*

    **Key Arguments:**

    - ``rawValue`` -- the ``INSTRUME`` value (``SOXS``, ``XSHOOTER`` or ``SHOOT``) or an identifier (``soxs`` or
      ``xsh``). Letter case and surrounding spaces are ignored

    **Return:**

    - ``identifier`` -- ``soxs`` or ``xsh``

    **Usage:**

    ```python
    from soxspipe.commonutils.instrument_identifier import instrument_identifier
    instrument_identifier("SHOOT")  # "xsh"
    ```

    Raises ``ValueError`` for any other value.
    """
    key = rawValue.strip().upper() if isinstance(rawValue, str) else None
    identifier = _HEADER_VALUE_TO_IDENTIFIER.get(key)
    if identifier is None:
        raise ValueError(
            f"unknown instrument {rawValue!r}: expected SOXS, XSHOOTER or SHOOT (the INSTRUME header value), "
            f"or {SOXS_INSTRUMENT} or {XSH_INSTRUMENT}"
        )
    return identifier


def settings_instrument(settings: Mapping[str, Any]) -> str:
    """*return the instrument identifier of a settings dictionary*

    **Key Arguments:**

    - ``settings`` -- the soxspipe settings. A dictionary without an ``instrument`` key is a SOXS one

    **Return:**

    - ``identifier`` -- ``soxs`` or ``xsh``, whatever the letter case of the setting
    """
    return instrument_identifier(settings.get("instrument", SOXS_INSTRUMENT))
