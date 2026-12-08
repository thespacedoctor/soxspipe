"""*the instrument identifier: the one name, ``soxs`` or ``xsh``, that every instrument branch tests*

The ``INSTRUME`` header card names the instrument as ``SOXS``, ``XSHOOTER`` or ``SHOOT`` (2009 commissioning data).
``instrument_identifier`` maps that value to the identifier once, where the instrument is first read. The ``instrument``
setting is mapped once where the settings are loaded, by ``settings_with_identifier``. Code after that point tests the
identifier, never a header value. A product header keeps the real ``INSTRUME`` value.
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

SOXS_INSTRUMENT = "soxs"
XSH_INSTRUMENT = "xsh"
INSTRUMENT_IDENTIFIERS = (SOXS_INSTRUMENT, XSH_INSTRUMENT)

# THE INSTRUME HEADER VALUES (UPPER CASE) AND THE IDENTIFIER EACH ONE NAMES
_HEADER_VALUE_TO_IDENTIFIER = {
    "SOXS": SOXS_INSTRUMENT,
    "XSHOOTER": XSH_INSTRUMENT,
    "SHOOT": XSH_INSTRUMENT,
}


def header_values(identifier: str) -> tuple[str, ...]:
    """*return the ``INSTRUME`` header values (upper case) that name an instrument identifier*

    **Key Arguments:**

    - ``identifier`` -- ``soxs`` or ``xsh``

    **Return:**

    - ``values`` -- the header values, sorted. ``xsh`` has ``SHOOT`` and ``XSHOOTER``

    **Usage:**

    ```python
    from soxspipe.commonutils.instrument_identifier import header_values
    header_values("xsh")  # ("SHOOT", "XSHOOTER")
    ```
    """
    return tuple(sorted(value for value, named in _HEADER_VALUE_TO_IDENTIFIER.items() if named == identifier))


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
    if isinstance(rawValue, str):
        cleaned = rawValue.strip()
        identifier = _HEADER_VALUE_TO_IDENTIFIER.get(cleaned.upper())
        if identifier is not None:
            return identifier
        if cleaned.lower() in INSTRUMENT_IDENTIFIERS:
            return cleaned.lower()
    raise ValueError(
        f"unknown instrument {rawValue!r}: expected SOXS, XSHOOTER or SHOOT (the INSTRUME header value), "
        f"or {SOXS_INSTRUMENT} or {XSH_INSTRUMENT}"
    )


def settings_with_identifier(settings: Any) -> Any:
    """*return the settings with the ``instrument`` setting as the instrument identifier*

    Call this once, where the settings are loaded. The settings given are not changed.

    **Key Arguments:**

    - ``settings`` -- the soxspipe settings. A value that is not a mapping, or a mapping with no ``instrument`` key,
      is returned as it is

    **Return:**

    - ``settings`` -- a copy with ``instrument`` set to ``soxs`` or ``xsh``, whatever the letter case of the setting
    """
    if not isinstance(settings, Mapping) or "instrument" not in settings:
        return settings
    return {**settings, "instrument": instrument_identifier(settings["instrument"])}


def settings_instrument(settings: Mapping[str, Any]) -> str:
    """*return the instrument identifier of a settings dictionary, as a guard for settings that were not loaded*

    Utilities that name a file by the instrument call this, because a test or an external caller can hand them
    settings that ``settings_with_identifier`` has not seen. It does nothing to settings that it has.

    **Key Arguments:**

    - ``settings`` -- the soxspipe settings. A dictionary without an ``instrument`` key is a SOXS one

    **Return:**

    - ``identifier`` -- ``soxs`` or ``xsh``, whatever the letter case of the setting
    """
    if "instrument" not in settings:
        return SOXS_INSTRUMENT
    return instrument_identifier(settings["instrument"])
