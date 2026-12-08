"""The instrument identifier: the one name, `soxs` or `xsh`, that every instrument branch tests (DY-2666)."""

from __future__ import annotations

import pytest

from soxspipe.commonutils.instrument_identifier import (
    SOXS_INSTRUMENT,
    XSH_INSTRUMENT,
    header_values,
    instrument_identifier,
    settings_instrument,
    settings_with_identifier,
)

pytestmark = pytest.mark.unit


@pytest.mark.parametrize(
    ("rawValue", "expected"),
    [
        ("SOXS", SOXS_INSTRUMENT),
        ("XSHOOTER", XSH_INSTRUMENT),
        ("SHOOT", XSH_INSTRUMENT),
    ],
)
def test_the_instrume_header_values_map_to_the_instrument_identifier(rawValue: str, expected: str) -> None:
    # ACT / ASSERT
    assert instrument_identifier(rawValue) == expected


@pytest.mark.parametrize(
    ("rawValue", "expected"),
    [
        ("soxs", SOXS_INSTRUMENT),
        ("Soxs", SOXS_INSTRUMENT),
        (" SOXS ", SOXS_INSTRUMENT),
        ("xshooter", XSH_INSTRUMENT),
        ("Shoot", XSH_INSTRUMENT),
    ],
)
def test_the_mapping_ignores_letter_case_and_surrounding_spaces(rawValue: str, expected: str) -> None:
    # ACT / ASSERT
    assert instrument_identifier(rawValue) == expected


@pytest.mark.parametrize("identifier", [SOXS_INSTRUMENT, XSH_INSTRUMENT])
def test_an_instrument_identifier_maps_to_itself(identifier: str) -> None:
    # ACT / ASSERT
    assert instrument_identifier(identifier) == identifier


@pytest.mark.parametrize("rawValue", ["", "OTHER", "XSH2", None, 3])
def test_an_unknown_instrument_value_raises_an_error_that_names_it_and_the_accepted_values(rawValue: object) -> None:
    # ACT
    with pytest.raises(ValueError, match="unknown instrument") as excinfo:
        instrument_identifier(rawValue)

    # ASSERT
    assert repr(rawValue) in str(excinfo.value)
    assert "SOXS" in str(excinfo.value)
    assert "SHOOT" in str(excinfo.value)


def test_the_settings_instrument_defaults_to_soxs_when_the_key_is_absent() -> None:
    # ACT / ASSERT
    assert settings_instrument({}) == SOXS_INSTRUMENT


@pytest.mark.parametrize(
    ("value", "expected"), [("xsh", XSH_INSTRUMENT), ("XSH", XSH_INSTRUMENT), ("SOXS", SOXS_INSTRUMENT)]
)
def test_the_settings_instrument_is_returned_as_the_lowercase_identifier(value: str, expected: str) -> None:
    # ACT / ASSERT
    assert settings_instrument({"instrument": value}) == expected


def test_a_settings_instrument_that_is_unknown_raises() -> None:
    # ACT / ASSERT
    with pytest.raises(ValueError, match="unknown instrument"):
        settings_instrument({"instrument": "other"})


def test_a_settings_instrument_read_from_a_value_that_is_not_a_mapping_raises_a_type_error() -> None:
    # ACT / ASSERT
    with pytest.raises(TypeError):
        settings_instrument(False)


def test_settings_with_identifier_returns_a_copy_that_holds_the_lowercase_identifier() -> None:
    # ARRANGE
    settings = {"instrument": "SOXS", "workspace-root-dir": "/work"}

    # ACT
    normalised = settings_with_identifier(settings)

    # ASSERT
    assert normalised == {"instrument": "soxs", "workspace-root-dir": "/work"}
    assert settings["instrument"] == "SOXS"


@pytest.mark.parametrize("settings", [{}, {"workspace-root-dir": "/work"}, False, None])
def test_settings_with_identifier_leaves_settings_with_no_instrument_as_they_are(settings: object) -> None:
    # ACT / ASSERT
    assert settings_with_identifier(settings) is settings


def test_settings_with_identifier_refuses_an_unknown_instrument() -> None:
    # ACT / ASSERT
    with pytest.raises(ValueError, match="unknown instrument 'other'"):
        settings_with_identifier({"instrument": "other"})


@pytest.mark.parametrize(
    ("identifier", "expected"),
    [(SOXS_INSTRUMENT, ("SOXS",)), (XSH_INSTRUMENT, ("SHOOT", "XSHOOTER"))],
)
def test_header_values_lists_the_instrume_values_of_an_identifier(identifier: str, expected: tuple[str, ...]) -> None:
    # ACT / ASSERT
    assert header_values(identifier) == expected
