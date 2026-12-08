"""Where the instrument is first read, it becomes the instrument identifier (DY-2666)."""

from __future__ import annotations

import sqlite3
from typing import Any

import pytest

from soxspipe.commonutils import detector_lookup, keyword_lookup
from soxspipe.commonutils.toolkit import get_calibrations_path
from soxspipe.recipes import base_recipe
from tests.factories import workspace_organiser

pytestmark = pytest.mark.unit


class _HeaderValues:
    """The one ``values`` seam of an ``ImageFileCollection`` that ``_verify_single_instrument_and_arm`` reads."""

    def __init__(self, instrumentValues: list[Any]) -> None:
        self.instrumentValues = instrumentValues

    def values(self, keyword: str, unique: bool) -> list[Any]:
        assert keyword == "INSTRUME"
        assert unique is True
        return list(self.instrumentValues)


def _recipe(log: Any, instrumentValues: list[Any]) -> base_recipe:
    recipe = base_recipe.__new__(base_recipe)
    recipe.log = log
    recipe.kw = lambda name: name
    recipe.inputFrames = _HeaderValues(instrumentValues)
    return recipe


@pytest.mark.parametrize(
    ("headerValue", "expected"),
    [("SOXS", "soxs"), ("XSHOOTER", "xsh"), ("SHOOT", "xsh")],
    ids=["soxs", "xshooter", "shoot"],
)
def test_a_recipe_keeps_the_identifier_of_the_instrume_value_of_its_frames(
    log: Any, headerValue: str, expected: str
) -> None:
    # ARRANGE
    recipe = _recipe(log, [headerValue])

    # ACT
    recipe._verify_single_instrument_and_arm(["VIS"])

    # ASSERT
    assert recipe.inst == expected


def test_a_recipe_refuses_frames_with_an_unknown_instrume_value(log: Any) -> None:
    # ARRANGE
    recipe = _recipe(log, ["HARPS"])

    # ACT / ASSERT
    with pytest.raises(ValueError, match="unknown instrument 'HARPS'"):
        recipe._verify_single_instrument_and_arm(["VIS"])


@pytest.mark.parametrize("instrument", ["SOXS", "Soxs", "soxs"])
def test_the_detector_parameter_file_is_found_for_an_instrument_setting_in_any_case(log: Any, instrument: str) -> None:
    # ACT
    lookup = detector_lookup(log=log, settings={"instrument": instrument})

    # ASSERT
    assert lookup.instrument == "soxs"


@pytest.mark.parametrize("instrument", ["XSH", "Xsh", "xsh"])
def test_the_xshooter_detector_parameter_file_is_found_for_an_instrument_setting_in_any_case(
    log: Any, instrument: str
) -> None:
    # ACT
    lookup = detector_lookup(log=log, settings={"instrument": instrument})

    # ASSERT
    assert lookup.instrument == "xsh"


def test_a_detector_lookup_refuses_an_unknown_instrument_setting(log: Any) -> None:
    # ACT / ASSERT
    with pytest.raises(ValueError, match="unknown instrument 'other'"):
        detector_lookup(log=log, settings={"instrument": "other"})


@pytest.mark.parametrize("headerValue", ["SHOOT", "XSHOOTER"])
def test_a_keyword_lookup_reads_an_instrume_value_as_the_xshooter_keywords(log: Any, headerValue: str) -> None:
    # ACT
    lookup = keyword_lookup(log=log, instrument=headerValue)

    # ASSERT
    assert lookup.instrument == "xsh"
    assert lookup.get("DET_NDITSKIP") == "ESO DET NDITSKIP"


def test_the_static_calibration_folder_is_named_by_the_identifier_for_an_instrument_setting_in_any_case(
    log: Any,
) -> None:
    # ACT
    path = get_calibrations_path(log=log, settings={"instrument": "XSH"})

    # ASSERT
    assert path.endswith("/resources/static_calibrations/xsh")


@pytest.mark.parametrize(
    ("storedValue", "expected"),
    [("SOXS", "soxs"), ("XSHOOTER", "xsh"), ("SHOOT", "xsh")],
    ids=["soxs", "xshooter", "shoot"],
)
def test_the_data_organiser_selects_the_identifier_of_the_stored_instrume_value(
    tmp_path: Any, log: Any, storedValue: str, expected: str
) -> None:
    # ARRANGE
    organiser = workspace_organiser(tmp_path, log=log)
    organiser.sessionId = "base"
    organiser.conn = sqlite3.connect(":memory:")
    organiser.conn.execute("CREATE TABLE raw_frames (instrume TEXT)")
    organiser.conn.execute("INSERT INTO raw_frames VALUES (?)", (storedValue,))

    # ACT
    organiser._select_instrument()

    # ASSERT
    assert organiser.instrument == expected


def test_the_data_organiser_refuses_a_stored_instrume_value_it_does_not_know(tmp_path: Any, log: Any) -> None:
    # ARRANGE
    organiser = workspace_organiser(tmp_path, log=log)
    organiser.sessionId = "base"
    organiser.conn = sqlite3.connect(":memory:")
    organiser.conn.execute("CREATE TABLE raw_frames (instrume TEXT)")
    organiser.conn.execute("INSERT INTO raw_frames VALUES ('HARPS')")

    # ACT / ASSERT
    with pytest.raises(ValueError, match="unknown instrument 'HARPS'"):
        organiser._select_instrument()
