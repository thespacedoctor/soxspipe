"""Unit contracts for the report reason of a SOF that waits for an interrupted calibration (DY-2513)."""

from __future__ import annotations

import sqlite3

import pandas as pd
import pytest

from soxspipe.commonutils.missing_calibrations import (
    describe_missing,
    find_missing_calibrations,
    interrupted_reasons,
    interrupted_waits,
)

pytestmark = pytest.mark.unit

NEAREST_SOF = "SPAT_NEAR.sof"
OTHER_SOF = "SPAT_OTHER.sof"
SCIENCE_SOF = "STARE.sof"


@pytest.fixture
def connection():
    """A database where the stare matched one product of `NEAREST_SOF` as `fail` and one of `OTHER_SOF` as `pass`."""
    conn = sqlite3.connect(":memory:")
    conn.execute("CREATE TABLE product_frames (sof TEXT, filepath TEXT)")
    conn.execute("CREATE TABLE cal_spat_solution (sof TEXT, filepath TEXT, upstream_status TEXT)")
    conn.execute("CREATE TABLE cal_mflat (sof TEXT, filepath TEXT, upstream_status TEXT)")
    conn.executemany(
        "INSERT INTO product_frames VALUES (?, ?)",
        [(NEAREST_SOF, "near.fits"), (OTHER_SOF, "other.fits")],
    )
    conn.executemany(
        "INSERT INTO cal_spat_solution VALUES (?, ?, ?)",
        [(SCIENCE_SOF, "near.fits", "fail"), (SCIENCE_SOF, "other.fits", "pass")],
    )
    yield conn
    conn.close()


def _reasons(connection, calibrationTypes, sofs, interruptedSofs):
    waits = interrupted_waits(connection, calibrationTypes, interruptedSofs)
    return interrupted_reasons(waits, calibrationTypes, sofs)


def test_a_type_whose_match_is_an_interrupted_product_is_reported_with_the_sof_it_waits_for(connection) -> None:
    # ACT
    reasons = _reasons(connection, ["spat_solution"], [SCIENCE_SOF], frozenset({NEAREST_SOF}))

    # ASSERT
    assert reasons == {"spat_solution": f"interrupted, waiting for {NEAREST_SOF}"}


def test_a_type_whose_failed_match_is_not_interrupted_has_no_interrupted_reason(connection) -> None:
    assert _reasons(connection, ["spat_solution"], [SCIENCE_SOF], frozenset({OTHER_SOF})) == {}


def test_nothing_is_interrupted_when_no_sof_is_interrupted(connection) -> None:
    assert _reasons(connection, ["spat_solution"], [SCIENCE_SOF], frozenset()) == {}


def test_a_sof_outside_the_group_is_not_reported(connection) -> None:
    assert _reasons(connection, ["spat_solution"], ["OTHER_STARE.sof"], frozenset({NEAREST_SOF})) == {}


def test_a_type_with_no_match_rows_is_not_reported(connection) -> None:
    assert _reasons(connection, ["mflat"], [SCIENCE_SOF], frozenset({NEAREST_SOF})) == {}


def test_every_interrupted_sof_a_group_waits_for_is_named_once_in_order(connection) -> None:
    # ARRANGE
    connection.execute("UPDATE cal_spat_solution SET upstream_status = 'fail'")

    # ACT
    reasons = _reasons(connection, ["spat_solution"], [SCIENCE_SOF], frozenset({OTHER_SOF, NEAREST_SOF}))

    # ASSERT
    assert reasons == {"spat_solution": f"interrupted, waiting for {NEAREST_SOF}, {OTHER_SOF}"}


def test_the_description_shows_the_interrupted_reason_beside_the_missing_type() -> None:
    # ACT
    description = describe_missing({"spat_solution": 0}, {"spat_solution": f"interrupted, waiting for {NEAREST_SOF}"})

    # ASSERT
    assert description == f"spatial solution (interrupted, waiting for {NEAREST_SOF})"


def _incomplete_sets():
    return pd.DataFrame({"sof": [SCIENCE_SOF], "recipe": ["stare_obj"], "eso seq arm": ["VIS"]})


SOF_MAP = {"stare": {"recipe": "stare_obj", "calibrations": {"VIS": ["spat_solution"]}}}


def test_a_type_is_missing_when_one_of_its_matches_is_interrupted_although_another_passes(connection) -> None:
    # ACT
    missing = find_missing_calibrations(connection, _incomplete_sets(), SOF_MAP)

    # ASSERT
    assert missing == {SCIENCE_SOF: {"spat_solution": 0}}


def test_a_type_is_not_missing_when_every_match_passes(connection) -> None:
    # ARRANGE
    connection.execute("UPDATE cal_spat_solution SET upstream_status = 'pass'")

    # ACT
    missing = find_missing_calibrations(connection, _incomplete_sets(), SOF_MAP)

    # ASSERT
    assert missing == {SCIENCE_SOF: {}}


OPTIONAL_SOF_MAP = {
    "nod": {
        "recipe": "nod_obj",
        "calibrations": {"NIR": ["spat_solution"]},
        "optional calibrations": {"NIR": ["mdark"]},
    }
}


def _nir_sets():
    return pd.DataFrame({"sof": [SCIENCE_SOF], "recipe": ["nod_obj"], "eso seq arm": ["NIR"]})


def test_a_set_is_missing_an_optional_calibration_only_when_that_calibration_is_interrupted(connection) -> None:
    # ARRANGE
    connection.execute("CREATE TABLE cal_mdark (sof TEXT, filepath TEXT, upstream_status TEXT)")
    connection.execute("UPDATE cal_spat_solution SET upstream_status = 'pass'")

    # ACT
    withoutMatch = find_missing_calibrations(connection, _nir_sets(), OPTIONAL_SOF_MAP)
    connection.execute("INSERT INTO cal_mdark VALUES (?, 'near.fits', 'fail')", (SCIENCE_SOF,))
    interrupted = find_missing_calibrations(connection, _nir_sets(), OPTIONAL_SOF_MAP)

    # ASSERT: AN OPTIONAL TYPE IS NEVER MISSING FOR WANT OF A MATCH, AND IT FOLLOWS THE REQUIRED TYPES IN THE MAP
    assert withoutMatch == {SCIENCE_SOF: {}}
    assert interrupted == {SCIENCE_SOF: {"mdark": 1}}


def test_the_reason_of_an_interrupted_optional_calibration_names_the_sof_it_waits_for(connection) -> None:
    # ARRANGE
    connection.execute("CREATE TABLE cal_mdark (sof TEXT, filepath TEXT, upstream_status TEXT)")
    connection.execute("INSERT INTO cal_mdark VALUES (?, 'near.fits', 'fail')", (SCIENCE_SOF,))

    # ACT
    reasons = _reasons(connection, ["mdark"], [SCIENCE_SOF], frozenset({NEAREST_SOF}))

    # ASSERT
    assert reasons == {"mdark": f"interrupted, waiting for {NEAREST_SOF}"}


def test_the_interrupted_matches_are_read_once_for_each_type(connection) -> None:
    # ACT
    waits = interrupted_waits(connection, ["spat_solution", "mflat"], frozenset({NEAREST_SOF}))

    # ASSERT
    assert waits == {"spat_solution": {SCIENCE_SOF: (NEAREST_SOF,)}, "mflat": {}}
