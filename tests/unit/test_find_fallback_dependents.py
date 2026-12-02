"""Unit contracts for `find_fallback_dependents`, the SOFs built without a calibration that recovered (DY-2513)."""

from __future__ import annotations

import sqlite3

import pytest

from soxspipe.commonutils import calibration_matching
from soxspipe.commonutils.calibration_matching import PRODUCT_COLUMNS, find_fallback_dependents

pytestmark = pytest.mark.unit

STANDARD_SOF = "STD.sof"
SOF_MAP = "sof_map_test"


def _product(connection, file, recipe, order, mjd, sof=None, complete=1):
    row = {
        "file": file,
        "sof": sof or f"{file}.sof",
        "eso pro catg": f"{recipe.upper()}_VIS",
        "filepath": f"./product/{file}",
        "recipe": recipe,
        "recipe_order": order,
        "status": "pass",
        "complete": complete,
        "eso seq arm": "VIS",
        "mjd-obs": mjd,
        "exptime": 0.0,
        "binning": "1x1",
        "gain": 1.2,
        "rospeed": "1",
        "slit": "SLIT5.0",
    }
    columns = ", ".join(f'"{column}"' for column in PRODUCT_COLUMNS)
    marks = ", ".join("?" for _ in PRODUCT_COLUMNS)
    sqlQuery = f"INSERT INTO product_frames ({columns}) VALUES ({marks})"  # noqa: S608
    connection.execute(sqlQuery, [row[c] for c in PRODUCT_COLUMNS])


@pytest.fixture
def connection():
    """A database with a standard that lists spatial solution `spat-b` while `spat-a`, which is nearer, recovered."""
    conn = sqlite3.connect(":memory:")
    columns = ", ".join(f'"{column}"' for column in PRODUCT_COLUMNS)
    conn.execute(f"CREATE TABLE product_frames ({columns})")
    conn.execute("CREATE VIEW z_unique_product_sof_files AS SELECT * FROM product_frames")
    conn.execute(f"CREATE TABLE {SOF_MAP} (sof TEXT, filepath TEXT)")
    _product(conn, "spat-a", "spat_solution", 5, 100.0)
    _product(conn, "spat-b", "spat_solution", 5, 101.0)
    _product(conn, "std", "stare_std", 6, 102.0, sof=STANDARD_SOF)
    conn.execute(f"INSERT INTO {SOF_MAP} VALUES (?, './product/spat-b')", (STANDARD_SOF,))  # noqa: S608
    yield conn
    conn.close()


def test_a_recovered_product_that_a_complete_sof_does_not_list_is_reported_as_unused(connection) -> None:
    # ARRANGE
    connection.execute(f"INSERT INTO {SOF_MAP} VALUES (?, './product/spat-b')", ("OTHER.sof",))  # noqa: S608

    # ACT
    uses = find_fallback_dependents(connection, SOF_MAP, ["./product/spat-a"])

    # ASSERT
    assert [(use.sof, use.calType, use.recovered, sorted(use.nowUses)) for use in uses] == [
        (STANDARD_SOF, "spat_solution", ("spat-a",), ["spat-a", "spat-b"])
    ]


def test_a_sof_that_already_lists_the_recovered_product_is_not_reported(connection) -> None:
    # ARRANGE
    connection.execute(f"INSERT INTO {SOF_MAP} VALUES (?, './product/spat-a')", (STANDARD_SOF,))  # noqa: S608

    # ACT
    uses = find_fallback_dependents(connection, SOF_MAP, ["./product/spat-a"])

    # ASSERT
    assert uses == []


def test_no_recovered_product_reports_nothing(connection) -> None:
    assert find_fallback_dependents(connection, SOF_MAP, []) == []


def test_a_recovered_product_that_is_not_among_the_nearest_matches_is_not_reported(connection) -> None:
    # ARRANGE
    _product(connection, "spat-far", "spat_solution", 5, 500.0)

    # ACT
    uses = find_fallback_dependents(connection, SOF_MAP, ["./product/spat-far"])

    # ASSERT
    assert uses == []


def test_a_sof_that_is_not_complete_is_not_reported(connection) -> None:
    # ARRANGE
    connection.execute("UPDATE product_frames SET complete = 0 WHERE sof = ?", (STANDARD_SOF,))

    # ACT
    uses = find_fallback_dependents(connection, SOF_MAP, ["./product/spat-a"])

    # ASSERT
    assert uses == []


def test_more_recovered_products_than_one_query_can_bind_are_all_read(connection, monkeypatch) -> None:
    # ARRANGE: A BATCH OF ONE FORCES THE RECOVERED PRODUCT INTO A LATER QUERY THAN THE FIRST
    monkeypatch.setattr(calibration_matching, "MAX_BOUND_VALUES", 1)
    recovered = ["./product/none-1", "./product/none-2", "./product/spat-a"]

    # ACT
    uses = find_fallback_dependents(connection, SOF_MAP, recovered)

    # ASSERT
    assert [use.sof for use in uses] == [STANDARD_SOF]
