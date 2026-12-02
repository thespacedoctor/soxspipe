"""The verdicts on an arm that only the workspace database holds: a failed SOF and a failing QC verdict (DY-2372)."""

from __future__ import annotations

import sqlite3

import pytest

from soxspipe.commonutils.join_arm_status import arm_qc_table, database_failure

pytestmark = pytest.mark.unit

SESSION = "base"
ARM_FILE = "20260102T030405_VIS_STARE_OBJ_TARGET_SPECTRUM.fits"
ARM_SOF = "20260102T030405_VIS_STARE_OBJ_TARGET.sof"


@pytest.fixture(name="conn")
def _conn() -> sqlite3.Connection:
    conn = sqlite3.connect(":memory:")
    conn.execute("CREATE TABLE product_frames (file TEXT, sof TEXT, recipe TEXT, status_base TEXT)")
    conn.execute(
        "CREATE TABLE quality_control (sof_name TEXT, qc_name TEXT, qc_flag TEXT, qc_order TEXT, qc_value TEXT)"
    )
    yield conn
    conn.close()


def _arm_row(conn: sqlite3.Connection, status: str | None, qcFlags: tuple[str, ...] = ("pass",)) -> None:
    conn.execute("INSERT INTO product_frames VALUES (?, ?, 'stare_obj', ?)", (ARM_FILE, ARM_SOF, status))
    conn.executemany(
        "INSERT INTO quality_control VALUES (?, ?, ?, '-1', '1')",
        [(ARM_SOF, f"QC{i}", flag) for i, flag in enumerate(qcFlags)],
    )


def test_an_arm_whose_sof_passed_with_passing_qcs_has_no_database_failure(conn: sqlite3.Connection) -> None:
    # ARRANGE
    _arm_row(conn, "pass")

    # ACT / ASSERT
    assert database_failure(conn, SESSION, ARM_FILE) is None


def test_an_arm_whose_sof_failed_has_a_database_failure_that_says_so(conn: sqlite3.Connection) -> None:
    # ARRANGE
    _arm_row(conn, "fail")

    # ACT
    reason = database_failure(conn, SESSION, ARM_FILE)

    # ASSERT
    assert "failed" in reason
    assert ARM_SOF in reason


def test_an_arm_with_a_failing_quality_control_verdict_has_a_database_failure_that_says_so(
    conn: sqlite3.Connection,
) -> None:
    # ARRANGE
    _arm_row(conn, "pass", qcFlags=("pass", "fail"))

    # ACT
    reason = database_failure(conn, SESSION, ARM_FILE)

    # ASSERT
    assert "quality-control" in reason


def test_an_arm_the_database_does_not_know_has_no_database_failure(conn: sqlite3.Connection) -> None:
    # ACT / ASSERT
    assert database_failure(conn, SESSION, ARM_FILE) is None


def test_no_connection_means_no_database_failure() -> None:
    # ACT / ASSERT
    assert database_failure(None, SESSION, ARM_FILE) is None


def test_the_qc_table_of_an_arm_holds_the_qc_rows_of_its_sof(conn: sqlite3.Connection) -> None:
    # ARRANGE
    _arm_row(conn, "pass")
    conn.execute("INSERT INTO quality_control VALUES ('other.sof', 'EXTRACT APERTURE WIDTH', 'pass', '-1', '4')")
    conn.execute("INSERT INTO quality_control VALUES (?, 'EXTRACT APERTURE WIDTH', 'pass', '-1', '4')", (ARM_SOF,))

    # ACT
    table = arm_qc_table(conn, ARM_FILE)

    # ASSERT
    assert sorted(table["qc_name"]) == ["EXTRACT APERTURE WIDTH", "QC0"]


def test_an_arm_the_database_does_not_know_or_no_connection_has_no_qc_table(conn: sqlite3.Connection) -> None:
    # ACT / ASSERT
    assert arm_qc_table(conn, ARM_FILE) is None
    assert arm_qc_table(None, ARM_FILE) is None
