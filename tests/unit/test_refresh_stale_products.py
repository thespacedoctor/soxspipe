"""Unit tests for the stale products that a refresh records for a SOF whose calibration match changed (DY-2644)."""

from __future__ import annotations

import logging
import sqlite3
from pathlib import Path

import pytest

from soxspipe.commonutils.data_organiser import _validate_owned_path
from soxspipe.commonutils.refresh_stale_products import record_stale_products_of_changed_sofs
from soxspipe.commonutils.sqlite_dataframe_writer import SqliteTransactionOpenError
from soxspipe.commonutils.stale_files_pending import pending_stale_files

pytestmark = pytest.mark.unit

SESSION = "base"
STANDARD = "STANDARD.sof"
STARE = "STARE.sof"
OTHER_SESSION_STATUS = "keeps"


@pytest.fixture
def workspace(tmp_path: Path) -> Path:
    """A workspace whose `reduced` directory is a symlink to the session directory, with a product for each SOF."""
    sessionDirectory = tmp_path / "sessions" / SESSION
    sessionDirectory.mkdir(parents=True)
    (tmp_path / "reduced").symlink_to(sessionDirectory)
    for name in ("standard.fits", "stare.fits"):
        (sessionDirectory / name).write_text("stale")
    return tmp_path


@pytest.fixture
def connection(workspace: Path):
    """A database where the stare lists the standard's product, so the stare is a consumer of the standard."""
    conn = sqlite3.connect(":memory:", autocommit=True)
    conn.execute(
        "CREATE TABLE product_frames (sof TEXT, file TEXT, filepath TEXT, recipe TEXT, status TEXT, "
        "status_base TEXT, status_other TEXT)"
    )
    conn.execute(f"CREATE TABLE sof_map_{SESSION} (sof TEXT, file TEXT, filepath TEXT)")
    conn.execute("CREATE TABLE raw_frames (filepath TEXT)")
    conn.executemany(
        "INSERT INTO product_frames VALUES (?, ?, ?, ?, 'pass', 'pass', ?)",
        [
            (STANDARD, "standard.fits", "./reduced/standard.fits", "stare_std", OTHER_SESSION_STATUS),
            (STARE, "stare.fits", "./reduced/stare.fits", "stare_obj", OTHER_SESSION_STATUS),
        ],
    )
    conn.executemany(
        f"INSERT INTO sof_map_{SESSION} VALUES (?, ?, ?)",  # noqa: S608
        [
            (STANDARD, "raw-std.fits", "./raw/raw-std.fits"),
            (STARE, "raw-stare.fits", "./raw/raw-stare.fits"),
            (STARE, "standard.fits", "./reduced/standard.fits"),
        ],
    )
    conn.executemany("INSERT INTO raw_frames VALUES (?)", [("./raw/raw-std.fits",), ("./raw/raw-stare.fits",)])
    conn.commit()
    yield conn
    conn.close()


def _record(connection: sqlite3.Connection, workspace: Path, changedSofs: list[str]) -> list[str]:
    return record_stale_products_of_changed_sofs(
        connection, SESSION, changedSofs, workspace, _validate_owned_path, logging.getLogger(__name__)
    )


def test_returns_no_consumers_and_writes_nothing_when_no_sof_changed(connection, workspace) -> None:
    # ACT
    consumers = _record(connection, workspace, [])

    # ASSERT
    assert consumers == []
    assert pending_stale_files(connection, SESSION) == []
    assert connection.execute("SELECT count(*) FROM product_frames WHERE status = 'pass'").fetchone() == (2,)


def test_records_the_product_of_each_changed_sof_and_of_its_consumers(connection, workspace) -> None:
    # ACT
    consumers = _record(connection, workspace, [STANDARD])

    # ASSERT
    assert consumers == [STARE]
    recorded = {Path(staleFile.filepath).name for staleFile in pending_stale_files(connection, SESSION)}
    assert recorded == {"standard.fits", "stare.fits"}


def test_clears_the_status_of_the_consumers_in_this_session_only(connection, workspace) -> None:
    # ACT
    _record(connection, workspace, [STANDARD])

    # ASSERT
    rows = connection.execute("SELECT sof, status, status_base, status_other FROM product_frames ORDER BY sof")
    assert rows.fetchall() == [
        (STANDARD, "pass", "pass", OTHER_SESSION_STATUS),
        (STARE, None, None, OTHER_SESSION_STATUS),
    ]


def test_deletes_nothing_from_disk(connection, workspace) -> None:
    # ACT
    _record(connection, workspace, [STANDARD])

    # ASSERT
    assert (workspace / "sessions" / SESSION / "standard.fits").exists()
    assert (workspace / "sessions" / SESSION / "stare.fits").exists()


def test_refuses_to_write_inside_an_open_transaction(connection, workspace) -> None:
    # ARRANGE: THE CALLER'S OWN WORK IS PENDING ON THE CONNECTION
    connection.execute("BEGIN")

    # ACT + ASSERT
    with pytest.raises(SqliteTransactionOpenError):
        _record(connection, workspace, [STANDARD])
    assert pending_stale_files(connection, SESSION) == []
    assert connection.execute("SELECT status FROM product_frames WHERE sof = ?", (STARE,)).fetchone() == ("pass",)


def test_records_the_sof_files_of_the_changed_sofs_and_the_consumers_when_given_the_sof_directory(
    connection, workspace
) -> None:
    # ARRANGE: THE WORKSPACE `sof` LINK POINTS AT THE SESSION'S SOF DIRECTORY
    sofDirectory = workspace / "sessions" / SESSION / "sof"
    sofDirectory.mkdir()
    (workspace / "sof").symlink_to(sofDirectory)
    for sof in (STANDARD, STARE):
        (sofDirectory / sof).write_text("old")

    # ACT
    record_stale_products_of_changed_sofs(
        connection, SESSION, [STANDARD], workspace, _validate_owned_path, logging.getLogger(__name__), sofDirectory
    )

    # ASSERT
    recorded = {Path(staleFile.filepath).name for staleFile in pending_stale_files(connection, SESSION)}
    assert {STANDARD, STARE} <= recorded


def test_leaves_out_a_sof_file_that_is_a_symlink(connection, workspace) -> None:
    # ARRANGE
    sofDirectory = workspace / "sessions" / SESSION / "sof"
    sofDirectory.mkdir()
    (workspace / "sof").symlink_to(sofDirectory)
    elsewhere = workspace / "notes.txt"
    elsewhere.write_text("keep")
    (sofDirectory / STANDARD).symlink_to(elsewhere)

    # ACT
    record_stale_products_of_changed_sofs(
        connection, SESSION, [STANDARD], workspace, _validate_owned_path, logging.getLogger(__name__), sofDirectory
    )

    # ASSERT
    recorded = {Path(staleFile.filepath).name for staleFile in pending_stale_files(connection, SESSION)}
    assert STANDARD not in recorded
    assert elsewhere.exists()
