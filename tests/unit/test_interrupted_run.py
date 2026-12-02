"""The interrupted-run marker tells a run that was cut off from a run that recorded a verdict (DY-2512)."""

from __future__ import annotations

import contextlib
import sqlite3
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from soxspipe.commonutils.interrupted_run import (
    INTERRUPTED_MESSAGE,
    INTERRUPTED_PREFIX,
    clear_interrupted_marker,
    interrupted_sofs,
    is_interrupted_message,
    write_interrupted_marker,
)
from soxspipe.commonutils.reducer import _write_sof_statuses
from tests.unit.test_base_recipe_finalization import _patch_organiser, _recipe

pytestmark = pytest.mark.unit

SESSION = "20240102"
STATUS_COLUMN = f"status_{SESSION}"


@pytest.fixture
def database() -> sqlite3.Connection:
    """An in-memory workspace database with a session status column and a message column."""
    connection = sqlite3.connect(":memory:", autocommit=True)
    connection.execute(f"create table product_frames (sof text, file text, error_message text, {STATUS_COLUMN} text)")
    yield connection
    connection.close()


def _add_row(database: sqlite3.Connection, sof: str | None, status: str | None, message: str | None) -> None:
    database.execute(
        "insert into product_frames (sof, file, error_message, status_20240102) values (?, 'f.fits', ?, ?)",
        (sof, message, status),
    )


def _messages(database: sqlite3.Connection) -> dict[str, str | None]:
    return dict(database.execute("select sof, error_message from product_frames"))


def test_is_interrupted_message_accepts_only_the_marker() -> None:
    assert is_interrupted_message(INTERRUPTED_MESSAGE)
    assert not is_interrupted_message("The following QC values are outside of acceptable limits: RON.")
    assert not is_interrupted_message("")
    assert not is_interrupted_message(None)


def test_interrupted_sofs_lists_a_failed_sof_that_holds_the_marker(database: sqlite3.Connection) -> None:
    _add_row(database, "cut-off.sof", "fail", INTERRUPTED_MESSAGE)

    assert interrupted_sofs(database, SESSION) == frozenset({"cut-off.sof"})


@pytest.mark.parametrize(
    ("status", "message"),
    [
        ("fail", None),
        ("fail", "QC values outside of acceptable limits: RON."),
        ("fail", "ValueError: a recipe exception"),
        ("pass", INTERRUPTED_MESSAGE),
        (None, INTERRUPTED_MESSAGE),
    ],
    ids=["failed-qc-no-message", "failed-qc-message", "exception", "stale-marker-on-pass", "no-status"],
)
def test_interrupted_sofs_leaves_out_a_sof_that_recorded_a_verdict(
    database: sqlite3.Connection, status: str | None, message: str | None
) -> None:
    _add_row(database, "verdict.sof", status, message)

    assert interrupted_sofs(database, SESSION) == frozenset()


def test_interrupted_sofs_is_empty_for_a_database_with_no_message_column() -> None:
    connection = sqlite3.connect(":memory:")
    connection.execute(f"create table product_frames (sof text, {STATUS_COLUMN} text)")
    connection.execute("insert into product_frames values ('a.sof', 'fail')")

    assert interrupted_sofs(connection, SESSION) == frozenset()


def test_write_interrupted_marker_fails_every_row_of_the_sof_and_no_other(database: sqlite3.Connection) -> None:
    _add_row(database, "a.sof", "pass", None)
    _add_row(database, "a.sof", "pass", None)
    _add_row(database, "b.sof", "pass", None)

    write_interrupted_marker(database.cursor(), STATUS_COLUMN, "a.sof")

    assert interrupted_sofs(database, SESSION) == frozenset({"a.sof"})
    assert dict(database.execute("select sof, status_20240102 from product_frames where sof = 'b.sof'")) == {
        "b.sof": "pass"
    }


def test_clear_interrupted_marker_keeps_a_message_that_is_not_the_marker(database: sqlite3.Connection) -> None:
    _add_row(database, "cut-off.sof", "fail", INTERRUPTED_MESSAGE)
    _add_row(database, "raised.sof", "fail", "ValueError: boom")

    clear_interrupted_marker(database.cursor(), ["cut-off.sof", "raised.sof"])

    assert _messages(database) == {"cut-off.sof": None, "raised.sof": "ValueError: boom"}


def test_write_sof_statuses_clears_the_marker_of_a_sof_that_now_passes(database: sqlite3.Connection) -> None:
    _add_row(database, "rebuilt.sof", "fail", INTERRUPTED_MESSAGE)
    _add_row(database, "failed-again.sof", "fail", INTERRUPTED_MESSAGE)

    _write_sof_statuses(
        database.cursor(), STATUS_COLUMN, ["rebuilt.sof"], ["failed-again.sof"], {"failed-again.sof": "QC out of range"}
    )

    assert _messages(database) == {"rebuilt.sof": None, "failed-again.sof": "QC out of range"}


def _database_file_with_row(tmp_path: Path, status: str | None, message: str | None) -> Path:
    databasePath = tmp_path / "soxspipe.db"
    with contextlib.closing(sqlite3.connect(databasePath)) as setup, setup:
        setup.execute(f"create table product_frames (sof text, error_message text, {STATUS_COLUMN} text)")
        setup.execute(
            f"insert into product_frames (sof, error_message, {STATUS_COLUMN}) values ('synthetic.sof', ?, ?)",  # noqa: S608
            (message, status),
        )
    return databasePath


def _open_then_clean_up(log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, qcFlag: str, forceFail: Any) -> Path:
    """Run the real start-of-run write, record the stored marker, then run the real `clean_up`."""
    databasePath = _database_file_with_row(tmp_path, "pass", None)
    recipe = _recipe(log=log, tmp_path=tmp_path, qc=pd.DataFrame({"qc_flag": [qcFlag], "qc_name": ["RON"]}), status="")
    recipe.settings = {"workspace-root-dir": str(tmp_path)}
    recipe.conn = None
    _patch_organiser(monkeypatch)
    recipe._open_session_database()
    with contextlib.closing(sqlite3.connect(databasePath)) as midRun:
        assert interrupted_sofs(midRun, SESSION) == frozenset({"synthetic.sof"})
    recipe.clean_up(forceFail=forceFail)
    return databasePath


@pytest.mark.parametrize(
    ("qcFlag", "forceFail", "status", "message"),
    [
        ("pass", False, "pass", None),
        ("fail", False, "fail", None),
        ("pass", "RuntimeError: boom", "fail", "RuntimeError: boom"),
    ],
    ids=["pass", "failed-qc", "failure-message"],
)
def test_a_run_that_starts_holds_the_marker_until_clean_up_records_its_verdict(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    qcFlag: str,
    forceFail: Any,
    status: str,
    message: str | None,
) -> None:
    # ACT
    databasePath = _open_then_clean_up(log, tmp_path, monkeypatch, qcFlag, forceFail)

    # ASSERT
    with contextlib.closing(sqlite3.connect(databasePath)) as verify:
        stored = verify.execute(f"select {STATUS_COLUMN}, error_message from product_frames").fetchone()  # noqa: S608
    assert stored == (status, message)
    assert not (stored[1] or "").startswith(INTERRUPTED_PREFIX)
