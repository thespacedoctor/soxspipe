"""The interrupted-run marker tells a run that was cut off from a run that recorded a verdict (DY-2512)."""

from __future__ import annotations

import contextlib
import sqlite3
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from soxspipe.commonutils.interrupted_run import (
    clear_interrupted_marker,
    ensure_interrupted_runs_table,
    interrupted_sofs,
    passed_sofs,
    write_interrupted_marker,
)
from tests.unit.test_base_recipe_finalization import _patch_organiser, _recipe

pytestmark = pytest.mark.unit

SESSION = "20240102"
OTHER_SESSION = "20240103"
STATUS_COLUMN = f"status_{SESSION}"


@pytest.fixture
def database() -> sqlite3.Connection:
    """An in-memory workspace database with two session status columns and no `interrupted_runs` table."""
    connection = sqlite3.connect(":memory:", autocommit=True)
    connection.execute(
        f"create table product_frames (sof text, file text, {STATUS_COLUMN} text, status_{OTHER_SESSION} text)"
    )
    yield connection
    connection.close()


def _add_row(database: sqlite3.Connection, sof: str, status: str | None, otherStatus: str | None = None) -> None:
    database.execute(
        f"insert into product_frames (sof, file, {STATUS_COLUMN}, status_{OTHER_SESSION}) values (?, 'f.fits', ?, ?)",  # noqa: S608
        (sof, status, otherStatus),
    )


def _markers(database: sqlite3.Connection) -> set[tuple[str, str]]:
    return set(database.execute("select session_id, sof from interrupted_runs"))


def test_interrupted_sofs_lists_a_failed_sof_that_holds_a_marker(database: sqlite3.Connection) -> None:
    _add_row(database, "cut-off.sof", "fail")
    write_interrupted_marker(database.cursor(), SESSION, "cut-off.sof")

    assert interrupted_sofs(database, SESSION) == frozenset({"cut-off.sof"})


@pytest.mark.parametrize("status", ["pass", None], ids=["stale-marker-on-pass", "no-status"])
def test_interrupted_sofs_leaves_out_a_marked_sof_that_is_not_failed(
    database: sqlite3.Connection, status: str | None
) -> None:
    _add_row(database, "marked.sof", status)
    write_interrupted_marker(database.cursor(), SESSION, "marked.sof")

    assert interrupted_sofs(database, SESSION) == frozenset()


def test_interrupted_sofs_leaves_out_a_failed_sof_with_no_marker(database: sqlite3.Connection) -> None:
    _add_row(database, "failed-qc.sof", "fail")
    ensure_interrupted_runs_table(database.cursor())

    assert interrupted_sofs(database, SESSION) == frozenset()


def test_interrupted_sofs_is_empty_for_a_database_with_no_interrupted_runs_table(database: sqlite3.Connection) -> None:
    _add_row(database, "a.sof", "fail")

    assert interrupted_sofs(database, SESSION) == frozenset()
    assert database.execute("select count(*) from sqlite_master where name = 'interrupted_runs'").fetchone() == (0,)


def test_write_interrupted_marker_creates_the_table_and_is_idempotent(database: sqlite3.Connection) -> None:
    write_interrupted_marker(database.cursor(), SESSION, "a.sof")
    write_interrupted_marker(database.cursor(), SESSION, "a.sof")

    assert _markers(database) == {(SESSION, "a.sof")}


def test_clear_interrupted_marker_works_on_a_database_with_no_table(database: sqlite3.Connection) -> None:
    clear_interrupted_marker(database.cursor(), SESSION, ["a.sof"])

    assert _markers(database) == set()


def test_a_marker_in_one_session_does_not_make_a_qc_failure_in_another_session_interrupted(
    database: sqlite3.Connection,
) -> None:
    _add_row(database, "shared.sof", "fail", "fail")
    write_interrupted_marker(database.cursor(), SESSION, "shared.sof")

    assert interrupted_sofs(database, SESSION) == frozenset({"shared.sof"})
    assert interrupted_sofs(database, OTHER_SESSION) == frozenset()


def test_a_verdict_in_one_session_keeps_the_marker_of_another_session(database: sqlite3.Connection) -> None:
    _add_row(database, "shared.sof", "fail", "fail")
    write_interrupted_marker(database.cursor(), SESSION, "shared.sof")
    write_interrupted_marker(database.cursor(), OTHER_SESSION, "shared.sof")

    clear_interrupted_marker(database.cursor(), OTHER_SESSION, ["shared.sof"])

    assert _markers(database) == {(SESSION, "shared.sof")}
    assert interrupted_sofs(database, SESSION) == frozenset({"shared.sof"})


def _database_file(tmp_path: Path, status: str | None) -> Path:
    databasePath = tmp_path / "soxspipe.db"
    with contextlib.closing(sqlite3.connect(databasePath)) as setup, setup:
        setup.execute(f"create table product_frames (sof text, error_message text, {STATUS_COLUMN} text)")
        setup.execute(
            f"insert into product_frames (sof, {STATUS_COLUMN}) values ('synthetic.sof', ?)",  # noqa: S608
            (status,),
        )
    return databasePath


def _markers_in(databasePath: Path) -> set[tuple[str, str]]:
    with contextlib.closing(sqlite3.connect(databasePath)) as connection:
        return _markers(connection)


def _start_run(log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, qcFlag: str) -> Any:
    """Run the real start-of-run write against a database file, and return the recipe."""
    recipe = _recipe(log=log, tmp_path=tmp_path, qc=pd.DataFrame({"qc_flag": [qcFlag], "qc_name": ["RON"]}), status="")
    recipe.settings = {"workspace-root-dir": str(tmp_path)}
    recipe.currentSession = SESSION
    recipe.conn = None
    recipe._open_session_database()
    return recipe


@pytest.mark.parametrize(
    ("qcFlag", "forceFail", "status", "message"),
    [
        ("pass", False, "pass", None),
        ("fail", False, "fail", None),
        ("pass", True, "fail", None),
        ("pass", "RuntimeError: boom", "fail", "RuntimeError: boom"),
    ],
    ids=["pass", "failed-qc", "force-fail-true", "force-fail-message"],
)
def test_a_run_holds_the_marker_until_clean_up_records_its_verdict(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    qcFlag: str,
    forceFail: Any,
    status: str,
    message: str | None,
) -> None:
    # ARRANGE
    databasePath = _database_file(tmp_path, "pass")
    _patch_organiser(monkeypatch)
    recipe = _start_run(log, tmp_path, monkeypatch, qcFlag)
    assert _markers_in(databasePath) == {(SESSION, "synthetic.sof")}

    # ACT
    recipe.clean_up(forceFail=forceFail)

    # ASSERT
    assert _markers_in(databasePath) == set()
    with contextlib.closing(sqlite3.connect(databasePath)) as verify:
        stored = verify.execute(f"select {STATUS_COLUMN}, error_message from product_frames").fetchone()  # noqa: S608
    assert stored == (status, message)


def test_a_refresh_that_raises_cannot_leave_a_qc_failed_recipe_marked(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    databasePath = _database_file(tmp_path, "fail")

    class RaisingOrganiser:
        def __init__(self, **kwargs: object) -> None:
            pass

        def session_refresh(self, **kwargs: object) -> None:
            raise RuntimeError("refresh failed")

        def close(self) -> None:
            pass

    monkeypatch.setattr("soxspipe.commonutils.data_organiser", RaisingOrganiser)
    recipe = _start_run(log, tmp_path, monkeypatch, qcFlag="pass")
    recipe.status = "fail"

    # ACT
    with pytest.raises(RuntimeError, match="refresh failed"):
        recipe.clean_up()

    # ASSERT
    assert _markers_in(databasePath) == set()
    with contextlib.closing(sqlite3.connect(databasePath)) as verify:
        assert verify.execute(f"select {STATUS_COLUMN} from product_frames").fetchone() == ("pass",)  # noqa: S608


def test_a_verdict_in_one_session_keeps_the_marker_another_session_holds(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    databasePath = _database_file(tmp_path, "pass")
    _patch_organiser(monkeypatch)
    recipe = _start_run(log, tmp_path, monkeypatch, qcFlag="pass")
    with contextlib.closing(sqlite3.connect(databasePath)) as other, other:
        write_interrupted_marker(other.cursor(), OTHER_SESSION, "synthetic.sof")

    # ACT
    recipe.clean_up()

    # ASSERT
    assert _markers_in(databasePath) == {(OTHER_SESSION, "synthetic.sof")}


def test_passed_sofs_lists_a_sof_only_when_every_row_passed(database: sqlite3.Connection) -> None:
    _add_row(database, "all-pass.sof", "pass")
    _add_row(database, "all-pass.sof", "pass")
    _add_row(database, "mixed.sof", "pass")
    _add_row(database, "mixed.sof", "fail")
    _add_row(database, "no-status.sof", None)
    _add_row(database, "failed.sof", "fail")
    _add_row(database, "half-null.sof", "pass")
    _add_row(database, "half-null.sof", None)

    assert passed_sofs(database, SESSION) == frozenset({"all-pass.sof"})


def test_passed_sofs_lists_a_passed_sof_that_did_not_write_one_of_its_files(database: sqlite3.Connection) -> None:
    """A row stored as `unwritten` does not take the pass from its SOF, and does not give one either (DY-2778)."""
    _add_row(database, "no-2d.sof", "unwritten")
    _add_row(database, "no-2d.sof", "pass")
    _add_row(database, "failed.sof", "unwritten")
    _add_row(database, "failed.sof", "fail")
    _add_row(database, "only-unwritten.sof", "unwritten")
    _add_row(database, "half-null.sof", "unwritten")
    _add_row(database, "half-null.sof", "pass")
    _add_row(database, "half-null.sof", None)

    assert passed_sofs(database, SESSION) == frozenset({"no-2d.sof"})


def test_passed_sofs_is_empty_for_a_database_with_no_status_column() -> None:
    connection = sqlite3.connect(":memory:")
    connection.execute("create table product_frames (sof text)")
    connection.execute("insert into product_frames values ('a.sof')")

    assert passed_sofs(connection, SESSION) == frozenset()
