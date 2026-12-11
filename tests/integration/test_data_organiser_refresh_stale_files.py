"""Integration contracts for the stale-file rows that a database refresh carries over from its backup (DY-2624).

A requeue records the stale products it must delete in `stale_files_pending`, in the same transaction as its reset.
A refresh rebuilds the database from the template, which has no such table, so it copies the rows from the backup.
The next SOF build then deletes the stale products, and the recipe that rebuilds them does not refuse to run.
"""

from __future__ import annotations

import sqlite3
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits

import soxspipe.commonutils.toolkit as toolkit
from soxspipe.commonutils.data_organiser import data_organiser
from soxspipe.commonutils.stale_files_pending import STALE_FILES_PENDING_TABLE, pending_stale_files
from soxspipe.commonutils.workspace_database import connect_workspace_database
from soxspipe.recipes import base_recipe
from soxspipe.recipes.base_recipe import RecipeProductExistsError
from tests.factories.bare_recipes import bare_recipe
from tests.integration.test_data_organiser_interrupted_calibration import (
    SESSION,
    _fall_back_then_recover,
    _kill_before_the_stale_files_are_deleted,
    _Killed,
    _product_paths,
    _record_recovery,
    _refresh,
    _seed_status,
    _sof,
    _status_row,
    _touch,
    _warnings,
    k4x_workspace,  # noqa: F401  (THE FIXTURE THE WRAPPER BELOW BUILDS ON)
)

pytestmark = pytest.mark.integration

INSTRUMENT = "soxs"
# SQLITE_CORRUPT: THE ERROR A DATABASE THAT FAILS ITS INTEGRITY CHECK RAISES, SO THE SELF-HEAL KEEPS A RAW COPY
SQLITE_CORRUPT = 11


@pytest.fixture
def k4x_refreshable_workspace(
    k4x_workspace: data_organiser,  # noqa: F811
    monkeypatch: pytest.MonkeyPatch,
) -> data_organiser:
    """The K4x workspace of DY-2513, whose raw frames are read again when a refresh rebuilds the database."""
    organiser = k4x_workspace
    # THE FIXTURE INSERTS THE FRAMES STRAIGHT INTO THE DATABASE, SO A REBUILD HAS NO FILES TO READ THEM FROM
    rawFrames = pd.read_sql_query("SELECT * FROM raw_frames", organiser.conn).assign(processed=0)

    def sync_raw_frames() -> None:
        if not organiser.conn.execute("SELECT count(*) FROM raw_frames").fetchone()[0]:
            rawFrames.to_sql("raw_frames", con=organiser.conn, index=False, if_exists="append")
        organiser._select_instrument(inst=INSTRUMENT)

    monkeypatch.setattr(organiser, "_sync_raw_frames", sync_raw_frames)
    return organiser


def _write_fits(path: Path) -> None:
    """Write a whole FITS file, so the recipe counts it as a complete product and refuses to run over it."""
    path.unlink()
    fits.HDUList([fits.PrimaryHDU(np.zeros((4, 4), dtype="float32"))]).writeto(path)


def _kill_after_the_requeue_commits(
    organiser: data_organiser, monkeypatch: pytest.MonkeyPatch
) -> tuple[str, str, list[Path]]:
    """Leave the state of DY-2597: the requeue committed its pending rows, then the process died before the delete.

    Return the standard and the stare, which are queued to be rebuilt, and their stale products, all whole FITS files.
    """
    nearest, standard, stare, stale = _fall_back_then_recover(organiser)
    for path in stale:
        _write_fits(path)
    _record_recovery(organiser, nearest)
    with monkeypatch.context() as patch:
        _kill_before_the_stale_files_are_deleted(patch)
        with pytest.raises(_Killed):
            _refresh(organiser, failure=False)
    assert all(path.exists() for path in stale)
    assert len(pending_stale_files(organiser.conn, SESSION)) >= 2
    return standard, stare, stale


def _rebuild(organiser: data_organiser, sof: str, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Run the start of `soxs-stare-std` on the standard ``sof``: it raises `RecipeProductExistsError` over a stale
    product, and otherwise returns the path it would write."""
    monkeypatch.setattr(toolkit, "add_recipe_logger", lambda log, productPath: log)
    recipe = bare_recipe(
        base_recipe, organiser.log, recipeName="soxs-stare-std", settings={"workspace-root-dir": organiser.rootDir}
    )
    sofPath = Path(organiser.rootDir) / "sessions" / SESSION / "sof" / sof
    recipe._resolve_product_path(organiser.log, str(sofPath), verbose=False, overwrite=False)
    return Path(recipe.productPath)


def test_a_refresh_keeps_the_pending_rows_so_the_stale_products_are_deleted_before_the_rebuild(
    k4x_refreshable_workspace: data_organiser, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    # ARRANGE
    organiser = k4x_refreshable_workspace
    standard, stare, stale = _kill_after_the_requeue_commits(organiser, monkeypatch)
    with pytest.raises(RecipeProductExistsError):
        _rebuild(organiser, standard, monkeypatch)

    # ACT: THE USER REFRESHES THE WORKSPACE BEFORE ANY OTHER SOF BUILD
    organiser.prepare(refresh=True, report=False)
    assert "pending stale-file rows from the preserved database" in capsys.readouterr().out

    # ASSERT: THE REFRESH'S OWN SOF BUILD DELETED THE STALE PRODUCTS AND SETTLED THEIR ROWS
    assert not any(path.exists() for path in stale)
    assert pending_stale_files(organiser.conn, SESSION) == []
    assert [_status_row(organiser, sof) for sof in (standard, stare)] == [{(None, None, None, 1)}] * 2
    assert not _rebuild(organiser, standard, monkeypatch).exists()


def test_the_self_heal_rebuild_keeps_the_pending_rows_from_its_raw_copy(
    k4x_refreshable_workspace: data_organiser, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE DATABASE FAILED ITS INTEGRITY CHECK, BUT ITS RAW COPY CAN STILL BE READ. THE READABLE COPY STANDS
    # IN FOR A DATABASE THAT FAILED TO OPEN ONLY FOR A MOMENT; A TRULY CORRUPT ONE WOULD ONLY WARN (SEE THE LAST TEST)
    organiser = k4x_refreshable_workspace
    standard, stare, stale = _kill_after_the_requeue_commits(organiser, monkeypatch)
    error = sqlite3.DatabaseError("database disk image is malformed")
    error.sqlite_errorcode = SQLITE_CORRUPT

    # ACT
    organiser._rebuild_database_that_failed_to_open(error)
    # THE REBUILD PRINTS THE PREPARE REPORT, WHICH CLOSES ITS CONNECTION; ITS CALLER OPENS A NEW ONE
    organiser.conn = connect_workspace_database(organiser.rootDbPath)

    # ASSERT
    assert "corrupt" in Path(organiser.databaseBackupPath).name
    assert not any(path.exists() for path in stale)
    assert pending_stale_files(organiser.conn, SESSION) == []
    assert [_status_row(organiser, sof) for sof in (standard, stare)] == [{(None, None, None, 1)}] * 2
    assert not _rebuild(organiser, standard, monkeypatch).exists()


def test_a_backup_with_no_pending_table_is_warned_about_and_the_refresh_completes(
    k4x_refreshable_workspace: data_organiser,
) -> None:
    # ARRANGE
    organiser = k4x_refreshable_workspace
    organiser.conn.execute(f"DROP TABLE IF EXISTS {STALE_FILES_PENDING_TABLE}")  # noqa: S608
    standard = _sof(organiser, "stare_std")

    # ACT
    organiser.prepare(refresh=True, report=False)

    # ASSERT
    assert any("No pending stale-file deletes were recorded" in message for message in _warnings(organiser))
    assert _status_row(organiser, standard)
    assert pending_stale_files(organiser.conn, SESSION) == []


def test_a_backup_that_cannot_be_read_is_warned_about_and_the_refresh_completes(
    k4x_refreshable_workspace: data_organiser, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    # ARRANGE
    organiser = k4x_refreshable_workspace
    standard = _sof(organiser, "stare_std")

    def unreadable(backupPath: str) -> None:
        raise sqlite3.OperationalError(f"unable to open the preserved database `{backupPath}`")

    # THE PACKAGE RE-EXPORTS THE `data_organiser` CLASS UNDER THE MODULE'S NAME, SO PATCH THE MODULE ITSELF
    monkeypatch.setattr(sys.modules["soxspipe.commonutils.data_organiser"], "open_backup_read_only", unreadable)
    monkeypatch.setattr(organiser, "_restore_quality_control_history", lambda backupPath: 0)
    monkeypatch.setattr(organiser, "_restore_session_statuses", lambda backupPath: None)

    # ACT
    organiser.prepare(refresh=True, report=False)

    # ASSERT
    assert any("pending stale-file rows" in message and "unable to open" in message for message in _warnings(organiser))
    assert "WARNING: could not restore the pending stale-file rows" in capsys.readouterr().out
    assert _status_row(organiser, standard)


def _recover_then_refresh_before_the_requeue(
    organiser: data_organiser, capsys: pytest.CaptureFixture[str]
) -> tuple[str, str, list[Path]]:
    """Leave the state of DY-2644: a calibration recovered, and a `prep --refresh` runs before any requeue.

    The output of the refresh is left in ``capsys``.

    Return the standard and the stare, which were built on the fallback, and their stale products, all whole FITS files.
    """
    nearest, standard, stare, stale = _fall_back_then_recover(organiser)
    for path in stale:
        _write_fits(path)
    _record_recovery(organiser, nearest)
    assert pending_stale_files(organiser.conn, SESSION) == []
    organiser.prepare(refresh=True, report=False)
    return standard, stare, stale


def test_a_refresh_before_the_requeue_deletes_the_product_built_on_the_old_calibration(
    k4x_refreshable_workspace: data_organiser, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    # ARRANGE + ACT: THE STANDARD AND THE STARE WERE BUILT ON THE FALLBACK; THE REFRESH MATCHES THEM TO THE RECOVERY
    organiser = k4x_refreshable_workspace
    standard, stare, stale = _recover_then_refresh_before_the_requeue(organiser, capsys)

    # ASSERT: THE OLD PRODUCTS ARE GONE, SO THE STANDARD'S RECIPE DOES NOT REFUSE TO REBUILD IT
    assert not any(path.exists() for path in stale)
    assert pending_stale_files(organiser.conn, SESSION) == []
    assert not _rebuild(organiser, standard, monkeypatch).exists()


def test_a_refresh_before_the_requeue_resets_the_dependents_of_the_changed_sof(
    k4x_refreshable_workspace: data_organiser, capsys: pytest.CaptureFixture[str]
) -> None:
    # ARRANGE + ACT
    organiser = k4x_refreshable_workspace
    standard, stare, _ = _recover_then_refresh_before_the_requeue(organiser, capsys)

    # ASSERT: THE STARE KEEPS NO `pass` ON PRODUCTS BUILT FROM THE OLD STANDARD
    assert [_status_row(organiser, sof) for sof in (standard, stare)] == [{(None, None, None, 1)}] * 2


def test_a_dependent_whose_own_frames_did_not_change_is_reset_only_as_a_consumer(
    k4x_refreshable_workspace: data_organiser, capsys: pytest.CaptureFixture[str]
) -> None:
    # ARRANGE + ACT: THE STARE HOLDS THE SAME FRAMES AFTER THE REFRESH, SO ITS BACKUP STATUS ALONE WOULD BE RESTORED
    organiser = k4x_refreshable_workspace
    standard, stare, _ = _recover_then_refresh_before_the_requeue(organiser, capsys)

    # ASSERT: ONLY THE STANDARD IS NAMED AS CHANGED, THE STARE IS RESET AS A SOF BUILT FROM IT, AND ITS PRODUCT IS GONE
    lines = capsys.readouterr().out.splitlines()
    changedLine = next(line for line in lines if "USE OTHER CALIBRATIONS" in line)
    consumerLine = next(line for line in lines if "USE A PRODUCT THAT WILL BE REBUILT" in line)
    assert standard in changedLine
    assert stare not in changedLine
    assert stare in consumerLine
    assert _status_row(organiser, stare) == {(None, None, None, 1)}
    stareProducts = _product_paths(organiser, stare)
    assert stareProducts
    assert not any(path.exists() for path in stareProducts)


def test_a_kill_after_the_refresh_commits_still_rewrites_the_sof_files_from_the_recovered_calibration(
    k4x_refreshable_workspace: data_organiser, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: A CALIBRATION RECOVERED. THE REFRESH COMMITS ITS PENDING ROWS, THEN THE PROCESS DIES BEFORE IT DELETES
    # ANY FILE, SO THE STALE PRODUCTS AND THEIR PENDING ROWS ARE LEFT. THE SOF BUILD BEFORE THE KILL ALREADY REWROTE THE
    # STANDARD'S SOF FILE, WHICH DIFFERED FROM THE SOF MAP (DY-2697)
    organiser = k4x_refreshable_workspace
    nearest, standard, stare, stale = _fall_back_then_recover(organiser)
    fallbackStamp = _sof(organiser, "spat_solution", 1).split("_SPAT")[0]
    for path in stale:
        _write_fits(path)
    _record_recovery(organiser, nearest)
    sofPath = Path(organiser.rootDir) / "sessions" / SESSION / "sof" / standard
    with monkeypatch.context() as patch:
        _kill_before_the_stale_files_are_deleted(patch)
        with pytest.raises(_Killed):
            organiser.prepare(refresh=True, report=False)
    assert all(path.exists() for path in stale)
    assert pending_stale_files(organiser.conn, SESSION) != []

    # ACT: THE NEXT RUN IS A PLAIN SOF BUILD, AS THE START OF `reduce` DOES
    _refresh(organiser, failure=None)

    # ASSERT: NO STALE PRODUCT IS LEFT, AND THE SOF FILE NAMES THE RECOVERED CALIBRATION
    assert not any(path.exists() for path in stale)
    assert pending_stale_files(organiser.conn, SESSION) == []
    sofText = sofPath.read_text()
    assert nearest.split("_SPAT")[0] + "_SSOL_" in sofText
    assert fallbackStamp not in sofText
    assert [_status_row(organiser, sof) for sof in (standard, stare)] == [{(None, None, None, 1)}] * 2


def test_a_refresh_where_no_calibration_match_changed_records_and_deletes_nothing(
    k4x_refreshable_workspace: data_organiser, capsys: pytest.CaptureFixture[str]
) -> None:
    # ARRANGE: THE STANDARD AND THE STARE ARE REDUCED ON THE CALIBRATIONS THAT A REFRESH MATCHES THEM TO AGAIN
    organiser = k4x_refreshable_workspace
    standard, stare = _sof(organiser, "stare_std"), _sof(organiser, "stare_obj")
    products = [path for sof in (standard, stare) for path in _product_paths(organiser, sof)]
    for sof in (standard, stare):
        _seed_status(organiser, SESSION, sof, "pass")
    for path in products:
        _touch(path)
        _write_fits(path)

    # ACT
    organiser.prepare(refresh=True, report=False)

    # ASSERT: THEIR STATUSES ARE RESTORED, SO NOTHING IS STALE
    assert capsys.readouterr().out.count("REDUCED AGAIN") == 0
    assert all(path.exists() for path in products)
    assert pending_stale_files(organiser.conn, SESSION) == []
    assert [_status_row(organiser, sof) for sof in (standard, stare)] == [{(None, "pass", None, 1)}] * 2
