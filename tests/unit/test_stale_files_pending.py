"""Unit tests for the record of the stale product files that a requeue must still delete (DY-2597)."""

from __future__ import annotations

import os
import sqlite3
from pathlib import Path

import pytest

from soxspipe.commonutils.calibration_recovery import delete_pending_stale_files
from soxspipe.commonutils.data_organiser import _validate_owned_path
from soxspipe.commonutils.stale_files_pending import (
    StaleFile,
    clear_stale_files_pending,
    ensure_stale_files_pending_table,
    is_same_file,
    pending_stale_files,
    write_stale_files_pending,
)

pytestmark = pytest.mark.unit

SESSION = "base"


@pytest.fixture
def connection():
    conn = sqlite3.connect(":memory:", autocommit=True)
    yield conn
    conn.close()


@pytest.fixture
def reduced(tmp_path) -> Path:
    """A workspace `reduced` directory: a symlink to the session directory, as `prepare` makes it."""
    sessionDirectory = tmp_path / "sessions" / SESSION
    sessionDirectory.mkdir(parents=True)
    (tmp_path / "reduced").symlink_to(sessionDirectory)
    return (tmp_path / "reduced").resolve()


def _stale(directory: Path, name: str) -> Path:
    path = directory / name
    path.write_text("stale")
    return path


def _recorded(connection) -> list[str]:
    return [Path(staleFile.filepath).name for staleFile in pending_stale_files(connection, SESSION)]


def test_a_database_with_no_table_has_no_stale_file(connection) -> None:
    assert pending_stale_files(connection, SESSION) == []


def test_only_files_on_disk_are_recorded_and_only_in_their_own_session(connection, tmp_path) -> None:
    # ARRANGE
    present = _stale(tmp_path, "product.fits")
    missing = tmp_path / "product_ERROR.log"

    # ACT
    write_stale_files_pending(connection.cursor(), SESSION, [present, missing])
    write_stale_files_pending(connection.cursor(), SESSION, [present])

    # ASSERT
    stat = present.lstat()
    assert pending_stale_files(connection, SESSION) == [StaleFile(str(present), stat.st_ino, stat.st_mtime_ns)]
    assert pending_stale_files(connection, "other") == []


def test_a_path_given_twice_in_one_call_is_recorded_once(connection, tmp_path) -> None:
    # ARRANGE: TWO `product_frames` ROWS CAN NAME THE SAME PRODUCT FILE
    present = _stale(tmp_path, "product.fits")

    # ACT
    write_stale_files_pending(connection.cursor(), SESSION, [present, present])

    # ASSERT
    assert _recorded(connection) == ["product.fits"]


def test_a_cleared_file_is_no_longer_recorded(connection, tmp_path) -> None:
    # ARRANGE
    first, second = _stale(tmp_path, "a.fits"), _stale(tmp_path, "b.fits")
    write_stale_files_pending(connection.cursor(), SESSION, [first, second])

    # ACT
    clear_stale_files_pending(connection.cursor(), SESSION, [str(first)])

    # ASSERT
    assert _recorded(connection) == ["b.fits"]


def test_ensure_can_run_twice(connection) -> None:
    ensure_stale_files_pending_table(connection.cursor())
    ensure_stale_files_pending_table(connection.cursor())
    assert connection.execute("select count(*) from stale_files_pending").fetchone() == (0,)


def test_a_file_rewritten_after_it_was_recorded_is_not_the_same_file(tmp_path) -> None:
    # ARRANGE
    path = _stale(tmp_path, "product.fits")
    stat = path.lstat()
    staleFile = StaleFile(str(path), stat.st_ino, stat.st_mtime_ns)
    os.utime(path, ns=(stat.st_atime_ns, stat.st_mtime_ns + 1_000_000_000))

    # ACT / ASSERT
    assert not is_same_file(path, staleFile)
    assert not is_same_file(tmp_path / "gone.fits", staleFile)


def test_recorded_stale_files_are_deleted_and_their_rows_dropped(connection, reduced, tmp_path, log) -> None:
    # ARRANGE
    stale = _stale(reduced, "product.fits")
    write_stale_files_pending(connection.cursor(), SESSION, [stale])

    # ACT
    undeleted = delete_pending_stale_files(connection, SESSION, tmp_path, _validate_owned_path, log)

    # ASSERT
    assert undeleted == []
    assert not stale.exists()
    assert _recorded(connection) == []


def test_a_recorded_sof_file_in_the_sof_directory_is_deleted_and_its_row_dropped(
    connection, reduced, tmp_path, log
) -> None:
    # ARRANGE: THE WORKSPACE `sof` LINK POINTS AT THE CURRENT SESSION'S SOF DIRECTORY, A SIBLING OF `reduced`
    sofDirectory = tmp_path / "sessions" / SESSION / "sof"
    sofDirectory.mkdir()
    (tmp_path / "sof").symlink_to(sofDirectory)
    sofFile = _stale(sofDirectory, "standard.sof")
    write_stale_files_pending(connection.cursor(), SESSION, [sofFile.resolve()])

    # ACT
    undeleted = delete_pending_stale_files(connection, SESSION, tmp_path, _validate_owned_path, log)

    # ASSERT
    assert undeleted == []
    assert not sofFile.exists()
    assert _recorded(connection) == []


def test_a_file_that_cannot_be_deleted_keeps_its_row_and_is_reported(connection, reduced, tmp_path, log) -> None:
    # ARRANGE: A DIRECTORY CANNOT BE UNLINKED, SO IT STANDS IN FOR A FILE ON A READ-ONLY DISK
    stuck = reduced / "product.fits"
    stuck.mkdir()
    write_stale_files_pending(connection.cursor(), SESSION, [stuck])

    # ACT
    undeleted = delete_pending_stale_files(connection, SESSION, tmp_path, _validate_owned_path, log)

    # ASSERT
    warnings = [message for level, message in log.messages if level == "warning"]
    assert undeleted == [stuck]
    assert _recorded(connection) == ["product.fits"]
    assert any("could not be deleted" in message and "product.fits" in message for message in warnings)


def test_a_product_rebuilt_after_it_was_recorded_is_kept(connection, reduced, tmp_path, log) -> None:
    # ARRANGE
    product = _stale(reduced, "product.fits")
    write_stale_files_pending(connection.cursor(), SESSION, [product])
    product.unlink()
    product.write_text("rebuilt")
    stat = product.lstat()
    os.utime(product, ns=(stat.st_atime_ns, stat.st_mtime_ns + 1_000_000_000))

    # ACT
    delete_pending_stale_files(connection, SESSION, tmp_path, _validate_owned_path, log)

    # ASSERT
    assert product.read_text() == "rebuilt"
    assert _recorded(connection) == []


def test_a_recorded_path_outside_the_reduced_directory_is_never_deleted(connection, reduced, tmp_path, log) -> None:
    # ARRANGE
    outside = _stale(tmp_path, "notes.txt")
    write_stale_files_pending(connection.cursor(), SESSION, [outside])

    # ACT
    delete_pending_stale_files(connection, SESSION, tmp_path, _validate_owned_path, log)

    # ASSERT
    warnings = [message for level, message in log.messages if level == "warning"]
    assert outside.exists()
    assert _recorded(connection) == []
    assert any("notes.txt" in message and "not a safe path" in message for message in warnings)


@pytest.fixture
def linked(tmp_path) -> tuple[Path, Path]:
    """The workspace `reduced` and `sof` links, each pointing at its own folder of the session, as `prepare` makes them.

    Return the resolved `reduced` folder and the resolved `sof` folder.
    """
    sessionDirectory = tmp_path / "sessions" / SESSION
    (sessionDirectory / "reduced").mkdir(parents=True)
    (sessionDirectory / "sof").mkdir()
    (tmp_path / "reduced").symlink_to(sessionDirectory / "reduced")
    (tmp_path / "sof").symlink_to(sessionDirectory / "sof")
    return (tmp_path / "reduced").resolve(), (tmp_path / "sof").resolve()


def _drain(connection, tmp_path, log) -> list[str]:
    """Run the drain and return its warnings."""
    delete_pending_stale_files(connection, SESSION, tmp_path, _validate_owned_path, log)
    return [message for level, message in log.messages if level == "warning"]


def test_a_recorded_symlinked_sof_file_is_refused_and_its_target_is_kept(connection, linked, tmp_path, log) -> None:
    # ARRANGE: A SOF FILE THAT IS A LINK TO A FILE OUTSIDE BOTH FOLDERS
    _, sofDirectory = linked
    target = _stale(tmp_path, "notes.txt")
    link = sofDirectory / "standard.sof"
    link.symlink_to(target)
    write_stale_files_pending(connection.cursor(), SESSION, [link])

    # ACT
    warnings = _drain(connection, tmp_path, log)

    # ASSERT: THE LINK AND ITS TARGET STAY, THE ROW IS DROPPED, AND THE LOG SAYS THE PATH IS NOT SAFE
    assert link.is_symlink()
    assert target.exists()
    assert _recorded(connection) == []
    assert any("standard.sof" in message and "not a safe path" in message for message in warnings)


def test_a_recorded_path_outside_the_reduced_and_sof_directories_is_refused_and_kept(
    connection, linked, tmp_path, log
) -> None:
    # ARRANGE: A FILE IN THE SESSION FOLDER, NEXT TO BOTH DIRECTORIES
    outside = _stale(tmp_path / "sessions" / SESSION, "soxspipe.yaml")
    write_stale_files_pending(connection.cursor(), SESSION, [outside])

    # ACT
    warnings = _drain(connection, tmp_path, log)

    # ASSERT
    assert outside.exists()
    assert _recorded(connection) == []
    assert any("soxspipe.yaml" in message and "not a safe path" in message for message in warnings)


@pytest.mark.parametrize("root", ["reduced", "sof"])
def test_a_recorded_path_through_a_link_that_leaves_its_directory_is_refused_and_kept(
    connection, linked, tmp_path, log, root
) -> None:
    # ARRANGE: THE LINK IS A DIRECTORY INSIDE THE ROOT, NOT THE FILE ITSELF, SO ONLY THE VALIDATION CAN REFUSE THE ROW
    directory = dict(zip(("reduced", "sof"), linked, strict=True))[root]
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    target = _stale(elsewhere, "file.sof")
    (directory / "dirlink").symlink_to(elsewhere)
    write_stale_files_pending(connection.cursor(), SESSION, [directory / "dirlink" / "file.sof"])

    # ACT
    warnings = _drain(connection, tmp_path, log)

    # ASSERT
    assert target.exists()
    assert _recorded(connection) == []
    assert any("file.sof" in message and "not a safe path" in message for message in warnings)


@pytest.mark.parametrize("root", ["reduced", "sof"])
def test_a_recorded_path_that_is_the_directory_itself_is_refused_and_kept(
    connection, linked, tmp_path, log, root
) -> None:
    # ARRANGE: THE ROW NAMES THE DIRECTORY, WHICH HOLDS A FILE THAT MUST SURVIVE
    directory = dict(zip(("reduced", "sof"), linked, strict=True))[root]
    kept = _stale(directory, "kept.fits")
    write_stale_files_pending(connection.cursor(), SESSION, [directory])

    # ACT
    warnings = _drain(connection, tmp_path, log)

    # ASSERT
    assert directory.is_dir()
    assert kept.exists()
    assert _recorded(connection) == []
    assert any(directory.name in message and "not a safe path" in message for message in warnings)


@pytest.mark.parametrize("root", ["reduced", "sof"])
def test_a_recorded_path_that_climbs_out_of_its_directory_is_refused_and_kept(
    connection, linked, tmp_path, log, root
) -> None:
    # ARRANGE: THE PATH STARTS IN A GOOD DIRECTORY AND USES `..` TO REACH A FILE OUTSIDE BOTH
    outside = _stale(tmp_path / "sessions" / SESSION, "soxspipe.yaml")
    climbing = dict(zip(("reduced", "sof"), linked, strict=True))[root] / ".." / "soxspipe.yaml"
    write_stale_files_pending(connection.cursor(), SESSION, [climbing])

    # ACT
    warnings = _drain(connection, tmp_path, log)

    # ASSERT
    assert outside.exists()
    assert _recorded(connection) == []
    assert any("soxspipe.yaml" in message and "not a safe path" in message for message in warnings)


@pytest.mark.parametrize(("recordedUnder", "targetIn"), [("reduced", "sof"), ("sof", "reduced")])
def test_a_path_recorded_under_one_directory_that_resolves_into_the_other_is_refused_and_kept(
    connection, linked, tmp_path, log, recordedUnder, targetIn
) -> None:
    # ARRANGE: A LINK INSIDE ONE DIRECTORY LEADS TO THE OTHER, SO THE ROW NAMES A FILE THAT IS NOT IN ITS OWN DIRECTORY
    directories = dict(zip(("reduced", "sof"), linked, strict=True))
    target = _stale(directories[targetIn], "product.fits")
    (directories[recordedUnder] / "alias").symlink_to(directories[targetIn])
    aliased = directories[recordedUnder] / "alias" / "product.fits"
    write_stale_files_pending(connection.cursor(), SESSION, [aliased])

    # ACT
    warnings = _drain(connection, tmp_path, log)

    # ASSERT
    assert target.exists()
    assert _recorded(connection) == []
    assert any("product.fits" in message and "not a safe path" in message for message in warnings)


def test_nothing_is_written_when_the_session_has_no_stale_file(connection, tmp_path, log) -> None:
    # ARRANGE: THE TABLE HOLDS A ROW OF ANOTHER SESSION ONLY
    write_stale_files_pending(connection.cursor(), "other", [_stale(tmp_path, "other.fits")])
    connection.execute("BEGIN")

    # ACT: A CONNECTION INSIDE A TRANSACTION IS FINE WHEN THERE IS NOTHING TO DELETE
    undeleted = delete_pending_stale_files(connection, SESSION, tmp_path, _validate_owned_path, log)

    # ASSERT
    connection.execute("ROLLBACK")
    assert undeleted == []
    assert (tmp_path / "other.fits").exists()
    assert len(pending_stale_files(connection, "other")) == 1
