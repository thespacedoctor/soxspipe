"""`reduce all` prints one count line per recipe for the SOFs it skips, not one line per SOF (DY-2788).

The tests run the real `reducer.reduce` loop, serial and `-m`, over a workspace whose SOFs have a product or an error
log on disk. The stand-in recipe body keeps the real product-exists check.
"""

from __future__ import annotations

import sqlite3
from contextlib import closing
from pathlib import Path
from typing import Any

import pytest

from tests.integration.test_reduce_all_interrupted_recipe import (
    _install_recipe_body,
    _Observed,
    _reducer,
    _start_run,
    _stored,
    _write_product,
    workspace,  # noqa: F401
)
from tests.integration.test_reducer_selection import STATUS_COLUMN

pytestmark = pytest.mark.integration

SERIAL_AND_MULTIPROCESS = pytest.mark.parametrize("multiprocess", [False, True], ids=["serial", "multiprocess"])


def _sof_name(minute: int, recipe: str = "MFLAT") -> str:
    return f"20261022T13{minute:02d}00_VIS_1X1_1_{recipe}_SOXS.sof"


def _add_sof(workspacePath: Path, sofName: str, recipe: str = "mflat", recipeOrder: int = 1) -> None:
    """Add a complete SOF that has never run to the workspace database."""
    with closing(sqlite3.connect(workspacePath / "soxspipe.db")) as connection, connection:
        connection.execute("INSERT INTO raw_frame_sets VALUES (?, 1, ?, ?, 'VIS')", (recipeOrder, recipe, sofName))
        connection.execute(
            "INSERT INTO product_frames (sof, file, complete) VALUES (?, ?, 1)", (sofName, f"{sofName}.fits")
        )


def _set_status(workspacePath: Path, sofName: str, status: str) -> None:
    with closing(sqlite3.connect(workspacePath / "soxspipe.db")) as connection, connection:
        connection.execute(
            f"UPDATE product_frames SET {STATUS_COLUMN} = ? WHERE sof = ?",  # noqa: S608
            (status, sofName),
        )


def _leave_product(log: Any, workspacePath: Path, sofName: str, status: str = "fail") -> None:
    """Leave the product of an earlier run of the SOF on disk, with its stored status."""
    _write_product(_start_run(log, workspacePath, overwrite=False, turnOffMP=True, sofName=sofName), "earlier run")
    _set_status(workspacePath, sofName, status)


def _leave_error_log(log: Any, workspacePath: Path, sofName: str) -> None:
    """Leave the error log of an earlier failed run of the SOF on disk, with the status ``fail``."""
    productPath = Path(
        _start_run(log, workspacePath, overwrite=False, turnOffMP=True, sofName=sofName).productPath  # type: ignore[arg-type]
    )
    productPath.parent.mkdir(parents=True, exist_ok=True)
    productPath.with_name(f"{productPath.stem}_ERROR.log").write_text("it broke")
    _set_status(workspacePath, sofName, "fail")


def _messages(log: Any, level: str) -> list[str]:
    return [message for messageLevel, message in log.messages if messageLevel == level and "Skipped" in message]


@pytest.fixture
def observed(workspace: Path, monkeypatch: pytest.MonkeyPatch) -> _Observed:  # noqa: F811
    """Install the stand-in recipe body, and empty the workspace database of the SOF it starts with."""
    with closing(sqlite3.connect(workspace / "soxspipe.db")) as connection, connection:
        connection.execute("DELETE FROM raw_frame_sets")
        connection.execute("DELETE FROM product_frames")
    recipeBody = _Observed()
    _install_recipe_body(monkeypatch, workspace, recipeBody)
    return recipeBody


@SERIAL_AND_MULTIPROCESS
def test_reduce_all_prints_one_count_line_per_reason_and_no_line_per_sof(
    log: Any,
    workspace: Path,  # noqa: F811
    observed: _Observed,
    multiprocess: bool,
) -> None:
    # ARRANGE: THREE SOFS THAT FAILED THEIR QC, TWO THAT RAISED, AND ONE THAT HAS NOT RUN
    withProduct = [_sof_name(minute) for minute in range(3)]
    withErrorLog = [_sof_name(minute) for minute in range(3, 5)]
    newSof = _sof_name(5)
    for sofName in [*withProduct, *withErrorLog, newSof]:
        _add_sof(workspace, sofName)
    for sofName in withProduct:
        _leave_product(log, workspace, sofName)
    for sofName in withErrorLog:
        _leave_error_log(log, workspace, sofName)

    # ACT
    _reducer(log, workspace).reduce(multiprocess=multiprocess)

    # ASSERT
    assert _messages(log, "print") == [
        "Skipped 3 mflat SOFs: their products exist from an earlier run that did not pass. "
        "To run one again, use `soxspipe mflat sof/<SOF file> -x`.",
        "Skipped 2 mflat SOFs: they failed in an earlier run and left an error log. "
        "To run one again, use `soxspipe mflat sof/<SOF file> -x`.",
    ]
    details = _messages(log, "debug")
    assert len(details) == 5
    for sofName in [*withProduct, *withErrorLog]:
        assert len([message for message in details if sofName in message]) == 1
    assert observed.overwrites == [False]
    assert _stored(workspace, newSof)[0] == "pass"
    assert {_stored(workspace, sofName)[0] for sofName in [*withProduct, *withErrorLog]} == {"fail"}


@SERIAL_AND_MULTIPROCESS
def test_reduce_all_counts_the_skipped_sofs_of_each_recipe_apart(
    log: Any,
    workspace: Path,  # noqa: F811
    observed: _Observed,
    multiprocess: bool,
) -> None:
    # ARRANGE
    flat, stare = _sof_name(0), _sof_name(1, "STARE")
    _add_sof(workspace, flat)
    _add_sof(workspace, stare, "stare_obj", 2)
    _leave_product(log, workspace, flat)
    _leave_product(log, workspace, stare)
    collection = _reducer(log, workspace)
    collection.recipeList = ["mflat", "stare_obj"]

    # ACT
    collection.reduce(multiprocess=multiprocess)

    # ASSERT: THE RECIPE IS NAMED AS ITS COMMAND IS
    assert _messages(log, "print") == [
        "Skipped 1 mflat SOF: its product exists from an earlier run that did not pass. "
        "To run it again, use `soxspipe mflat sof/<SOF file> -x`.",
        "Skipped 1 stare SOF: its product exists from an earlier run that did not pass. "
        "To run it again, use `soxspipe stare sof/<SOF file> -x`.",
    ]


@SERIAL_AND_MULTIPROCESS
def test_reduce_all_prints_no_count_line_when_nothing_was_skipped(
    log: Any,
    workspace: Path,  # noqa: F811
    observed: _Observed,
    multiprocess: bool,
) -> None:
    _add_sof(workspace, _sof_name(0))

    _reducer(log, workspace).reduce(multiprocess=multiprocess)

    assert observed.overwrites == [False]
    assert _messages(log, "print") == []


def test_reduce_all_prints_the_count_before_it_quits_on_a_failure(
    log: Any,
    workspace: Path,  # noqa: F811
    observed: _Observed,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE: A SKIPPED SOF, THEN ONE WHOSE RECIPE RAISES
    skipped, broken = _sof_name(0), _sof_name(1)
    for sofName in (skipped, broken):
        _add_sof(workspace, sofName)
    _leave_product(log, workspace, skipped)

    def broken_write(*args: Any) -> None:
        raise RuntimeError("it broke")

    monkeypatch.setattr("tests.integration.test_reduce_all_interrupted_recipe._write_product", broken_write)
    collection = _reducer(log, workspace)
    collection.quitOnFail = True

    # ACT
    with pytest.raises(SystemExit):
        collection.reduce()

    # ASSERT
    assert len(_messages(log, "print")) == 1


def test_reduce_sof_prints_the_full_message_for_the_named_sof_and_counts_the_others(
    log: Any,
    workspace: Path,  # noqa: F811
    observed: _Observed,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE
    upstream = [_sof_name(0), _sof_name(1)]
    named = _sof_name(2, "STARE")
    for sofName in upstream:
        _add_sof(workspace, sofName)
    _add_sof(workspace, named, "stare_obj", 2)
    for sofName in [*upstream, named]:
        _leave_product(log, workspace, sofName)
    collection = _reducer(log, workspace)
    selected = collection.select_sof_files_to_process(reductionTarget="all")
    monkeypatch.setattr(collection, "select_sof_files_to_process", lambda **kwargs: selected)
    collection.reductionTarget = named

    # ACT
    collection.reduce()

    # ASSERT
    printed = _messages(log, "print")
    assert len(printed) == 2
    assert printed[0].startswith(f"Skipped the stare recipe for `{named}`: The product of this recipe already exists")
    assert printed[1].startswith("Skipped 2 mflat SOFs: ")
