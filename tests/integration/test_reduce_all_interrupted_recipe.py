"""`reduce all` rebuilds a recipe whose run was cut off after its product was written, and only that one (DY-2512).

A kill between the main product write and the verdict write in `clean_up` leaves a complete product and a `fail`
status with no verdict. The tests build that state with the real start-of-run write, then run the real `reducer.reduce`
loop (serial and `-m`) with a stand-in for the recipe body that keeps the real product-exists check and the real
`clean_up`.
"""

from __future__ import annotations

import sqlite3
from contextlib import closing
from importlib import import_module
from pathlib import Path
from typing import Any

import pandas as pd
import pytest
from astropy.io import fits

from soxspipe.commonutils import toolkit
from soxspipe.recipes.base_recipe import base_recipe
from tests.factories import logging_settings
from tests.factories.bare_recipes import bare_recipe
from tests.integration.test_reducer_selection import SESSION_ID, STATUS_COLUMN, _create_selection_database

pytestmark = pytest.mark.integration

SOF_STEM = "20261022T120000_VIS_1X1_1_MFLAT_SOXS"
SOF_NAME = f"{SOF_STEM}.sof"


class _Observed:
    """What the stand-in recipe body saw: the `overwrite` flag of each run that got past the product-exists check."""

    def __init__(self) -> None:
        self.overwrites: list[bool] = []
        self.qcFlag = "pass"


@pytest.fixture
def workspace(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Build a workspace database with one complete, never-reduced mflat SOF, and stub the data organiser."""
    workspacePath = tmp_path / "workspace"
    workspacePath.mkdir()
    databasePath = workspacePath / "soxspipe.db"
    _create_selection_database(databasePath)
    with closing(sqlite3.connect(databasePath)) as connection, connection:
        connection.execute("ALTER TABLE product_frames ADD COLUMN error_message TEXT")
        connection.execute("INSERT INTO raw_frame_sets VALUES (1, 1, 'mflat', ?, 'VIS')", (SOF_NAME,))
        connection.execute("INSERT INTO product_frames (sof, file, complete) VALUES (?, 'flat.fits', 1)", (SOF_NAME,))

    class StubOrganiser:
        def __init__(self, **kwargs: object) -> None:
            pass

        def session_refresh(self, **kwargs: object) -> bool:
            return False

        def get_incomplete_sets_report(self) -> tuple[pd.DataFrame, pd.DataFrame]:
            return pd.DataFrame(), pd.DataFrame()

        def _dataframe_to_sqlite(self, *args: object, **kwargs: object) -> None:
            return None

        def close(self) -> None:
            return None

    monkeypatch.setattr("soxspipe.commonutils.data_organiser", StubOrganiser)
    monkeypatch.setattr(toolkit, "add_recipe_logger", lambda log, productPath: log)
    return workspacePath


def _settings(workspace: Path) -> dict[str, Any]:
    return {"workspace-root-dir": str(workspace), **logging_settings(workspace / "reduce.log")}


def _start_run(
    log: Any, workspace: Path, overwrite: bool, turnOffMP: bool = False, sofName: str = SOF_NAME
) -> base_recipe:
    """Run the real start of a recipe: the product-exists check, then the start-of-run status write."""
    recipe = bare_recipe(
        base_recipe,
        log,
        settings=_settings(workspace),
        recipeName="soxs-mflat",
        workspaceRootPath=str(workspace),
        turnOffMP=turnOffMP,
    )
    recipe._resolve_product_path(log, f"{workspace}/sessions/{SESSION_ID}/sof/{sofName}", False, overwrite)
    recipe.currentSession = SESSION_ID
    recipe.conn = None
    recipe.status = None
    if not turnOffMP:
        recipe._open_session_database()
    recipe.outDir = str(workspace / "tmp" / "intermediate")
    Path(recipe.outDir).mkdir(parents=True, exist_ok=True)
    return recipe


def _write_product(recipe: base_recipe, content: str) -> None:
    Path(recipe.productPath).parent.mkdir(parents=True, exist_ok=True)
    fits.PrimaryHDU(header=fits.Header({"CONTENT": content})).writeto(recipe.productPath, overwrite=True)


def _product_content(workspace: Path) -> str:
    productPath = next((workspace / "reduced").rglob("*.fits"))
    return str(fits.getheader(productPath)["CONTENT"])


def _stored(workspace: Path, sofName: str = SOF_NAME) -> tuple[str | None, str | None]:
    """Return the session status and the error message stored for the SOF."""
    with closing(sqlite3.connect(workspace / "soxspipe.db")) as connection:
        return connection.execute(  # type: ignore[no-any-return]
            f"SELECT {STATUS_COLUMN}, error_message FROM product_frames WHERE sof = ?",  # noqa: S608
            (sofName,),
        ).fetchone()


def _markers(workspace: Path) -> set[tuple[str, str]]:
    """Return the `(session, sof)` rows of the `interrupted_runs` table, or none when the table is not there."""
    with closing(sqlite3.connect(workspace / "soxspipe.db")) as connection:
        try:
            return set(connection.execute("SELECT session_id, sof FROM interrupted_runs"))
        except sqlite3.OperationalError:
            return set()


def _install_recipe_body(monkeypatch: pytest.MonkeyPatch, workspace: Path, observed: _Observed) -> None:
    """Replace the recipe body of `run_recipe`, keeping the real product-exists check and the real `clean_up`."""
    reducerModule = import_module("soxspipe.commonutils.reducer")

    def run_recipe(log: Any, recipe: str, sof: str, settings: dict, overwrite: bool, **kwargs: Any) -> tuple[str, Any]:
        run = _start_run(log, workspace, overwrite, turnOffMP=bool(kwargs.get("turnOffMP")), sofName=Path(sof).name)
        observed.overwrites.append(overwrite)
        _write_product(run, "rebuilt")
        run.qc = pd.DataFrame({"qc_flag": [observed.qcFlag], "qc_name": ["RON"]})
        qc = run.qc
        run.clean_up()
        return run.productPath, qc

    def run_in_process(function: Any, inputDicts: list[dict], poolSize: int, log: Any, **kwargs: Any) -> list:
        return [function(inputDict, log=log, **kwargs) for inputDict in inputDicts]

    monkeypatch.setattr(reducerModule, "run_recipe", run_recipe)
    monkeypatch.setattr(reducerModule, "_run_in_spawn_pool", run_in_process)


def _reducer(log: Any, workspace: Path) -> Any:
    reducerModule = import_module("soxspipe.commonutils.reducer")
    collection = reducerModule.reducer.__new__(reducerModule.reducer)
    collection.log = log
    collection.settings = _settings(workspace)
    collection.workspaceDirectory = str(workspace)
    collection.reductionTarget = "all"
    collection.overwrite = False
    collection.pathToSettings = False
    collection.quitOnFail = False
    collection.daemon = True
    collection.verbose = False
    collection.sessionId = SESSION_ID
    collection.recipeList = ["mflat"]
    collection.sessionPath = f"{workspace}/sessions/{SESSION_ID}"
    collection.sessionDB = f"{workspace}/soxspipe.db"
    return collection


def _leave_k4_state(log: Any, workspace: Path) -> None:
    """Start a run, write the main product, and stop before `clean_up` records a verdict (scenario K4)."""
    interrupted = _start_run(log, workspace, overwrite=False)
    _write_product(interrupted, "from the interrupted run")
    interrupted.conn.close()
    assert _stored(workspace)[0] == "fail"
    assert _markers(workspace) == {(SESSION_ID, SOF_NAME)}


@pytest.mark.parametrize("multiprocess", [False, True], ids=["serial", "multiprocess"])
def test_reduce_all_rebuilds_a_recipe_interrupted_after_its_product_was_written(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch, multiprocess: bool
) -> None:
    # ARRANGE
    observed = _Observed()
    _install_recipe_body(monkeypatch, workspace, observed)
    _leave_k4_state(log, workspace)

    # ACT
    _reducer(log, workspace).reduce(multiprocess=multiprocess)

    # ASSERT
    assert observed.overwrites == [True]
    assert _product_content(workspace) == "rebuilt"
    assert _stored(workspace) == ("pass", None)
    assert _markers(workspace) == set()


def test_reduce_all_says_which_recipe_it_is_rebuilding_and_why(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    _install_recipe_body(monkeypatch, workspace, _Observed())
    _leave_k4_state(log, workspace)

    # ACT
    _reducer(log, workspace).reduce()

    # ASSERT
    printed = [message for level, message in log.messages if level == "print"]
    assert any(SOF_NAME in message and "interrupted" in message for message in printed)


def test_reduce_all_does_not_rerun_a_recipe_that_failed_its_qc(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    observed = _Observed()
    observed.qcFlag = "fail"
    _install_recipe_body(monkeypatch, workspace, observed)
    _reducer(log, workspace).reduce()
    assert observed.overwrites == [False]
    assert _stored(workspace) == ("fail", None)
    assert _markers(workspace) == set()

    # ACT
    _reducer(log, workspace).reduce()

    # ASSERT
    assert observed.overwrites == [False]
    assert _product_content(workspace) == "rebuilt"
    assert _stored(workspace) == ("fail", None)
    assert _markers(workspace) == set()


def test_reduce_all_multiprocess_does_not_rerun_a_recipe_that_failed_its_qc(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    observed = _Observed()
    observed.qcFlag = "fail"
    _install_recipe_body(monkeypatch, workspace, observed)
    _reducer(log, workspace).reduce(multiprocess=True)
    qcFailure = ("fail", "The following QC values are outside of acceptable limits: RON.")
    assert _stored(workspace) == qcFailure

    # ACT
    _reducer(log, workspace).reduce(multiprocess=True)

    # ASSERT
    assert observed.overwrites == [False]
    assert _product_content(workspace) == "rebuilt"
    assert _stored(workspace) == qcFailure
    assert _markers(workspace) == set()


def test_reduce_all_does_not_rerun_a_recipe_that_raised_after_it_was_interrupted(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE REBUILD OF A CUT-OFF RUN RAISES, WHICH IS A VERDICT
    observed = _Observed()
    _install_recipe_body(monkeypatch, workspace, observed)
    _leave_k4_state(log, workspace)
    reducerModule = import_module("soxspipe.commonutils.reducer")
    realRunRecipe = reducerModule.run_recipe

    def raising_run_recipe(*args: Any, **kwargs: Any) -> None:
        _start_run(log, workspace, kwargs["overwrite"])
        raise RuntimeError("plot failed")

    monkeypatch.setattr(reducerModule, "run_recipe", raising_run_recipe)
    _reducer(log, workspace).reduce()
    assert _stored(workspace) == ("fail", "plot failed")
    assert _markers(workspace) == set()
    monkeypatch.setattr(reducerModule, "run_recipe", realRunRecipe)

    # ACT
    _reducer(log, workspace).reduce()

    # ASSERT
    assert observed.overwrites == []


def test_reduce_all_names_the_recipe_and_the_remedy_when_it_skips_a_failed_recipe(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    observed = _Observed()
    observed.qcFlag = "fail"
    _install_recipe_body(monkeypatch, workspace, observed)
    _reducer(log, workspace).reduce()

    # ACT
    _reducer(log, workspace).reduce()

    # ASSERT
    printed = [message for level, message in log.messages if level == "print"]
    skipped = [message for message in printed if "Skipped" in message]
    assert len(skipped) == 1
    assert "soxspipe mflat sof/<SOF file> -x" in skipped[0]


def test_reduce_all_prints_nothing_for_a_product_that_passed(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE SOF PASSED, AND A TARGETED REDUCTION SELECTS IT AGAIN
    observed = _Observed()
    _install_recipe_body(monkeypatch, workspace, observed)
    collection = _reducer(log, workspace)
    collection.reduce()
    assert _stored(workspace) == ("pass", None)

    # ACT
    hasRun, skipped = collection._run_serial_recipe(
        "mflat", f"{workspace}/sof/{SOF_NAME}", {"sof": SOF_NAME, "command": "mflat"}, collection._stored_run_state
    )

    # ASSERT
    assert hasRun is False
    assert skipped is None
    assert not [message for level, message in log.messages if level == "print" and "Skipped" in message]


def test_reduce_all_says_when_it_skips_a_product_that_has_no_stored_status(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: A PRODUCT ON DISK WHOSE SESSION STATUS WAS RESET
    _install_recipe_body(monkeypatch, workspace, _Observed())
    collection = _reducer(log, workspace)
    collection.reduce()
    with closing(sqlite3.connect(workspace / "soxspipe.db")) as connection, connection:
        connection.execute(f"UPDATE product_frames SET {STATUS_COLUMN} = NULL")  # noqa: S608

    # ACT
    hasRun, skipped = collection._run_serial_recipe(
        "mflat", f"{workspace}/sof/{SOF_NAME}", {"sof": SOF_NAME, "command": "mflat"}, collection._stored_run_state
    )

    # ASSERT
    assert hasRun is False
    assert skipped is not None
    assert (skipped.recipe, skipped.sofName, skipped.hasErrorLog) == ("mflat", SOF_NAME, False)


def test_reduce_all_reads_the_stored_run_state_once_for_a_group_of_skipped_recipes(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: TWO SOFS THAT FAILED THEIR QC
    otherSof = "20261022T120100_VIS_1X1_1_MFLAT_SOXS.sof"
    with closing(sqlite3.connect(workspace / "soxspipe.db")) as connection, connection:
        connection.execute("INSERT INTO raw_frame_sets VALUES (1, 1, 'mflat', ?, 'VIS')", (otherSof,))
        connection.execute("INSERT INTO product_frames (sof, file, complete) VALUES (?, 'flat2.fits', 1)", (otherSof,))
    observed = _Observed()
    observed.qcFlag = "fail"
    _install_recipe_body(monkeypatch, workspace, observed)
    _reducer(log, workspace).reduce()
    reads: list[int] = []
    collection = _reducer(log, workspace)
    realRead = collection._stored_run_state
    monkeypatch.setattr(collection, "_stored_run_state", lambda: reads.append(1) or realRead())

    # ACT
    collection.reduce()

    # ASSERT
    assert len(reads) == 1
    assert len([message for level, message in log.messages if level == "print" and "Skipped 2 mflat" in message]) == 1


def _bulk_with_result(log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch, makeResult: Any) -> None:
    """Run a `-m` batch over the K4 state, with a pool that returns the result `makeResult` builds."""
    reducerModule = import_module("soxspipe.commonutils.reducer")
    _leave_k4_state(log, workspace)
    monkeypatch.setattr(
        reducerModule,
        "_run_in_spawn_pool",
        lambda function, inputDicts, poolSize, log, **kwargs: [makeResult(inputDicts[0])],
    )
    _reducer(log, workspace).reduce(multiprocess=True)


def test_a_worker_that_timed_out_has_recorded_a_verdict_so_its_marker_goes(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    reducerModule = import_module("soxspipe.commonutils.reducer")

    _bulk_with_result(
        log,
        workspace,
        monkeypatch,
        lambda inputDict: reducerModule._failed_result(inputDict, "timed out", crashed=False),
    )

    assert _stored(workspace) == ("fail", "timed out")
    assert _markers(workspace) == set()


def test_a_worker_that_crashed_keeps_its_marker(log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    reducerModule = import_module("soxspipe.commonutils.reducer")

    _bulk_with_result(log, workspace, monkeypatch, lambda inputDict: reducerModule._failed_result(inputDict, "crashed"))

    assert _stored(workspace) == ("fail", "crashed")
    assert _markers(workspace) == {(SESSION_ID, SOF_NAME)}


def test_the_failure_results_mark_a_crash_and_not_a_timeout_of_a_started_worker(tmp_path: Path) -> None:
    reducerModule = import_module("soxspipe.commonutils.reducer")
    task = reducerModule._pool_task(
        lambda: None,
        [{"sof": "/w/a.sof", "command": "c"}],
        import_module("logging").getLogger("test"),
        {},
        str(tmp_path),
    )
    Path(task.marker_path(0)).touch()

    assert reducerModule._crashed_result(task, 0)["crashed"] is True
    assert reducerModule._timed_out_result(task, 0, hasStarted=True)["crashed"] is False
    assert reducerModule._timed_out_result(task, 0, hasStarted=False)["crashed"] is True
    assert reducerModule._failed_result({"sof": "/w/a.sof"}, "start")["crashed"] is True


def test_an_interrupted_sof_the_batch_deadline_never_started_keeps_its_marker_and_is_rebuilt_next_run(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE DEADLINE HAS PASSED BEFORE ANY WORKER STARTS, SO THE TOP-LEVEL DEADLINE CHECK SETTLES THE BATCH
    reducerModule = import_module("soxspipe.commonutils.reducer")
    observed = _Observed()
    realPool = reducerModule._run_in_spawn_pool
    _install_recipe_body(monkeypatch, workspace, observed)
    inProcessPool = reducerModule._run_in_spawn_pool
    realTimeout = reducerModule.POOL_TIMEOUT_SECONDS
    _leave_k4_state(log, workspace)
    monkeypatch.setattr(reducerModule, "_run_in_spawn_pool", realPool)
    monkeypatch.setattr(reducerModule, "POOL_TIMEOUT_SECONDS", 0)
    _reducer(log, workspace).reduce(multiprocess=True)
    monkeypatch.setattr(reducerModule, "_run_in_spawn_pool", inProcessPool)
    monkeypatch.setattr(reducerModule, "POOL_TIMEOUT_SECONDS", realTimeout)
    assert observed.overwrites == []
    assert _stored(workspace)[0] == "fail"
    assert _markers(workspace) == {(SESSION_ID, SOF_NAME)}

    # ACT
    _reducer(log, workspace).reduce(multiprocess=True)

    # ASSERT
    assert observed.overwrites == [True]
    assert _stored(workspace)[0] == "pass"
    assert _markers(workspace) == set()


class _StubExecutor:
    """The part of an executor that `_stop_workers` touches."""

    _processes: dict = {}  # noqa: RUF012

    def shutdown(self, wait: bool, cancel_futures: bool) -> None:
        return None


def test_the_deadline_gives_a_verdict_only_to_an_input_that_had_started(tmp_path: Path) -> None:
    # ARRANGE: TWO SUBMITTED INPUTS THAT NEVER FINISH. ONLY THE FIRST TOUCHED ITS START MARKER
    from concurrent.futures import Future

    reducerModule = import_module("soxspipe.commonutils.reducer")
    inputDicts = [{"sof": "/w/started.sof", "command": "c"}, {"sof": "/w/queued.sof", "command": "c"}]
    task = reducerModule._pool_task(
        lambda: None, inputDicts, log=import_module("logging").getLogger("t"), kwargs={}, markerDirectory=str(tmp_path)
    )
    Path(task.marker_path(0)).touch()
    futures = {Future(): 0, Future(): 1}

    # ACT
    outcome = reducerModule._collect_round(_StubExecutor(), task, futures, [], 0.01)

    # ASSERT
    assert outcome.resolved[0]["crashed"] is False
    assert outcome.resolved[1]["crashed"] is True


def test_inputs_left_over_from_a_broken_round_get_no_verdict_when_the_deadline_has_passed(tmp_path: Path) -> None:
    # ARRANGE: TWO INPUTS WITH START MARKERS FROM THE BROKEN ROUND. THEY NEVER RAN ALONE
    reducerModule = import_module("soxspipe.commonutils.reducer")
    inputDicts = [{"sof": "/w/a.sof", "command": "c"}, {"sof": "/w/b.sof", "command": "c"}]
    task = reducerModule._pool_task(
        lambda: None, inputDicts, import_module("logging").getLogger("t"), {}, str(tmp_path)
    )
    for index in (0, 1):
        Path(task.marker_path(index)).touch()

    # ACT
    settled = reducerModule._settle_in_flight(task, [0, 1], deadline=0)

    # ASSERT
    assert [settled[index]["crashed"] for index in (0, 1)] == [True, True]


class _ParentKilled(BaseException):
    """Stands in for SIGKILL of the `reduce all -m` parent: nothing after the point it is raised at runs."""


def _kill_the_parent_after_the_workers_ran(monkeypatch: pytest.MonkeyPatch) -> None:
    """Make the pool run every worker, then end the parent before it records any result (scenario M1)."""
    reducerModule = import_module("soxspipe.commonutils.reducer")

    def run_workers_then_die(function: Any, inputDicts: list[dict], poolSize: int, log: Any, **kwargs: Any) -> list:
        for inputDict in inputDicts:
            function(inputDict, log=log, **kwargs)
        raise _ParentKilled

    monkeypatch.setattr(reducerModule, "_run_in_spawn_pool", run_workers_then_die)


def test_reduce_all_m_marks_a_sof_interrupted_before_its_worker_starts(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    _install_recipe_body(monkeypatch, workspace, _Observed())
    reducerModule = import_module("soxspipe.commonutils.reducer")
    seenByTheWorker: list[tuple[tuple[str | None, str | None], set[tuple[str, str]]]] = []

    def look_then_run(function: Any, inputDicts: list[dict], poolSize: int, log: Any, **kwargs: Any) -> list:
        seenByTheWorker.append((_stored(workspace), _markers(workspace)))
        return [function(inputDict, log=log, **kwargs) for inputDict in inputDicts]

    monkeypatch.setattr(reducerModule, "_run_in_spawn_pool", look_then_run)

    # ACT
    _reducer(log, workspace).reduce(multiprocess=True)

    # ASSERT
    stored, markers = seenByTheWorker[0]
    assert stored[0] == "fail"
    assert markers == {(SESSION_ID, SOF_NAME)}


def test_reduce_all_m_rebuilds_a_product_whose_parent_was_killed_before_any_verdict(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    observed = _Observed()
    _install_recipe_body(monkeypatch, workspace, observed)
    _kill_the_parent_after_the_workers_ran(monkeypatch)
    with pytest.raises(_ParentKilled):
        _reducer(log, workspace).reduce(multiprocess=True)
    assert _product_content(workspace) == "rebuilt"
    assert _stored(workspace)[0] == "fail"
    assert _markers(workspace) == {(SESSION_ID, SOF_NAME)}
    observed.overwrites.clear()
    _install_recipe_body(monkeypatch, workspace, observed)

    # ACT
    _reducer(log, workspace).reduce(multiprocess=True)

    # ASSERT
    assert observed.overwrites == [True]
    assert _stored(workspace) == ("pass", None)
    assert _markers(workspace) == set()


def test_reduce_all_m_keeps_a_sof_interrupted_when_its_worker_crashed(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    _install_recipe_body(monkeypatch, workspace, _Observed())
    reducerModule = import_module("soxspipe.commonutils.reducer")

    def every_worker_crashes(function: Any, inputDicts: list[dict], poolSize: int, log: Any, **kwargs: Any) -> list:
        return [reducerModule._failed_result(inputDict, reducerModule.WORKER_CRASH_MESSAGE) for inputDict in inputDicts]

    monkeypatch.setattr(reducerModule, "_run_in_spawn_pool", every_worker_crashes)

    # ACT
    _reducer(log, workspace).reduce(multiprocess=True)

    # ASSERT
    assert _stored(workspace)[0] == "fail"
    assert _markers(workspace) == {(SESSION_ID, SOF_NAME)}


def test_reduce_all_m_does_not_record_an_existing_product_with_no_verdict_as_pass(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    observed = _Observed()
    _install_recipe_body(monkeypatch, workspace, observed)
    product = _start_run(log, workspace, overwrite=False, turnOffMP=True)
    _write_product(product, "left by a worker whose parent was killed")
    assert _stored(workspace) == (None, None)

    # ACT
    _reducer(log, workspace).reduce(multiprocess=True)

    # ASSERT
    assert observed.overwrites == []
    assert _stored(workspace) == (None, None)
    assert _markers(workspace) == set()
    printed = [message for level, message in log.messages if level == "print"]
    assert any("Skipped 1 mflat SOF:" in message for message in printed)


def _rerun_alone_after_a_pool_break(
    monkeypatch: pytest.MonkeyPatch, workspace: Path, productBeforeDispatch: bool
) -> None:
    """Break the pool after its worker wrote a product, so the worker runs again alone, as `_settle_in_flight` does."""
    reducerModule = import_module("soxspipe.commonutils.reducer")
    productPath = next((workspace / "reduced").rglob("*.fits"), None)
    with closing(sqlite3.connect(workspace / "soxspipe.db")) as connection, connection:
        connection.execute("ALTER TABLE product_frames ADD COLUMN filepath TEXT")
        connection.execute(
            "UPDATE product_frames SET filepath = ? WHERE sof = ?",
            (str(productPath) if productBeforeDispatch and productPath else "./reduced/none.fits", SOF_NAME),
        )

    def break_then_run_alone(function: Any, inputDicts: list[dict], poolSize: int, log: Any, **kwargs: Any) -> list:
        # CALLS `_isolated_input` DIRECTLY: THE SPAWN-POOL TEST COVERS `_settle_in_flight`
        # THE KILLED FIRST ATTEMPT WROTE ITS PRODUCT (NO VERDICT, AS A `-m` WORKER WRITES NONE)
        if not productBeforeDispatch:
            killed = reducerModule.run_recipe
            killed(log, "mflat", inputDicts[0]["sof"], {}, False, turnOffMP=True)
        return [function(reducerModule._isolated_input(inputDict), log=log, **kwargs) for inputDict in inputDicts]

    monkeypatch.setattr(reducerModule, "_run_in_spawn_pool", break_then_run_alone)


def test_a_rerun_after_a_pool_break_rebuilds_the_product_its_killed_attempt_wrote(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: NO PRODUCT BEFORE THE DISPATCH
    observed = _Observed()
    _install_recipe_body(monkeypatch, workspace, observed)
    _rerun_alone_after_a_pool_break(monkeypatch, workspace, productBeforeDispatch=False)

    # ACT
    _reducer(log, workspace).reduce(multiprocess=True)

    # ASSERT: THE KILLED ATTEMPT'S PRODUCT WAS BUILT OVER, NOT REFUSED AND TAKEN FOR A FINISHED ONE
    assert observed.overwrites == [False, True]
    assert _stored(workspace) == ("pass", None)
    assert _markers(workspace) == set()


def test_a_rerun_after_a_pool_break_keeps_the_refusal_over_a_product_that_was_there_before(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: A PRODUCT THAT NO RUN OF THIS BATCH WROTE, AND NO VERDICT
    observed = _Observed()
    _install_recipe_body(monkeypatch, workspace, observed)
    product = _start_run(log, workspace, overwrite=False, turnOffMP=True)
    _write_product(product, "from an earlier run")
    _rerun_alone_after_a_pool_break(monkeypatch, workspace, productBeforeDispatch=True)

    # ACT
    _reducer(log, workspace).reduce(multiprocess=True)

    # ASSERT
    assert observed.overwrites == []
    assert _product_content(workspace) == "from an earlier run"
    assert _stored(workspace) == (None, None)


def _record_refreshes(monkeypatch: pytest.MonkeyPatch) -> list[dict[str, Any]]:
    """Replace the data organiser with a stub that records the arguments of every `session_refresh`."""
    calls: list[dict[str, Any]] = []

    class RecordingOrganiser:
        def __init__(self, **kwargs: object) -> None:
            pass

        def session_refresh(self, **kwargs: Any) -> bool:
            calls.append(kwargs)
            return False

        def get_incomplete_sets_report(self) -> tuple[pd.DataFrame, pd.DataFrame]:
            return pd.DataFrame(), pd.DataFrame()

        def _dataframe_to_sqlite(self, *args: object, **kwargs: object) -> None:
            return None

        def close(self) -> None:
            return None

    monkeypatch.setattr("soxspipe.commonutils.data_organiser", RecordingOrganiser)
    return calls


def _pending(workspace: Path) -> set[tuple[str, str]]:
    """Return the `(session, sof)` rows of the `recovered_pending` table, or none when the table is not there."""
    with closing(sqlite3.connect(workspace / "soxspipe.db")) as connection:
        try:
            return set(connection.execute("SELECT session_id, sof FROM recovered_pending"))
        except sqlite3.OperationalError:
            return set()


def test_a_multiprocess_batch_names_the_interrupted_recipe_that_passed_as_recovered(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    observed = _Observed()
    _install_recipe_body(monkeypatch, workspace, observed)
    calls = _record_refreshes(monkeypatch)
    _leave_k4_state(log, workspace)

    # ACT
    _reducer(log, workspace).reduce(multiprocess=True)

    # ASSERT
    assert _stored(workspace) == ("pass", None)
    assert [call for call in calls if call.get("recoveredSofs")] == [{"failure": True, "recoveredSofs": [SOF_NAME]}]
    assert _pending(workspace) == {(SESSION_ID, SOF_NAME)}


def test_a_multiprocess_batch_names_nothing_as_recovered_for_a_recipe_that_never_failed(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    observed = _Observed()
    _install_recipe_body(monkeypatch, workspace, observed)
    calls = _record_refreshes(monkeypatch)

    # ACT
    _reducer(log, workspace).reduce(multiprocess=True)

    # ASSERT
    assert [call for call in calls if call.get("recoveredSofs")] == []
    assert _pending(workspace) == set()


@pytest.mark.parametrize("multiprocess", [False, True], ids=["serial", "multiprocess"])
def test_a_rule_follows_each_recipe_reduction_on_the_console_and_never_reaches_the_log(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], multiprocess: bool
) -> None:
    # ARRANGE (DY-2724)
    _install_recipe_body(monkeypatch, workspace, _Observed())
    monkeypatch.setenv("COLUMNS", "40")
    collection = _reducer(log, workspace)
    collection.daemon = False

    # ACT
    collection.reduce(multiprocess=multiprocess)

    # ASSERT
    consoleLines = capsys.readouterr().out.splitlines()
    assert consoleLines.count("─" * 40) == 1
    assert not any("─" in message or "=" * 70 in message for _, message in log.messages)
    assert any("Recipe Run Time" in message for _, message in log.messages)


def test_a_failed_serial_reduction_prints_one_rule_and_no_equals_line(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    # ARRANGE (DY-2724)
    reducerModule = import_module("soxspipe.commonutils.reducer")

    def failing_run_recipe(*args: Any, **kwargs: Any) -> None:
        raise RuntimeError("the recipe broke")

    monkeypatch.setattr(reducerModule, "run_recipe", failing_run_recipe)
    monkeypatch.setenv("COLUMNS", "40")
    collection = _reducer(log, workspace)
    collection.daemon = False

    # ACT
    collection.reduce()

    # ASSERT
    consoleText = capsys.readouterr().out
    assert consoleText.splitlines().count("─" * 40) == 1
    assert "=" * 70 not in consoleText
    assert any("the recipe broke" in message for _, message in log.messages)


def test_the_worker_warning_count_line_counts_only_the_reductions_run_in_the_batch(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE (DY-2728): ONE SOF RUNS AND ONE IS SKIPPED OVER ITS EARLIER PRODUCT, AND THE WORKERS LOGGED 3 WARNINGS
    import contextlib

    reducerModule = import_module("soxspipe.commonutils.reducer")
    skippedName = "20261022T120001_VIS_1X1_1_MFLAT_SOXS.sof"
    sofPaths = [f"{workspace}/sessions/{SESSION_ID}/sof/{name}" for name in (SOF_NAME, skippedName)]

    @contextlib.contextmanager
    def warned_log_queue(parentLog: Any, forwarder: Any) -> Any:
        forwarder.warningCount = 3
        yield None

    def fixed_results(function: Any, inputDicts: list[dict], poolSize: int, log: Any, **kwargs: Any) -> list:
        return [
            {"status": "pass", "sof": sofPaths[0], "productPath": None, "qcTable": None, "error_message": None},
            {
                "status": "previous-pass",
                "sof": sofPaths[1],
                "productPath": None,
                "qcTable": None,
                "error_message": "exists",
            },
        ]

    monkeypatch.setattr(reducerModule, "_worker_log_queue", warned_log_queue)
    monkeypatch.setattr(reducerModule, "_run_in_spawn_pool", fixed_results)

    # ACT
    reducerModule.run_recipe_bulk(
        log=log,
        recipe="mflat",
        sofList=sofPaths,
        commandList=["soxspipe mflat a", "soxspipe mflat b"],
        settings=_settings(workspace),
        overwrite=False,
        workspaceDirectory=str(workspace),
        conn=sqlite3.connect(workspace / "soxspipe.db"),
        sessionId=SESSION_ID,
    )

    # ASSERT
    printed = [message for level, message in log.messages if level == "print"]
    assert "3 warnings from 1 reduction; see the per-recipe .log files" in printed
