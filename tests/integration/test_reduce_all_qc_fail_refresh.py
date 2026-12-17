"""`reduce all` refreshes the SOFs after a calibration that fails its QC, before its dependents run (DY-2600).

A recipe that fails its QC does not raise: it records ``fail`` through ``clean_up(forceFail=True)`` and returns. The
tests run the real `reducer.reduce` loop with a stand-in recipe body that keeps the real start-of-run write and the real
`clean_up`. The stand-in session refresh rewrites the dependent's SOF to name the fallback calibration, as the real
refresh does after a failure, and the dependent records the SOF it was given when it ran.
"""

from __future__ import annotations

import sqlite3
from contextlib import closing
from importlib import import_module
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from soxspipe.commonutils import toolkit
from tests.integration.test_reduce_all_interrupted_recipe import (
    SOF_NAME,
    _leave_k4_state,
    _reducer,
    _start_run,
    _stored,
    _write_product,
)
from tests.integration.test_reducer_selection import SESSION_ID, STATUS_COLUMN, _create_selection_database

pytestmark = pytest.mark.integration

CALIBRATION_SOF = SOF_NAME
DEPENDENT_SOF = "20261022T130000_VIS_NOD_STD_SOXS.sof"
FAILED_CALIBRATION = "names the failed calibration"
FALLBACK_CALIBRATION = "names the fallback calibration"
SLIT_EDGE_MESSAGE = "N ORDERS SLIT EDGE: the standard star spills over the slit edge."


class _Run:
    """What the reduction did, in order: the session refreshes and the SOF text each dependent run was given."""

    def __init__(self) -> None:
        self.events: list[tuple[str, Any]] = []
        self.calibrationQc = "fail"
        self.calibrationForceFail: bool | str = False
        self.unwrittenProducts: tuple[str, ...] = ()

    def failure_refreshes(self) -> int:
        return sum(1 for event, value in self.events if event == "refresh" and value is True)

    def dependent_sofs(self) -> list[str]:
        return [value for event, value in self.events if event == "dependent"]


def _sof_path(workspace: Path, sofName: str) -> Path:
    return workspace / "sessions" / SESSION_ID / "sof" / sofName


@pytest.fixture
def run() -> _Run:
    return _Run()


@pytest.fixture
def workspace(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, run: _Run) -> Path:
    """Build a workspace with an mflat calibration and a nod_std SOF that uses it, and stub the data organiser."""
    workspacePath = tmp_path / "workspace"
    workspacePath.mkdir()
    databasePath = workspacePath / "soxspipe.db"
    _create_selection_database(databasePath)
    with closing(sqlite3.connect(databasePath)) as connection, connection:
        connection.execute("ALTER TABLE product_frames ADD COLUMN error_message TEXT")
        connection.execute("INSERT INTO raw_frame_sets VALUES (1, 1, 'mflat', ?, 'VIS')", (CALIBRATION_SOF,))
        connection.execute("INSERT INTO raw_frame_sets VALUES (2, 1, 'nod_std', ?, 'VIS')", (DEPENDENT_SOF,))
        connection.executemany(
            "INSERT INTO product_frames (sof, file, complete) VALUES (?, ?, 1)",
            [(CALIBRATION_SOF, "flat.fits"), (DEPENDENT_SOF, "nod.fits")],
        )
    dependentSof = _sof_path(workspacePath, DEPENDENT_SOF)
    dependentSof.parent.mkdir(parents=True)
    dependentSof.write_text(FAILED_CALIBRATION)

    class StubOrganiser:
        def __init__(self, **kwargs: object) -> None:
            pass

        def session_refresh(self, failure: Any = True, **kwargs: object) -> bool:
            run.events.append(("refresh", failure))
            if failure is True:
                dependentSof.write_text(FALLBACK_CALIBRATION)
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


def _install_recipe_body(monkeypatch: pytest.MonkeyPatch, workspace: Path, run: _Run) -> None:
    """Replace the recipe classes, keeping the real `run_recipe`, start-of-run write and `clean_up`.

    The real `run_recipe` builds the stand-in recipe, so the failure reaches the worker through the production wiring.
    """
    reducerModule = import_module("soxspipe.commonutils.reducer")

    def build_recipe(*, log: Any, inputFrames: str, overwrite: bool, turnOffMP: bool = False, **kwargs: Any) -> Any:
        sof = inputFrames
        sofName = Path(sof).name
        recipeRun = _start_run(log, workspace, overwrite, turnOffMP=turnOffMP, sofName=sofName)

        def produce_product() -> tuple[str, Any]:
            qcFlag = run.calibrationQc
            if sofName == DEPENDENT_SOF:
                run.events.append(("dependent", Path(sof).read_text()))
                qcFlag = "pass"
            _write_product(recipeRun, sofName)
            recipeRun.qc = pd.DataFrame({"qc_flag": [qcFlag], "qc_name": ["RON"]})
            qc = recipeRun.qc
            recipeRun.unwrittenProducts = run.unwrittenProducts
            recipeRun.clean_up(forceFail=False if sofName == DEPENDENT_SOF else run.calibrationForceFail)
            return recipeRun.productPath, qc

        recipeRun.produce_product = produce_product
        return recipeRun

    def run_in_process(function: Any, inputDicts: list[dict], poolSize: int, log: Any, **kwargs: Any) -> list:
        return [function(inputDict, log=log, **kwargs) for inputDict in inputDicts]

    monkeypatch.setattr(import_module("soxspipe.recipes"), "soxs_mflat", build_recipe)
    monkeypatch.setattr(import_module("soxspipe.commonutils.stare_mode"), "nod_recipe", build_recipe)
    monkeypatch.setattr(reducerModule, "_run_in_spawn_pool", run_in_process)


def _two_recipe_reducer(log: Any, workspace: Path) -> Any:
    collection = _reducer(log, workspace)
    collection.recipeList = ["mflat", "nod_std"]
    return collection


@pytest.mark.parametrize("multiprocess", [False, True], ids=["serial", "multiprocess"])
def test_the_dependent_of_a_calibration_that_failed_its_qc_runs_on_the_refreshed_sof(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch, run: _Run, multiprocess: bool
) -> None:
    # ARRANGE
    _install_recipe_body(monkeypatch, workspace, run)

    # ACT
    _two_recipe_reducer(log, workspace).reduce(multiprocess=multiprocess)

    # ASSERT
    assert _stored(workspace, CALIBRATION_SOF)[0] == "fail"
    assert run.failure_refreshes() == 1
    assert run.dependent_sofs() == [FALLBACK_CALIBRATION]


@pytest.mark.parametrize("multiprocess", [False, True], ids=["serial", "multiprocess"])
@pytest.mark.parametrize("forceFail", [True, SLIT_EDGE_MESSAGE], ids=["bare", "message"])
def test_the_dependent_of_a_flux_standard_that_failed_through_force_fail_runs_on_the_refreshed_sof(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch, run: _Run, multiprocess: bool, forceFail: bool | str
) -> None:
    # ARRANGE: THE RECIPE FAILS THROUGH `clean_up(forceFail=...)` AND ITS QC TABLE HAS NO ROW FLAGGED `fail` (DY-2642)
    run.calibrationQc = "pass"
    run.calibrationForceFail = forceFail
    _install_recipe_body(monkeypatch, workspace, run)

    # ACT
    _two_recipe_reducer(log, workspace).reduce(multiprocess=multiprocess)

    # ASSERT
    assert _stored(workspace, CALIBRATION_SOF)[0] == "fail"
    assert run.failure_refreshes() == 1
    assert run.dependent_sofs() == [FALLBACK_CALIBRATION]


def test_a_calibration_that_passes_does_not_refresh_the_sofs_as_a_failure(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch, run: _Run
) -> None:
    # ARRANGE
    run.calibrationQc = "pass"
    _install_recipe_body(monkeypatch, workspace, run)

    # ACT
    _two_recipe_reducer(log, workspace).reduce()

    # ASSERT
    assert run.failure_refreshes() == 0
    assert run.dependent_sofs() == [FAILED_CALIBRATION]


def test_a_calibration_that_had_already_failed_its_qc_and_fails_again_does_not_refresh_the_sofs(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch, run: _Run
) -> None:
    # ARRANGE: THE EARLIER RECORDED FAILURE HAS ALREADY MOVED THE DEPENDENTS TO A FALLBACK
    _install_recipe_body(monkeypatch, workspace, run)
    with closing(sqlite3.connect(workspace / "soxspipe.db")) as connection, connection:
        connection.execute(f"UPDATE product_frames SET {STATUS_COLUMN} = 'fail' WHERE sof = ?", (CALIBRATION_SOF,))  # noqa: S608
    collection = _two_recipe_reducer(log, workspace)
    collection.overwrite = True

    # ACT
    collection.reduce()

    # ASSERT
    assert _stored(workspace, CALIBRATION_SOF)[0] == "fail"
    assert run.failure_refreshes() == 0


def test_an_interrupted_calibration_whose_rebuild_fails_its_qc_refreshes_the_sofs(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch, run: _Run
) -> None:
    # ARRANGE: THE STORED 'fail' OF A RUN CUT OFF BEFORE ITS VERDICT IS NOT A RECORDED FAILURE (DY-2513)
    _install_recipe_body(monkeypatch, workspace, run)
    _leave_k4_state(log, workspace)

    # ACT
    _two_recipe_reducer(log, workspace).reduce()

    # ASSERT
    assert _stored(workspace, CALIBRATION_SOF)[0] == "fail"
    assert run.failure_refreshes() == 1
    assert run.dependent_sofs() == [FALLBACK_CALIBRATION]


def test_quit_on_fail_does_not_stop_the_run_at_a_qc_failure(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch, run: _Run
) -> None:
    # ARRANGE: `-q` STOPS ONLY WHEN A RECIPE RAISES, AS BEFORE
    _install_recipe_body(monkeypatch, workspace, run)
    collection = _two_recipe_reducer(log, workspace)
    collection.quitOnFail = True

    # ACT
    collection.reduce()

    # ASSERT
    assert run.dependent_sofs() == [FALLBACK_CALIBRATION]


def test_a_stored_status_that_cannot_be_read_is_logged_and_the_run_goes_on(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch, run: _Run
) -> None:
    # ARRANGE
    _install_recipe_body(monkeypatch, workspace, run)
    reducerModule = import_module("soxspipe.commonutils.reducer")

    def locked_database(*args: object, **kwargs: object) -> None:
        raise sqlite3.OperationalError("database is locked")

    monkeypatch.setattr(reducerModule, "_stored_statuses", locked_database)

    # ACT
    _two_recipe_reducer(log, workspace).reduce()

    # ASSERT
    errorMessages = [message for level, message in log.messages if level == "error"]
    assert any(CALIBRATION_SOF in message and "database is locked" in message for message in errorMessages)
    assert run.failure_refreshes() == 0
    assert run.dependent_sofs() == [FAILED_CALIBRATION]


def _predict_2d_file(workspace: Path) -> None:
    """Give the nod SOF a predicted 2D file, whose row comes before the row of its spectrum."""
    with closing(sqlite3.connect(workspace / "soxspipe.db")) as connection, connection:
        connection.execute("DELETE FROM product_frames WHERE sof = ?", (DEPENDENT_SOF,))
        connection.executemany(
            "INSERT INTO product_frames (sof, file, complete) VALUES (?, ?, 1)",
            [(DEPENDENT_SOF, "nod_2D.fits"), (DEPENDENT_SOF, "nod.fits")],
        )


def _statuses(workspace: Path) -> dict[str, str | None]:
    """Return the session status of each product file of the nod SOF."""
    with closing(sqlite3.connect(workspace / "soxspipe.db")) as connection:
        return dict(
            connection.execute(
                f"SELECT file, {STATUS_COLUMN} FROM product_frames WHERE sof = ?",  # noqa: S608
                (DEPENDENT_SOF,),
            )
        )


def _skip_messages(log: Any) -> list[str]:
    return [str(message) for _, message in log.messages if "Skipped the" in str(message)]


@pytest.fixture
def unwritten_2d(workspace: Path, monkeypatch: pytest.MonkeyPatch, run: _Run) -> dict[str, str]:
    """Make the nod recipe pass without its predicted 2D file, and return the statuses that must be stored."""
    run.calibrationQc = "pass"
    run.unwrittenProducts = ("nod_2D.fits",)
    _predict_2d_file(workspace)
    _install_recipe_body(monkeypatch, workspace, run)
    return {"nod.fits": "pass", "nod_2D.fits": "unwritten"}


@pytest.mark.parametrize("multiprocess", [False, True], ids=["serial", "multiprocess"])
def test_a_second_reduce_all_leaves_out_a_passed_sof_that_did_not_write_its_2d_file(
    log: Any, workspace: Path, run: _Run, unwritten_2d: dict[str, str], multiprocess: bool
) -> None:
    """The missing file is not stored as a pass, and the SOF still counts as passed (DY-2778)."""
    # ARRANGE
    _two_recipe_reducer(log, workspace).reduce(multiprocess=multiprocess)
    assert _statuses(workspace) == unwritten_2d

    # ACT
    second = _two_recipe_reducer(log, workspace)
    selected = second.select_sof_files_to_process(reductionTarget="all")
    second.reduce(multiprocess=multiprocess)

    # ASSERT
    assert DEPENDENT_SOF not in selected["sof"].tolist()
    assert len(run.dependent_sofs()) == 1
    assert _skip_messages(log) == []
    assert _statuses(workspace) == unwritten_2d
    assert run.failure_refreshes() == 0


@pytest.mark.parametrize("multiprocess", [False, True], ids=["serial", "multiprocess"])
def test_a_passed_sof_that_did_not_write_its_2d_file_is_refused_with_no_message_and_keeps_its_statuses(
    log: Any,
    workspace: Path,
    monkeypatch: pytest.MonkeyPatch,
    run: _Run,
    unwritten_2d: dict[str, str],
    multiprocess: bool,
) -> None:
    """A selected SOF whose product is in place refuses to run, and the refusal changes no status (DY-2778)."""
    # ARRANGE: SELECT THE PASSED SOFS TOO, AS A NAMED SOF IS
    _two_recipe_reducer(log, workspace).reduce(multiprocess=multiprocess)
    second = _two_recipe_reducer(log, workspace)
    monkeypatch.setattr(second, "_passed_this_session_clause", lambda: "")

    # ACT
    second.reduce(multiprocess=multiprocess)

    # ASSERT
    assert len(run.dependent_sofs()) == 1
    assert _skip_messages(log) == []
    assert _statuses(workspace) == unwritten_2d


@pytest.mark.parametrize("multiprocess", [False, True], ids=["serial", "multiprocess"])
def test_an_interrupted_rerun_of_a_sof_that_did_not_write_its_2d_file_is_rebuilt(
    log: Any, workspace: Path, run: _Run, unwritten_2d: dict[str, str], multiprocess: bool
) -> None:
    """The start of a run takes the pass from every row, so a run that was cut off never counts as passed (DY-2778)."""
    # ARRANGE: A RERUN STARTS AND IS KILLED BEFORE ITS VERDICT
    _two_recipe_reducer(log, workspace).reduce(multiprocess=multiprocess)
    _start_run(log, workspace, True, sofName=DEPENDENT_SOF).conn.close()
    assert set(_statuses(workspace).values()) == {"fail"}

    # ACT
    _two_recipe_reducer(log, workspace).reduce(multiprocess=multiprocess)

    # ASSERT
    assert len(run.dependent_sofs()) == 2
    assert _statuses(workspace) == unwritten_2d


@pytest.mark.parametrize("multiprocess", [False, True], ids=["serial", "multiprocess"])
def test_a_rerun_that_writes_the_2d_file_stores_it_as_pass_and_does_not_count_as_a_recovery(
    log: Any, workspace: Path, run: _Run, unwritten_2d: dict[str, str], multiprocess: bool
) -> None:
    # ARRANGE: THE SOF PASSED BEFORE, SO THE SOFS THAT USE IT NEED NO REFRESH
    _two_recipe_reducer(log, workspace).reduce(multiprocess=multiprocess)
    run.unwrittenProducts = ()
    second = _two_recipe_reducer(log, workspace)
    second.overwrite = True
    run.events.clear()

    # ACT
    second.reduce(multiprocess=multiprocess)

    # ASSERT
    assert _statuses(workspace) == {"nod.fits": "pass", "nod_2D.fits": "pass"}
    assert [value for event, value in run.events if event == "refresh" and value is not None] == []
