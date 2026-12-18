"""Characterization tests for recipe dispatch and bulk reduction bookkeeping."""

from __future__ import annotations

import sqlite3
from importlib import import_module
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pandas as pd
import pytest

from soxspipe.recipes.base_recipe import RecipePreviouslyFailedError, RecipeProductExistsError
from tests.factories import logging_settings

pytestmark = pytest.mark.unit


@pytest.fixture(autouse=True)
def no_reducer_gc_collect(monkeypatch: pytest.MonkeyPatch) -> None:
    """Skip the full ``gc.collect()`` that ``run_recipe`` makes after every recipe; it costs ~0.4 s on a large heap.

    These tests check recipe dispatch, not memory. ``test_resource_leak_pins.py`` pins that call.
    """
    monkeypatch.setattr(import_module("soxspipe.commonutils.reducer"), "gc", SimpleNamespace(collect=lambda: 0))


class RecordingCursor:
    """Record the SQL statements issued by bulk reduction bookkeeping."""

    def __init__(self, changedRows: int = 0) -> None:
        self.changedRows = changedRows
        self.executed: list[tuple[str, list[Any] | None]] = []
        self.executedMany: list[tuple[str, list[tuple[str, str]]]] = []
        self.isClosed = False

    def execute(self, query: str, params: list[Any] | None = None) -> None:
        self.executed.append((query, params))

    def executemany(self, query: str, rows: list[tuple[str, str]]) -> None:
        self.executedMany.append((query, rows))

    def fetchone(self) -> tuple[int]:
        return (self.changedRows,)

    def fetchall(self) -> list[tuple[str]]:
        return []

    def close(self) -> None:
        self.isClosed = True


class RecordingConnection:
    """Provide the subset of the SQLite connection contract used by the reducer."""

    in_transaction = False

    def __init__(self, changedRows: int = 0) -> None:
        self.recordingCursor = RecordingCursor(changedRows=changedRows)
        self.isClosed = False

    def execute(self, query: str) -> None:
        self.recordingCursor.execute(query)

    def cursor(self) -> RecordingCursor:
        return self.recordingCursor

    def close(self) -> None:
        self.isClosed = True


@pytest.mark.parametrize(
    ("recipeToken", "recipeAttribute"),
    [
        ("mbias", "soxs_mbias"),
        ("mdark", "soxs_mdark"),
        ("disp_solution", "soxs_disp_solution"),
        ("order_centres", "soxs_order_centres"),
        ("mflat", "soxs_mflat"),
        ("spat_solution", "soxs_spatial_solution"),
        ("stare_obj", "soxs_stare"),
        ("nod_std", "soxs_nod"),
        ("offset_obj", "soxs_offset"),
    ],
)
def test_run_recipe_dispatches_supported_tokens_with_unchanged_arguments(
    monkeypatch: pytest.MonkeyPatch,
    log: Any,
    recipeToken: str,
    recipeAttribute: str,
) -> None:
    """Map each reducer token to its public recipe constructor."""
    reducerModule = import_module("soxspipe.commonutils.reducer")
    recipesModule = import_module("soxspipe.recipes")
    constructorCalls: list[dict[str, object]] = []
    expectedQc = pd.DataFrame([{"qc_name": "signal", "qc_flag": "pass"}])

    class RecordingRecipe:
        def __init__(self, **kwargs: object) -> None:
            constructorCalls.append(kwargs)

        def produce_product(self) -> tuple[str, pd.DataFrame]:
            return "/workspace/product.fits", expectedQc

    monkeypatch.setattr(recipesModule, recipeAttribute, RecordingRecipe)

    result = reducerModule.run_recipe(
        log=log,
        recipe=recipeToken,
        sof="/workspace/input.sof",
        settings={"workspace-root-dir": "/workspace"},
        overwrite=True,
        command="soxspipe recipe input.sof",
        verbose=True,
        turnOffMP=True,
    )

    assert result == ("/workspace/product.fits", expectedQc)
    assert constructorCalls == [
        {
            "log": log,
            "settings": {"workspace-root-dir": "/workspace"},
            "inputFrames": "/workspace/input.sof",
            "overwrite": True,
            "command": "soxspipe recipe input.sof",
            "verbose": True,
            "turnOffMP": True,
        }
    ]


@pytest.mark.parametrize(
    ("recipeToken", "sofName", "settingsBlock"),
    [
        ("nod_obj", "/workspace/20251212T045200_VIS_1X1_1_NOD_OBJ_SOXS.sof", "soxs-nod"),
        ("nod_std", "/workspace/20251212T045200_VIS_1X1_1_NOD_STD_SOXS.sof", "soxs-nod-std"),
    ],
)
def test_run_recipe_reduces_a_nod_sof_in_stare_mode_when_the_settings_key_is_true(
    monkeypatch: pytest.MonkeyPatch, log: Any, recipeToken: str, sofName: str, settingsBlock: str
) -> None:
    """The reducer has no flag: the `reduce-as-stare` key of the SOF's own block picks the stare recipe."""
    # ARRANGE
    reducerModule = import_module("soxspipe.commonutils.reducer")
    recipesModule = import_module("soxspipe.recipes")
    stareCalls: list[dict[str, object]] = []
    nodCalls: list[dict[str, object]] = []

    class RecordingStare:
        def __init__(self, **kwargs: object) -> None:
            stareCalls.append(kwargs)

        def produce_product(self) -> tuple[str, str]:
            return "/workspace/stare.fits", "qc"

    class RecordingNod(RecordingStare):
        def __init__(self, **kwargs: object) -> None:
            nodCalls.append(kwargs)

    monkeypatch.setattr(recipesModule, "soxs_stare", RecordingStare)
    monkeypatch.setattr(recipesModule, "soxs_nod", RecordingNod)
    settings = {"workspace-root-dir": "/workspace", settingsBlock: {"reduce-as-stare": True}}

    # ACT
    result = reducerModule.run_recipe(
        log=log, recipe=recipeToken, sof=sofName, settings=settings, overwrite=False, turnOffMP=True
    )

    # ASSERT
    assert result == ("/workspace/stare.fits", "qc")
    assert nodCalls == []
    assert len(stareCalls) == 1
    assert stareCalls[0]["reduceNodAsStare"] is True
    assert stareCalls[0]["inputFrames"] == sofName


def test_run_recipe_keeps_nod_mode_for_a_nod_sof_when_the_settings_key_is_false(
    monkeypatch: pytest.MonkeyPatch, log: Any
) -> None:
    # ARRANGE
    reducerModule = import_module("soxspipe.commonutils.reducer")
    recipesModule = import_module("soxspipe.recipes")
    stareCalls: list[dict[str, object]] = []
    nodCalls: list[dict[str, object]] = []

    class RecordingNod:
        def __init__(self, **kwargs: object) -> None:
            nodCalls.append(kwargs)

        def produce_product(self) -> tuple[str, str]:
            return "/workspace/nod.fits", "qc"

    monkeypatch.setattr(recipesModule, "soxs_stare", lambda **kwargs: stareCalls.append(kwargs))
    monkeypatch.setattr(recipesModule, "soxs_nod", RecordingNod)
    settings = {"workspace-root-dir": "/workspace", "soxs-nod": {"reduce-as-stare": False}}

    # ACT
    reducerModule.run_recipe(
        log=log, recipe="nod_obj", sof="/workspace/a_NOD_OBJ.sof", settings=settings, overwrite=False
    )

    # ASSERT
    assert stareCalls == []
    assert len(nodCalls) == 1
    assert "reduceNodAsStare" not in nodCalls[0]


def test_run_recipe_preserves_unknown_token_failure(log: Any) -> None:
    """Keep the current failure type for unsupported recipe tokens."""
    reducerModule = import_module("soxspipe.commonutils.reducer")

    with pytest.raises(UnboundLocalError):
        reducerModule.run_recipe(
            log=log,
            recipe="unsupported",
            sof="input.sof",
            settings={},
            overwrite=False,
        )


def test_run_recipe_bulk_records_status_qc_errors_and_refreshes_changed_sofs(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    log: Any,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Translate worker outcomes into session status, error, QC, and refresh writes."""
    reducerModule = import_module("soxspipe.commonutils.reducer")
    commonutilsModule = import_module("soxspipe.commonutils")
    workerCalls: list[dict[str, object]] = []
    organiserCalls: list[tuple[str, object]] = []
    workspacePath = tmp_path / "workspace"
    temporaryPath = workspacePath / "tmp" / "tmpleftover"
    temporaryPath.mkdir(parents=True)

    def fake_run_recipe(**kwargs: object) -> tuple[str, pd.DataFrame]:
        workerCalls.append(kwargs)
        sofName = Path(str(kwargs["sof"])).name
        if sofName == "good.sof":
            return "good.fits", pd.DataFrame([{"qc_name": "signal", "qc_flag": "pass"}])
        if sofName == "bad-qc.sof":
            return "bad.fits", pd.DataFrame(
                [
                    {"qc_name": "signal", "qc_flag": "fail"},
                    {"qc_name": "noise", "qc_flag": "fail"},
                ]
            )
        if sofName == "previous-fail.sof":
            raise RecipePreviouslyFailedError("an error log exists")
        if sofName == "previous-pass.sof":
            raise RecipeProductExistsError("the product of this recipe exists")
        if sofName == "other-exists.sof":
            raise FileExistsError("unclassified existing output")
        raise RuntimeError("worker exploded")

    def fake_pool(function: Any, inputDicts: list[dict[str, str]], poolSize: int, log: Any, **kwargs: Any) -> list[Any]:
        assert poolSize == 3
        assert kwargs["wrapperTurnOffMP"] is True
        return [function(inputDict, log=log, **kwargs) for inputDict in inputDicts]

    class RecordingOrganiser:
        def __init__(self, **kwargs: object) -> None:
            organiserCalls.append(("init", kwargs))

        def session_refresh(self, **kwargs: object) -> bool:
            organiserCalls.append(("refresh", kwargs))
            return False

        def _dataframe_to_sqlite(self, dataframe: pd.DataFrame, tableName: str, replace: bool) -> None:
            organiserCalls.append(("sqlite", (dataframe.copy(), tableName, replace)))

        def close(self) -> None:
            organiserCalls.append(("close", None))

    monkeypatch.setattr(reducerModule, "run_recipe", fake_run_recipe)
    monkeypatch.setattr(reducerModule, "_run_in_spawn_pool", fake_pool)
    monkeypatch.setattr(commonutilsModule, "data_organiser", RecordingOrganiser)
    connection = sqlite3.connect(str(tmp_path / "reducer.db"), autocommit=True)
    connection.execute("create table product_frames (sof text, status_night1 text, error_message text)")
    sofNames = [
        "good.sof",
        "bad-qc.sof",
        "previous-fail.sof",
        "previous-pass.sof",
        "other-exists.sof",
        "exception.sof",
    ]
    connection.executemany("insert into product_frames values (?, null, null)", [(sofName,) for sofName in sofNames])
    sofPaths = [str(workspacePath / "sof" / sofName) for sofName in sofNames]

    result = reducerModule.run_recipe_bulk(
        log=log,
        recipe="mflat",
        sofList=sofPaths,
        commandList=[f"soxspipe mflat {sofName}" for sofName in sofNames],
        settings={"workspace-root-dir": str(workspacePath), **logging_settings(tmp_path / "bulk.log")},
        overwrite=True,
        workspaceDirectory=str(workspacePath),
        conn=connection,
        sessionId="night1",
    )

    # ONE PASSED AND THREE FAILED; THE TWO REFUSED SOFS DID NOT RUN
    assert result == 4
    assert all(call["turnOffMP"] is True for call in workerCalls)
    with pytest.raises(sqlite3.ProgrammingError):
        connection.execute("select 1")
    storedRows = sqlite3.connect(str(tmp_path / "reducer.db")).execute(
        "select sof, status_night1, error_message from product_frames order by sof"
    )
    assert storedRows.fetchall() == [
        ("bad-qc.sof", "fail", "The following QC values are outside of acceptable limits: signal, noise."),
        ("exception.sof", "fail", "worker exploded"),
        ("good.sof", "pass", None),
        ("other-exists.sof", "fail", "unclassified existing output"),
        ("previous-fail.sof", "fail", None),
        # A REFUSED RUN OVER A PRODUCT THAT NEVER HAD A VERDICT SAYS NOTHING ABOUT IT, SO IT STAYS UNRUN
        ("previous-pass.sof", None, None),
    ]
    assert ("refresh", {"failure": True, "recoveredSofs": []}) in organiserCalls
    sqliteWrites = [call for call in organiserCalls if call[0] == "sqlite"]
    assert len(sqliteWrites) == 1
    writtenQc, tableName, replace = sqliteWrites[0][1]
    assert tableName == "quality_control"
    assert replace is False
    # EACH QC ROW OF A PASSING SOF IS WRITTEN ONCE
    assert writtenQc["qc_name"].tolist() == ["signal", "signal", "noise"]
    assert not temporaryPath.exists()
    assert temporaryPath.parent.is_dir()
    output = capsys.readouterr().out
    printed = [message for level, message in log.messages if level == "print"]
    assert any("pool size of 3" in message for message in printed)
    skipped = [message for message in printed if "Skipped" in message]
    assert [message.split(":")[0] for message in skipped] == ["Skipped 1 mflat SOF", "Skipped 1 mflat SOF"]
    details = [message for level, message in log.messages if level == "debug" and "Skipped the mflat" in message]
    assert len(details) == 2
    assert "Number of successful mflat reductions: 1" in output
    assert "Number of failed mflat reductions: 3" in output
    assert "Number of pre-existing mflat reductions: 2" in output


def test_run_recipe_bulk_skips_refresh_and_qc_when_workers_return_nothing(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    log: Any,
) -> None:
    """Avoid organizer writes when a bulk dispatch has no worker results."""
    reducerModule = import_module("soxspipe.commonutils.reducer")
    commonutilsModule = import_module("soxspipe.commonutils")
    organiserWasCreated = False

    def fail_if_created(**kwargs: object) -> None:
        nonlocal organiserWasCreated
        organiserWasCreated = True

    monkeypatch.setattr(reducerModule, "_run_in_spawn_pool", lambda **kwargs: [])
    monkeypatch.setattr(commonutilsModule, "data_organiser", fail_if_created)
    connection = RecordingConnection(changedRows=0)

    reducerModule.run_recipe_bulk(
        log=log,
        recipe="mbias",
        sofList=[],
        commandList=[],
        settings=logging_settings(tmp_path / "bulk.log"),
        overwrite=False,
        workspaceDirectory=str(tmp_path),
        conn=connection,
        sessionId="night1",
    )

    assert organiserWasCreated is False
    assert connection.recordingCursor.executedMany == []


def test_run_recipe_bulk_binds_a_hostile_sof_name_as_a_parameter_in_a_real_database(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    log: Any,
) -> None:
    """A sof name shaped like a SQL injection payload updates only its own row.

    `run_recipe_bulk` interpolated the passing/failing sof names into `select`
    and `update` text. A sof name shaped `x.sof') OR (1=1) OR ('a'='` closes
    the `in (...)` clause early and forces an always-true condition, flipping
    every row's status rather than just the reduced one -- confirmed against
    this exact payload with the old, unparameterized query text.
    """
    reducerModule = import_module("soxspipe.commonutils.reducer")
    commonutilsModule = import_module("soxspipe.commonutils")
    workspacePath = tmp_path / "workspace"
    (workspacePath / "tmp").mkdir(parents=True)
    hostileSofName = "x.sof') OR (1=1) OR ('a'='"

    def fake_run_recipe(**kwargs: object) -> tuple[str, pd.DataFrame]:
        return "product.fits", pd.DataFrame([{"qc_name": "signal", "qc_flag": "pass"}])

    def fake_pool(function: Any, inputDicts: list[dict[str, str]], poolSize: int, log: Any, **kwargs: Any) -> list[Any]:
        assert poolSize == 3
        assert kwargs["wrapperTurnOffMP"] is True
        return [function(inputDict, log=log, **kwargs) for inputDict in inputDicts]

    class NoOpOrganiser:
        def __init__(self, **kwargs: object) -> None:
            pass

        def session_refresh(self, **kwargs: object) -> bool:
            return False

        def _dataframe_to_sqlite(self, dataframe: pd.DataFrame, tableName: str, replace: bool) -> None:
            pass

        def close(self) -> None:
            pass

    monkeypatch.setattr(reducerModule, "run_recipe", fake_run_recipe)
    monkeypatch.setattr(reducerModule, "_run_in_spawn_pool", fake_pool)
    monkeypatch.setattr(commonutilsModule, "data_organiser", NoOpOrganiser)

    # `autocommit=True` MATCHES THE CONNECTION `run_recipe` OPENS IN PRODUCTION
    # (`sql.connect(databasePath, ..., autocommit=True, ...)`); WITHOUT IT,
    # SQLITE'S IMPLICIT TRANSACTION IS NEVER COMMITTED BEFORE `run_recipe_bulk`
    # CLOSES THE CONNECTION, MASKING THE BEHAVIOUR UNDER TEST.
    databasePath = tmp_path / "reducer.db"
    connection = sqlite3.connect(str(databasePath), autocommit=True)
    connection.execute("create table product_frames (sof text, status_night1 text, error_message text)")
    connection.executemany(
        "insert into product_frames values (?, ?, ?)",
        [
            (hostileSofName, None, None),
            ("decoy.sof", "fail", None),
        ],
    )
    connection.commit()

    reducerModule.run_recipe_bulk(
        log=log,
        recipe="mflat",
        sofList=[str(workspacePath / "sof" / hostileSofName)],
        commandList=[f"soxspipe mflat {hostileSofName}"],
        settings={"workspace-root-dir": str(workspacePath), **logging_settings(tmp_path / "bulk.log")},
        overwrite=True,
        workspaceDirectory=str(workspacePath),
        conn=connection,
        sessionId="night1",
    )

    verifyConnection = sqlite3.connect(str(databasePath))
    rows = verifyConnection.execute("select sof, status_night1 from product_frames order by sof").fetchall()
    verifyConnection.close()
    # ONLY THE ROW THAT ACTUALLY REDUCED IS STAMPED 'pass'. IF THE PAYLOAD WERE
    # STILL INTERPOLATED, THE ALWAYS-TRUE CONDITION WOULD HAVE STAMPED THE
    # UNRELATED `decoy.sof` ROW TOO, OVERWRITING ITS 'fail' STATUS.
    assert rows == [
        ("decoy.sof", "fail"),
        (hostileSofName, "pass"),
    ]


def _bulk_batch_refreshes(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    log: Any,
    *,
    storedStatus: str | None,
    workerStatus: str,
) -> list[dict[str, object]]:
    """Run one bulk batch of a single SOF over a real table and return the session refreshes it requested."""
    reducerModule = import_module("soxspipe.commonutils.reducer")
    commonutilsModule = import_module("soxspipe.commonutils")
    workspacePath = tmp_path / "workspace"
    workspacePath.mkdir()
    refreshes: list[dict[str, object]] = []

    class RecordingOrganiser:
        def __init__(self, **kwargs: object) -> None:
            pass

        def session_refresh(self, **kwargs: object) -> None:
            refreshes.append(kwargs)

        def _dataframe_to_sqlite(self, dataframe: pd.DataFrame, tableName: str, replace: bool) -> None:
            pass

        def close(self) -> None:
            pass

    qcTable = pd.DataFrame([{"qc_name": "signal", "qc_flag": "pass"}]) if workerStatus == "pass" else None
    workerResult = {"sof": "A.sof", "status": workerStatus, "qcTable": qcTable, "error_message": None}
    monkeypatch.setattr(reducerModule, "_run_in_spawn_pool", lambda **kwargs: [workerResult])
    monkeypatch.setattr(commonutilsModule, "data_organiser", RecordingOrganiser)
    connection = sqlite3.connect(str(tmp_path / "reducer.db"), autocommit=True)
    connection.execute("create table product_frames (sof text, status_night1 text, error_message text)")
    connection.execute("insert into product_frames values ('A.sof', ?, null)", (storedStatus,))

    reducerModule.run_recipe_bulk(
        log=log,
        recipe="mbias",
        sofList=[str(workspacePath / "sof" / "A.sof")],
        commandList=["soxspipe mbias A.sof"],
        settings={"workspace-root-dir": str(workspacePath), **logging_settings(tmp_path / "bulk.log")},
        overwrite=True,
        workspaceDirectory=str(workspacePath),
        conn=connection,
        sessionId="night1",
    )
    return refreshes


@pytest.mark.parametrize("storedStatus", ["fail", "running"])
def test_run_recipe_bulk_refreshes_the_session_once_when_an_unfinished_sof_now_passes(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    log: Any,
    storedStatus: str,
) -> None:
    """A batch in which a SOF stored as failed or interrupted now passes refreshes before the next selection."""
    refreshes = _bulk_batch_refreshes(monkeypatch, tmp_path, log, storedStatus=storedStatus, workerStatus="pass")

    assert len(refreshes) == 1


@pytest.mark.parametrize(
    ("storedStatus", "workerStatus"),
    [("pass", "previous-pass"), ("fail", "previous-fail"), (None, "pass")],
)
def test_run_recipe_bulk_does_not_refresh_the_session_when_no_sof_changed_status_to_or_from_fail(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    log: Any,
    storedStatus: str | None,
    workerStatus: str,
) -> None:
    """A batch that only repeats earlier results, or passes a SOF that never ran, skips the SOF rebuild."""
    refreshes = _bulk_batch_refreshes(monkeypatch, tmp_path, log, storedStatus=storedStatus, workerStatus=workerStatus)

    assert refreshes == []


@pytest.mark.parametrize(
    ("error", "expectedStatus"),
    [
        (RecipePreviouslyFailedError("any text at all"), "previous-fail"),
        (RecipeProductExistsError("this recipe previously failed"), "previous-pass"),
        (RecipeProductExistsError("any text at all"), "previous-pass"),
    ],
)
def test_bulk_worker_classifies_a_refused_run_by_the_type_of_the_refusal_and_not_by_its_text(
    monkeypatch: pytest.MonkeyPatch, log: Any, error: Exception, expectedStatus: str
) -> None:
    """The wording of a refusal must not decide whether the earlier run counts as a pass or a failure."""
    reducerModule = import_module("soxspipe.commonutils.reducer")

    def refuse(**kwargs: object) -> None:
        raise error

    monkeypatch.setattr(reducerModule, "run_recipe", refuse)

    result = reducerModule._bulk_worker(
        {"sof": "A.sof", "command": "soxspipe mflat A.sof"},
        log,
        "mflat",
        {},
        False,
        "/workspace",
        None,
    )

    assert result["status"] == expectedStatus
    assert result["error_message"] == str(error)


@pytest.mark.parametrize(
    ("storedStatuses", "isPass"),
    [
        (["pass"], True),
        (["pass", "pass"], True),
        (["pass", "unwritten"], True),
        (["unwritten"], False),
        (["pass", None], False),
        (["fail"], False),
        ([None], False),
        (["pass", "fail"], False),
        ([], False),
    ],
)
def test_a_refused_run_counts_as_a_pass_only_when_every_stored_row_already_says_pass(
    storedStatuses: list[str | None], isPass: bool
) -> None:
    """A product that exists says nothing about its verdict, so only a stored `pass` makes it a pass."""
    reducerModule = import_module("soxspipe.commonutils.reducer")
    priorRows = {"A.sof": list(enumerate(storedStatuses))}
    result = {"status": "previous-pass", "sof": "A.sof", "qcTable": None, "error_message": "exists"}

    outcome = reducerModule._sort_results([result], priorRows, "mflat")

    assert (outcome.passing == ["A.sof"]) is isPass
    assert outcome.refused == ["A.sof"]
    assert ([skipped.sofName for skipped in outcome.skipped] == ["A.sof"]) is (not isPass)


def test_a_failed_dispatch_write_marks_no_sof_and_starts_no_worker(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: Any
) -> None:
    """The dispatch is all or nothing: a SOF is never left marked by a batch that did not start."""
    reducerModule = import_module("soxspipe.commonutils.reducer")
    realWrite = reducerModule.write_interrupted_marker
    markedSofs: list[str] = []

    def fail_on_the_second_sof(cursor: sqlite3.Cursor, sessionId: str, sofName: str) -> None:
        if markedSofs:
            raise sqlite3.OperationalError("database is locked")
        realWrite(cursor, sessionId, sofName)
        markedSofs.append(sofName)

    def pool_must_not_start(**kwargs: object) -> list:
        raise AssertionError("the pool started")

    monkeypatch.setattr(reducerModule, "write_interrupted_marker", fail_on_the_second_sof)
    monkeypatch.setattr(reducerModule, "_run_in_spawn_pool", pool_must_not_start)
    connection = sqlite3.connect(str(tmp_path / "reducer.db"), autocommit=True)
    connection.execute("create table product_frames (sof text, status_night1 text, error_message text)")
    connection.executemany("insert into product_frames values (?, 'pass', null)", [("A.sof",), ("B.sof",)])

    with pytest.raises(sqlite3.OperationalError, match="locked"):
        reducerModule.run_recipe_bulk(
            log=log,
            recipe="mbias",
            sofList=[str(tmp_path / "A.sof"), str(tmp_path / "B.sof")],
            commandList=["soxspipe mbias A.sof", "soxspipe mbias B.sof"],
            settings=logging_settings(tmp_path / "bulk.log"),
            overwrite=True,
            workspaceDirectory=str(tmp_path),
            conn=connection,
            sessionId="night1",
        )

    assert connection.execute("select sof, status_night1 from product_frames order by sof").fetchall() == [
        ("A.sof", "pass"),
        ("B.sof", "pass"),
    ]
    # THE TABLE THAT HELD THE FIRST MARKER WAS CREATED IN THE SAME TRANSACTION, SO IT IS GONE TOO
    assert connection.execute("select count(*) from sqlite_master where name = 'interrupted_runs'").fetchone() == (0,)


def test_a_manager_that_cannot_start_marks_no_sof(monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: Any) -> None:
    """The dispatch write comes after the log manager is up, so a batch that cannot start leaves every SOF as it was."""
    reducerModule = import_module("soxspipe.commonutils.reducer")

    def manager_cannot_start() -> None:
        raise OSError("the manager process could not start")

    monkeypatch.setattr(reducerModule, "_start_log_manager", manager_cannot_start)
    connection = sqlite3.connect(str(tmp_path / "reducer.db"), autocommit=True)
    connection.execute("create table product_frames (sof text, status_night1 text, error_message text)")
    connection.execute("insert into product_frames values ('A.sof', 'pass', null)")

    with pytest.raises(OSError, match="could not start"):
        reducerModule.run_recipe_bulk(
            log=log,
            recipe="mbias",
            sofList=[str(tmp_path / "A.sof")],
            commandList=["soxspipe mbias A.sof"],
            settings=logging_settings(tmp_path / "bulk.log"),
            overwrite=True,
            workspaceDirectory=str(tmp_path),
            conn=connection,
            sessionId="night1",
        )

    assert connection.execute("select sof, status_night1 from product_frames").fetchall() == [("A.sof", "pass")]
    assert connection.execute("select count(*) from sqlite_master where name = 'interrupted_runs'").fetchone() == (0,)


def _batch_inputs(monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: Any, productPaths: dict | None) -> list:
    """Run a bulk batch of the SOFs `A.sof` and `B.sof` over a real table, and return the inputs the pool was given.

    `productPaths` maps a SOF to its stored `filepath`. *None* leaves the table without a `filepath` column.
    """
    reducerModule = import_module("soxspipe.commonutils.reducer")
    seenInputs: list[dict] = []

    def capture_pool(function: Any, inputDicts: list[dict], poolSize: int, log: Any, **kwargs: Any) -> list:
        seenInputs.extend(inputDicts)
        return []

    monkeypatch.setattr(reducerModule, "_run_in_spawn_pool", capture_pool)
    (tmp_path / "reduced").mkdir()
    (tmp_path / "reduced" / "A.fits").touch()
    connection = sqlite3.connect(str(tmp_path / "reducer.db"), autocommit=True)
    pathColumn = "" if productPaths is None else ", filepath text"
    connection.execute(f"create table product_frames (sof text, status_night1 text, error_message text{pathColumn})")
    for sofName in ("A.sof", "B.sof"):
        if productPaths is None:
            connection.execute("insert into product_frames values (?, null, null)", (sofName,))
        else:
            connection.execute("insert into product_frames values (?, null, null, ?)", (sofName, productPaths[sofName]))
    reducerModule.run_recipe_bulk(
        log=log,
        recipe="mbias",
        sofList=[str(tmp_path / "A.sof"), str(tmp_path / "B.sof")],
        commandList=["soxspipe mbias A.sof", "soxspipe mbias B.sof"],
        settings=logging_settings(tmp_path / "bulk.log"),
        overwrite=False,
        workspaceDirectory=str(tmp_path),
        conn=connection,
        sessionId="night1",
    )
    return seenInputs


def test_each_input_of_a_batch_says_whether_its_product_existed_before_the_dispatch(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: Any
) -> None:
    """The isolated rerun after a pool break needs this, to tell its own product from one that was already there."""
    inputs = _batch_inputs(monkeypatch, tmp_path, log, {"A.sof": "./reduced/A.fits", "B.sof": "./reduced/B.fits"})

    assert [(inputDict["sof"].split("/")[-1], inputDict["productExisted"]) for inputDict in inputs] == [
        ("A.sof", True),
        ("B.sof", False),
    ]


def test_a_batch_over_a_database_with_no_product_paths_assumes_every_product_existed(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: Any
) -> None:
    """With no path to look at, the safe reading is that a product is there, so no rerun builds over it."""
    inputs = _batch_inputs(monkeypatch, tmp_path, log, None)

    assert [inputDict["productExisted"] for inputDict in inputs] == [True, True]


def test_a_failed_rollback_does_not_hide_the_error_that_caused_it() -> None:
    """The caller must see the original error, not the error of the rollback."""
    reducerModule = import_module("soxspipe.commonutils.reducer")

    class Connection:
        in_transaction = True

        def execute(self, statement: str) -> None:
            if statement == "ROLLBACK":
                raise sqlite3.OperationalError("cannot rollback - no transaction is active")

    with pytest.raises(ValueError, match="the original error"), reducerModule._immediate_transaction(Connection()):
        raise ValueError("the original error")
