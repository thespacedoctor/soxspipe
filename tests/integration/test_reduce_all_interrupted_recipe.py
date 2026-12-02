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


def _start_run(log: Any, workspace: Path, overwrite: bool, turnOffMP: bool = False) -> base_recipe:
    """Run the real start of a recipe: the product-exists check, then the start-of-run status write."""
    recipe = base_recipe.__new__(base_recipe)
    recipe.log = log
    recipe.settings = _settings(workspace)
    recipe.recipeName = "soxs-mflat"
    recipe.productNameMarker = ""
    recipe.workspaceRootPath = str(workspace)
    recipe._resolve_product_path(log, f"{workspace}/sessions/{SESSION_ID}/sof/{SOF_NAME}", False, overwrite)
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


def _stored(workspace: Path) -> tuple[str | None, str | None]:
    """Return the session status and the error message stored for the SOF."""
    with closing(sqlite3.connect(workspace / "soxspipe.db")) as connection:
        return connection.execute(  # type: ignore[no-any-return]
            f"SELECT {STATUS_COLUMN}, error_message FROM product_frames WHERE sof = ?",  # noqa: S608
            (SOF_NAME,),
        ).fetchone()


def _install_recipe_body(monkeypatch: pytest.MonkeyPatch, workspace: Path, observed: _Observed) -> None:
    """Replace the recipe body of `run_recipe`, keeping the real product-exists check and the real `clean_up`."""
    reducerModule = import_module("soxspipe.commonutils.reducer")

    def run_recipe(log: Any, recipe: str, sof: str, settings: dict, overwrite: bool, **kwargs: Any) -> tuple[str, Any]:
        run = _start_run(log, workspace, overwrite, turnOffMP=bool(kwargs.get("turnOffMP")))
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


@pytest.mark.parametrize("multiprocess", [False, True], ids=["serial", "multiprocess"])
def test_reduce_all_does_not_rerun_a_recipe_that_failed_its_qc(
    log: Any, workspace: Path, monkeypatch: pytest.MonkeyPatch, multiprocess: bool
) -> None:
    # ARRANGE
    observed = _Observed()
    observed.qcFlag = "fail"
    _install_recipe_body(monkeypatch, workspace, observed)
    _reducer(log, workspace).reduce(multiprocess=multiprocess)
    assert _stored(workspace)[0] == "fail"
    assert observed.overwrites == [False]

    # ACT
    _reducer(log, workspace).reduce(multiprocess=multiprocess)

    # ASSERT
    assert observed.overwrites == [False]
    assert _product_content(workspace) == "rebuilt"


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
    assert "mflat" in skipped[0]
    assert SOF_NAME in skipped[0]
    assert "-x" in skipped[0]
