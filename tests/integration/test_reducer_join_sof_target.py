"""`reduce sof` on a join SOF runs the join and reduces no arm SOF (DY-2592)."""

from __future__ import annotations

import sqlite3
from importlib import import_module
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

pytestmark = pytest.mark.integration

SESSION_ID = "20261203t120000"
STATUS_COLUMN = f"status_{SESSION_ID}"

# SOF NAME, RECIPE, ARM, PRODUCT FILE, FILES OF OTHER SOFS THE SOF READS
CALIBRATION_ROWS = [
    ("vis_bias.sof", "mbias", "VIS", "vis_bias.fits", []),
    ("nir_bias.sof", "mbias", "NIR", "nir_bias.fits", []),
    ("vis_offset.sof", "offset_obj", "VIS", "vis_offset.fits", ["vis_bias.fits"]),
    ("nir_offset.sof", "offset_obj", "NIR", "nir_offset.fits", ["nir_bias.fits"]),
]
JOIN_ROWS = {
    "VISNIR": ("20260124T080809_VISNIR_JOIN_OFFSET_X.sof", ["vis_offset.fits", "nir_offset.fits"]),
    "NIR": ("20260124T080809_NIR_JOIN_OFFSET_X.sof", ["nir_offset.fits"]),
}


def _workspace_database(tmp_path: Path, joinArms: str) -> tuple[Path, str]:
    """Build a session database of two arm chains and one join SOF; return its path and the join SOF name."""
    workspacePath = tmp_path / "workspace"
    workspacePath.mkdir()
    databasePath = workspacePath / "soxspipe.db"
    joinName, joinInputs = JOIN_ROWS[joinArms]
    allRows = [
        *CALIBRATION_ROWS,
        (joinName, "join", joinArms, f"{joinName}.ph3.fits", joinInputs),
    ]
    with sqlite3.connect(databasePath) as connection:
        connection.execute(
            "CREATE TABLE raw_frame_sets "
            '(recipe_order INTEGER, complete INTEGER, recipe TEXT, sof TEXT, "eso seq arm" TEXT)'
        )
        connection.execute(f"CREATE TABLE product_frames (sof TEXT, file TEXT, complete INTEGER, {STATUS_COLUMN} TEXT)")
        connection.execute("CREATE TABLE sof_map_base (sof TEXT, file TEXT)")
        for order, (sofName, recipe, arm, productFile, inputFiles) in enumerate(allRows):
            connection.execute("INSERT INTO raw_frame_sets VALUES (?, 1, ?, ?, ?)", (order, recipe, sofName, arm))
            connection.execute(
                "INSERT INTO product_frames (sof, file, complete) VALUES (?, ?, 1)", (sofName, productFile)
            )
            connection.executemany(
                "INSERT INTO sof_map_base VALUES (?, ?)", [(sofName, inputFile) for inputFile in inputFiles]
            )
    return databasePath, joinName


def _reducer(log: Any, databasePath: Path, reductionTarget: str) -> object:
    reducerModule = import_module("soxspipe.commonutils.reducer")
    collection = reducerModule.reducer.__new__(reducerModule.reducer)
    collection.log = log
    collection.sessionDB = str(databasePath)
    collection.workspaceDirectory = str(databasePath.parent)
    collection.pathToSettings = False
    collection.sessionId = SESSION_ID
    collection.overwrite = False
    collection.sessionPath = str(databasePath.parent / "sessions" / SESSION_ID)
    collection.reductionTarget = reductionTarget
    collection.recipeList = ["mbias", "offset_obj", "join"]
    collection.settings = {}
    collection.verbose = False
    collection.quitOnFail = False
    collection.daemon = True
    return collection


@pytest.mark.parametrize("joinArms", ["VISNIR", "NIR"])
def test_select_join_sof_target_returns_only_the_join_sof(tmp_path: Path, log: Any, joinArms: str) -> None:
    # ARRANGE
    databasePath, joinName = _workspace_database(tmp_path, joinArms)
    collection = _reducer(log, databasePath, joinName)

    # ACT
    selected = collection.select_sof_files_to_process(reductionTarget=joinName)

    # ASSERT
    assert selected["sof"].tolist() == [joinName]
    assert selected["recipe"].tolist() == ["join"]
    assert selected["command"].tolist() == [f"soxspipe join sof/{joinName}"]


def test_select_arm_sof_target_still_returns_its_calibration_chain(tmp_path: Path, log: Any) -> None:
    # ARRANGE
    databasePath, _ = _workspace_database(tmp_path, "NIR")
    collection = _reducer(log, databasePath, "nir_offset.sof")

    # ACT
    selected = collection.select_sof_files_to_process(reductionTarget="nir_offset.sof")

    # ASSERT
    assert selected["sof"].tolist() == ["nir_bias.sof", "nir_offset.sof"]


@pytest.mark.parametrize("joinArms", ["VISNIR", "NIR"])
def test_reduce_sof_of_a_join_sof_runs_the_join_recipe_and_no_arm_recipe(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: Any, joinArms: str
) -> None:
    # ARRANGE
    reducerModule = import_module("soxspipe.commonutils.reducer")
    commonutilsModule = import_module("soxspipe.commonutils")
    databasePath, joinName = _workspace_database(tmp_path, joinArms)
    collection = _reducer(log, databasePath, joinName)
    runCalls: list[tuple[str, str]] = []

    class QuietOrganiser:
        def __init__(self, **kwargs: object) -> None:
            pass

        def session_refresh(self, **kwargs: object) -> bool:
            return False

        def close(self) -> None:
            pass

    def fake_run_recipe(log: object, recipe: str, sof: str, **kwargs: object) -> None:
        runCalls.append((recipe, Path(sof).name))

    monkeypatch.setattr(commonutilsModule, "data_organiser", QuietOrganiser)
    monkeypatch.setattr(reducerModule, "run_recipe", fake_run_recipe)

    # ACT
    collection.reduce(batch=10, multiprocess=False)

    # ASSERT
    assert runCalls == [("join", joinName)]


def test_select_join_sof_target_returns_nothing_when_the_data_organiser_retired_the_join_sof(
    tmp_path: Path, log: Any
) -> None:
    # ARRANGE (A RETIRED JOIN SOF, REPLACED BY A JOIN SOF OF A NEW PAIRING, IS SET INCOMPLETE; A FAILED ARM IS NOT)
    databasePath, joinName = _workspace_database(tmp_path, "NIR")
    with sqlite3.connect(databasePath) as connection:
        connection.execute("UPDATE product_frames SET complete = 0 WHERE sof = ?", (joinName,))
    collection = _reducer(log, databasePath, joinName)

    # ACT
    selected = collection.select_sof_files_to_process(reductionTarget=joinName)

    # ASSERT
    assert selected.empty
    assert isinstance(selected, pd.DataFrame)
