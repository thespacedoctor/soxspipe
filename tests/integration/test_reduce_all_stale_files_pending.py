"""`reduce all` deletes the pending stale product files before it runs any recipe (DY-2643).

A requeue records the stale products it must delete in `stale_files_pending`, commits, then deletes them. A kill
between the commit and the delete leaves the rows and the files. The tests leave that state in a prepared workspace,
run the real `reducer.reduce` loop (serial and `-m`) with no `prep` before it, and stand in for the recipe body with
the real product-exists check. The SOF must run in that same call, and not be skipped over its stale product.
"""

from __future__ import annotations

from importlib import import_module
from pathlib import Path
from typing import Any

import pytest

import soxspipe.commonutils.toolkit as toolkit
from soxspipe.commonutils.data_organiser import data_organiser
from soxspipe.commonutils.stale_files_pending import pending_stale_files
from soxspipe.recipes.base_recipe import RecipeProductExistsError, base_recipe
from tests.integration.test_data_organiser_interrupted_calibration import SESSION, _sof, k4x_workspace  # noqa: F401
from tests.integration.test_data_organiser_refresh_stale_files import _kill_after_the_requeue_commits

pytestmark = pytest.mark.integration


class _Run:
    """What the stand-in recipe body saw: the SOFs that ran, and the SOFs that met a product that was in the way."""

    def __init__(self) -> None:
        self.ran: list[str] = []
        self.refused: list[str] = []


def _install_recipe_body(monkeypatch: pytest.MonkeyPatch, organiser: data_organiser, run: _Run) -> None:
    """Replace the recipe body of `run_recipe` and of `run_recipe_bulk`, keeping the real product-exists check."""
    reducerModule = import_module("soxspipe.commonutils.reducer")
    monkeypatch.setattr(toolkit, "add_recipe_logger", lambda log, productPath: log)

    def run_recipe(log: Any, recipe: str, sof: str, settings: dict, overwrite: bool, **kwargs: Any) -> None:
        stand_in = base_recipe.__new__(base_recipe)
        stand_in.recipeName = f"soxs-{recipe.replace('_', '-')}"
        stand_in.productNameMarker = ""
        stand_in.settings = {"workspace-root-dir": organiser.rootDir}
        try:
            stand_in._resolve_product_path(log, sof, verbose=False, overwrite=overwrite)
        except RecipeProductExistsError:
            run.refused.append(Path(sof).name)
            raise
        run.ran.append(Path(sof).name)

    def run_recipe_bulk(log: Any, recipe: str, sofList: list[str], settings: dict, overwrite: bool, **kwargs: Any):
        for sof in sofList:
            try:
                run_recipe(log, recipe, sof, settings, overwrite)
            except RecipeProductExistsError:
                continue

    monkeypatch.setattr(reducerModule, "run_recipe", run_recipe)
    monkeypatch.setattr(reducerModule, "run_recipe_bulk", run_recipe_bulk)


def _reducer(organiser: data_organiser) -> Any:
    reducerModule = import_module("soxspipe.commonutils.reducer")
    collection = reducerModule.reducer.__new__(reducerModule.reducer)
    collection.log = organiser.log
    collection.settings = {}
    collection.workspaceDirectory = organiser.rootDir
    collection.reductionTarget = "all"
    collection.overwrite = False
    collection.pathToSettings = False
    collection.quitOnFail = False
    collection.daemon = True
    collection.verbose = False
    collection.sessionId = SESSION
    collection.recipeList = ["stare_std"]
    collection.sessionPath = f"{organiser.rootDir}/sessions/{SESSION}"
    collection.sessionDB = organiser.rootDbPath
    return collection


@pytest.mark.parametrize("multiprocess", [False, True], ids=["serial", "multiprocess"])
def test_reduce_all_without_prep_rebuilds_a_sof_whose_stale_product_is_still_pending(
    k4x_workspace: data_organiser,  # noqa: F811
    monkeypatch: pytest.MonkeyPatch,
    multiprocess: bool,
) -> None:
    # ARRANGE: THE PROCESS WAS KILLED AFTER THE REQUEUE COMMITTED AND BEFORE IT DELETED THE STALE PRODUCTS
    organiser = k4x_workspace
    standard, _, stale = _kill_after_the_requeue_commits(organiser, monkeypatch)
    run = _Run()
    _install_recipe_body(monkeypatch, organiser, run)

    # ACT: THE NEXT RUN IS `reduce all`, WITH NO `prep` BEFORE IT
    _reducer(organiser).reduce(multiprocess=multiprocess)

    # ASSERT: THE STANDARD RAN IN THIS CALL, AND NO STALE FILE OR ROW IS LEFT
    assert run.refused == []
    assert run.ran == [standard]
    assert not any(path.exists() for path in stale)
    assert pending_stale_files(organiser.conn, SESSION) == []


def test_reduce_all_without_pending_rows_runs_the_sofs_as_before(
    k4x_workspace: data_organiser,  # noqa: F811
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE: NO REQUEUE HAS RUN, SO NOTHING IS PENDING
    organiser = k4x_workspace
    run = _Run()
    _install_recipe_body(monkeypatch, organiser, run)

    # ACT
    _reducer(organiser).reduce()

    # ASSERT
    assert pending_stale_files(organiser.conn, SESSION) == []
    assert run.refused == []
    assert _sof(organiser, "stare_std") in run.ran
