"""`reduce` deletes the pending stale product files before it runs any recipe (DY-2643, DY-2644).

A requeue records the stale products it must delete in `stale_files_pending`, commits, then deletes them. A kill
between the commit and the delete leaves the rows and the files. A refresh that finds a SOF with a changed calibration
match records the products of that SOF and of its dependents the same way. The tests run the real `reducer.reduce`
loop (serial and `-m`) with no `prep` before it, and stand in for the recipe body with the real product-exists check.
The SOF must run in that same call, and not be skipped over its stale product.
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
from tests.factories.bare_recipes import bare_recipe
from tests.integration.test_data_organiser_interrupted_calibration import (
    SESSION,
    _sof,
    k4x_workspace,  # noqa: F401  (THE FIXTURE THE REFRESHABLE WORKSPACE BUILDS ON)
)
from tests.integration.test_data_organiser_refresh_stale_files import (
    _kill_after_the_requeue_commits,
    _recover_then_refresh_before_the_requeue,
    k4x_refreshable_workspace,  # noqa: F401  (THE FIXTURE THESE TESTS BUILD ON)
)

pytestmark = pytest.mark.integration

REDUCER_MODULE = "soxspipe.commonutils.reducer"


class _Run:
    """What the stand-in recipe body saw: the SOFs that ran, and the SOFs that met a product that was in the way."""

    def __init__(self) -> None:
        self.ran: list[str] = []
        self.refused: list[str] = []


def _install_recipe_body(monkeypatch: pytest.MonkeyPatch, organiser: data_organiser, run: _Run) -> None:
    """Replace the recipe body of `run_recipe` and of `run_recipe_bulk`, keeping the real product-exists check."""
    reducerModule = import_module(REDUCER_MODULE)
    monkeypatch.setattr(toolkit, "add_recipe_logger", lambda log, productPath: log)

    def run_recipe(log: Any, recipe: str, sof: str, settings: dict, overwrite: bool, **kwargs: Any) -> None:
        standIn = bare_recipe(
            base_recipe,
            log,
            recipeName=f"soxs-{recipe.replace('_', '-')}",
            settings={"workspace-root-dir": organiser.rootDir},
        )
        try:
            standIn._resolve_product_path(log, sof, verbose=False, overwrite=overwrite)
        except RecipeProductExistsError:
            run.refused.append(Path(sof).name)
            raise
        run.ran.append(Path(sof).name)

    def run_recipe_bulk(log: Any, recipe: str, sofList: list[str], settings: dict, overwrite: bool, **kwargs: Any):
        runCount = 0
        for sof in sofList:
            try:
                run_recipe(log, recipe, sof, settings, overwrite)
            except RecipeProductExistsError:
                continue
            runCount += 1
        return runCount

    monkeypatch.setattr(reducerModule, "run_recipe", run_recipe)
    monkeypatch.setattr(reducerModule, "run_recipe_bulk", run_recipe_bulk)


def _reducer(organiser: data_organiser, recipes: list[str], target: str = "all") -> Any:
    """Build the reducer through its real constructor, then limit it to ``recipes`` so the test stays small."""
    collection = import_module(REDUCER_MODULE).reducer(
        log=organiser.log, workspaceDirectory=organiser.rootDir, reductionTarget=target, settings={}, daemon=True
    )
    assert collection.sessionId == SESSION
    if target == "all":
        collection.recipeList = recipes
    return collection


@pytest.mark.parametrize("multiprocess", [False, True], ids=["serial", "multiprocess"])
def test_reduce_all_without_prep_rebuilds_a_sof_whose_stale_product_is_still_pending(
    k4x_refreshable_workspace: data_organiser,  # noqa: F811
    monkeypatch: pytest.MonkeyPatch,
    multiprocess: bool,
) -> None:
    # ARRANGE: THE PROCESS WAS KILLED AFTER THE REQUEUE COMMITTED AND BEFORE IT DELETED THE STALE PRODUCTS
    organiser = k4x_refreshable_workspace
    standard, _, stale = _kill_after_the_requeue_commits(organiser, monkeypatch)
    run = _Run()
    _install_recipe_body(monkeypatch, organiser, run)

    # ACT: THE NEXT RUN IS `reduce all`, WITH NO `prep` BEFORE IT
    _reducer(organiser, ["stare_std"]).reduce(multiprocess=multiprocess)

    # ASSERT: THE STANDARD RAN IN THIS CALL, AND NO STALE FILE OR ROW IS LEFT
    assert run.refused == []
    assert run.ran == [standard]
    assert not any(path.exists() for path in stale)
    assert pending_stale_files(organiser.conn, SESSION) == []


def test_reduce_sof_rebuilds_a_target_whose_stale_product_is_still_pending(
    k4x_refreshable_workspace: data_organiser,  # noqa: F811
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE
    organiser = k4x_refreshable_workspace
    standard, _, stale = _kill_after_the_requeue_commits(organiser, monkeypatch)
    run = _Run()
    _install_recipe_body(monkeypatch, organiser, run)

    # ACT: THE TARGET IS ONE SOF, NOT `all`
    _reducer(organiser, [], target=standard).reduce()

    # ASSERT
    assert run.refused == []
    assert run.ran == [standard]
    assert not any(path.exists() for path in stale)


def test_reduce_all_without_pending_rows_runs_a_sof_with_no_stale_product(
    k4x_refreshable_workspace: data_organiser,  # noqa: F811
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE: NO REQUEUE HAS RUN, SO NOTHING IS PENDING AND NO PRODUCT IS IN THE WAY
    organiser = k4x_refreshable_workspace
    run = _Run()
    _install_recipe_body(monkeypatch, organiser, run)

    # ACT
    _reducer(organiser, ["stare_std"]).reduce()

    # ASSERT
    assert pending_stale_files(organiser.conn, SESSION) == []
    assert run.refused == []
    assert run.ran == [_sof(organiser, "stare_std")]


def test_reduce_all_after_a_refresh_rebuilds_the_standard_and_its_stare_from_the_recovered_calibration(
    k4x_refreshable_workspace: data_organiser,  # noqa: F811
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    # ARRANGE: A CALIBRATION RECOVERED, AND A REFRESH RAN BEFORE ANY REQUEUE (DY-2644). THE STARE'S OWN FRAMES DID NOT
    # CHANGE, SO ONLY ITS DEPENDENCE ON THE STANDARD'S PRODUCT MAKES IT STALE
    organiser = k4x_refreshable_workspace
    nearest = _sof(organiser, "spat_solution", 0)
    standard, stare = _sof(organiser, "stare_std"), _sof(organiser, "stare_obj")
    fallbackStamp = _sof(organiser, "spat_solution", 1).split("_SPAT")[0]
    _recover_then_refresh_before_the_requeue(organiser, capsys)
    run = _Run()
    _install_recipe_body(monkeypatch, organiser, run)

    # ACT
    _reducer(organiser, ["stare_std", "stare_obj"]).reduce()

    # ASSERT: BOTH RAN, AND NEITHER WAS REFUSED OVER AN OLD PRODUCT
    assert run.refused == []
    assert run.ran == [standard, stare]
    # THE STANDARD'S SOF NAMES THE RECOVERED CALIBRATION, NOT THE FALLBACK
    sofText = (Path(organiser.rootDir) / "sessions" / SESSION / "sof" / standard).read_text()
    assert nearest.split("_SPAT")[0] + "_SSOL_" in sofText
    assert fallbackStamp + "_SSOL_" not in sofText
