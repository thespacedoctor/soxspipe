"""A `-m` worker reports a recipe that fails through `clean_up(forceFail=...)` as `fail` (DY-2642).

A `-m` recipe has no database connection, so `clean_up` records nothing and the recipe's failure must travel back with
its return value. The tests run the real `run_recipe` and `_bulk_worker` around a stand-in recipe object for each recipe
family that fails this way. The stand-in is a real `base_recipe` that runs the real `clean_up`.
"""

from __future__ import annotations

from importlib import import_module
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from soxspipe.commonutils import toolkit
from tests.integration.test_reduce_all_interrupted_recipe import SOF_NAME, _start_run

pytestmark = pytest.mark.integration

SLIT_EDGE_MESSAGE = "N ORDERS SLIT EDGE: the standard star spills over the slit edge."

# THE RECIPE NAME THE REDUCER PASSES, AND THE MODULE AND ATTRIBUTE THAT BUILD ITS RECIPE
FAMILIES = [
    pytest.param("stare_std", "soxspipe.recipes", "soxs_stare", id="stare"),
    pytest.param("nod_std", "soxspipe.commonutils.stare_mode", "nod_recipe", id="nod"),
    pytest.param("offset_std", "soxspipe.recipes", "soxs_offset", id="offset"),
]


def _install_recipe(
    monkeypatch: pytest.MonkeyPatch,
    workspace: Path,
    log: Any,
    target: tuple[str, str],
    qcFlag: str,
    forceFail: bool | str,
) -> None:
    """Make the recipe class of one family build a stand-in that runs the real `clean_up` with `forceFail`."""

    def build_recipe(**kwargs: Any) -> Any:
        recipeRun = _start_run(log, workspace, False, turnOffMP=True)

        def produce_product() -> tuple[str, pd.DataFrame]:
            recipeRun.qc = pd.DataFrame({"qc_flag": [qcFlag], "qc_name": ["RON"]})
            qc = recipeRun.qc
            recipeRun.clean_up(forceFail=forceFail)
            return recipeRun.productPath, qc

        recipeRun.produce_product = produce_product
        return recipeRun

    monkeypatch.setattr(import_module(target[0]), target[1], build_recipe)
    monkeypatch.setattr(toolkit, "add_recipe_logger", lambda log, productPath: log)


def _worker_result(log: Any, workspace: Path, recipe: str) -> dict[str, Any]:
    reducerModule = import_module("soxspipe.commonutils.reducer")
    return reducerModule._bulk_worker(
        {"sof": f"{workspace}/{SOF_NAME}", "command": f"soxspipe {recipe} {SOF_NAME}"},
        log,
        recipe,
        {},
        False,
        str(workspace),
        None,
    )


@pytest.mark.parametrize(("recipe", "module", "attribute"), FAMILIES)
@pytest.mark.parametrize("forceFail", [True, SLIT_EDGE_MESSAGE], ids=["bare", "message"])
def test_a_worker_reports_fail_for_a_recipe_that_fails_through_force_fail_with_no_flagged_qc(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, recipe: str, module: str, attribute: str, forceFail: Any
) -> None:
    # ARRANGE
    _install_recipe(monkeypatch, tmp_path, log, (module, attribute), "pass", forceFail)

    # ACT
    result = _worker_result(log, tmp_path, recipe)

    # ASSERT
    assert result["status"] == "fail"
    assert isinstance(result["error_message"], str)
    if isinstance(forceFail, str):
        assert result["error_message"] == forceFail
    else:
        assert result["error_message"]


@pytest.mark.parametrize(("recipe", "module", "attribute"), FAMILIES)
def test_a_worker_reports_pass_for_a_recipe_that_passes_with_no_flagged_qc(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, recipe: str, module: str, attribute: str
) -> None:
    # ARRANGE
    _install_recipe(monkeypatch, tmp_path, log, (module, attribute), "pass", False)

    # ACT
    result = _worker_result(log, tmp_path, recipe)

    # ASSERT
    assert result["status"] == "pass"
    assert result["error_message"] is None


@pytest.mark.parametrize(("recipe", "module", "attribute"), FAMILIES)
def test_a_worker_names_the_flagged_qc_when_a_recipe_fails_its_qc(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, recipe: str, module: str, attribute: str
) -> None:
    # ARRANGE
    _install_recipe(monkeypatch, tmp_path, log, (module, attribute), "fail", False)

    # ACT
    result = _worker_result(log, tmp_path, recipe)

    # ASSERT
    assert result["status"] == "fail"
    assert result["error_message"] == "The following QC values are outside of acceptable limits: RON."


def test_a_worker_reports_fail_for_a_join_that_raises(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE JOIN ERROR PATH CALLS `clean_up(forceFail=<message>)` AND THEN RAISES
    def build_recipe(**kwargs: Any) -> Any:
        recipeRun = _start_run(log, tmp_path, False, turnOffMP=True)

        def produce_product() -> None:
            recipeRun.qc = pd.DataFrame({"qc_flag": ["pass"], "qc_name": ["RON"]})
            recipeRun.clean_up(forceFail="join failed")
            raise ValueError("join failed")

        recipeRun.produce_product = produce_product
        return recipeRun

    monkeypatch.setattr(import_module("soxspipe.recipes"), "soxs_join", build_recipe)
    monkeypatch.setattr(toolkit, "add_recipe_logger", lambda log, productPath: log)

    # ACT
    result = _worker_result(log, tmp_path, "join")

    # ASSERT
    assert result["status"] == "fail"
    assert result["error_message"] == "join failed"
