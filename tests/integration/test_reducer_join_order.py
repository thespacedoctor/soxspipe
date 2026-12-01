"""The reducer runs `soxs-join` after every arm recipe, and dispatches it to the join recipe (DY-2370)."""

from __future__ import annotations

from importlib import import_module
from typing import Any

import pytest

from tests.factories import session_workspace

pytestmark = pytest.mark.integration


def test_join_runs_after_offset_obj_which_is_the_last_arm_recipe(tmp_path, log: Any) -> None:
    # ARRANGE
    reducerModule = import_module("soxspipe.commonutils.reducer")
    workspace = session_workspace(tmp_path, "base")

    # ACT
    collection = reducerModule.reducer(log=log, workspaceDirectory=str(workspace))

    # ASSERT
    assert collection.recipeList[-2:] == ["offset_obj", "join"]
    assert collection.recipeList.count("join") == 1


def test_run_recipe_dispatches_the_join_token_to_the_join_recipe(monkeypatch: pytest.MonkeyPatch, log: Any) -> None:
    # ARRANGE
    reducerModule = import_module("soxspipe.commonutils.reducer")
    recipesModule = import_module("soxspipe.recipes")
    constructorCalls: list[dict[str, object]] = []

    class RecordingRecipe:
        def __init__(self, **kwargs: object) -> None:
            constructorCalls.append(kwargs)

        def produce_product(self) -> tuple[str, str]:
            return "/workspace/join.fits", "qc"

    monkeypatch.setattr(recipesModule, "soxs_join", RecordingRecipe)

    # ACT
    result = reducerModule.run_recipe(
        log=log,
        recipe="join",
        sof="/workspace/join.sof",
        settings={"workspace-root-dir": "/workspace"},
        overwrite=False,
        command="soxspipe join sof/join.sof",
        verbose=False,
        turnOffMP=True,
    )

    # ASSERT
    assert result == ("/workspace/join.fits", "qc")
    assert constructorCalls[0]["inputFrames"] == "/workspace/join.sof"
