"""`soxs-join` is a stub until DY-2372: the recipe exists for the reducer and the command line, and writes nothing."""

from __future__ import annotations

import pytest

from soxspipe.recipes import base_recipe, soxs_join

pytestmark = pytest.mark.unit


def test_the_stub_is_a_recipe_that_refuses_to_run_until_the_join_is_built() -> None:
    # ARRANGE
    recipe = soxs_join.__new__(soxs_join)

    # ACT / ASSERT
    assert isinstance(recipe, base_recipe)
    with pytest.raises(NotImplementedError, match="DY-2372"):
        recipe.produce_product()


def test_the_stub_builds_as_the_soxs_join_recipe_from_the_arguments_of_every_recipe(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # ARRANGE
    baseCalls: list[dict[str, object]] = []

    def recording_init(self: object, **kwargs: object) -> None:
        baseCalls.append(kwargs)

    monkeypatch.setattr(base_recipe, "__init__", recording_init)

    # ACT
    recipe = soxs_join(log="log", settings={"a": 1}, inputFrames="join.sof", overwrite=True, command="soxspipe join")

    # ASSERT
    assert baseCalls[0]["recipeName"] == "soxs-join"
    assert baseCalls[0]["inputFrames"] == "join.sof"
    assert baseCalls[0]["overwrite"] is True
    assert recipe.inputFrames == "join.sof"
