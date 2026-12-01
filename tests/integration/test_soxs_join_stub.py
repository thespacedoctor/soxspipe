"""`soxs-join` is a stub until DY-2372: the recipe exists for the reducer and the command line, and writes nothing.

The tests run the recipe's own constructor and replace only the boundaries it inherits from `base_recipe`: the session
lookup, the product-path prediction, the recipe logger and the output directories.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pytest

import soxspipe.commonutils as commonutils
import soxspipe.commonutils.toolkit as toolkit
from soxspipe.recipes import base_recipe, soxs_join

pytestmark = pytest.mark.integration

SOF_STEM = "20240102T030500_VISNIR_JOIN_STARE_SN2024ABC"


class IsolatedOrganiser:
    """The session lookup `base_recipe.__init__` makes, with no workspace behind it."""

    def __init__(self, **_: object) -> None:
        return None

    def session_list(self, *, silent: bool) -> tuple[str, list[str]]:
        return "base", []

    def close(self) -> None:
        return None


@pytest.fixture
def predictions(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> list[tuple[str, str]]:
    """Replace the boundaries of `base_recipe.__init__` and return the (SOF, recipe name) pairs it predicts for."""
    predicted: list[tuple[str, str]] = []

    def predict_product_path(sof: str, recipeName: str, *_: object, **__: object) -> tuple[str, str]:
        predicted.append((Path(sof).name, recipeName))
        return str(tmp_path / "reduced" / "join.fits"), "2024-01-02"

    monkeypatch.setattr(commonutils, "data_organiser", IsolatedOrganiser)
    monkeypatch.setattr(toolkit, "predict_product_path", predict_product_path)
    monkeypatch.setattr(toolkit, "add_recipe_logger", lambda receivedLog, _: receivedLog)
    monkeypatch.setattr(toolkit, "get_calibrations_path", lambda **_: "calibrations")
    monkeypatch.setattr(toolkit, "utility_setup", lambda **_: (str(tmp_path / "qc"), str(tmp_path / "products")))
    return predicted


def _build(log: Any, tmp_path: Path) -> soxs_join:
    return soxs_join(
        log=log,
        settings={"workspace-root-dir": str(tmp_path), "instrument": "soxs"},
        inputFrames=str(tmp_path / f"{SOF_STEM}.sof"),
        command="soxspipe join sof/join.sof",
        turnOffMP=True,
    )


def test_the_stub_runs_the_recipe_constructor_as_the_soxs_join_recipe(
    log: Any, tmp_path: Path, predictions: list[tuple[str, str]]
) -> None:
    # ACT
    recipe = _build(log, tmp_path)

    # ASSERT
    assert isinstance(recipe, base_recipe)
    assert recipe.recipeName == "soxs-join"
    assert recipe.sofName == SOF_STEM
    assert predictions == [(f"{SOF_STEM}.sof", "soxs-join")]
    assert ("print", "\nRecipe Command: soxspipe join sof/join.sof") in log.messages


def test_the_stub_refuses_to_produce_a_product_until_the_join_is_built(
    log: Any, tmp_path: Path, predictions: list[tuple[str, str]]
) -> None:
    # ARRANGE
    recipe = _build(log, tmp_path)

    # ACT / ASSERT
    with pytest.raises(NotImplementedError, match="DY-2372"):
        recipe.produce_product()
