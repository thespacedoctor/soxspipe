"""Contract tests for the shared builder of recipes whose ``__init__`` has not run (DY-1672)."""

from __future__ import annotations

from typing import Any

import pandas as pd
import pytest

from soxspipe.recipes import base_recipe, soxs_mbias, soxs_nod, soxs_offset, soxs_stare
from tests.factories.bare_recipes import bare_recipe

pytestmark = pytest.mark.unit


def test_bare_recipe_does_not_run_init(log: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE
    def refuse(*_: object, **__: object) -> None:
        raise AssertionError("__init__ ran")

    monkeypatch.setattr(base_recipe, "__init__", refuse)
    monkeypatch.setattr(soxs_nod, "__init__", refuse)

    # ACT
    recipe = bare_recipe(soxs_nod, log)

    # ASSERT
    assert type(recipe) is soxs_nod
    assert recipe.log is log


def test_bare_recipe_sets_the_state_init_sets(log: Any) -> None:
    # ACT
    recipe = bare_recipe(soxs_mbias, log)

    # ASSERT
    expectedQc, expectedProducts = recipe._empty_qc_and_product_tables(pd)
    assert list(recipe.qc.columns) == list(expectedQc.columns)
    assert list(recipe.products.columns) == list(expectedProducts.columns)
    assert recipe.qc.empty and recipe.products.empty
    assert recipe.turnOffMP is True
    assert recipe.debug is False
    assert recipe.verbose is False
    assert recipe.productNameMarker == ""
    assert recipe.arm is None
    assert recipe.detectorParams is None
    assert recipe.dateObs is None
    assert recipe.conn is None
    assert recipe.status is None
    assert recipe.cosmicRayMasks == []
    assert recipe.cosmicRayProduct is None
    assert recipe.darkDetrendWarningIssued2 is False


def test_bare_recipe_applies_overrides_over_the_defaults(log: Any) -> None:
    # ARRANGE
    def keyword(name: str) -> str:
        return name

    # ACT
    recipe = bare_recipe(soxs_mbias, log, arm="NIR", turnOffMP=False, kw=keyword, recipeName="soxs-mbias")

    # ASSERT
    assert recipe.arm == "NIR"
    assert recipe.turnOffMP is False
    assert recipe.kw is keyword
    assert recipe.recipeName == "soxs-mbias"


@pytest.mark.parametrize("recipeClass", [soxs_nod, soxs_offset, soxs_stare])
def test_bare_science_recipe_carries_what_the_object_frame_readers_set(log: Any, recipeClass: type) -> None:
    # ACT
    recipe = bare_recipe(recipeClass, log)

    # ASSERT
    assert recipe.scienceHeaders == []
    assert recipe.masterHeaderFrame is False


def test_bare_stare_recipe_is_not_in_nod_mode(log: Any) -> None:
    # ACT
    recipe = bare_recipe(soxs_stare, log)

    # ASSERT
    assert recipe.reduceNodAsStare is False


def test_bare_calibration_recipe_has_no_science_reader_state(log: Any) -> None:
    # ACT
    recipe = bare_recipe(soxs_mbias, log)

    # ASSERT
    assert not hasattr(recipe, "scienceHeaders")
    assert not hasattr(recipe, "reduceNodAsStare")


def test_bare_recipes_share_no_mutable_state(log: Any) -> None:
    # ACT
    first = bare_recipe(soxs_nod, log)
    second = bare_recipe(soxs_nod, log)

    # ASSERT
    assert first.qc is not second.qc
    assert first.products is not second.products
    assert first.cosmicRayMasks is not second.cosmicRayMasks
    assert first.scienceHeaders is not second.scienceHeaders
