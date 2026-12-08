"""Stare, nod and offset find their DISP_IMAGE product through `base_recipe._locate_dispersion_image` (DY-2587).

Each test builds the recipe through its real constructor (the seams of the characterization tests), swaps in a SOF
collection that routes the calibration products, and runs the recipe's own lookup method. A SOF without a dispersion
map image makes the stare, nod and offset lookups raise `IndexError`, as the three copies did.
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import Any

import pytest

from soxspipe.recipes.base_recipe import base_recipe
from tests.factories.recipe_routes import RouteCollection
from tests.unit import test_soxs_nod_characterization as nod_seam
from tests.unit import test_soxs_offset_characterization as offset_seam
from tests.unit import test_soxs_stare_characterization as stare_seam

pytestmark = pytest.mark.unit


def _routes(recipe: Any, tmpPath: Path, categories: list[str]) -> RouteCollection:
    """Return a SOF collection that holds one file for each product category, keyed as the recipe's lookup asks."""
    proCatg = recipe.kw("PRO_CATG")
    return RouteCollection({frozenset({(proCatg, name)}): [str(tmpPath / f"{name}.fits")] for name in categories})


def _constructed_stare(log: Any, monkeypatch: pytest.MonkeyPatch, tmpPath: Path) -> Any:
    recipe, _ = stare_seam._construct(log, monkeypatch, tmpPath, inventory=stare_seam.FrameInventory(), calls=[])
    return recipe


def _constructed_nod(log: Any, monkeypatch: pytest.MonkeyPatch, tmpPath: Path) -> Any:
    return nod_seam._construct(log, monkeypatch, tmpPath, calls=[])[0]


def _constructed_offset(log: Any, monkeypatch: pytest.MonkeyPatch, tmpPath: Path) -> Any:
    return offset_seam._construct(log, monkeypatch, tmpPath, calls=[])[0]


def _stare_lookup(recipe: Any) -> str:
    """Run the stare lookup and return the dispersion map image path it found."""
    return recipe._locate_calibration_tables(recipe.kw, "VIS")[2]


def _nod_lookup(recipe: Any) -> str:
    """Run the nod lookup and return the dispersion map image path it stored on the recipe."""
    recipe._read_nod_calibration_inputs(recipe.kw, "VIS")
    return recipe.twoDMap


def _offset_lookup(recipe: Any) -> str:
    """Run the offset lookup and return the dispersion map image path it stored on the recipe."""
    recipe._read_calibration_inputs(recipe.kw, "VIS")
    return recipe.twoDMap


def _record_helper_calls(monkeypatch: pytest.MonkeyPatch) -> list[str]:
    """Wrap the helper so each call records its arm, and return the list of arms."""
    asked: list[str] = []
    realHelper = base_recipe._locate_dispersion_image

    def recording_helper(self: base_recipe, kw: Callable[[str], str], arm: str) -> str:
        asked.append(arm)
        return realHelper(self, kw, arm)

    monkeypatch.setattr(base_recipe, "_locate_dispersion_image", recording_helper)
    return asked


RECIPES: list[tuple[str, Callable[..., Any], Callable[[Any], str]]] = [
    ("stare", _constructed_stare, _stare_lookup),
    ("nod", _constructed_nod, _nod_lookup),
    ("offset", _constructed_offset, _offset_lookup),
]
CALIBRATIONS = ["ORDER_TAB_VIS", "DISP_TAB_VIS"]


@pytest.mark.parametrize(("name", "construct", "lookup"), RECIPES, ids=[row[0] for row in RECIPES])
def test_the_recipe_finds_its_dispersion_image_through_the_base_recipe_helper(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    name: str,
    construct: Callable[..., Any],
    lookup: Callable[[Any], str],
) -> None:
    # ARRANGE
    recipe = construct(log, monkeypatch, tmp_path)
    recipe.inputFrames = _routes(recipe, tmp_path, [*CALIBRATIONS, "DISP_IMAGE_VIS", "DISP_IMAGE_NIR"])
    asked = _record_helper_calls(monkeypatch)

    # ACT
    found = lookup(recipe)

    # ASSERT
    assert asked == ["VIS"]
    assert found == str(tmp_path / "DISP_IMAGE_VIS.fits")


@pytest.mark.parametrize(("name", "construct", "lookup"), RECIPES, ids=[row[0] for row in RECIPES])
def test_the_recipe_raises_index_error_when_the_sof_has_no_dispersion_image_for_the_arm(
    log: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    name: str,
    construct: Callable[..., Any],
    lookup: Callable[[Any], str],
) -> None:
    # ARRANGE: A SOF WITH THE OTHER CALIBRATIONS AND A DISPERSION IMAGE FOR ANOTHER ARM ONLY
    recipe = construct(log, monkeypatch, tmp_path)
    recipe.inputFrames = _routes(recipe, tmp_path, [*CALIBRATIONS, "DISP_IMAGE_NIR"])
    asked = _record_helper_calls(monkeypatch)

    # ACT / ASSERT: THE ERROR COMES FROM THE HELPER, NOT FROM AN EARLIER LOOKUP
    with pytest.raises(IndexError, match="list index out of range"):
        lookup(recipe)
    assert asked == ["VIS"]
