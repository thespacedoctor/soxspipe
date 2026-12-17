"""One builder for a recipe whose ``__init__`` has not run, for tests that drive a single recipe method (DY-1672).

A test that builds a recipe with ``recipeClass.__new__(recipeClass)`` must set by hand every attribute the code under
test reads. When ``__init__`` or a frame reader starts to set a new attribute, every such double breaks (DY-1666).
``bare_recipe`` sets that state in one place: a new recipe attribute needs one edit, here.

Tests that must run the real ``__init__`` (the tier 3 constructor seam, DY-99) do not use this builder.
"""

from __future__ import annotations

from typing import Any

import pandas as pd

from soxspipe.recipes import soxs_nod, soxs_offset, soxs_stare

# THE SCIENCE RECIPES: THEIR OBJECT-FRAME READERS SET `scienceHeaders`, AND THEIR READERS OR STACKING SET
# `masterHeaderFrame`
SCIENCE_RECIPES = (soxs_nod, soxs_offset, soxs_stare)


def _init_state(recipe: Any) -> dict[str, Any]:
    """Return the state `base_recipe.__init__` sets that needs no settings file, workspace or database."""
    qc, products = recipe._empty_qc_and_product_tables(pd)
    return {
        "verbose": False,
        "debug": False,
        # `__init__` DEFAULTS TO MULTIPROCESSING; A TEST RECIPE RUNS SERIALLY AND OPENS NO SESSION DATABASE
        "turnOffMP": True,
        "productNameMarker": "",
        "arm": None,
        "detectorParams": None,
        "dateObs": None,
        "conn": None,
        "status": None,
        # NO SESSION, AND FOLDERS THAT DO NOT EXIST, SO A LOOK FOR AN OLD PRODUCT FINDS NOTHING. A TEST THAT READS OR
        # WRITES FILES SETS ITS OWN
        "currentSession": None,
        "workspaceRootPath": "no-workspace",
        "productDir": "no-workspace/reduced",
        "qc": qc,
        "products": products,
        "cosmicRayMasks": [],
        "cosmicRayProduct": None,
        "darkDetrendWarningIssued2": False,
    }


def _reader_state(recipe: Any) -> dict[str, Any]:
    """Return the state the subclass `__init__` and the object-frame readers set before any frame is read."""
    state: dict[str, Any] = {}
    if isinstance(recipe, SCIENCE_RECIPES):
        state.update(scienceHeaders=[], masterHeaderFrame=False)
    if isinstance(recipe, soxs_stare):
        state["reduceNodAsStare"] = False
    return state


def bare_recipe[RecipeT](recipeClass: type[RecipeT], log: Any, **attributes: Any) -> RecipeT:
    """Return a ``recipeClass`` whose ``__init__`` has not run, holding ``__init__``'s state and ``attributes``.

    **Key Arguments:**

    - ``recipeClass`` -- the recipe class to build
    - ``log`` -- the logger the recipe writes to
    - ``attributes`` -- attributes to set after the defaults; each one replaces the default of the same name
    """
    recipe = recipeClass.__new__(recipeClass)
    state = {"log": log, **_init_state(recipe), **_reader_state(recipe), **attributes}
    for name, value in state.items():
        setattr(recipe, name, value)
    return recipe
