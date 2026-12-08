"""`base_recipe._locate_dispersion_image` finds the DISP_IMAGE product of an arm in the SOF (DY-2587).

Stare, nod and offset each held a copy of this lookup. The helper returns the path of the first matching frame and
raises the `IndexError` that the copies raised when the SOF has none: the recipes check the SOF before they reach it,
so the error never shows to a user and its text is not part of a contract.
"""

from __future__ import annotations

from typing import Any

import pytest

from soxspipe.recipes import base_recipe

pytestmark = pytest.mark.unit

PRO_CATG_KEYWORD = "ESO PRO CATG"


class _sof_frames:
    """The slice of the SOF collection the lookup reads: `filter` then `files_filtered`."""

    def __init__(self, framesByCategory: dict[str, list[str]], matched: list[str] | None = None) -> None:
        self._framesByCategory = framesByCategory
        self._matched = matched or []

    def filter(self, **criteria: str) -> _sof_frames:
        category = criteria[PRO_CATG_KEYWORD]
        return _sof_frames(self._framesByCategory, self._framesByCategory.get(category, []))

    def files_filtered(self, include_path: bool = False) -> list[str]:
        return list(self._matched)


def _recipe(log: Any, framesByCategory: dict[str, list[str]]) -> base_recipe:
    """Build a base recipe with only the attributes the lookup reads."""
    recipe = base_recipe.__new__(base_recipe)
    recipe.log = log
    recipe.inputFrames = _sof_frames(framesByCategory)
    return recipe


def _kw(name: str) -> str:
    """Return the header keyword for the PRO_CATG alias, as the keyword lookup does."""
    assert name == "PRO_CATG"
    return PRO_CATG_KEYWORD


def test_returns_the_path_of_the_dispersion_image_of_the_arm(log: Any) -> None:
    # ARRANGE
    recipe = _recipe(
        log, {"DISP_IMAGE_VIS": ["/sof/map_VIS_DISP_IMAGE.fits"], "DISP_IMAGE_NIR": ["/sof/map_NIR_DISP_IMAGE.fits"]}
    )

    # ACT
    found = recipe._locate_dispersion_image(_kw, "VIS")

    # ASSERT
    assert found == "/sof/map_VIS_DISP_IMAGE.fits"


def test_returns_the_first_dispersion_image_when_the_sof_names_several(log: Any) -> None:
    # ARRANGE
    recipe = _recipe(log, {"DISP_IMAGE_VIS": ["/sof/first.fits", "/sof/second.fits"]})

    # ACT
    found = recipe._locate_dispersion_image(_kw, "VIS")

    # ASSERT
    assert found == "/sof/first.fits"


def test_raises_index_error_when_the_sof_has_no_dispersion_image_for_the_arm(log: Any) -> None:
    # ARRANGE: A SOF WITH A DISPERSION IMAGE FOR ANOTHER ARM ONLY
    recipe = _recipe(log, {"DISP_IMAGE_NIR": ["/sof/map_NIR_DISP_IMAGE.fits"]})

    # ACT / ASSERT
    with pytest.raises(IndexError):
        recipe._locate_dispersion_image(_kw, "VIS")
