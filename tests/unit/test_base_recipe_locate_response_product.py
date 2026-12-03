"""`base_recipe._locate_response_product` finds the RESP product in the SOF and checks its basis (DY-1722).

Stare, nod and offset each held a copy of this lookup. The helper returns the response path, or False when the SOF
has no RESP product for the arm, and refuses a product of an old basis with the message of `require_response_basis`.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pytest

from soxspipe.commonutils.response_basis import RESPONSE_BASIS_KEYWORD, require_response_basis
from soxspipe.recipes import base_recipe
from tests.factories import response_product_fits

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


def test_returns_false_when_the_sof_has_no_response_for_the_arm(log: Any, tmp_path: Path) -> None:
    # ARRANGE: A SOF WITH A RESPONSE FOR ANOTHER ARM ONLY
    recipe = _recipe(log, {"RESP_TAB_NIR": [str(response_product_fits(tmp_path / "RESP_TAB_NIR.fits"))]})

    # ACT
    found = recipe._locate_response_product(_kw, "VIS")

    # ASSERT
    assert found is False


def test_returns_the_path_of_a_current_basis_response(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    responsePath = response_product_fits(tmp_path / "RESP_TAB_VIS.fits")
    recipe = _recipe(log, {"RESP_TAB_VIS": [str(responsePath)]})

    # ACT
    found = recipe._locate_response_product(_kw, "VIS")

    # ASSERT
    assert found == str(responsePath)


@pytest.mark.parametrize("basis", [None, "PER_BINNED_PIXEL"])
def test_raises_the_basis_error_for_an_old_basis_response(log: Any, tmp_path: Path, basis: str | None) -> None:
    # ARRANGE
    responsePath = response_product_fits(tmp_path / "RESP_TAB_VIS.fits", basis=basis)
    recipe = _recipe(log, {"RESP_TAB_VIS": [str(responsePath)]})
    header = {} if basis is None else {RESPONSE_BASIS_KEYWORD: basis}
    with pytest.raises(ValueError) as expected:
        require_response_basis(header, str(responsePath))

    # ACT
    with pytest.raises(ValueError) as caught:
        recipe._locate_response_product(_kw, "VIS")

    # ASSERT
    assert str(caught.value) == str(expected.value)
