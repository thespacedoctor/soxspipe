"""The SOXS ``soxs-mdark`` block ranges the NIR master dark read noise (DY-2691)."""

from __future__ import annotations

import pytest

from tests.factories.shipped_settings import shipped_settings

pytestmark = pytest.mark.unit


def _mdark_block() -> dict:
    return shipped_settings("soxs_default_settings.yaml")["soxs-mdark"]


def test_nir_master_dark_has_a_master_ron_range():
    # ACT
    ranges = _mdark_block()["nir"]["qc-acceptable-ranges"]

    # ASSERT
    assert ranges["master-ron"] == [0, 15]


def test_nir_ranges_keep_every_range_the_recipe_block_sets():
    # THE ARM BLOCK REPLACES THE RECIPE BLOCK'S `qc-acceptable-ranges` WHOLE, SO IT MUST REPEAT THEM
    # ARRANGE
    block = _mdark_block()
    recipeRanges = block["qc-acceptable-ranges"]

    # ACT
    nirRanges = block["nir"]["qc-acceptable-ranges"]

    # ASSERT
    assert {name: nirRanges[name] for name in recipeRanges} == recipeRanges


def test_uvb_and_vis_master_dark_have_no_master_ron_range():
    # ACT
    ranges = _mdark_block()["qc-acceptable-ranges"]

    # ASSERT
    assert "master-ron" not in ranges
