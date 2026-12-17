"""A SOXS NIR master dark with too many hot pixels fails its QC (DY-2773).

A band of light in the raw darks is clipped as hot pixels, so the master dark masks whole orders.

The fractions are ones recorded for real NIR master darks: the good ones reach 0.0149 and the banded ones start at
0.0413.
"""

from __future__ import annotations

from typing import Any

import pandas as pd
import pytest

from soxspipe.recipes import base_recipe
from tests.factories import StubInputFrames, noise_frame_pair
from tests.factories.shipped_settings import shipped_settings

pytestmark = pytest.mark.unit


def _hotpix_flag(log: Any, *, arm: str, fraction: float) -> str:
    """The QC flag a SOXS master dark gets for this hot-pixel fraction under the shipped settings."""
    recipe = base_recipe.__new__(base_recipe)
    recipe.log = log
    recipe.recipeName = "soxs-mdark"
    recipe.dateObs = "2026-01-14T15:06:24"
    recipe.inputFrames = StubInputFrames(noise_frame_pair())
    recipe.qc = pd.DataFrame(
        [{"soxspipe_recipe": "soxs-mdark", "qc_name": "HOTPIX FRAC", "qc_value": fraction, "qc_order": None}]
    )
    recipe.inst = "soxs"
    recipe.detectorTemp = 40.0
    recipe.cptemp = 11.2
    recipe.recipeSettings = shipped_settings("soxs_default_settings.yaml")["soxs-mdark"][arm]
    recipe.flag_poor_data()
    return recipe.qc.set_index("qc_name")["qc_flag"]["HOTPIX FRAC"]


@pytest.mark.parametrize("fraction", [0.041336, 0.052049, 0.068700])
def test_a_banded_nir_master_dark_fails(log: Any, fraction: float) -> None:
    assert _hotpix_flag(log, arm="nir", fraction=fraction) == "fail"


@pytest.mark.parametrize("fraction", [0.0, 0.004700, 0.014856])
def test_a_good_nir_master_dark_passes(log: Any, fraction: float) -> None:
    assert _hotpix_flag(log, arm="nir", fraction=fraction) == "pass"


def test_the_vis_master_dark_has_no_hot_pixel_limit(log: Any) -> None:
    assert _hotpix_flag(log, arm="vis", fraction=0.5) == "pass"
