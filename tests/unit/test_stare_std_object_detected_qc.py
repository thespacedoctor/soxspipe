"""A stare standard with no detected object fails its QC; a stare science frame only warns (DY-2720).

The ``OBJECT DETECTED`` QC of the stare object check (DY-2446) is range-checked through the ``qc-acceptable-ranges`` of
every arm of ``soxs-stare-std``, in the SOXS and the X-Shooter default settings. ``soxs-stare`` holds no range for it.
"""

from __future__ import annotations

from typing import Any

import pandas as pd
import pytest

from soxspipe.commonutils.settings_migration import MISSING, apply_migration, removed_settings, superseded_defaults
from soxspipe.recipes import base_recipe
from tests.factories import StubInputFrames, noise_frame_pair
from tests.factories.shipped_settings import shipped_settings

pytestmark = pytest.mark.unit

QC_NAME = "OBJECT DETECTED"
RANGE_KEY = "object-detected"
STANDARD_RECIPE = "soxs-stare-std"
SCIENCE_RECIPE = "soxs-stare"
INSTRUMENT_ARMS = (
    ("soxs", "soxs_default_settings.yaml", "VIS"),
    ("soxs", "soxs_default_settings.yaml", "NIR"),
    ("xsh", "xsh_default_settings.yaml", "UVB"),
    ("xsh", "xsh_default_settings.yaml", "VIS"),
    ("xsh", "xsh_default_settings.yaml", "NIR"),
)


def _flag(instrument: str, settingsFile: str, arm: str, recipeName: str, objectDetected: int, log: Any) -> str:
    """Run `flag_poor_data` with the shipped recipe settings of one arm, and return the flag of the object QC."""
    recipe = base_recipe.__new__(base_recipe)
    recipe.log = log
    recipe.settings = shipped_settings(settingsFile)
    recipe.recipeName = recipeName
    recipe.arm = arm
    recipe.recipeSettings = recipe.get_recipe_settings()
    recipe.inst = instrument
    recipe.detectorTemp = 40.0
    recipe.cptemp = 11.2
    recipe.dateObs = "2026-07-05T05:26:29"
    recipe.inputFrames = StubInputFrames(noise_frame_pair())
    recipe.qc = pd.DataFrame(
        [{"soxspipe_recipe": recipeName, "qc_name": QC_NAME, "qc_value": objectDetected, "qc_order": None}]
    )

    recipe.flag_poor_data()

    return recipe.qc.set_index("qc_name")["qc_flag"][QC_NAME]


@pytest.mark.parametrize(("instrument", "settingsFile", "arm"), INSTRUMENT_ARMS)
def test_a_stare_standard_with_no_detected_object_fails(instrument: str, settingsFile: str, arm: str, log: Any) -> None:
    # ACT
    flag = _flag(instrument, settingsFile, arm, STANDARD_RECIPE, 0, log)

    # ASSERT
    assert flag == "fail"


@pytest.mark.parametrize(("instrument", "settingsFile", "arm"), INSTRUMENT_ARMS)
def test_a_stare_standard_with_a_detected_object_passes(instrument: str, settingsFile: str, arm: str, log: Any) -> None:
    # ACT
    flag = _flag(instrument, settingsFile, arm, STANDARD_RECIPE, 1, log)

    # ASSERT
    assert flag == "pass"


@pytest.mark.parametrize(("instrument", "settingsFile", "arm"), INSTRUMENT_ARMS)
def test_a_stare_science_frame_with_no_detected_object_still_passes(
    instrument: str, settingsFile: str, arm: str, log: Any
) -> None:
    # ACT
    flag = _flag(instrument, settingsFile, arm, SCIENCE_RECIPE, 0, log)

    # ASSERT
    assert flag == "pass"


@pytest.mark.parametrize(("instrument", "settingsFile", "arm"), INSTRUMENT_ARMS)
def test_a_workspace_without_the_range_gains_it_on_migration(instrument: str, settingsFile: str, arm: str) -> None:
    # ARRANGE
    defaults = shipped_settings(settingsFile)
    workspace = shipped_settings(settingsFile)
    armBlock = workspace[STANDARD_RECIPE][arm.lower()]
    del armBlock["qc-acceptable-ranges"][RANGE_KEY]
    # A WORKSPACE MADE BEFORE DY-2720 HAS NO RANGES BLOCK AT ALL WHERE THE RANGE IS THE BLOCK'S ONLY KEY
    if not armBlock["qc-acceptable-ranges"]:
        del armBlock["qc-acceptable-ranges"]

    # ACT
    result = apply_migration(workspace, defaults, superseded_defaults(instrument), removed_settings(instrument))

    # ASSERT
    migratedRanges = result.settings[STANDARD_RECIPE][arm.lower()]["qc-acceptable-ranges"]
    assert migratedRanges == defaults[STANDARD_RECIPE][arm.lower()]["qc-acceptable-ranges"]
    rangePath = f"{STANDARD_RECIPE}/{arm.lower()}/qc-acceptable-ranges/{RANGE_KEY}"
    addedPaths = [change.path for change in result.changes if change.kind == MISSING]
    assert any(rangePath.startswith(path) for path in addedPaths)
