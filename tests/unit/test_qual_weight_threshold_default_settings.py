"""Every recipe that extracts a spectrum ships ``qual-weight-threshold``, and ``soxspipe prep`` adds it (DY-2741)."""

from __future__ import annotations

from copy import deepcopy
from pathlib import Path
from typing import Any

import pytest
import yaml

import soxspipe
from soxspipe.commonutils.horne_extraction import QUAL_WEIGHT_THRESHOLD_DEFAULT, QUAL_WEIGHT_THRESHOLD_SETTING
from soxspipe.commonutils.settings_migration import migrate_session_settings

pytestmark = pytest.mark.unit

RECIPES = ["soxs-stare", "soxs-stare-std", "soxs-nod", "soxs-nod-std", "soxs-offset"]


def _defaults(instrument: str) -> dict[str, Any]:
    path = Path(soxspipe.__file__).parent / f"{instrument}_default_settings.yaml"
    return yaml.safe_load(path.read_text())


@pytest.mark.parametrize("instrument", ["soxs", "xsh"])
@pytest.mark.parametrize("recipe", RECIPES)
def test_the_recipe_block_holds_the_default_threshold(instrument: str, recipe: str) -> None:
    # ACT AND ASSERT
    assert _defaults(instrument)[recipe][QUAL_WEIGHT_THRESHOLD_SETTING] == QUAL_WEIGHT_THRESHOLD_DEFAULT


def test_prep_adds_the_threshold_to_an_old_workspace_and_keeps_a_user_value(log: Any, tmp_path: Path) -> None:
    # ARRANGE: A WORKSPACE FROM BEFORE THE SETTING, BUT FOR ONE RECIPE WHERE THE USER CHOSE A VALUE
    settings = deepcopy(_defaults("soxs"))
    for recipe in RECIPES:
        del settings[recipe][QUAL_WEIGHT_THRESHOLD_SETTING]
    settings["soxs-nod"][QUAL_WEIGHT_THRESHOLD_SETTING] = 0.2
    yamlPath = tmp_path / "soxspipe.yaml"
    yamlPath.write_text(yaml.safe_dump(settings))

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    migrated = yaml.safe_load(yamlPath.read_text())
    values = {recipe: migrated[recipe][QUAL_WEIGHT_THRESHOLD_SETTING] for recipe in RECIPES}
    assert values == {recipe: 0.2 if recipe == "soxs-nod" else 0.05 for recipe in RECIPES}
