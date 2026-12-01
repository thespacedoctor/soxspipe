"""The shipped sky-fit knot settings of the stare recipes: SOXS VIS minimum (DY-1977), no starting grid (DY-2505)."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

import soxspipe

pytestmark = pytest.mark.unit

PACKAGE_DIR = Path(soxspipe.__file__).parent
REMOVED_KEY = "starting_points_per_knot"
MINIMUM_KEY = "min_points_per_knot"
# (FILE, RECIPE, ARM, MINIMUM POINTS PER KNOT)
CASES = [
    ("soxs_default_settings.yaml", "soxs-stare", "vis", 20),
    ("soxs_default_settings.yaml", "soxs-stare-std", "vis", 77),
    ("soxs_default_settings.yaml", "soxs-stare", "nir", 15),
    ("soxs_default_settings.yaml", "soxs-stare-std", "nir", 15),
    ("xsh_default_settings.yaml", "soxs-stare", "uvb", 11),
    ("xsh_default_settings.yaml", "soxs-stare", "vis", 11),
    ("xsh_default_settings.yaml", "soxs-stare", "nir", 9),
]


@pytest.mark.parametrize(("fileName", "recipe", "arm", "minimum"), CASES)
def test_each_stare_arm_ships_its_minimum_knot_spacing_and_no_starting_grid(
    fileName: str, recipe: str, arm: str, minimum: int
) -> None:
    settings = yaml.safe_load((PACKAGE_DIR / fileName).read_text())

    skySettings = settings[recipe][arm]["sky-subtraction"]

    assert skySettings[MINIMUM_KEY] == minimum
    assert REMOVED_KEY not in skySettings
