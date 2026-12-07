"""Each X-Shooter standard and offset settings section copies its X-Shooter science section (DY-2668)."""

from __future__ import annotations

import pytest

from tests.factories.shipped_settings import shipped_settings
from tests.unit.test_xsh_settings_parity import flatten

pytestmark = pytest.mark.unit

# SECTION -> THE X-SHOOTER SECTION IT COPIES
COPIED_SECTIONS = {
    "soxs-stare-std": "soxs-stare",
    "soxs-nod-std": "soxs-nod",
    "soxs-offset": "soxs-nod",
    "soxs-offset-std": "soxs-offset",
}
# THE KEYS THAT ONLY A STANDARD OR OFFSET SECTION HOLDS, AND THEIR X-SHOOTER VALUE
STANDARD_ONLY_KEYS = {"slit-end-margin-arcsec": None}


@pytest.mark.parametrize(("section", "science"), COPIED_SECTIONS.items())
def test_every_key_a_section_shares_with_its_science_section_has_the_same_value(section: str, science: str) -> None:
    # ARRANGE
    xsh = shipped_settings("xsh_default_settings.yaml")
    copy, original = flatten(xsh[section]), flatten(xsh[science])

    # ACT
    different = sorted(".".join(path) for path in copy.keys() & original.keys() if copy[path] != original[path])

    # ASSERT
    assert different == []


@pytest.mark.parametrize("section", ["soxs-stare-std", "soxs-nod-std"])
def test_the_standard_only_key_is_off_for_every_arm_of_a_standard_section(section: str) -> None:
    # ARRANGE
    xsh = shipped_settings("xsh_default_settings.yaml")
    values = flatten(xsh[section])

    # ACT
    found = {path: value for path, value in values.items() if len(path) == 2 and path[1] in STANDARD_ONLY_KEYS}

    # ASSERT
    assert sorted(found) == sorted((arm, key) for arm in ("uvb", "vis", "nir") for key in STANDARD_ONLY_KEYS)
    assert all(value == STANDARD_ONLY_KEYS[path[1]] for path, value in found.items())
