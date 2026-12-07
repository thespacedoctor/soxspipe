"""Each X-Shooter standard and offset settings section copies its X-Shooter science section (DY-2668)."""

from __future__ import annotations

import pytest

from tests.factories.shipped_settings import flatten, shipped_settings
from tests.unit.test_xsh_settings_parity import COPIED_SECTIONS, SKIPPED_SECTION, SOXS_ONLY_ALLOWED, is_allowed

pytestmark = pytest.mark.unit

# THE KEYS THAT ONLY A STANDARD OR OFFSET SECTION HOLDS, AND THEIR X-SHOOTER VALUE
STANDARD_ONLY_KEYS = {"slit-end-margin-arcsec": None}


@pytest.mark.parametrize(("section", "science"), COPIED_SECTIONS.items())
def test_every_key_a_section_shares_with_its_science_section_has_the_same_value(section: str, science: str) -> None:
    # ARRANGE
    xsh = shipped_settings("xsh_default_settings.yaml")
    copiedSettings, sourceSettings = flatten(xsh[section]), flatten(xsh[science])

    # ACT
    different = sorted(
        ".".join(path)
        for path in copiedSettings.keys() & sourceSettings.keys()
        if copiedSettings[path] != sourceSettings[path]
    )

    # ASSERT
    assert different == []


def comparable_paths(section: str, settings: dict) -> set[tuple[str, ...]]:
    """Return the key paths of a section that the SOXS and X-Shooter files must share.

    The UVB arm (SOXS has none), the QC ranges and the allow-listed keys are left out.
    """
    return {
        path
        for path in flatten(settings[section])
        if path[0] != "uvb"
        and SKIPPED_SECTION not in path
        and not is_allowed(
            ".".join((section, *(part for part in path if part not in ("vis", "nir")))), SOXS_ONLY_ALLOWED
        )
    }


@pytest.mark.parametrize("section", COPIED_SECTIONS)
def test_a_copied_section_holds_exactly_the_soxs_keys_of_its_recipe(section: str) -> None:
    # ARRANGE
    soxs = shipped_settings("soxs_default_settings.yaml")
    xsh = shipped_settings("xsh_default_settings.yaml")

    # ACT
    soxsPaths, xshPaths = comparable_paths(section, soxs), comparable_paths(section, xsh)

    # ASSERT
    assert sorted(".".join(path) for path in xshPaths - soxsPaths) == []
    assert sorted(".".join(path) for path in soxsPaths - xshPaths) == []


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
