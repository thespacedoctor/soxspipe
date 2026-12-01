"""Only the SOXS NIR spatial solution ships wavelength ramps: the DY-2473 ramps with the slopes refitted in DY-2503."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

import soxspipe
from soxspipe.commonutils.settings_migration import apply_migration, superseded_defaults
from soxspipe.commonutils.wavelength_ramp import order_end_ramp, read_ramp_settings

pytestmark = pytest.mark.unit

PACKAGE_DIR = Path(soxspipe.__file__).parent


def _settings(fileName: str) -> dict:
    return yaml.safe_load((PACKAGE_DIR / fileName).read_text())


def test_the_soxs_nir_spatial_solution_ships_the_refitted_ramps() -> None:
    # ARRANGE
    block = _settings("soxs_default_settings.yaml")["soxs-spat-solution"]["nir"]["wavelength-ramps"]
    assert block["apply"] is True

    # ACT
    ramps = read_ramp_settings(block)

    # ASSERT
    assert ramps == {13: order_end_ramp(1549.097, 0.010), 14: order_end_ramp(1436.499, 0.002)}


def test_the_soxs_vis_spatial_solution_ships_no_ramps() -> None:
    # ACT
    vis = _settings("soxs_default_settings.yaml")["soxs-spat-solution"]["vis"]

    # ASSERT
    assert "wavelength-ramps" not in vis


@pytest.mark.parametrize("recipe", ["soxs-disp-solution", "soxs-spat-solution"])
def test_the_x_shooter_default_settings_ship_no_ramps(recipe: str) -> None:
    # ARRANGE
    settings = _settings("xsh_default_settings.yaml")[recipe]
    blocks = [settings, *(settings[arm] for arm in ("uvb", "vis", "nir") if arm in settings)]

    # ACT
    found = ["wavelength-ramps" in block for block in blocks]

    # ASSERT
    assert not any(found)


def test_an_older_workspace_settings_file_gets_the_ramps_from_the_migration() -> None:
    # ARRANGE
    defaults = _settings("soxs_default_settings.yaml")
    olderSettings = _settings("soxs_default_settings.yaml")
    del olderSettings["soxs-spat-solution"]["nir"]["wavelength-ramps"]

    # ACT
    result = apply_migration(olderSettings, defaults, superseded_defaults("soxs"))

    # ASSERT
    migrated = result.settings["soxs-spat-solution"]["nir"]["wavelength-ramps"]
    assert read_ramp_settings(migrated) == {13: order_end_ramp(1549.097, 0.010), 14: order_end_ramp(1436.499, 0.002)}
    assert [change.path for change in result.changes] == ["soxs-spat-solution/nir/wavelength-ramps"]


def test_a_user_who_switched_the_ramps_off_keeps_them_off_after_the_migration() -> None:
    # ARRANGE
    defaults = _settings("soxs_default_settings.yaml")
    userSettings = _settings("soxs_default_settings.yaml")
    userSettings["soxs-spat-solution"]["nir"]["wavelength-ramps"] = {"apply": False}

    # ACT
    result = apply_migration(userSettings, defaults, superseded_defaults("soxs"))

    # ASSERT
    migrated = result.settings["soxs-spat-solution"]["nir"]["wavelength-ramps"]
    assert migrated["apply"] is False
    assert read_ramp_settings(migrated) == {}


def test_the_migration_cannot_switch_the_ramps_back_on_when_the_user_removed_an_order_too() -> None:
    # ARRANGE
    defaults = _settings("soxs_default_settings.yaml")
    userSettings = _settings("soxs_default_settings.yaml")
    userSettings["soxs-spat-solution"]["nir"]["wavelength-ramps"] = {
        "apply": False,
        "orders": {13: {"joint-nm": 1549.097, "slope-angstrom-per-nm": 0.040}},
    }

    # ACT
    result = apply_migration(userSettings, defaults, superseded_defaults("soxs"))

    # ASSERT
    migrated = result.settings["soxs-spat-solution"]["nir"]["wavelength-ramps"]
    assert sorted(migrated["orders"]) == [13, 14]
    assert read_ramp_settings(migrated) == {}
