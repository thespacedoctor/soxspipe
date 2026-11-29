"""Only the SOXS NIR spatial solution ships wavelength ramps, and they are the ones of the DY-2473 report."""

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


def test_the_soxs_nir_spatial_solution_ships_the_ramps_of_the_report() -> None:
    # ARRANGE
    block = _settings("soxs_default_settings.yaml")["soxs-spat-solution"]["nir"]["wavelength-ramps"]

    # ACT
    ramps = read_ramp_settings(block)

    # ASSERT
    assert ramps == {13: order_end_ramp(1549.097, 0.040), 14: order_end_ramp(1436.499, 0.016)}


def test_the_soxs_vis_spatial_solution_ships_no_ramps() -> None:
    # ACT
    vis = _settings("soxs_default_settings.yaml")["soxs-spat-solution"]["vis"]

    # ASSERT
    assert "wavelength-ramps" not in vis


@pytest.mark.parametrize("recipe", ["soxs-disp-solution", "soxs-spat-solution"])
def test_the_x_shooter_default_settings_ship_no_ramps(recipe: str) -> None:
    # ACT
    settings = _settings("xsh_default_settings.yaml")[recipe]

    # ASSERT
    assert "wavelength-ramps" not in str(settings)


def test_an_older_workspace_settings_file_gets_the_ramps_from_the_migration() -> None:
    # ARRANGE
    defaults = _settings("soxs_default_settings.yaml")
    olderSettings = _settings("soxs_default_settings.yaml")
    del olderSettings["soxs-spat-solution"]["nir"]["wavelength-ramps"]

    # ACT
    result = apply_migration(olderSettings, defaults, superseded_defaults("soxs"))

    # ASSERT
    migrated = result.settings["soxs-spat-solution"]["nir"]["wavelength-ramps"]
    assert read_ramp_settings(migrated) == {13: order_end_ramp(1549.097, 0.040), 14: order_end_ramp(1436.499, 0.016)}
    assert [change.path for change in result.changes] == ["soxs-spat-solution/nir/wavelength-ramps"]
