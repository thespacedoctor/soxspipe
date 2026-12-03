"""The SOXS NIR response masks 810-835 nm, both SOXS arms guard their ends, and old workspaces migrate (DY-2609)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pytest
import yaml

import soxspipe
from soxspipe.commonutils.settings_migration import migrate_session_settings, superseded_defaults

pytestmark = pytest.mark.unit

PACKAGE_DIR = Path(soxspipe.__file__).parent
NIR_TELLURIC_OLD = [[890, 980], [1095, 1175], [1305, 1500], [1780, 1975], [1995, 2028]]
NIR_TELLURIC_NEW = [[810, 835], *NIR_TELLURIC_OLD]


def _soxs_defaults() -> dict[str, Any]:
    return yaml.safe_load((PACKAGE_DIR / "soxs_default_settings.yaml").read_text())


def test_the_nir_response_masks_the_810_to_835_nm_band_like_the_vis_response() -> None:
    # ARRANGE
    response = _soxs_defaults()["soxs-response"]

    # ACT
    nirRegions = response["nir"]["telluric_regions"]

    # ASSERT
    assert nirRegions == NIR_TELLURIC_NEW
    assert [810, 835] in response["vis"]["telluric_regions"]


@pytest.mark.parametrize("arm", ["vis", "nir"])
def test_the_arm_end_guard_is_on_for_both_soxs_arms(arm: str) -> None:
    # ACT
    minRunBins = _soxs_defaults()["soxs-response"][arm]["arm_end_min_run_bins"]

    # ASSERT
    assert minRunBins == 2


def test_the_registry_supersedes_the_old_nir_telluric_regions() -> None:
    # ACT
    chain = [
        (item.old, item.new, item.ticket)
        for item in superseded_defaults("soxs")
        if item.path == "soxs-response/nir/telluric_regions"
    ]

    # ASSERT
    assert chain == [(NIR_TELLURIC_OLD, NIR_TELLURIC_NEW, "DY-2609")]


def test_an_old_workspace_gets_the_new_nir_regions_and_the_guard_and_a_user_list_stays(
    log: Any, tmp_path: Path
) -> None:
    # ARRANGE: TWO WORKSPACES WRITTEN BEFORE DY-2609, ONE WITH THE OLD DEFAULT AND ONE WITH A LIST THE USER CHOSE
    userRegions = [[890, 990], [1095, 1175]]
    paths = {}
    for label, regions in (("old", NIR_TELLURIC_OLD), ("user", userRegions)):
        settings = _soxs_defaults()
        settings["soxs-response"]["nir"]["telluric_regions"] = regions
        for arm in ("vis", "nir"):
            del settings["soxs-response"][arm]["arm_end_min_run_bins"]
        paths[label] = tmp_path / f"{label}.yaml"
        paths[label].write_text(yaml.safe_dump(settings, sort_keys=False, default_flow_style=None))

    # ACT
    for path in paths.values():
        migrate_session_settings(path, "soxs", log)

    # ASSERT
    migrated = {label: yaml.safe_load(path.read_text())["soxs-response"] for label, path in paths.items()}
    assert migrated["old"]["nir"]["telluric_regions"] == NIR_TELLURIC_NEW
    assert migrated["user"]["nir"]["telluric_regions"] == userRegions
    assert all(block[arm]["arm_end_min_run_bins"] == 2 for block in migrated.values() for arm in ("vis", "nir"))
