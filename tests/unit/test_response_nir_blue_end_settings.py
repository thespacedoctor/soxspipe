"""The SOXS NIR response masks 810-835 nm with a 0.1 smoothing penalty, guards both arm ends, and migrates (DY-2609)."""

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
NIR_PENALTY_OLD = 1
NIR_PENALTY_NEW = 0.1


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


def test_the_soxs_nir_smoothing_penalty_is_lowered_to_follow_the_steep_blue_end() -> None:
    # ACT
    penalty = _soxs_defaults()["soxs-response"]["nir"]["smoothing_penalty"]

    # ASSERT
    assert penalty == NIR_PENALTY_NEW


def test_the_registry_supersedes_the_old_nir_smoothing_penalty() -> None:
    # ACT
    chain = [
        (item.old, item.new, item.ticket)
        for item in superseded_defaults("soxs")
        if item.path == "soxs-response/nir/smoothing_penalty"
    ]

    # ASSERT
    assert chain == [(NIR_PENALTY_OLD, NIR_PENALTY_NEW, "DY-2609")]


@pytest.mark.parametrize(("stored", "expected"), [(NIR_PENALTY_OLD, NIR_PENALTY_NEW), (2.0, 2.0)])
def test_an_old_workspace_gets_the_new_nir_penalty_and_a_user_value_stays(
    log: Any, tmp_path: Path, stored: float, expected: float
) -> None:
    # ARRANGE
    settings = _soxs_defaults()
    settings["soxs-response"]["nir"]["smoothing_penalty"] = stored
    path = tmp_path / "soxspipe.yaml"
    path.write_text(yaml.safe_dump(settings, sort_keys=False, default_flow_style=None))

    # ACT
    migrate_session_settings(path, "soxs", log)

    # ASSERT
    assert yaml.safe_load(path.read_text())["soxs-response"]["nir"]["smoothing_penalty"] == expected
