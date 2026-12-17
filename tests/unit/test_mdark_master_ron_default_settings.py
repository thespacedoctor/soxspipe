"""The SOXS ``soxs-mdark`` block ranges the NIR master dark read noise, per arm like every other recipe (DY-2691)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pytest
import yaml

from soxspipe.commonutils.settings_migration import migrate_session_settings, removed_settings
from tests.factories.shipped_settings import shipped_settings

pytestmark = pytest.mark.unit

RANGES_PATH = "soxs-mdark/qc-acceptable-ranges"
SHARED_RANGES = {"mdark-median": [-15, 50], "raw-ron": [0, 30], "detector-temp": [0, 50]}
# THE soxs-mdark RANGES OF EVERY WORKSPACE `soxspipe.yaml` BEFORE DY-2691: ONE RECIPE-LEVEL BLOCK FOR EVERY ARM
OLD_RECIPE_RANGES = {"mdark-median": [-15, 50], "raw-ron": [0, 30], "detector-temp": [0, 50]}


def _mdark_block() -> dict:
    return shipped_settings("soxs_default_settings.yaml")["soxs-mdark"]


def _old_form_settings() -> dict[str, Any]:
    settings = shipped_settings("soxs_default_settings.yaml")
    block = {key: value for key, value in settings["soxs-mdark"].items() if key not in ("vis", "nir")}
    block["qc-acceptable-ranges"] = dict(OLD_RECIPE_RANGES)
    settings["soxs-mdark"] = block
    return settings


def _write_yaml(path: Path, settings: dict[str, Any]) -> Path:
    path.write_text(yaml.safe_dump(settings))
    return path


def test_nir_master_dark_has_a_master_ron_range_beside_the_shared_ranges():
    # ACT
    ranges = _mdark_block()["nir"]["qc-acceptable-ranges"]

    # ASSERT
    assert ranges == {"master-ron": [0, 15], "hotpix-frac": [-1, 0.025], **SHARED_RANGES}


def test_vis_master_dark_keeps_the_shared_ranges_and_has_no_master_ron_range():
    # ACT
    ranges = _mdark_block()["vis"]["qc-acceptable-ranges"]

    # ASSERT
    assert ranges == SHARED_RANGES


def test_the_recipe_block_holds_no_qc_ranges_of_its_own():
    # ACT
    block = _mdark_block()

    # ASSERT
    assert "qc-acceptable-ranges" not in block


def test_the_registry_removes_the_recipe_level_ranges_of_an_old_workspace():
    # ACT
    removed = {item.path: item.ticket for item in removed_settings("soxs")}

    # ASSERT
    assert removed[RANGES_PATH] == "DY-2691"


def test_an_old_workspace_yaml_is_migrated_to_the_per_arm_ranges(log: Any, tmp_path: Path):
    # ARRANGE
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", _old_form_settings())

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    assert yaml.safe_load(yamlPath.read_text()) == shipped_settings("soxs_default_settings.yaml")


def test_an_edited_recipe_level_range_is_dropped_and_logged_with_its_ticket(log: Any, tmp_path: Path):
    # ARRANGE
    settings = _old_form_settings()
    settings["soxs-mdark"]["qc-acceptable-ranges"]["raw-ron"] = [0, 40]
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    migrated = yaml.safe_load(yamlPath.read_text())
    assert "qc-acceptable-ranges" not in migrated["soxs-mdark"]
    assert any(RANGES_PATH in message and "DY-2691" in message for _, message in log.messages)
