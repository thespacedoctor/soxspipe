"""`prep` brings the `soxspipe.yaml` of an X-Shooter workspace up to the complete X-Shooter defaults (DY-2668)."""

from __future__ import annotations

import copy
from pathlib import Path
from typing import Any

import pytest
import yaml

from soxspipe.commonutils.settings_migration import MISSING, migrate_session_settings
from tests.factories.shipped_settings import shipped_settings

pytestmark = pytest.mark.unit

# THE SECTIONS AND TOP-LEVEL KEYS THAT THE X-SHOOTER DEFAULTS DID NOT HOLD BEFORE DY-2668
ADDED_SECTIONS = ("soxs-stare-std", "soxs-nod-std", "soxs-offset", "soxs-offset-std", "soxs-join", "order-join-levels")
ADDED_TOP_LEVEL_KEYS = ("PAE", "ignore-dflats", "ignore-dome-flats")
USER_SLIT_LENGTH = 33


def _workspace_yaml_before_dy2668(tmp_path: Path) -> Path:
    """Write the `soxspipe.yaml` of an X-Shooter workspace made before the defaults held every SOXS key."""
    settings = shipped_settings("xsh_default_settings.yaml")
    for key in (*ADDED_SECTIONS, *ADDED_TOP_LEVEL_KEYS):
        del settings[key]
    for arm in ("uvb", "vis", "nir"):
        del settings["soxs-stare"][arm]["lacosmic-sigma"]
        del settings["soxs-stare"][arm]["lacosmic-grow-pixels"]
    settings["soxs-stare"]["vis"]["horne-extraction-slit-length"] = USER_SLIT_LENGTH
    path = tmp_path / "soxspipe.yaml"
    path.write_text(yaml.safe_dump(settings, sort_keys=False, default_flow_style=None))
    return path


def test_an_xshooter_workspace_gets_the_added_sections_and_keys_at_their_defaults(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    yamlPath = _workspace_yaml_before_dy2668(tmp_path)
    defaults = shipped_settings("xsh_default_settings.yaml")

    # ACT
    result = migrate_session_settings(yamlPath, "xsh", log)

    # ASSERT
    migrated = yaml.safe_load(yamlPath.read_text())
    for key in (*ADDED_SECTIONS, *ADDED_TOP_LEVEL_KEYS):
        assert migrated[key] == defaults[key]
    assert migrated["soxs-stare"]["nir"]["lacosmic-sigma"] == defaults["soxs-stare"]["nir"]["lacosmic-sigma"]
    assert {change.kind for change in result.changes} == {MISSING}


def test_an_xshooter_workspace_keeps_the_value_the_user_chose(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    yamlPath = _workspace_yaml_before_dy2668(tmp_path)

    # ACT
    migrate_session_settings(yamlPath, "xsh", log)

    # ASSERT
    migrated = yaml.safe_load(yamlPath.read_text())
    assert migrated["soxs-stare"]["vis"]["horne-extraction-slit-length"] == USER_SLIT_LENGTH


def test_an_xshooter_workspace_that_the_defaults_already_describe_is_left_as_it_is(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    yamlPath = _workspace_yaml_before_dy2668(tmp_path)
    migrate_session_settings(yamlPath, "xsh", log)
    afterFirst = yamlPath.read_bytes()

    # ACT
    result = migrate_session_settings(yamlPath, "xsh", log)

    # ASSERT
    assert result.changes == ()
    assert yamlPath.read_bytes() == afterFirst


def test_a_null_default_is_added_as_null_and_not_skipped(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    yamlPath = _workspace_yaml_before_dy2668(tmp_path)

    # ACT
    migrate_session_settings(yamlPath, "xsh", log)

    # ASSERT
    migrated = yaml.safe_load(yamlPath.read_text())
    assert "reference-order" in migrated["order-join-levels"]["vis"]
    assert migrated["order-join-levels"]["vis"]["reference-order"] is None


def test_the_removed_knot_setting_is_still_deleted_from_an_xshooter_workspace(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    yamlPath = _workspace_yaml_before_dy2668(tmp_path)
    settings = yaml.safe_load(yamlPath.read_text())
    settings["soxs-stare"]["uvb"]["sky-subtraction"]["starting_points_per_knot"] = 5
    yamlPath.write_text(yaml.safe_dump(copy.deepcopy(settings), sort_keys=False, default_flow_style=None))

    # ACT
    migrate_session_settings(yamlPath, "xsh", log)

    # ASSERT
    migrated = yaml.safe_load(yamlPath.read_text())
    assert "starting_points_per_knot" not in migrated["soxs-stare"]["uvb"]["sky-subtraction"]
