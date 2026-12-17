"""Contracts for migrating the `soxspipe.yaml` of an existing session to the current defaults (DY-2475)."""

from __future__ import annotations

import copy
import datetime
import os
import stat
from pathlib import Path
from typing import Any

import pytest
import yaml

from soxspipe.commonutils import settings_migration
from soxspipe.commonutils.settings_migration import (
    apply_migration,
    migrate_session_settings,
    removed_settings,
    superseded_defaults,
)
from soxspipe.commonutils.settings_migration import removed_setting as removal
from soxspipe.commonutils.settings_migration import superseded_default as entry
from tests.factories.shipped_settings import shipped_settings

pytestmark = pytest.mark.unit

SPECTRAL_DEG_PATH = "soxs-spat-solution/nir/order-deg"
JOIN_SCALE_WINDOWS_PATH = "soxs-join/scale-windows-nm"
OWN_CORRECTION_PATHS = [
    f"{recipe}/nir/sky-tuning/own-correction-orders"
    for recipe in ["soxs-stare", "soxs-stare-std", "soxs-nod", "soxs-nod-std", "soxs-offset"]
]
STARTING_KNOT_PATHS = {
    "soxs": [
        f"{recipe}/{arm}/sky-subtraction/starting_points_per_knot"
        for recipe in ["soxs-stare", "soxs-stare-std"]
        for arm in ["vis", "nir"]
    ],
    "xsh": [f"soxs-stare/{arm}/sky-subtraction/starting_points_per_knot" for arm in ["uvb", "vis", "nir"]],
}
RAMP_SLOPE_PATHS = {
    order: f"soxs-spat-solution/nir/wavelength-ramps/orders/{order}/slope-angstrom-per-nm" for order in (13, 14)
}
RAMP_JOINT_PATHS = {order: f"soxs-spat-solution/nir/wavelength-ramps/orders/{order}/joint-nm" for order in (13, 14)}
NIR_SSOL_DETECTION_PATH = "soxs-spat-solution/nir/pinhole-detection-thres-sigma"
# THE SLIT-END MARGIN OF THE FLUX STANDARDS, IN ARCSEC: VIS 1.2, NIR OFF (DY-2509)
SLIT_END_MARGIN_DEFAULTS = {
    f"{recipe}/{arm}/slit-end-margin-arcsec": margin
    for recipe in ["soxs-stare-std", "soxs-nod-std"]
    for arm, margin in [("vis", 1.2), ("nir", None)]
}


def _shipped_defaults(instrument: str) -> dict[str, Any]:
    return shipped_settings(f"{instrument}_default_settings.yaml")


def _key(node: dict[Any, Any], part: str) -> Any:
    # YAML READS `13:` AS THE INTEGER 13; THE REGISTRY PATHS OF THESE TESTS SPELL ORDER NUMBERS PLAINLY
    return int(part) if part not in node and part.isdigit() and int(part) in node else part


def _value_at(settings: dict[str, Any], path: str) -> Any:
    value: Any = settings
    for part in path.split("/"):
        value = value[_key(value, part)]
    return value


def _set_at(settings: dict[str, Any], path: str, value: Any) -> None:
    *parents, leaf = path.split("/")
    node = settings
    for part in parents:
        node = node[_key(node, part)]
    node[_key(node, leaf)] = value


def _delete_at(settings: dict[str, Any], path: str) -> None:
    *parents, leaf = path.split("/")
    node = settings
    for part in parents:
        node = node[part]
    del node[leaf]


def _write_yaml(path: Path, settings: dict[str, Any]) -> Path:
    path.write_text(yaml.safe_dump(settings, sort_keys=False, default_flow_style=None))
    return path


def _info_lines(log: Any) -> list[str]:
    return [message for level, message in log.messages if level == "info"]


def _print_lines(log: Any) -> list[str]:
    return [message for level, message in log.messages if level == "print"]


# THE PURE MIGRATION


def test_value_equal_to_an_old_default_becomes_the_new_default() -> None:
    # ARRANGE
    defaults = {"recipe": {"nir": {"order-deg": [5, 4]}}}
    settings = {"recipe": {"nir": {"order-deg": [4, 4]}}}
    registry = [entry("recipe/nir/order-deg", [4, 4], [5, 4], "DY-1989")]

    # ACT
    result = apply_migration(settings, defaults, registry)

    # ASSERT
    assert result.settings == {"recipe": {"nir": {"order-deg": [5, 4]}}}
    assert [(c.kind, c.path, c.old, c.new, c.ticket) for c in result.changes] == [
        ("superseded", "recipe/nir/order-deg", [4, 4], [5, 4], "DY-1989")
    ]


def test_value_under_an_integer_key_equal_to_an_old_default_becomes_the_new_default() -> None:
    # ARRANGE: YAML READS `13:` AS THE INTEGER 13, BUT A REGISTRY PATH IS TEXT
    defaults = {"recipe": {"orders": {13: {"slope": 0.010}}}}
    settings = {"recipe": {"orders": {13: {"slope": 0.040}, 14: {"slope": 0.040}}}}
    registry = [entry("recipe/orders/13/slope", 0.040, 0.010, "DY-2503")]

    # ACT
    result = apply_migration(settings, defaults, registry)

    # ASSERT
    assert result.settings == {"recipe": {"orders": {13: {"slope": 0.010}, 14: {"slope": 0.040}}}}
    assert [(c.kind, c.path, c.old, c.new) for c in result.changes] == [
        ("superseded", "recipe/orders/13/slope", 0.040, 0.010)
    ]


@pytest.mark.parametrize(
    ("registryPart", "settingsKey"),
    [("013", 13), ("1", True), ("²", 2)],
    ids=["leading-zero", "boolean-key", "unicode-digit"],
)
def test_a_path_part_names_an_integer_key_only_when_it_is_the_plain_spelling_of_that_integer(
    registryPart: str, settingsKey: Any
) -> None:
    # ARRANGE
    settings = {"recipe": {"orders": {settingsKey: {"slope": 0.040}}}}
    registry = [entry(f"recipe/orders/{registryPart}/slope", 0.040, 0.010, "DY-2503")]

    # ACT
    result = apply_migration(settings, {}, registry)

    # ASSERT
    assert result.settings == settings
    assert result.changes == ()


def test_a_text_key_is_matched_before_the_integer_key_of_the_same_number() -> None:
    # ARRANGE
    settings = {"recipe": {"orders": {"13": {"slope": 0.040}, 13: {"slope": 0.040}}}}
    registry = [entry("recipe/orders/13/slope", 0.040, 0.010, "DY-2503")]

    # ACT
    result = apply_migration(settings, {}, registry)

    # ASSERT
    assert result.settings == {"recipe": {"orders": {"13": {"slope": 0.010}, 13: {"slope": 0.040}}}}


def test_value_that_differs_from_the_old_and_new_defaults_is_not_changed() -> None:
    # ARRANGE
    defaults = {"recipe": {"order-deg": [5, 4]}}
    settings = {"recipe": {"order-deg": [3, 3]}}
    registry = [entry("recipe/order-deg", [4, 4], [5, 4], "DY-1989")]

    # ACT
    result = apply_migration(settings, defaults, registry)

    # ASSERT
    assert result.settings == settings
    assert result.changes == ()


def test_up_to_date_settings_give_no_changes() -> None:
    # ARRANGE
    defaults = {"recipe": {"order-deg": [5, 4]}, "flag": True}
    registry = [entry("recipe/order-deg", [4, 4], [5, 4], "DY-1989")]

    # ACT
    result = apply_migration(copy.deepcopy(defaults), defaults, registry)

    # ASSERT
    assert result.settings == defaults
    assert result.changes == ()


def test_registry_path_missing_from_the_settings_is_not_added_as_a_superseded_value() -> None:
    # ARRANGE: THE MISSING-KEY STEP ADDS IT AT THE CURRENT DEFAULT, NOT THE SUPERSEDED STEP
    defaults = {"recipe": {"order-deg": [5, 4]}}
    registry = [entry("recipe/order-deg", [4, 4], [5, 4], "DY-1989")]

    # ACT
    result = apply_migration({"recipe": {}}, defaults, registry)

    # ASSERT
    assert [c.kind for c in result.changes] == ["missing"]


def test_a_boolean_is_not_taken_for_the_integer_old_default() -> None:
    # ARRANGE
    defaults = {"limit": 5}
    registry = [entry("limit", 1, 5, "DY-1")]

    # ACT
    result = apply_migration({"limit": True}, defaults, registry)

    # ASSERT
    assert result.settings == {"limit": True}
    assert result.changes == ()


def test_a_chain_of_superseded_defaults_ends_at_the_latest_default() -> None:
    # ARRANGE
    defaults = {"limit": 9}
    registry = [entry("limit", 1, 5, "DY-1"), entry("limit", 5, 9, "DY-2")]

    # ACT
    result = apply_migration({"limit": 1}, defaults, registry)

    # ASSERT
    assert result.settings == {"limit": 9}
    assert [(c.old, c.new, c.ticket) for c in result.changes] == [(1, 5, "DY-1"), (5, 9, "DY-2")]


def test_missing_top_level_key_is_added_at_its_default() -> None:
    # ARRANGE
    defaults = {"keep": 1, "nir-max-detector-temp-k": 80}

    # ACT
    result = apply_migration({"keep": 1}, defaults, [])

    # ASSERT
    assert result.settings == defaults
    assert [(c.kind, c.path, c.old, c.new, c.ticket) for c in result.changes] == [
        ("missing", "nir-max-detector-temp-k", "missing", 80, None)
    ]


def test_missing_nested_key_is_added_beside_the_keys_that_are_present() -> None:
    # ARRANGE
    defaults = {"stare": {"nir": {"sky-tuning": {"clip-sigma": 3.0, "global-fit": True}}}}
    settings = {"stare": {"nir": {"sky-tuning": {"clip-sigma": 2.0}}}}

    # ACT
    result = apply_migration(settings, defaults, [])

    # ASSERT
    assert result.settings == {"stare": {"nir": {"sky-tuning": {"clip-sigma": 2.0, "global-fit": True}}}}
    assert [c.path for c in result.changes] == ["stare/nir/sky-tuning/global-fit"]


def test_missing_subtree_is_added_as_one_change() -> None:
    # ARRANGE
    defaults = {"stare": {"nir": {"sky-tuning": {"clip-sigma": 3.0, "global-fit": True}}}}

    # ACT
    result = apply_migration({"stare": {}}, defaults, [])

    # ASSERT
    assert result.settings == defaults
    assert [c.path for c in result.changes] == ["stare/nir"]


def test_key_the_defaults_no_longer_have_is_left_in_place() -> None:
    # ARRANGE
    defaults = {"stare": {"clip-sigma": 3.0}}
    settings = {"stare": {"clip-sigma": 3.0, "object_wing_gate_fraction": 0.1}}

    # ACT
    result = apply_migration(settings, defaults, [])

    # ASSERT
    assert result.settings == settings
    assert result.changes == ()


def test_migration_does_not_change_its_inputs_or_share_default_values() -> None:
    # ARRANGE
    defaults = {"stare": {"nir": {"orders": [1, 2]}}}
    settings: dict[str, Any] = {"stare": {}}
    registry = [entry("x", 1, 2, "DY-1")]

    # ACT
    result = apply_migration(settings, defaults, registry)
    result.settings["stare"]["nir"]["orders"].append(3)

    # ASSERT
    assert settings == {"stare": {}}
    assert defaults == {"stare": {"nir": {"orders": [1, 2]}}}


def test_a_value_that_is_not_a_mapping_where_the_defaults_have_one_is_left_alone_and_reported() -> None:
    # ARRANGE
    defaults = {"stare": {"clip-sigma": 3.0}}

    # ACT
    result = apply_migration({"stare": None}, defaults, [])

    # ASSERT
    assert result.settings == {"stare": None}
    assert result.changes == ()
    assert result.not_mappings == ("stare",)


def test_a_removed_setting_is_deleted_whatever_its_value() -> None:
    # ARRANGE
    settings = {"stare": {"knots": 150, "kept": 1}}
    defaults = {"stare": {"kept": 1}}

    # ACT
    result = apply_migration(settings, defaults, (), (removal("stare/knots", "DY-2505"),))

    # ASSERT
    assert result.settings == {"stare": {"kept": 1}}
    assert [(change.kind, change.path, change.old, change.ticket) for change in result.changes] == [
        ("removed", "stare/knots", 150, "DY-2505")
    ]
    assert settings == {"stare": {"knots": 150, "kept": 1}}


def test_a_removed_setting_that_the_settings_lack_gives_no_change() -> None:
    # ARRANGE
    settings = {"stare": {"kept": 1}}

    # ACT
    result = apply_migration(settings, {"stare": {"kept": 1}}, (), (removal("stare/knots", "DY-2505"),))

    # ASSERT
    assert result.changes == ()
    assert result.settings == {"stare": {"kept": 1}}


# THE REGISTRY


@pytest.mark.parametrize("instrument", ["soxs", "xsh"])
def test_every_registry_path_exists_in_the_current_defaults(instrument: str) -> None:
    # ARRANGE
    defaults = _shipped_defaults(instrument)

    # ACT
    registry = superseded_defaults(instrument)

    # ASSERT
    if not registry:
        pytest.skip(f"the {instrument} registry is empty, so there is no path to check")
    for item in registry:
        assert _value_at(defaults, item.path) is not None, item.path


@pytest.mark.parametrize("instrument", ["soxs", "xsh"])
def test_the_last_registry_value_of_each_path_is_the_current_default(instrument: str) -> None:
    # ARRANGE
    defaults = _shipped_defaults(instrument)
    registry = superseded_defaults(instrument)

    # ACT
    latest = {item.path: item.new for item in registry}

    # ASSERT
    if not latest:
        pytest.skip(f"the {instrument} registry is empty, so there is no value to check")
    for path, new in latest.items():
        assert _value_at(defaults, path) == new, path


def test_every_registry_entry_names_a_ticket_and_changes_the_value() -> None:
    # ACT
    registry = superseded_defaults("soxs")

    # ASSERT
    assert registry
    for item in registry:
        assert item.ticket.startswith("DY-"), item.path
        assert item.old != item.new, item.path


def test_the_soxs_registry_holds_the_p3215_values() -> None:
    # ACT
    registry = {item.path: (item.old, item.new) for item in superseded_defaults("soxs")}

    # ASSERT
    assert registry[SPECTRAL_DEG_PATH] == ([4, 4], [5, 4])
    assert registry["soxs-spat-solution/nir/wavelength-deg"] == ([5, 4], [6, 4])
    assert registry["soxs-mflat/nir/qc-acceptable-ranges/ordexp90"] == ([30000, 60000], [30000, 70000])
    assert registry["soxs-stare-std/vis/sky-subtraction/min_points_per_knot"] == (155, 77)


@pytest.mark.parametrize("path", OWN_CORRECTION_PATHS)
def test_the_soxs_registry_supersedes_the_own_correction_orders_default_of_orders_10_and_11(path: str) -> None:
    # ACT
    registry = {item.path: (item.old, item.new, item.ticket) for item in superseded_defaults("soxs")}

    # ASSERT
    assert registry[path] == ([10, 11], [10, 11, 12], "DY-2498")


def _registry_chain(path: str) -> list[tuple[Any, Any, str]]:
    """*the (old, new, ticket) entries of one registry path, in the order they are applied*"""
    return [(item.old, item.new, item.ticket) for item in superseded_defaults("soxs") if item.path == path]


def test_the_soxs_registry_chains_the_nir_detlines_frac_range_from_dy2207_to_dy2722() -> None:
    # ACT
    chain = _registry_chain("soxs-disp-solution/nir/qc-acceptable-ranges/detlines-frac")

    # ASSERT
    assert chain == [([0.9, 1.01], [0.85, 1.01], "DY-2207"), ([0.85, 1.01], [0.78, 1.01], "DY-2722")]


def test_the_soxs_registry_chains_the_ramp_slopes_of_orders_13_and_14_from_dy2473_to_dy2507() -> None:
    # ACT
    chains = {order: _registry_chain(RAMP_SLOPE_PATHS[order]) for order in (13, 14)}

    # ASSERT
    assert chains[13] == [(0.040, 0.010, "DY-2503"), (0.010, 0.009, "DY-2507")]
    assert chains[14] == [(0.016, 0.002, "DY-2503"), (0.002, -0.001, "DY-2507")]
    assert _value_at(_shipped_defaults("soxs"), RAMP_SLOPE_PATHS[13]) == 0.009
    assert _value_at(_shipped_defaults("soxs"), RAMP_SLOPE_PATHS[14]) == -0.001


def test_the_soxs_registry_moves_the_order_14_ramp_joint_to_xe_i_1438_496_nm_and_keeps_the_order_13_joint() -> None:
    # ACT
    chains = {order: _registry_chain(RAMP_JOINT_PATHS[order]) for order in (13, 14)}

    # ASSERT
    assert chains[13] == []
    assert chains[14] == [(1436.499, 1438.496, "DY-2507")]
    assert _value_at(_shipped_defaults("soxs"), RAMP_JOINT_PATHS[13]) == 1549.097
    assert _value_at(_shipped_defaults("soxs"), RAMP_JOINT_PATHS[14]) == 1438.496


def test_the_soxs_registry_lowers_the_nir_spatial_solution_detection_threshold_from_5_to_3_sigma() -> None:
    # ACT
    registry = {item.path: (item.old, item.new, item.ticket) for item in superseded_defaults("soxs")}

    # ASSERT
    assert registry[NIR_SSOL_DETECTION_PATH] == (5, 3, "DY-2507")
    assert _value_at(_shipped_defaults("soxs"), NIR_SSOL_DETECTION_PATH) == 3


@pytest.mark.parametrize("recipe", ["soxs-stare", "soxs-stare-std"])
def test_the_soxs_registry_chains_the_nir_overlap_margin_from_0_3_to_0_45_to_0_9_and_keeps_vis_at_0_45(
    recipe: str,
) -> None:
    # ARRANGE
    nirPath = f"{recipe}/nir/slit-illumination/overlap-margin-arcsec"
    visPath = f"{recipe}/vis/slit-illumination/overlap-margin-arcsec"

    # ACT
    nirChain = _registry_chain(nirPath)
    visChain = _registry_chain(visPath)

    # ASSERT
    assert nirChain == [(0.3, 0.45, "DY-1958"), (0.45, 0.9, "DY-2745")]
    assert visChain == [(0.3, 0.45, "DY-1958")]
    assert _value_at(_shipped_defaults("soxs"), nirPath) == 0.9
    assert _value_at(_shipped_defaults("soxs"), visPath) == 0.45


def test_the_xsh_registry_is_read_from_its_own_section_in_any_letter_case(monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE
    # THE PACKAGED XSH SECTION IS EMPTY TODAY, SO A REGISTRY WITH ONE ENTRY PER INSTRUMENT SHOWS WHICH SECTION IS READ
    registry = {
        "soxs": [{"path": "soxs/setting", "old": 1, "new": 2, "ticket": "DY-1"}],
        "xsh": [{"path": "xsh/setting", "old": 3, "new": 4, "ticket": "DY-2"}],
        "removed": {"soxs": [], "xsh": []},
    }
    monkeypatch.setattr(settings_migration, "_load_registry", lambda: registry)

    # ACT
    entries = superseded_defaults("xsh")

    # ASSERT
    assert entries == (entry("xsh/setting", 3, 4, "DY-2"),)
    assert superseded_defaults("XSH") == entries


def test_the_packaged_xsh_registry_may_be_empty() -> None:
    # ACT
    registry = superseded_defaults("xsh")

    # ASSERT
    assert isinstance(registry, tuple)


@pytest.mark.parametrize("instrument", ["soxs", "xsh"])
def test_no_removed_setting_is_in_the_current_defaults_or_the_superseded_registry(instrument: str) -> None:
    # ARRANGE
    defaults = _shipped_defaults(instrument)
    supersededPaths = {item.path for item in superseded_defaults(instrument)}

    # ACT
    removed = removed_settings(instrument)

    # ASSERT
    for item in removed:
        assert item.ticket.startswith("DY-"), item.path
        assert item.path not in supersededPaths, item.path
        with pytest.raises(KeyError):
            _value_at(defaults, item.path)


@pytest.mark.parametrize("instrument", ["soxs", "xsh"])
def test_starting_points_per_knot_is_removed_from_every_stare_arm(instrument: str) -> None:
    # ACT
    removed = {item.path: item.ticket for item in removed_settings(instrument)}

    # ASSERT
    assert {path: removed.get(path) for path in STARTING_KNOT_PATHS[instrument]} == dict.fromkeys(
        STARTING_KNOT_PATHS[instrument], "DY-2505"
    )


# THE FILE MIGRATION


def test_every_soxs_registry_entry_is_rewritten_in_a_yaml_file(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    registry = superseded_defaults("soxs")
    for item in registry:
        _set_at(settings, item.path, copy.deepcopy(item.old))
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    migrated = yaml.safe_load(yamlPath.read_text())
    assert migrated == _shipped_defaults("soxs")


def test_a_rewritten_value_is_logged_with_its_path_old_value_new_value_and_ticket(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    _set_at(settings, SPECTRAL_DEG_PATH, [4, 4])
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    logged = [line for line in _info_lines(log) if SPECTRAL_DEG_PATH in line]
    assert len(logged) == 1
    assert "[4, 4]" in logged[0]
    assert "[5, 4]" in logged[0]
    assert "DY-1989" in logged[0]


def test_a_missing_key_is_logged_as_missing_with_its_default(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    _delete_at(settings, "nir-max-detector-temp-k")
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    assert yaml.safe_load(yamlPath.read_text())["nir-max-detector-temp-k"] == 80
    logged = [line for line in _info_lines(log) if "nir-max-detector-temp-k" in line]
    assert len(logged) == 1
    assert "missing" in logged[0]
    assert "80" in logged[0]


TILT_PATHS = [path.replace("own-correction-orders", "own-tilt-min-order") for path in OWN_CORRECTION_PATHS]


def test_a_workspace_without_the_own_tilt_setting_gets_it_at_order_15(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    for path in TILT_PATHS:
        _delete_at(settings, path)
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    migrated = yaml.safe_load(yamlPath.read_text())
    assert [_value_at(migrated, path) for path in TILT_PATHS] == [15] * len(TILT_PATHS)


def test_an_own_tilt_setting_that_a_user_switched_off_stays_null(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    _set_at(settings, TILT_PATHS[0], None)
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    migrated = yaml.safe_load(yamlPath.read_text())
    assert _value_at(migrated, TILT_PATHS[0]) is None


def test_one_summary_line_gives_the_counts(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    _set_at(settings, SPECTRAL_DEG_PATH, [4, 4])
    _delete_at(settings, "nir-max-detector-temp-k")
    _delete_at(settings, "soxs-stare/measure-telluric-shift")
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    summary = _print_lines(log)
    assert len(summary) == 1
    assert "1 superseded" in summary[0]
    assert "2 missing" in summary[0]


def test_a_user_value_and_a_per_workspace_value_are_not_changed(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    _set_at(settings, SPECTRAL_DEG_PATH, [7, 7])
    _set_at(settings, "logging settings/handlers/file/filename", "/work/space/soxspipe.log")
    _delete_at(settings, "nir-max-detector-temp-k")
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    migrated = yaml.safe_load(yamlPath.read_text())
    assert _value_at(migrated, SPECTRAL_DEG_PATH) == [7, 7]
    assert _value_at(migrated, "logging settings/handlers/file/filename") == "/work/space/soxspipe.log"


def test_an_old_own_correction_orders_default_is_migrated_to_orders_10_to_12_and_a_user_list_stays(
    log: Any, tmp_path: Path
) -> None:
    # ARRANGE: THE STARE BLOCK HOLDS THE OLD DEFAULT, THE NOD BLOCK A LIST THE USER CHOSE
    settings = _shipped_defaults("soxs")
    _set_at(settings, "soxs-stare/nir/sky-tuning/own-correction-orders", [10, 11])
    _set_at(settings, "soxs-nod/nir/sky-tuning/own-correction-orders", [10])
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    migrated = yaml.safe_load(yamlPath.read_text())
    assert _value_at(migrated, "soxs-stare/nir/sky-tuning/own-correction-orders") == [10, 11, 12]
    assert _value_at(migrated, "soxs-nod/nir/sky-tuning/own-correction-orders") == [10]


def test_old_ramp_slopes_are_migrated_to_the_refit_slopes_and_a_user_slope_stays(log: Any, tmp_path: Path) -> None:
    # ARRANGE: ORDER 13 HOLDS THE DY-2473 SLOPE, ORDER 14 A SLOPE THE USER CHOSE
    settings = _shipped_defaults("soxs")
    _set_at(settings, RAMP_SLOPE_PATHS[13], 0.040)
    _set_at(settings, RAMP_SLOPE_PATHS[14], 0.030)
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT: THE DY-2473 SLOPE RUNS THROUGH THE DY-2503 VALUE TO THE DY-2507 VALUE
    migrated = yaml.safe_load(yamlPath.read_text())
    assert _value_at(migrated, RAMP_SLOPE_PATHS[13]) == 0.009
    assert _value_at(migrated, RAMP_SLOPE_PATHS[14]) == 0.030


def test_the_dy2503_ramps_are_migrated_to_the_dy2507_ramps_and_a_user_joint_stays(log: Any, tmp_path: Path) -> None:
    # ARRANGE: ONE SESSION HOLDS THE DY-2503 DEFAULTS, THE OTHER AN ORDER 14 JOINT THE USER CHOSE
    oldSettings = _shipped_defaults("soxs")
    _set_at(oldSettings, RAMP_SLOPE_PATHS[13], 0.010)
    _set_at(oldSettings, RAMP_SLOPE_PATHS[14], 0.002)
    _set_at(oldSettings, RAMP_JOINT_PATHS[14], 1436.499)
    oldPath = _write_yaml(tmp_path / "old.yaml", oldSettings)
    userSettings = _shipped_defaults("soxs")
    _set_at(userSettings, RAMP_JOINT_PATHS[14], 1440.0)
    userPath = _write_yaml(tmp_path / "user.yaml", userSettings)

    # ACT
    migrate_session_settings(oldPath, "soxs", log)
    migrate_session_settings(userPath, "soxs", log)

    # ASSERT
    old = yaml.safe_load(oldPath.read_text())
    assert _value_at(old, RAMP_SLOPE_PATHS[13]) == 0.009
    assert _value_at(old, RAMP_SLOPE_PATHS[14]) == -0.001
    assert _value_at(old, RAMP_JOINT_PATHS[14]) == 1438.496
    assert _value_at(old, RAMP_JOINT_PATHS[13]) == 1549.097
    assert _value_at(yaml.safe_load(userPath.read_text()), RAMP_JOINT_PATHS[14]) == 1440.0


def test_an_old_nir_spatial_solution_detection_threshold_is_migrated_and_a_user_threshold_stays(
    log: Any, tmp_path: Path
) -> None:
    # ARRANGE: ONE SESSION HOLDS THE OLD DEFAULT, THE OTHER A THRESHOLD THE USER CHOSE
    oldSettings = _shipped_defaults("soxs")
    _set_at(oldSettings, NIR_SSOL_DETECTION_PATH, 5)
    oldPath = _write_yaml(tmp_path / "old.yaml", oldSettings)
    userSettings = _shipped_defaults("soxs")
    _set_at(userSettings, NIR_SSOL_DETECTION_PATH, 4)
    userPath = _write_yaml(tmp_path / "user.yaml", userSettings)

    # ACT
    migrate_session_settings(oldPath, "soxs", log)
    migrate_session_settings(userPath, "soxs", log)

    # ASSERT
    assert _value_at(yaml.safe_load(oldPath.read_text()), NIR_SSOL_DETECTION_PATH) == 3
    assert _value_at(yaml.safe_load(userPath.read_text()), NIR_SSOL_DETECTION_PATH) == 4


def test_a_key_the_defaults_no_longer_have_stays_in_the_file(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    settings["soxs-nod"]["horne-extraction-profile-global-clipping-sigma"] = 25
    _delete_at(settings, "nir-max-detector-temp-k")
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    migrated = yaml.safe_load(yamlPath.read_text())
    assert migrated["soxs-nod"]["horne-extraction-profile-global-clipping-sigma"] == 25


def test_an_up_to_date_yaml_is_not_rewritten_and_logs_no_changes(log: Any, tmp_path: Path) -> None:
    # ARRANGE: A HAND-WRITTEN FILE WITH A COMMENT, SO A REWRITE WOULD SHOW AS A CHANGED FILE
    settings = _shipped_defaults("soxs")
    yamlPath = tmp_path / "soxspipe.yaml"
    yamlPath.write_text("# KEPT WHEN NOTHING CHANGES\n" + yaml.safe_dump(settings, sort_keys=False))
    before = yamlPath.read_bytes()
    modifiedBefore = yamlPath.stat().st_mtime_ns

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    assert yamlPath.read_bytes() == before
    assert yamlPath.stat().st_mtime_ns == modifiedBefore
    assert _info_lines(log) == []
    assert _print_lines(log) == []


def test_migrating_twice_changes_nothing_the_second_time(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    _set_at(settings, SPECTRAL_DEG_PATH, [4, 4])
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)
    migrate_session_settings(yamlPath, "soxs", log)
    afterFirst = yamlPath.read_bytes()
    log.messages.clear()

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    assert yamlPath.read_bytes() == afterFirst
    assert _info_lines(log) == []


def test_xshooter_missing_keys_are_added_from_the_xsh_defaults(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    defaults = _shipped_defaults("xsh")
    settings = copy.deepcopy(defaults)
    topKey = next(key for key, value in defaults.items() if not isinstance(value, dict))
    del settings[topKey]
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)

    # ACT
    migrate_session_settings(yamlPath, "xsh", log)

    # ASSERT
    assert yaml.safe_load(yamlPath.read_text()) == defaults
    assert any(topKey in line for line in _info_lines(log))


def test_the_instrument_name_of_the_data_organiser_selects_the_defaults(log: Any, tmp_path: Path) -> None:
    # ARRANGE: THE DATA ORGANISER NAMES THE INSTRUMENTS `SOXS` AND `XSH`
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", {"version": 1})

    # ACT
    migrate_session_settings(yamlPath, "XSH", log)

    # ASSERT
    expected = _shipped_defaults("xsh")
    _delete_at(expected, "logging settings/handlers/file/filename")
    assert yaml.safe_load(yamlPath.read_text()) == expected


def test_a_yaml_that_is_not_a_mapping_is_refused_and_left_alone(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    yamlPath = tmp_path / "soxspipe.yaml"
    yamlPath.write_text("- not\n- a mapping\n")

    # ACT
    with pytest.raises(ValueError, match="not a mapping"):
        migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    assert yamlPath.read_text() == "- not\n- a mapping\n"


def test_an_unknown_instrument_is_refused(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", {"version": 1})

    # ACT
    with pytest.raises(ValueError, match="instrument"):
        migrate_session_settings(yamlPath, "hubble", log)


def test_a_registry_path_whose_parent_is_missing_is_skipped() -> None:
    # ARRANGE
    registry = [entry("recipe/nir/order-deg", [4, 4], [5, 4], "DY-1989")]

    # ACT
    result = apply_migration({"recipe": {}}, {"recipe": {}}, registry)

    # ASSERT
    assert result.settings == {"recipe": {}}
    assert result.changes == ()


def test_a_failed_write_leaves_the_original_file_and_no_temporary_file(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    _delete_at(settings, "nir-max-detector-temp-k")
    sessionDir = tmp_path / "session"
    sessionDir.mkdir()
    yamlPath = _write_yaml(sessionDir / "soxspipe.yaml", settings)
    before = yamlPath.read_bytes()

    def failing_dump(*args: Any, **kwargs: Any) -> None:
        raise OSError("disk full")

    monkeypatch.setattr(yaml, "safe_dump", failing_dump)

    # ACT
    with pytest.raises(OSError, match="disk full"):
        migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    assert yamlPath.read_bytes() == before
    assert [path.name for path in sessionDir.iterdir()] == ["soxspipe.yaml"]


def test_a_value_that_is_not_a_mapping_where_the_defaults_have_one_is_logged_as_a_warning(
    log: Any, tmp_path: Path
) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    settings["soxs-mbias"] = None
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    warnings = [message for level, message in log.messages if level == "warning"]
    assert len(warnings) == 1
    assert "soxs-mbias" in warnings[0]
    assert yaml.safe_load(yamlPath.read_text())["soxs-mbias"] is None


def test_a_nested_xshooter_key_is_added_beside_the_keys_that_are_present(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    defaults = _shipped_defaults("xsh")
    settings = copy.deepcopy(defaults)
    path = "soxs-disp-solution/uvb/order-deg"
    expected = _value_at(defaults, path)
    _delete_at(settings, path)
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)

    # ACT
    migrate_session_settings(yamlPath, "xsh", log)

    # ASSERT
    migrated = yaml.safe_load(yamlPath.read_text())
    assert _value_at(migrated, path) == expected
    assert migrated == defaults
    assert [line for line in _info_lines(log) if path in line]


def test_a_missing_per_workspace_key_is_not_added(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    _delete_at(settings, "logging settings/handlers/file/filename")
    _delete_at(settings, "nir-max-detector-temp-k")
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    migrated = yaml.safe_load(yamlPath.read_text())
    assert "filename" not in migrated["logging settings"]["handlers"]["file"]
    assert migrated["nir-max-detector-temp-k"] == 80


def test_a_missing_per_workspace_key_is_not_added_inside_a_missing_subtree(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    del settings["logging settings"]
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    migrated = yaml.safe_load(yamlPath.read_text())
    assert "filename" not in migrated["logging settings"]["handlers"]["file"]
    assert "level" in migrated["logging settings"]["handlers"]["file"]


def test_an_up_to_date_yaml_logs_a_zero_count_summary_at_debug_level(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", _shipped_defaults("soxs"))

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    debugLines = [message for level, message in log.messages if level == "debug"]
    assert any("0 superseded, 0 missing and 0 removed" in line for line in debugLines)


def test_a_symlinked_yaml_stays_a_symlink_and_its_target_is_rewritten(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    _delete_at(settings, "nir-max-detector-temp-k")
    target = _write_yaml(tmp_path / "target.yaml", settings)
    link = tmp_path / "soxspipe.yaml"
    link.symlink_to(target)

    # ACT
    migrate_session_settings(link, "soxs", log)

    # ASSERT
    assert link.is_symlink()
    assert yaml.safe_load(target.read_text())["nir-max-detector-temp-k"] == 80


def test_a_yaml_with_non_ascii_text_keeps_it(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    settings["note"] = "Å and é"
    _delete_at(settings, "nir-max-detector-temp-k")
    yamlPath = tmp_path / "soxspipe.yaml"
    yamlPath.write_text(yaml.safe_dump(settings, sort_keys=False, allow_unicode=True), encoding="utf-8")

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    assert yaml.safe_load(yamlPath.read_text(encoding="utf-8"))["note"] == "Å and é"
    assert "Å".encode() in yamlPath.read_bytes()


def test_a_failed_replace_leaves_the_original_file_and_no_temporary_file(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    _delete_at(settings, "nir-max-detector-temp-k")
    sessionDir = tmp_path / "session"
    sessionDir.mkdir()
    yamlPath = _write_yaml(sessionDir / "soxspipe.yaml", settings)
    before = yamlPath.read_bytes()

    def failing_replace(*args: Any, **kwargs: Any) -> None:
        raise OSError("replace refused")

    monkeypatch.setattr(os, "replace", failing_replace)

    # ACT
    with pytest.raises(OSError, match="replace refused"):
        migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    assert yamlPath.read_bytes() == before
    assert [path.name for path in sessionDir.iterdir()] == ["soxspipe.yaml"]


def test_the_permission_bits_of_the_yaml_survive_the_rewrite(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    _delete_at(settings, "nir-max-detector-temp-k")
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)
    yamlPath.chmod(0o640)

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    assert stat.S_IMODE(yamlPath.stat().st_mode) == 0o640


def test_the_temporary_file_has_the_final_permissions_before_the_replace(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    _delete_at(settings, "nir-max-detector-temp-k")
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)
    yamlPath.chmod(0o640)
    modesAtReplace: list[int] = []
    realReplace = os.replace

    def recording_replace(source: Any, destination: Any) -> None:
        modesAtReplace.append(stat.S_IMODE(os.stat(source).st_mode))
        realReplace(source, destination)

    monkeypatch.setattr(os, "replace", recording_replace)

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    assert modesAtReplace == [0o640]


def test_the_directory_of_the_yaml_is_synced_after_the_replace(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    _delete_at(settings, "nir-max-detector-temp-k")
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)
    events: list[str] = []
    realReplace, realFsync, realOpen = os.replace, os.fsync, os.open

    def recording_replace(source: Any, destination: Any) -> None:
        events.append("replace")
        realReplace(source, destination)

    def recording_open(path: Any, flags: int, *args: Any, **kwargs: Any) -> int:
        fd = realOpen(path, flags, *args, **kwargs)
        if Path(path) == tmp_path.resolve():
            events.append("open-directory")
        return fd

    def recording_fsync(fd: int) -> None:
        events.append("fsync")
        realFsync(fd)

    monkeypatch.setattr(os, "replace", recording_replace)
    monkeypatch.setattr(os, "open", recording_open)
    monkeypatch.setattr(os, "fsync", recording_fsync)

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    assert events[-3:] == ["replace", "open-directory", "fsync"]


def test_a_platform_that_refuses_to_sync_a_directory_does_not_fail_the_migration(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    _delete_at(settings, "nir-max-detector-temp-k")
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)
    realOpen = os.open

    def refusing_open(path: Any, flags: int, *args: Any, **kwargs: Any) -> int:
        if Path(path) == tmp_path.resolve():
            raise PermissionError("no directory handles")
        return realOpen(path, flags, *args, **kwargs)

    monkeypatch.setattr(os, "open", refusing_open)

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    assert yaml.safe_load(yamlPath.read_text())["nir-max-detector-temp-k"] == 80


def test_a_failed_fdopen_closes_the_raw_descriptor_and_removes_the_temporary_file(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    _delete_at(settings, "nir-max-detector-temp-k")
    sessionDir = tmp_path / "session"
    sessionDir.mkdir()
    yamlPath = _write_yaml(sessionDir / "soxspipe.yaml", settings)
    closed: list[int] = []
    realClose = os.close

    def failing_fdopen(*args: Any, **kwargs: Any) -> None:
        raise OSError("fdopen refused")

    def recording_close(fd: int) -> None:
        closed.append(fd)
        realClose(fd)

    monkeypatch.setattr(os, "fdopen", failing_fdopen)
    monkeypatch.setattr(os, "close", recording_close)

    # ACT
    with pytest.raises(OSError, match="fdopen refused"):
        migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    assert len(closed) == 1
    assert [path.name for path in sessionDir.iterdir()] == ["soxspipe.yaml"]


def test_a_cleanup_that_finds_the_temporary_file_gone_does_not_mask_the_original_error(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    _delete_at(settings, "nir-max-detector-temp-k")
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)

    def failing_replace(source: Any, destination: Any) -> None:
        os.unlink(source)
        raise OSError("replace refused")

    monkeypatch.setattr(os, "replace", failing_replace)

    # ACT
    with pytest.raises(OSError, match="replace refused"):
        migrate_session_settings(yamlPath, "soxs", log)


def test_a_date_value_in_the_settings_is_compared_without_error() -> None:
    # ARRANGE
    defaults = {"observed": datetime.date(2026, 11, 27), "limit": 9}
    settings = {"observed": datetime.date(2026, 1, 12), "limit": 1}
    registry = [
        entry("limit", 1, 9, "DY-1"),
        entry("observed", datetime.date(2026, 1, 12), defaults["observed"], "DY-2"),
    ]

    # ACT
    result = apply_migration(settings, defaults, registry)

    # ASSERT
    assert result.settings == defaults
    assert [c.path for c in result.changes] == ["limit", "observed"]


@pytest.mark.parametrize("instrument", ["soxs", "xsh"])
def test_a_removed_setting_is_deleted_from_the_yaml_and_logged(log: Any, tmp_path: Path, instrument: str) -> None:
    # ARRANGE
    settings = _shipped_defaults(instrument)
    for path in STARTING_KNOT_PATHS[instrument]:
        _set_at(settings, path, 150)
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)

    # ACT
    migrate_session_settings(yamlPath, instrument, log)

    # ASSERT
    assert yaml.safe_load(yamlPath.read_text()) == _shipped_defaults(instrument)
    logged = [line for line in _info_lines(log) if "starting_points_per_knot" in line]
    assert len(logged) == len(STARTING_KNOT_PATHS[instrument])
    assert all("150" in line and "removed" in line and "DY-2505" in line for line in logged)
    assert f"{len(STARTING_KNOT_PATHS[instrument])} removed" in _print_lines(log)[0]


@pytest.mark.parametrize("instrument", ["soxs", "xsh"])
def test_an_old_workspace_loses_its_offset_standard_block_and_the_removal_is_logged(
    log: Any, tmp_path: Path, instrument: str
) -> None:
    # ARRANGE: A SETTINGS FILE MADE BEFORE DY-2729 HOLDS AN OFFSET STANDARD BLOCK, A COPY OF THE OFFSET BLOCK
    settings = _shipped_defaults(instrument)
    settings["soxs-offset-std"] = copy.deepcopy(settings["soxs-offset"])
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)

    # ACT
    migrate_session_settings(yamlPath, instrument, log)

    # ASSERT
    assert yaml.safe_load(yamlPath.read_text()) == _shipped_defaults(instrument)
    logged = [line for line in _info_lines(log) if "`soxs-offset-std`" in line]
    assert len(logged) == 1
    assert "removed" in logged[0] and "DY-2729" in logged[0]


def test_the_shipped_flux_standards_hold_the_slit_end_margin_of_each_arm() -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")

    # ACT AND ASSERT
    assert {path: _value_at(settings, path) for path in SLIT_END_MARGIN_DEFAULTS} == SLIT_END_MARGIN_DEFAULTS


@pytest.mark.parametrize("recipe", ["soxs-stare", "soxs-nod", "soxs-offset"])
def test_no_other_recipe_holds_a_slit_end_margin(recipe: str) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")

    # ACT AND ASSERT
    assert [key for key in ("slit-end-margin-arcsec",) if key in settings[recipe]] == []
    assert not any("slit-end-margin-arcsec" in settings[recipe][arm] for arm in ("vis", "nir"))


def test_a_workspace_without_the_slit_end_margin_gets_it_from_prep_and_the_nir_one_is_null(
    log: Any, tmp_path: Path
) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    for path in SLIT_END_MARGIN_DEFAULTS:
        _delete_at(settings, path)
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    migrated = yaml.safe_load(yamlPath.read_text())
    for path, margin in SLIT_END_MARGIN_DEFAULTS.items():
        assert path.rsplit("/", 1)[1] in _value_at(migrated, path.rsplit("/", 1)[0])
        assert _value_at(migrated, path) == margin


def test_a_slit_end_margin_that_a_user_chose_or_switched_off_stays(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    settings = _shipped_defaults("soxs")
    _set_at(settings, "soxs-stare-std/vis/slit-end-margin-arcsec", 0.8)
    _set_at(settings, "soxs-nod-std/vis/slit-end-margin-arcsec", None)
    _set_at(settings, "soxs-nod-std/nir/slit-end-margin-arcsec", 2.0)
    yamlPath = _write_yaml(tmp_path / "soxspipe.yaml", settings)

    # ACT
    migrate_session_settings(yamlPath, "soxs", log)

    # ASSERT
    migrated = yaml.safe_load(yamlPath.read_text())
    assert _value_at(migrated, "soxs-stare-std/vis/slit-end-margin-arcsec") == 0.8
    assert _value_at(migrated, "soxs-nod-std/vis/slit-end-margin-arcsec") is None
    assert _value_at(migrated, "soxs-nod-std/nir/slit-end-margin-arcsec") == 2.0


@pytest.mark.parametrize(
    "oldWindows",
    [
        pytest.param([[795, 810], [835, 850]], id="dy-2368"),
        pytest.param([[806, 810], [836, 846]], id="dy-2379"),
    ],
)
def test_a_session_with_an_old_join_scale_windows_default_gets_the_one_window_default(oldWindows: list) -> None:
    # ARRANGE: A WORKSPACE PREPARED ON DEVELOP BEFORE DY-2379 OR BEFORE DY-2608
    defaults = _shipped_defaults("soxs")
    session = copy.deepcopy(defaults)
    session["soxs-join"]["scale-windows-nm"] = oldWindows

    # ACT
    result = apply_migration(session, defaults, superseded_defaults("soxs"))

    # ASSERT
    assert result.settings["soxs-join"]["scale-windows-nm"] == [[836, 846]]
    assert [change.path for change in result.changes if change.path == JOIN_SCALE_WINDOWS_PATH]


def test_a_join_scale_window_that_a_user_chose_stays() -> None:
    # ARRANGE
    defaults = _shipped_defaults("soxs")
    session = copy.deepcopy(defaults)
    session["soxs-join"]["scale-windows-nm"] = [[830, 846]]

    # ACT
    result = apply_migration(session, defaults, superseded_defaults("soxs"))

    # ASSERT
    assert result.settings["soxs-join"]["scale-windows-nm"] == [[830, 846]]


@pytest.mark.parametrize(
    ("instrument", "arms"), [("soxs", ["vis", "nir"]), ("xsh", ["uvb", "vis", "nir"])], ids=["soxs", "xsh"]
)
def test_a_workspace_without_the_saturated_trace_range_gets_it_in_every_standard_star_recipe(
    instrument: str, arms: list[str]
) -> None:
    # ARRANGE: AN OLDER WORKSPACE HAS NO RANGE, AND SOME ARMS HAVE NO qc-acceptable-ranges BLOCK AT ALL (DY-2721)
    defaults = _shipped_defaults(instrument)
    session = copy.deepcopy(defaults)
    paths = [f"{recipe}/{arm}/qc-acceptable-ranges" for recipe in ["soxs-stare-std", "soxs-nod-std"] for arm in arms]
    for path in paths:
        ranges = _value_at(session, path)
        if list(ranges) == ["n-saturated-trace"]:
            _delete_at(session, path)
        else:
            del ranges["n-saturated-trace"]

    # ACT
    result = apply_migration(session, defaults, superseded_defaults(instrument))

    # ASSERT
    assert [_value_at(result.settings, f"{path}/n-saturated-trace") for path in paths] == [[-1, 10]] * len(paths)


@pytest.mark.parametrize(
    ("instrument", "arms"), [("soxs", ["vis", "nir"]), ("xsh", ["uvb", "vis", "nir"])], ids=["soxs", "xsh"]
)
def test_science_recipes_ship_no_saturated_trace_range(instrument: str, arms: list[str]) -> None:
    # ARRANGE: A SATURATED SCIENCE TRACE WARNS BUT DOES NOT FAIL (DY-2721 RULING 2026-12-11)
    defaults = _shipped_defaults(instrument)

    # ACT
    ranges = [
        (defaults[recipe][arm].get("qc-acceptable-ranges") or {}).get("n-saturated-trace")
        for recipe in ["soxs-stare", "soxs-nod", "soxs-offset"]
        for arm in arms
    ]

    # ASSERT
    assert ranges == [None] * len(ranges)
