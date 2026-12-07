"""Contracts for the call sites that read YAML through the shared loader (DY-2635)."""

from __future__ import annotations

import ast
import copy
import warnings
from pathlib import Path
from typing import Any

import pytest
import yaml

import soxspipe
from soxspipe.commonutils import detector_lookup, host_line_mask, keyword_lookup, yaml_loader
from soxspipe.commonutils.data_organiser import _vlt_data_folders
from soxspipe.commonutils.response_fit import resolve_response_settings
from soxspipe.commonutils.settings_migration import (
    migrate_session_settings,
    removed_settings,
    superseded_defaults,
)
from soxspipe.recipes import base_recipe
from tests.factories import workspace_organiser

pytestmark = pytest.mark.unit

PACKAGE_DIR = Path(soxspipe.__file__).resolve().parent
YAML_LOAD_NAMES = {"safe_load", "load", "full_load", "unsafe_load"}
YAML_LOADER_CLASSES = {"Loader", "SafeLoader", "CSafeLoader", "FullLoader", "UnsafeLoader", "CLoader"}


def _cache_misses() -> int:
    return yaml_loader._parse_packaged_yaml.cache_info().misses


def _parsed(path: Path) -> Any:
    return yaml.safe_load(path.read_text(encoding="utf-8"))


def test_detector_lookups_do_not_share_arm_dictionaries(log: object, fresh_cache) -> None:
    first = detector_lookup(log=log, settings={"instrument": "soxs"})
    second = detector_lookup(log=log, settings={"instrument": "soxs"})
    pristine = copy.deepcopy(second.get("NIR"))

    first.get("NIR")["gain"] = "changed in place"
    first.get("NIR")["binning"].append(99)

    assert second.get("NIR") == pristine
    assert first.get("NIR") is not second.get("NIR")


def test_detector_and_keyword_lookups_parse_their_file_once(log: object, fresh_cache) -> None:
    for _ in range(3):
        detector_lookup(log=log, settings={"instrument": "soxs"})
        keyword_lookup(log=log, instrument="soxs")

    assert _cache_misses() == 2


def test_each_organiser_gets_its_own_sof_map_lookup(tmp_path: Path, log: object, fresh_cache) -> None:
    first = workspace_organiser(tmp_path / "one", log=log)
    first._select_instrument(inst="soxs")
    second = workspace_organiser(tmp_path / "two", log=log)
    second._select_instrument(inst="soxs")
    pristine = copy.deepcopy(second.sofMapLookup)

    first.sofMapLookup["added by one organiser"] = True

    assert second.sofMapLookup == pristine
    assert first.sofMapLookup is not second.sofMapLookup


def test_vlt_data_folders_return_the_advanced_settings_values(fresh_cache) -> None:
    advancedSettings = _parsed(PACKAGE_DIR / "advanced_settings.yaml")

    assert _vlt_data_folders() == (advancedSettings["vlt-data-raw"], advancedSettings["vlt-data-reduced"])


def test_advanced_settings_return_the_file_content_and_a_change_does_not_leak(fresh_cache) -> None:
    recipe = base_recipe.__new__(base_recipe)
    expected = _parsed(PACKAGE_DIR / "advanced_settings.yaml")

    first = recipe._advanced_settings()
    first["workspace-root-dir"] = "changed"
    first["added"] = True

    assert recipe._advanced_settings() == expected


@pytest.mark.parametrize("instrument", ["soxs", "xsh"])
def test_response_settings_return_the_defaults_and_a_change_does_not_leak(instrument: str, fresh_cache) -> None:
    expected = _parsed(PACKAGE_DIR / f"{instrument}_default_settings.yaml")["soxs-response"]["vis"]

    first = resolve_response_settings({}, "VIS", instrument)
    for value in first.values():
        if isinstance(value, list):
            value.append("changed in place")

    assert first != expected
    assert resolve_response_settings({}, "VIS", instrument) == expected


def test_migration_sees_a_session_yaml_edited_between_two_migrations(tmp_path: Path, log: object, fresh_cache) -> None:
    sessionYaml = tmp_path / "soxspipe.yaml"
    sessionYaml.write_text("my-own-setting: first\n", encoding="utf-8")
    first = migrate_session_settings(sessionYaml, "soxs", log)

    sessionYaml.write_text("my-own-setting: second\n", encoding="utf-8")
    second = migrate_session_settings(sessionYaml, "soxs", log)

    assert first.settings["my-own-setting"] == "first"
    assert second.settings["my-own-setting"] == "second"


def test_migration_caches_only_the_packaged_files(tmp_path: Path, log: object, fresh_cache) -> None:
    sessionYaml = tmp_path / "soxspipe.yaml"
    sessionYaml.write_text("my-own-setting: first\n", encoding="utf-8")

    migrate_session_settings(sessionYaml, "soxs", log)

    cachedPaths = yaml_loader._parse_packaged_yaml.cache_info().currsize
    assert cachedPaths == 2


def test_the_migration_registry_is_parsed_once(fresh_cache) -> None:
    for _ in range(3):
        superseded_defaults("soxs")
        removed_settings("xsh")

    assert _cache_misses() == 1


def test_host_lines_return_the_same_result_on_every_call(fresh_cache) -> None:
    first = host_line_mask.load_host_lines()

    assert host_line_mask.load_host_lines() == first
    assert _cache_misses() == 1


def test_host_lines_report_a_malformed_file_on_every_call(monkeypatch, tmp_path: Path, fresh_cache) -> None:
    path = tmp_path / "host.yaml"
    path.write_text("lines: [unclosed\n", encoding="utf-8")
    monkeypatch.setattr(host_line_mask, "HOST_LINES_FILE", path)

    for _ in range(2):
        with pytest.raises(ValueError, match="could not be read"):
            host_line_mask.load_host_lines()


def _yaml_loader_misuse(source: str) -> list[int]:
    """Return the line numbers where a module calls or imports a PyYAML load function or loader class."""
    with warnings.catch_warnings():
        # A PACKAGE DOCSTRING WITH AN INVALID ESCAPE SEQUENCE WARNS WHEN PARSED
        warnings.simplefilter("ignore", SyntaxWarning)
        tree = ast.parse(source)
    yamlNames = {
        alias.asname or alias.name
        for node in ast.walk(tree)
        if isinstance(node, ast.Import)
        for alias in node.names
        if alias.name == "yaml"
    }
    lines = []
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module == "yaml":
            lines.extend(node.lineno for alias in node.names if alias.name in YAML_LOAD_NAMES | YAML_LOADER_CLASSES)
        elif (
            isinstance(node, ast.Attribute)
            and isinstance(node.value, ast.Name)
            and node.value.id in yamlNames
            and node.attr in YAML_LOAD_NAMES | YAML_LOADER_CLASSES
        ):
            lines.append(node.lineno)
    return lines


@pytest.mark.parametrize(
    "source",
    [
        "import yaml\nx = yaml.safe_load(stream)\n",
        "import yaml\nx = yaml.load(stream, Loader=yaml.Loader)\n",
        "import yaml\nx = yaml.unsafe_load(stream)\n",
        "import yaml as y\nx = y.full_load(stream)\n",
        "from yaml import safe_load\nx = safe_load(stream)\n",
        "from yaml import load as read\nx = read(stream)\n",
        "from yaml import CSafeLoader\n",
        "from yaml import SafeLoader as Loader\n",
        "import yaml\nLoader = yaml.CSafeLoader\n",
    ],
)
def test_the_ast_guard_finds_each_way_to_reach_a_yaml_loader(source: str) -> None:
    assert _yaml_loader_misuse(source) != []


@pytest.mark.parametrize(
    "source",
    [
        "import yaml\nx = yaml.safe_dump(data)\n",
        "import yaml\ntry:\n    pass\nexcept yaml.YAMLError:\n    pass\n",
        "from yaml import YAMLError\n",
        "x = other.safe_load(stream)\n",
    ],
)
def test_the_ast_guard_ignores_code_that_loads_nothing(source: str) -> None:
    assert _yaml_loader_misuse(source) == []


def test_no_module_outside_the_loader_reaches_a_yaml_load_function() -> None:
    offenders = {
        f"{path.relative_to(PACKAGE_DIR)}:{lineNumber}"
        for path in PACKAGE_DIR.rglob("*.py")
        if path.name != "yaml_loader.py"
        for lineNumber in _yaml_loader_misuse(path.read_text(encoding="utf-8"))
    }

    assert offenders == set()
