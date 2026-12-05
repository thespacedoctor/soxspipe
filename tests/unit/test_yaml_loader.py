"""Tests for the shared YAML loader and the cache of packaged YAML files."""

from __future__ import annotations

import pickle
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

import soxspipe
from soxspipe.commonutils import yaml_loader

pytestmark = pytest.mark.unit

PACKAGE_DIR = Path(soxspipe.__file__).resolve().parent
SHIPPED_YAML_FILES = sorted(PACKAGE_DIR.rglob("*.yaml"))


@pytest.fixture
def fresh_cache():
    yaml_loader.clear_packaged_yaml_cache()
    yield
    yaml_loader.clear_packaged_yaml_cache()


def _write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


def test_safe_loader_is_the_libyaml_loader_when_libyaml_is_present() -> None:
    if not yaml.__with_libyaml__:
        pytest.skip("libyaml is not installed")

    assert yaml_loader.SAFE_LOADER is yaml.CSafeLoader


def test_safe_loader_class_falls_back_to_the_pure_python_loader_when_csafeloader_is_missing() -> None:
    stub = SimpleNamespace(SafeLoader=object())

    assert yaml_loader._safe_loader_class(stub) is stub.SafeLoader


def test_safe_loader_class_prefers_csafeloader_when_it_exists() -> None:
    stub = SimpleNamespace(SafeLoader=object(), CSafeLoader=object())

    assert yaml_loader._safe_loader_class(stub) is stub.CSafeLoader


def test_safe_load_refuses_python_object_tags() -> None:
    with pytest.raises(yaml.constructor.ConstructorError):
        yaml_loader.safe_load("!!python/object/apply:os.getcwd []")


def test_safe_load_accepts_a_string_and_a_stream(tmp_path: Path) -> None:
    path = _write(tmp_path / "a.yaml", "a: 1\nb: [2, 3]\n")

    with path.open(encoding="utf-8") as stream:
        fromStream = yaml_loader.safe_load(stream)

    assert fromStream == yaml_loader.safe_load("a: 1\nb: [2, 3]\n") == {"a": 1, "b": [2, 3]}


@pytest.mark.parametrize("yamlPath", SHIPPED_YAML_FILES, ids=lambda p: p.name)
def test_every_shipped_yaml_file_parses_identically_under_both_loaders(yamlPath: Path) -> None:
    text = yamlPath.read_text(encoding="utf-8")

    withPythonLoader = yaml.load(text, Loader=yaml.SafeLoader)  # noqa: S506
    withSharedLoader = yaml_loader.safe_load(text)

    assert pickle.dumps(withSharedLoader) == pickle.dumps(withPythonLoader)


def test_load_packaged_yaml_parses_each_path_once(tmp_path: Path, fresh_cache) -> None:
    path = _write(tmp_path / "a.yaml", "a: 1\n")

    yaml_loader.load_packaged_yaml(path)
    yaml_loader.load_packaged_yaml(path)
    yaml_loader.load_packaged_yaml(path)

    cacheInfo = yaml_loader._parse_packaged_yaml.cache_info()
    assert (cacheInfo.misses, cacheInfo.hits) == (1, 2)


def test_load_packaged_yaml_uses_one_cache_entry_for_different_spellings_of_a_path(tmp_path: Path, fresh_cache) -> None:
    (tmp_path / "sub").mkdir()
    path = _write(tmp_path / "a.yaml", "a: 1\n")
    detour = tmp_path / "sub" / ".." / "a.yaml"

    yaml_loader.load_packaged_yaml(str(path))
    yaml_loader.load_packaged_yaml(detour)

    assert yaml_loader._parse_packaged_yaml.cache_info().misses == 1


def test_load_packaged_yaml_returns_an_independent_deep_copy_on_every_call(tmp_path: Path, fresh_cache) -> None:
    path = _write(tmp_path / "a.yaml", "outer:\n  inner: [1, 2]\n")

    first = yaml_loader.load_packaged_yaml(path)
    first["outer"]["inner"].append(3)
    first["added"] = True
    second = yaml_loader.load_packaged_yaml(path)

    assert second == {"outer": {"inner": [1, 2]}}
    assert second is not first


def test_load_yaml_file_sees_an_edited_file(tmp_path: Path) -> None:
    path = _write(tmp_path / "a.yaml", "a: 1\n")
    assert yaml_loader.load_yaml_file(path) == {"a": 1}

    _write(path, "a: 2\n")

    assert yaml_loader.load_yaml_file(path) == {"a": 2}


def test_load_packaged_yaml_does_not_cache_a_missing_file(tmp_path: Path, fresh_cache) -> None:
    path = tmp_path / "late.yaml"
    with pytest.raises(FileNotFoundError):
        yaml_loader.load_packaged_yaml(path)

    _write(path, "a: 1\n")

    assert yaml_loader.load_packaged_yaml(path) == {"a": 1}


def test_clear_packaged_yaml_cache_forces_a_new_parse(tmp_path: Path, fresh_cache) -> None:
    path = _write(tmp_path / "a.yaml", "a: 1\n")
    assert yaml_loader.load_packaged_yaml(path) == {"a": 1}
    _write(path, "a: 2\n")
    assert yaml_loader.load_packaged_yaml(path) == {"a": 1}

    yaml_loader.clear_packaged_yaml_cache()

    assert yaml_loader.load_packaged_yaml(path) == {"a": 2}


def test_load_yaml_file_keeps_the_yaml_error_type(tmp_path: Path) -> None:
    path = _write(tmp_path / "bad.yaml", "a: [1, 2\n")

    with pytest.raises(yaml.YAMLError):
        yaml_loader.load_yaml_file(path)


def test_load_yaml_file_keeps_the_unicode_error_type(tmp_path: Path) -> None:
    path = tmp_path / "bad.yaml"
    path.write_bytes(b"a: \xff\xfe\n")

    with pytest.raises(UnicodeDecodeError):
        yaml_loader.load_yaml_file(path)
