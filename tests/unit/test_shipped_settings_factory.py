"""Contract tests for the cached loader of the default settings files that ship in the package (DY-2639)."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

import soxspipe
from tests.factories.shipped_settings import SHIPPED_DEFAULTS_FILES, shipped_settings

pytestmark = pytest.mark.unit

PACKAGE_DIR = Path(soxspipe.__file__).parent


def test_two_calls_return_equal_but_distinct_objects() -> None:
    # ARRANGE
    fileName = "soxs_default_settings.yaml"

    # ACT
    first = shipped_settings(fileName)
    second = shipped_settings(fileName)

    # ASSERT
    assert first == second
    assert first is not second
    assert first["soxs-stare"] is not second["soxs-stare"]


def test_changing_one_result_does_not_change_the_next_call() -> None:
    # ARRANGE
    fileName = "soxs_default_settings.yaml"
    pristine = yaml.safe_load((PACKAGE_DIR / fileName).read_text())
    changed = shipped_settings(fileName)

    # ACT
    changed["soxs-stare"]["poisoned"] = True
    del changed["soxs-nod"]
    changed.update({"extra": 1})

    # ASSERT
    assert shipped_settings(fileName) == pristine


@pytest.mark.parametrize("fileName", ["soxs_default_settings.yaml", "xsh_default_settings.yaml"])
def test_each_result_equals_a_fresh_parse_of_the_shipped_file(fileName: str) -> None:
    # ARRANGE
    expected = yaml.safe_load((PACKAGE_DIR / fileName).read_text())

    # ACT
    settings = shipped_settings(fileName)

    # ASSERT
    assert settings == expected
    assert fileName in SHIPPED_DEFAULTS_FILES


def test_the_soxs_defaults_are_the_default_file() -> None:
    # ARRANGE
    expected = yaml.safe_load((PACKAGE_DIR / "soxs_default_settings.yaml").read_text())

    # ACT
    settings = shipped_settings()

    # ASSERT
    assert settings == expected


def test_a_file_that_does_not_ship_as_a_default_is_refused() -> None:
    # ARRANGE
    fileName = "soxspipe.yaml"

    # ACT AND ASSERT
    with pytest.raises(ValueError, match="soxspipe.yaml"):
        shipped_settings(fileName)
