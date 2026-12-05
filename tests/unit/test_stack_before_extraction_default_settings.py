"""Every nod, offset and stare recipe block ships ``stack_before_extraction: True`` (DY-1611, DY-1612)."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

import soxspipe
from tests.factories.shipped_settings import SHIPPED_DEFAULTS_FILES, shipped_settings

pytestmark = pytest.mark.unit

PACKAGE_DIR = Path(soxspipe.__file__).parent
CASES = [
    ("soxs_default_settings.yaml", "soxs-nod"),
    ("soxs_default_settings.yaml", "soxs-nod-std"),
    ("soxs_default_settings.yaml", "soxs-offset"),
    ("soxs_default_settings.yaml", "soxs-offset-std"),
    ("xsh_default_settings.yaml", "soxs-nod"),
    ("test_settings_xsh.yaml", "soxs-nod"),
    ("soxs_default_settings.yaml", "soxs-stare"),
    ("soxs_default_settings.yaml", "soxs-stare-std"),
    ("xsh_default_settings.yaml", "soxs-stare"),
    ("test_settings_soxs_sim.yaml", "soxs-stare"),
    ("test_settings_xsh.yaml", "soxs-stare"),
]


def _settings(fileName: str) -> dict:
    """The shipped defaults come from the cached loader. The two tracked test settings files are parsed directly."""
    if fileName in SHIPPED_DEFAULTS_FILES:
        return shipped_settings(fileName)
    return yaml.safe_load((PACKAGE_DIR / fileName).read_text())


@pytest.mark.parametrize(("fileName", "recipe"), CASES)
def test_each_nod_and_offset_block_stacks_before_extraction_by_default(fileName, recipe):
    # ACT
    settings = _settings(fileName)

    # ASSERT
    assert settings[recipe]["stack_before_extraction"] is True
