"""Every nod, offset and stare recipe block ships ``stack_before_extraction: True`` (DY-1611, DY-1612)."""

from __future__ import annotations

import pytest

from tests.factories.shipped_settings import shipped_settings

pytestmark = pytest.mark.unit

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


@pytest.mark.parametrize(("fileName", "recipe"), CASES)
def test_each_extraction_block_stacks_before_extraction_by_default(fileName, recipe):
    # ACT
    settings = shipped_settings(fileName)

    # ASSERT
    assert settings[recipe]["stack_before_extraction"] is True
