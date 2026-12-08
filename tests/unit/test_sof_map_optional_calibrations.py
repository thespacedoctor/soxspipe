"""The NIR nod SOFs list the master dark as an optional calibration in both instruments, and nothing else (DY-2194)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pytest
import yaml

import soxspipe
from soxspipe.commonutils.calibration_matching import CALIBRATION_RULES

pytestmark = pytest.mark.unit

RESOURCES = Path(soxspipe.__file__).parent / "resources"
NOD_ENTRIES = ("science_nodding", "flux_standard_nodding", "telluric_standard_nodding")
# THE SOF MAPS, WITH THE ARMS OF EACH INSTRUMENT
SOF_MAPS = [
    pytest.param("soxs_sof_map.yaml", {"VIS", "NIR"}, id="soxs"),
    pytest.param("xsh_sof_map.yaml", {"UVB", "VIS", "NIR"}, id="xsh"),
]


def _sof_map(name: str) -> dict[str, dict[str, Any]]:
    return yaml.safe_load((RESOURCES / name).read_text())


@pytest.mark.parametrize(("mapName", "arms"), SOF_MAPS)
@pytest.mark.parametrize("entry", NOD_ENTRIES)
def test_a_nir_nod_sof_lists_the_master_dark_as_optional(mapName: str, arms: set[str], entry: str) -> None:
    # ACT
    filters = _sof_map(mapName)[entry]

    # ASSERT
    assert filters["optional calibrations"] == {"NIR": ["mdark"]}


@pytest.mark.parametrize(("mapName", "arms"), SOF_MAPS)
@pytest.mark.parametrize("entry", NOD_ENTRIES)
def test_the_master_dark_is_never_a_required_calibration_of_a_nod_sof(mapName: str, arms: set[str], entry: str) -> None:
    # ACT
    required = _sof_map(mapName)[entry]["calibrations"]

    # ASSERT
    assert all("mdark" not in types for types in required.values())
    assert set(required) == arms


@pytest.mark.parametrize(("mapName", "arms"), SOF_MAPS)
def test_only_the_nir_nod_sofs_have_optional_calibrations(mapName: str, arms: set[str]) -> None:
    # ACT
    withOptional = sorted(name for name, filters in _sof_map(mapName).items() if filters.get("optional calibrations"))

    # ASSERT
    assert withOptional == sorted(NOD_ENTRIES)


@pytest.mark.parametrize(("mapName", "arms"), SOF_MAPS)
def test_every_optional_calibration_type_has_a_matching_rule(mapName: str, arms: set[str]) -> None:
    # ACT
    optionalTypes = {
        calibrationType
        for filters in _sof_map(mapName).values()
        for types in (filters.get("optional calibrations") or {}).values()
        for calibrationType in types
    }

    # ASSERT
    assert optionalTypes == {"mdark"}
    assert optionalTypes <= set(CALIBRATION_RULES)
