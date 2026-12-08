"""The X-Shooter SOF map holds the minimum frame count of the stacking entries, the SOXS map none (DY-2671)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pytest
import yaml

from soxspipe.commonutils.group_minimum_frames import MINIMUM_FRAMES_KEY, entry_minimum_frames

pytestmark = pytest.mark.unit

RESOURCES = Path(__file__).resolve().parents[2] / "soxspipe" / "resources"
# THE RECIPES THAT STACK FRAMES NEED SEVERAL OF THEM TO CLIP COSMIC RAYS (THE TICKET'S "AT LEAST 3")
STACKING_RECIPES = ("mbias", "mdark", "mflat")
STACKING_MINIMUM = 3


def _entries(instrument: str) -> dict[str, dict[str, Any]]:
    return yaml.safe_load((RESOURCES / f"{instrument}_sof_map.yaml").read_text())


XSH_ENTRIES = _entries("xsh")
STACKING_ENTRIES = {name: entry for name, entry in XSH_ENTRIES.items() if entry["recipe"] in STACKING_RECIPES}
OTHER_ENTRIES = {name: entry for name, entry in XSH_ENTRIES.items() if name not in STACKING_ENTRIES}


@pytest.mark.parametrize("name", STACKING_ENTRIES)
def test_the_x_shooter_entries_that_stack_frames_need_at_least_three(name: str) -> None:
    # ARRANGE
    entry = STACKING_ENTRIES[name]

    # ACT
    minimum = entry_minimum_frames(name, entry)

    # ASSERT
    assert minimum is not None
    assert minimum >= STACKING_MINIMUM


@pytest.mark.parametrize("name", OTHER_ENTRIES)
def test_the_other_x_shooter_entries_have_no_minimum(name: str) -> None:
    # ARRANGE
    entry = OTHER_ENTRIES[name]

    # ACT
    minimum = entry_minimum_frames(name, entry)

    # ASSERT
    assert minimum is None


def test_the_x_shooter_map_has_stacking_entries() -> None:
    # ARRANGE / ACT
    recipes = {entry["recipe"] for entry in STACKING_ENTRIES.values()}

    # ASSERT
    assert recipes == set(STACKING_RECIPES)


@pytest.mark.parametrize("name", _entries("soxs"))
def test_no_soxs_entry_has_a_minimum_frame_count(name: str) -> None:
    # ARRANGE
    entry = _entries("soxs")[name]

    # ACT
    keys = set(entry)

    # ASSERT
    assert MINIMUM_FRAMES_KEY not in keys
