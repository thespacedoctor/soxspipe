"""The X-Shooter SOF map holds the minimum frame count of each entry, and the SOXS map holds none (DY-2671)."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

pytestmark = pytest.mark.unit

RESOURCES = Path(__file__).resolve().parents[2] / "soxspipe" / "resources"
MINIMUM_KEY = "minimum frames"
# THE RECIPES THAT STACK FRAMES NEED SEVERAL OF THEM TO CLIP COSMIC RAYS (THE TICKET'S "AT LEAST 3")
STACKING_RECIPES = ("mbias", "mdark", "mflat")
STACKING_MINIMUM = 3


def _entries(instrument: str) -> dict[str, dict]:
    return yaml.safe_load((RESOURCES / f"{instrument}_sof_map.yaml").read_text())


@pytest.mark.parametrize(("name", "entry"), _entries("xsh").items())
def test_every_x_shooter_entry_has_a_positive_whole_minimum_frame_count(name, entry) -> None:
    # ARRANGE
    # ACT
    minimum = entry.get(MINIMUM_KEY)

    # ASSERT
    assert isinstance(minimum, int), f"{name} has no `{MINIMUM_KEY}`"
    assert not isinstance(minimum, bool)
    assert minimum >= 1


@pytest.mark.parametrize(
    ("name", "entry"), [(n, e) for n, e in _entries("xsh").items() if e["recipe"] in STACKING_RECIPES]
)
def test_the_x_shooter_entries_that_stack_frames_need_at_least_three(name, entry) -> None:
    # ARRANGE
    # ACT
    minimum = entry[MINIMUM_KEY]

    # ASSERT
    assert minimum >= STACKING_MINIMUM, name


@pytest.mark.parametrize(("name", "entry"), _entries("soxs").items())
def test_no_soxs_entry_has_a_minimum_frame_count(name, entry) -> None:
    # ARRANGE
    # ACT
    keys = set(entry)

    # ASSERT
    assert MINIMUM_KEY not in keys, name
