"""`data_organiser._drop_small_groups` keeps the SOXS template rule and applies the X-Shooter minimum (DY-2671)."""

from __future__ import annotations

from types import SimpleNamespace

import pandas as pd
import pytest

from soxspipe.commonutils.data_organiser import data_organiser
from tests.conftest import RecordingLogger

pytestmark = pytest.mark.unit


def _groups(recipe: str, counts: list[int], nexp: int = 10) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "recipe": recipe,
            "counts": counts,
            "eso tpl nexp": nexp,
            "sof": [f"2024010{index}T000000_VIS_{recipe.upper()}.sof" for index in range(len(counts))],
        }
    )


def _drop(instrument: str, groups: pd.DataFrame, minFrames: int | None) -> tuple[pd.DataFrame, RecordingLogger]:
    log = RecordingLogger()
    organiser = SimpleNamespace(instrument=instrument, log=log)
    return data_organiser._drop_small_groups(organiser, groups, minFrames), log


def test_an_x_shooter_entry_with_no_minimum_keeps_every_group() -> None:
    # ARRANGE
    groups = _groups("mbias", [1, 2, 5])

    # ACT
    kept, log = _drop("xsh", groups, None)

    # ASSERT
    assert kept["counts"].tolist() == [1, 2, 5]
    assert log.messages == []


def test_an_x_shooter_group_below_the_minimum_is_dropped_and_logged_with_its_sof_and_count() -> None:
    # ARRANGE
    groups = _groups("mbias", [1, 2, 3])

    # ACT
    kept, log = _drop("xsh", groups, 3)

    # ASSERT
    assert kept["counts"].tolist() == [3]
    assert [level for level, _ in log.messages] == ["info", "info"]
    assert "`20240100T000000_VIS_MBIAS.sof`: it has 1 frame, below the minimum of 3" in log.messages[0][1]
    assert "it has 2 frames" in log.messages[1][1]


def test_an_x_shooter_group_that_holds_part_of_its_template_is_kept() -> None:
    # ARRANGE
    groups = _groups("mbias", [4], nexp=10)

    # ACT
    kept, _ = _drop("xsh", groups, 3)

    # ASSERT
    assert kept["counts"].tolist() == [4]


@pytest.mark.parametrize("recipe", ["mbias", "mdark"])
def test_a_soxs_group_below_its_template_size_is_dropped_whatever_the_minimum(recipe) -> None:
    # ARRANGE
    groups = _groups(recipe, [3, 10], nexp=10)

    # ACT
    kept, log = _drop("soxs", groups, 1)

    # ASSERT
    assert kept["counts"].tolist() == [10]
    assert log.messages == []


@pytest.mark.parametrize(("count", "isKept"), [(4, False), (5, True)])
def test_a_soxs_flat_group_needs_five_frames(count, isKept) -> None:
    # ARRANGE
    groups = _groups("mflat", [count])

    # ACT
    kept, _ = _drop("soxs", groups, 1)

    # ASSERT
    assert (len(kept.index) == 1) is isKept
