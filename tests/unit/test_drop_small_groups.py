"""`drop_small_groups` keeps the SOXS template rule and applies the X-Shooter minimum frames (DY-2671)."""

from __future__ import annotations

import sqlite3
from pathlib import Path
from typing import Any

import pandas as pd
import pytest
import yaml

from soxspipe.commonutils.group_minimum_frames import (
    MINIMUM_FRAMES_KEY,
    SETUP_AND_NIGHT_LOOSE_KEYS,
    SOXS_MIN_FLATS,
    drop_small_groups,
    entry_minimum_frames,
    loose_keys,
    setup_and_night_frames,
)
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


def test_an_x_shooter_entry_with_no_minimum_keeps_every_group() -> None:
    # ARRANGE
    groups = _groups("mbias", [1, 2, 5])
    log = RecordingLogger()

    # ACT
    kept = drop_small_groups(groups, "xsh", log, None)

    # ASSERT
    assert kept["counts"].tolist() == [1, 2, 5]
    assert log.messages == []


def test_an_x_shooter_group_below_the_minimum_is_dropped_and_warned_about_with_its_sof_and_count() -> None:
    # ARRANGE
    groups = _groups("mbias", [1, 2, 3])
    log = RecordingLogger()

    # ACT
    kept = drop_small_groups(groups, "xsh", log, 3)

    # ASSERT
    assert kept["counts"].tolist() == [3]
    assert [level for level, _ in log.messages] == ["warning", "warning"]
    assert "`20240100T000000_VIS_MBIAS.sof`: it has 1 frame, below the minimum of 3" in log.messages[0][1]
    assert "it has 2 frames" in log.messages[1][1]


def test_an_x_shooter_group_that_holds_part_of_its_template_is_kept() -> None:
    # ARRANGE
    groups = _groups("mbias", [4], nexp=10)

    # ACT
    kept = drop_small_groups(groups, "xsh", RecordingLogger(), 3)

    # ASSERT
    assert kept["counts"].tolist() == [4]


def test_a_group_that_was_already_warned_about_is_not_warned_about_again() -> None:
    # ARRANGE
    groups = _groups("mbias", [2])
    log = RecordingLogger()
    loggedSkips: set[tuple[str, int]] = set()

    # ACT
    drop_small_groups(groups, "xsh", log, 3, loggedSkips)
    drop_small_groups(groups, "xsh", log, 3, loggedSkips)

    # ASSERT
    assert len(log.messages) == 1


def test_a_group_whose_count_changed_is_warned_about_again() -> None:
    # ARRANGE
    log = RecordingLogger()
    loggedSkips: set[tuple[str, int]] = set()
    drop_small_groups(_groups("mbias", [1]), "xsh", log, 3, loggedSkips)

    # ACT
    drop_small_groups(_groups("mbias", [2]), "xsh", log, 3, loggedSkips)

    # ASSERT
    assert len(log.messages) == 2


@pytest.mark.parametrize("recipe", ["mbias", "mdark"])
def test_a_soxs_group_below_its_template_size_is_dropped_whatever_the_minimum(recipe: str) -> None:
    # ARRANGE
    groups = _groups(recipe, [3, 10], nexp=10)
    log = RecordingLogger()

    # ACT
    kept = drop_small_groups(groups, "soxs", log, 1)

    # ASSERT
    assert kept["counts"].tolist() == [10]
    assert log.messages == []


@pytest.mark.parametrize(("count", "isKept"), [(SOXS_MIN_FLATS - 1, False), (SOXS_MIN_FLATS, True)])
def test_a_soxs_flat_group_needs_five_frames(count: int, isKept: bool) -> None:
    # ARRANGE
    groups = _groups("mflat", [count])

    # ACT
    kept = drop_small_groups(groups, "soxs", RecordingLogger(), 1)

    # ASSERT
    assert SOXS_MIN_FLATS == 5
    assert (len(kept.index) == 1) is isKept


def test_an_entry_with_no_minimum_has_none() -> None:
    # ARRANGE
    entry: dict[str, Any] = {"recipe": "stare_obj"}

    # ACT / ASSERT
    assert entry_minimum_frames("science_stare", entry) is None


def test_an_entry_minimum_is_returned_as_it_is() -> None:
    # ARRANGE
    entry: dict[str, Any] = {"recipe": "mbias", MINIMUM_FRAMES_KEY: 3}

    # ACT / ASSERT
    assert entry_minimum_frames("bias_frame", entry) == 3


@pytest.mark.parametrize("value", [0, -1, 2.5, "3", True, None, [3]])
def test_an_entry_minimum_that_is_not_a_positive_whole_number_is_refused_with_the_entry_name(value: Any) -> None:
    # ARRANGE
    entry: dict[str, Any] = {"recipe": "mbias", MINIMUM_FRAMES_KEY: value}

    # ACT / ASSERT
    with pytest.raises(ValueError, match="bias_frame"):
        entry_minimum_frames("bias_frame", entry)


XSH_MAP = yaml.safe_load(
    (Path(__file__).resolve().parents[2] / "soxspipe" / "resources" / "xsh_sof_map.yaml").read_text()
)
SOXS_MAP = yaml.safe_load(
    (Path(__file__).resolve().parents[2] / "soxspipe" / "resources" / "soxs_sof_map.yaml").read_text()
)


def _frames(types: list[str], techs: list[str | None]) -> pd.DataFrame:
    return pd.DataFrame({"eso dpr type": types, "eso dpr tech": techs})


@pytest.mark.parametrize(("instrument", "minFrames", "expected"), [("xsh", 3, True), ("xsh", None, False)])
def test_only_an_x_shooter_entry_with_a_minimum_has_loose_keys(
    instrument: str, minFrames: int | None, expected: bool
) -> None:
    # ARRANGE / ACT
    keys = loose_keys(instrument, minFrames)

    # ASSERT
    assert bool(keys) is expected
    assert keys in ((), SETUP_AND_NIGHT_LOOSE_KEYS)


def test_a_soxs_entry_has_no_loose_keys_whatever_its_minimum() -> None:
    # ARRANGE / ACT / ASSERT
    assert loose_keys("soxs", 3) == ()


def test_the_x_shooter_map_lists_the_stacking_frame_types_as_setup_and_night_frames() -> None:
    # ARRANGE
    frames = setup_and_night_frames(XSH_MAP, "xsh")
    types = ["BIAS", "DARK", "LAMP,FLAT", "FLAT,LAMP", "FLAT,LAMP", "OBJECT", "LAMP,WAVE"]
    techs = [None, None, "ECHELLE,SLIT", "IMAGE", "ECHELLE,PINHOLE", "ECHELLE,SLIT,STARE", "ECHELLE,PINHOLE"]

    # ACT
    mask = frames.mask(_frames(types, techs))

    # ASSERT
    assert mask.tolist() == [True, True, True, True, False, False, False]


def test_the_soxs_map_has_no_setup_and_night_frames() -> None:
    # ARRANGE
    frames = setup_and_night_frames(SOXS_MAP, "soxs")

    # ACT
    mask = frames.mask(_frames(["BIAS"], [None]))

    # ASSERT
    assert frames.entries == ()
    assert mask.tolist() == [False]
    assert frames.sql_condition("r") == ("0", [])


def test_the_sql_condition_selects_the_same_frames_as_the_mask() -> None:
    # ARRANGE
    frames = setup_and_night_frames(XSH_MAP, "xsh")
    types = ["BIAS", "LAMP,FLAT", "FLAT,LAMP", "FLAT,LAMP", "OBJECT"]
    techs = [None, "ECHELLE,SLIT", "IMAGE", "ECHELLE,PINHOLE", "ECHELLE,SLIT,STARE"]
    connection = sqlite3.connect(":memory:")
    connection.execute("create table r (id integer, `eso dpr type` text, `eso dpr tech` text)")
    connection.executemany(
        "insert into r values (?, ?, ?)", [(index, t, k) for index, (t, k) in enumerate(zip(types, techs, strict=True))]
    )
    sqlClause, sqlParams = frames.sql_condition("r")

    # ACT
    selected = [row[0] for row in connection.execute(f"select id from r where {sqlClause} order by id", sqlParams)]  # noqa: S608

    # ASSERT
    assert selected == [index for index, flag in enumerate(frames.mask(_frames(types, techs))) if flag]
    connection.close()


def test_a_table_alias_that_is_not_an_identifier_is_refused() -> None:
    # ARRANGE
    frames = setup_and_night_frames(XSH_MAP, "xsh")

    # ACT / ASSERT
    with pytest.raises(ValueError, match="alias"):
        frames.sql_condition("r; drop table r")
