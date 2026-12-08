"""Integration contracts for X-Shooter frames that arrive after their set was grouped (DY-2671).

A stacked calibration group ignores the observation block and the template size, so a late frame of another
observation block rejoins the SOF of its setup and night. A science frame of another observation block does not.
"""

from __future__ import annotations

import sqlite3
from pathlib import Path

import pandas as pd
import pytest

from soxspipe.commonutils.group_minimum_frames import setup_and_night_frames
from soxspipe.commonutils.late_frame_rejoin import find_rejoined_sofs, session_map_tables
from tests.conftest import RecordingLogger
from tests.factories import insert_frames
from tests.factories.xshooter_frames import vis_bias_template_frames, vis_stare_object_template_frames
from tests.integration.test_data_organiser_xshooter_completeness import _prepared

pytestmark = pytest.mark.integration


def _sets(workspace: Path, recipe: str) -> list[tuple[str, int]]:
    connection = sqlite3.connect(f"file:{workspace / 'soxspipe.db'}?mode=ro", uri=True)
    try:
        return sorted(
            connection.execute("SELECT sof, counts FROM raw_frame_sets WHERE recipe = ? ORDER BY sof", (recipe,))
        )
    finally:
        connection.close()


def test_a_late_xshooter_bias_of_another_observation_block_rejoins_the_sof_of_its_setup_and_night(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    organiser = _prepared(
        tmp_path, RecordingLogger(), monkeypatch, "XSHOOTER", vis_bias_template_frames(count=3, nexp=6)
    )
    before = _sets(Path(organiser.rootDir), "mbias")
    insert_frames(organiser.conn, vis_bias_template_frames(count=1, nexp=8, firstIndex=1))
    organiser.conn.commit()

    # ACT
    organiser.prepare(report=False)
    organiser.conn.close()

    # ASSERT
    after = _sets(Path(organiser.rootDir), "mbias")
    assert [count for _, count in before] == [3]
    assert after == [(before[0][0], 4)]


def test_a_late_xshooter_bias_with_no_template_start_rejoins_the_sof_of_its_setup_and_night(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    organiser = _prepared(
        tmp_path, RecordingLogger(), monkeypatch, "XSHOOTER", vis_bias_template_frames(count=3, nexp=6)
    )
    before = _sets(Path(organiser.rootDir), "mbias")
    lateBias = vis_bias_template_frames(count=1, nexp=8, firstIndex=1).assign(**{"eso tpl start": None})
    insert_frames(organiser.conn, lateBias)
    organiser.conn.commit()

    # ACT
    organiser.prepare(report=False)
    organiser.conn.close()

    # ASSERT
    after = _sets(Path(organiser.rootDir), "mbias")
    assert after == [(before[0][0], 4)]


def _on_next_night(frames: pd.DataFrame) -> pd.DataFrame:
    """Return ``frames`` taken one night later, under file names of their own."""
    return frames.assign(
        **{
            "night start date": "2024-01-02",
            "night start mjd": frames["night start mjd"] + 1,
            "mjd-obs": frames["mjd-obs"] + 1,
            "file": "next-" + frames["file"],
            "filepath": frames["filepath"].str.replace("2024-01-01", "2024-01-02").str.replace("xsh-", "next-xsh-"),
        }
    )


def test_a_bias_of_another_night_is_neither_loaded_nor_regrouped_by_a_late_frame_rejoin(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    otherNight = _on_next_night(vis_bias_template_frames(count=3, nexp=6, firstIndex=3))
    organiser = _prepared(
        tmp_path,
        RecordingLogger(),
        monkeypatch,
        "XSHOOTER",
        pd.concat([vis_bias_template_frames(count=3, nexp=6), otherNight], ignore_index=True),
    )
    # `prepare` STORES THE EMPTY SLIT, SLIT MASK AND LAMP AS NULL; A DIRECT CALL NEEDS THE FRAME STORED THE SAME WAY
    lateBias = vis_bias_template_frames(count=1, nexp=8, firstIndex=1).assign(slit=None, slitmask=None, lamp=None)
    insert_frames(organiser.conn, lateBias)
    organiser.conn.commit()
    loaded: list[pd.DataFrame] = []
    readSql = pd.read_sql
    monkeypatch.setattr(pd, "read_sql", lambda *args, **kwargs: loaded.append(readSql(*args, **kwargs)) or loaded[-1])
    groupingKeys = [key for key in organiser.filterKeywords if key not in organiser.proKeywords]

    # ACT
    rejoined = find_rejoined_sofs(
        organiser.conn,
        session_map_tables(organiser.conn)[-1],
        groupingKeys,
        setup_and_night_frames(organiser.sofMapLookup, organiser.instrument),
    )
    organiser.conn.close()

    # ASSERT
    loadedFiles = set(loaded[0]["file"])
    assert len(rejoined) == 1
    assert not {name for name in loadedFiles if name.startswith("next-")}
    assert len(loadedFiles) == 4


def test_a_late_xshooter_science_frame_of_another_observation_block_does_not_rejoin(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    organiser = _prepared(
        tmp_path, RecordingLogger(), monkeypatch, "XSHOOTER", vis_stare_object_template_frames(count=1, nexp=3)
    )
    before = _sets(Path(organiser.rootDir), "stare_obj")
    insert_frames(organiser.conn, vis_stare_object_template_frames(count=1, nexp=5, firstIndex=1))
    organiser.conn.commit()

    # ACT
    organiser.prepare(report=False)
    organiser.conn.close()

    # ASSERT
    after = _sets(Path(organiser.rootDir), "stare_obj")
    assert [count for _, count in before] == [1]
    assert [count for _, count in after] == [1, 1]
    assert before[0] in after
