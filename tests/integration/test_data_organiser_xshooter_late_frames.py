"""Integration contracts for X-Shooter frames that arrive after their set was grouped (DY-2671).

A stacked calibration group ignores the observation block and the template size, so a late frame of another
observation block rejoins the SOF of its setup and night. A science frame of another observation block does not.
"""

from __future__ import annotations

import sqlite3
from pathlib import Path

import pytest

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
