"""Integration contracts for X-Shooter frames that sit in incomplete templates (DY-2671).

`ESO TPL NEXP` of an X-Shooter template counts the exposures of every arm, so the frames of one arm never reach it, and
an archive download often holds only part of a template. `prep` groups the frames by setup and night instead, and
skips a group that is below the minimum frame count of its SOF map entry. The SOXS rule is unchanged: an incomplete
template is dropped.
"""

from __future__ import annotations

import sqlite3
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from soxspipe.commonutils import data_organiser
from tests.conftest import RecordingLogger
from tests.factories import insert_frames, workspace_organiser
from tests.factories.workspaces import stub_prepare_inputs
from tests.factories.xshooter_frames import (
    incomplete_template_frames,
    partial_bias_template_frames,
    repeated_object_template_frames,
)

pytestmark = pytest.mark.integration

RAW_INSTRUMENTS = ("XSHOOTER", "SHOOT")


# A `raw_frames_valid` VIEW THAT ASKS EVERY TEMPLATE TO BE COMPLETE, AS THE TEMPLATE'S DID BEFORE DY-2671
OLD_VIEW = (
    'CREATE VIEW raw_frames_valid AS SELECT * FROM raw_frames WHERE "ignore" = 0 AND simulation = 0 '
    'AND set_size = "eso tpl nexp"'
)


def _prepared(
    scratch: Path,
    log: Any,
    patch: pytest.MonkeyPatch,
    rawInstrument: str,
    frames: pd.DataFrame,
    hasOldView: bool = False,
) -> data_organiser:
    """Build a workspace that holds ``frames`` (taken with ``rawInstrument``) and run `prep` on it.

    With ``hasOldView`` the workspace database holds the `raw_frames_valid` view of an older template.
    """
    patch.setenv("HOME", str(scratch / "home"))
    organiser = workspace_organiser(scratch, log=log)
    organiser.conn, _ = organiser._get_or_create_db_connection()
    if hasOldView:
        organiser.conn.execute("DROP VIEW raw_frames_valid")
        organiser.conn.execute(OLD_VIEW)
    insert_frames(organiser.conn, frames)
    stub_prepare_inputs(organiser, patch, syncRawFrames=lambda: organiser._select_instrument(inst=rawInstrument))
    organiser.prepare(report=False)
    return organiser


def _prepared_night(
    scratch: Path, rawInstrument: str, frames: pd.DataFrame, hasOldView: bool = False
) -> dict[str, Any]:
    """Prepare ``frames`` with ``rawInstrument`` and return the workspace folder and the log."""
    log = RecordingLogger()
    with pytest.MonkeyPatch.context() as patch:
        organiser = _prepared(scratch, log, patch, rawInstrument, frames, hasOldView)
        organiser.conn.close()
    return {"workspace": Path(organiser.rootDir), "log": log}


@pytest.fixture(name="xsh_night", scope="module", params=RAW_INSTRUMENTS)
def xsh_night_fixture(request: pytest.FixtureRequest, tmp_path_factory: pytest.TempPathFactory) -> dict[str, Any]:
    """Prepare the incomplete templates once with each X-Shooter `INSTRUME` value."""
    return _prepared_night(
        tmp_path_factory.mktemp(f"incomplete_{request.param.lower()}"),
        request.param,
        incomplete_template_frames(request.param),
    )


@pytest.fixture(name="soxs_night", scope="module")
def soxs_night_fixture(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Any]:
    """Prepare the same incomplete templates as SOXS frames."""
    return _prepared_night(tmp_path_factory.mktemp("incomplete_soxs"), "SOXS", incomplete_template_frames("SOXS"))


def _sets(workspace: Path, recipe: str) -> pd.DataFrame:
    """Return the SOF sets of ``recipe`` that `prep` built, with their arm and frame count."""
    connection = sqlite3.connect(f"file:{workspace / 'soxspipe.db'}?mode=ro", uri=True)
    try:
        return pd.read_sql(
            'SELECT sof, "eso seq arm" AS arm, counts FROM raw_frame_sets WHERE recipe = ?',
            con=connection,
            params=(recipe,),
        )
    finally:
        connection.close()


def test_an_incomplete_xshooter_bias_template_is_grouped_for_mbias(xsh_night: dict[str, Any]) -> None:
    # ARRANGE: THE PREPARED NIGHT IS A MODULE FIXTURE

    # ACT
    mbiasSets = _sets(xsh_night["workspace"], "mbias")

    # ASSERT
    uvbSets = mbiasSets[mbiasSets["arm"] == "UVB"]
    assert uvbSets["counts"].tolist() == [4]
    sofPath = next(xsh_night["workspace"].rglob(uvbSets["sof"].iloc[0]))
    assert len(sofPath.read_text().splitlines()) == 4


def test_an_incomplete_xshooter_flat_template_is_grouped_for_mflat(xsh_night: dict[str, Any]) -> None:
    # ARRANGE: THE PREPARED NIGHT IS A MODULE FIXTURE

    # ACT
    mflatSets = _sets(xsh_night["workspace"], "mflat")

    # ASSERT
    assert mflatSets["counts"].tolist() == [4]


def test_an_xshooter_group_below_its_minimum_is_skipped(xsh_night: dict[str, Any]) -> None:
    # ARRANGE: THE PREPARED NIGHT IS A MODULE FIXTURE

    # ACT
    mbiasSets = _sets(xsh_night["workspace"], "mbias")

    # ASSERT
    assert "VIS" not in set(mbiasSets["arm"])


def test_a_skipped_xshooter_group_is_warned_about_once_with_its_setup_and_its_count(
    xsh_night: dict[str, Any],
) -> None:
    # ARRANGE: THE PREPARED NIGHT IS A MODULE FIXTURE

    # ACT
    skipped = [text for level, text in xsh_night["log"].messages if level == "warning" and "skipped" in text]

    # ASSERT: `prep` GROUPS THE FRAMES TWICE, AND THE ONE VIS BIAS GROUP BELOW THE MINIMUM IS REPORTED ONCE
    assert len(skipped) == 1
    assert "_VIS_1X1_FAST_MBIAS_" in skipped[0]
    assert "2 frames" in skipped[0]
    assert "minimum of 3" in skipped[0]


def test_an_incomplete_soxs_template_is_still_dropped(soxs_night: dict[str, Any]) -> None:
    # ARRANGE: THE PREPARED NIGHT IS A MODULE FIXTURE

    # ACT
    mbiasSets = _sets(soxs_night["workspace"], "mbias")
    mflatSets = _sets(soxs_night["workspace"], "mflat")

    # ASSERT
    assert mbiasSets.empty
    assert mflatSets.empty


def test_prep_brings_the_view_of_an_older_workspace_up_to_date(tmp_path: Path) -> None:
    # ARRANGE
    night = _prepared_night(tmp_path, "XSHOOTER", incomplete_template_frames(), hasOldView=True)

    # ACT
    mbiasSets = _sets(night["workspace"], "mbias")

    # ASSERT
    assert mbiasSets["counts"].tolist() == [4]


def test_two_partial_xshooter_bias_templates_of_one_setup_and_night_are_one_group(tmp_path: Path) -> None:
    # ARRANGE
    night = _prepared_night(tmp_path, "XSHOOTER", partial_bias_template_frames())

    # ACT
    mbiasSets = _sets(night["workspace"], "mbias")

    # ASSERT
    assert mbiasSets["counts"].tolist() == [4]
    assert not [text for level, text in night["log"].messages if level == "warning" and "skipped" in text]


def test_two_observation_blocks_of_one_xshooter_object_are_not_merged(tmp_path: Path) -> None:
    # ARRANGE
    night = _prepared_night(tmp_path, "XSHOOTER", repeated_object_template_frames())

    # ACT
    stareSets = _sets(night["workspace"], "stare_obj")

    # ASSERT
    assert stareSets["counts"].tolist() == [1, 1]
