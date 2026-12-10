"""`prep` ignores offset-mode standard frames: SOXS and X-Shooter take no offset standards (DY-2500, DY-2729)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from soxspipe.commonutils.data_organiser import data_organiser
from tests.factories import insert_frames, workspace_organiser
from tests.factories.workspaces import stub_prepare_inputs
from tests.integration.test_data_organiser_offset_sky import FIXED_SKY_TECH, GENERIC_TECH, _offset_run

pytestmark = pytest.mark.integration

# A FLUX STANDARD OF THE STATIC LIBRARY, SO THE LIBRARY RULE DOES NOT FLAG THE FRAMES FIRST
LIBRARY_STANDARD = "GD71"
OFFSET_STANDARD_TYPES = ("STD,FLUX", "STD", "STD,TELLURIC", "STD,SKY")
REASON = "SOXS and X-Shooter take no offset standards (DY-2500, DY-2729)"


def _standard_runs(tech: str) -> pd.DataFrame:
    """Return one offset run of each standard type, each with a SKY frame, then an offset object run."""
    runs = [
        _offset_run(
            "VIS",
            tech,
            [dprType, "SKY"],
            tplStart=f"2025-12-01T0{index}:00:00",
            prefix=f"std{index}",
            firstSecond=index * 10,
        ).assign(
            **{"eso obs name": LIBRARY_STANDARD, "eso obs targ name": LIBRARY_STANDARD, "eso obs id": f"20{index}"}
        )
        for index, dprType in enumerate(OFFSET_STANDARD_TYPES)
    ]
    objectRun = _offset_run(
        "VIS", tech, ["OBJECT", "SKY"], tplStart="2025-12-01T09:00:00", prefix="obj", firstSecond=50
    )
    return pd.concat([*runs, objectRun], ignore_index=True)


def _prepared(
    tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch, frames: pd.DataFrame, instrument: str
) -> data_organiser:
    """Prepare a workspace of ``frames`` for ``instrument``, as `soxspipe prep` does, and return its organiser."""
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    organiser = workspace_organiser(tmp_path, log=log)
    organiser.conn, _ = organiser._get_or_create_db_connection()
    insert_frames(organiser.conn, frames.assign(instrume=instrument.upper()))
    stub_prepare_inputs(organiser, monkeypatch, syncRawFrames=lambda: organiser._select_instrument(inst=instrument))
    organiser.prepare(report=False)
    return organiser


def _files(organiser: data_organiser, sqlQuery: str) -> set[str]:
    return {row[0] for row in organiser.conn.execute(sqlQuery).fetchall()}


def _info_lines(log: Any) -> list[str]:
    return [message for level, message in log.messages if level == "info" and REASON in message]


@pytest.mark.parametrize(
    ("instrument", "tech"),
    [
        pytest.param("soxs", FIXED_SKY_TECH, id="soxs-fixed-sky-offset"),
        pytest.param("soxs", GENERIC_TECH, id="soxs-generic-offset"),
        pytest.param("xsh", FIXED_SKY_TECH, id="xsh-offset"),
    ],
)
def test_offset_standard_frames_are_ignored_and_put_in_no_sof(tmp_path, log, monkeypatch, instrument, tech) -> None:
    # ARRANGE
    frames = _standard_runs(tech)
    standardFiles = set(frames.loc[frames["eso dpr type"].isin(OFFSET_STANDARD_TYPES), "file"])
    standardSkyFiles = {name for name in frames["file"] if name.startswith("std") and name not in standardFiles}

    # ACT
    organiser = _prepared(tmp_path, log, monkeypatch, frames, instrument)

    # ASSERT
    ignored = _files(organiser, "SELECT file FROM raw_frames WHERE ignore = 1")
    inSofs = _files(organiser, "SELECT DISTINCT file FROM sof_map")
    standardSets = _files(organiser, "SELECT sof FROM raw_frame_sets WHERE `eso dpr type` LIKE 'STD%'")
    organiser.conn.close()
    assert standardFiles <= ignored
    assert inSofs.isdisjoint(standardFiles | standardSkyFiles)
    assert standardSets == set()
    assert _info_lines(log) == [
        f"ignored {len(standardFiles)} offset-mode standard frames: "
        f"offset-mode standard frames are not reduced: {REASON}"
    ]


def test_the_offset_object_run_is_still_grouped_beside_the_ignored_standards(tmp_path, log, monkeypatch) -> None:
    # ARRANGE
    frames = _standard_runs(FIXED_SKY_TECH)

    # ACT
    organiser = _prepared(tmp_path, log, monkeypatch, frames, "soxs")

    # ASSERT
    sets = organiser.conn.execute("SELECT recipe, counts FROM raw_frame_sets").fetchall()
    organiser.conn.close()
    assert sets == [("offset_obj", 2)]


def test_a_second_prep_logs_no_new_offset_standard_frames(tmp_path, log, monkeypatch) -> None:
    # ARRANGE
    organiser = _prepared(tmp_path, log, monkeypatch, _standard_runs(FIXED_SKY_TECH), "soxs")
    log.messages.clear()

    # ACT
    organiser.prepare(report=False)

    # ASSERT
    organiser.conn.close()
    assert _info_lines(log) == []
