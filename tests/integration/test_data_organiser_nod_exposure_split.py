"""`prep` warns when it splits a nodding template by exposure time, and still writes one SOF for each (DY-2702)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from tests.factories import insert_frames, workspace_organiser
from tests.factories.workspaces import stub_prepare_inputs
from tests.factories.xshooter_frames import STARE_TECH, split_nod_template_frames

pytestmark = pytest.mark.integration

VIS_EXPTIMES = (1886.0, 961.0)
UVB_EXPTIMES = (1980.0, 966.0)


def _prepare(
    scratch: Path, log: Any, patch: pytest.MonkeyPatch, frames: pd.DataFrame, rawInstrument: str = "XSHOOTER"
) -> tuple[dict[str, int], list[str], Path]:
    """Run `prep` twice on ``frames``; return each science set's frame count, the split warnings and the workspace."""
    patch.setenv("HOME", str(scratch / "home"))
    organiser = workspace_organiser(scratch, log=log)
    organiser.conn, _ = organiser._get_or_create_db_connection()
    insert_frames(organiser.conn, frames)
    stub_prepare_inputs(organiser, patch, syncRawFrames=lambda: organiser._select_instrument(inst=rawInstrument))
    organiser.prepare(report=False)
    organiser.prepare(report=False)
    sets = dict(
        organiser.conn.execute("SELECT sof, counts FROM raw_frame_sets WHERE \"eso dpr catg\" = 'SCIENCE'").fetchall()
    )
    organiser.conn.close()
    warnings = [message for level, message in log.messages if level == "warning" and "nodding template" in message]
    return sets, warnings, Path(organiser.rootDir)


def test_a_split_nod_template_gives_one_warning_for_all_its_arms_and_keeps_its_sofs(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    frames = split_nod_template_frames({"VIS": VIS_EXPTIMES, "UVB": UVB_EXPTIMES, "NIR": (600.0, 600.0)})

    # ACT
    sets, warnings, _ = _prepare(tmp_path, log, monkeypatch, frames)

    # ASSERT
    assert sorted(sets.values()) == [1, 1, 1, 1, 2]
    for exptime in ("1886_0S", "961_0S", "1980_0S", "966_0S", "600_0S"):
        assert sum(f"_{exptime}_" in sof for sof in sets) == 1
    assert len(warnings) == 1
    assert "`XSHOOTER_OBJECT` of `J0256-2137`, started 2024-01-02T00:00:00" in warnings[0]
    assert "VIS: 1886 s, 961 s" in warnings[0]
    assert "UVB: 1980 s, 966 s" in warnings[0]
    assert "NIR" not in warnings[0]
    assert "stare mode" in warnings[0]


def test_the_sofs_of_a_split_nod_standard_are_still_written_one_for_each_exposure_time(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    frames = split_nod_template_frames({"VIS": VIS_EXPTIMES}, dprType="STD,FLUX", hasCalibrations=True)

    # ACT
    sets, warnings, workspace = _prepare(tmp_path, log, monkeypatch, frames)

    # ASSERT
    written = {path.name: path.read_text() for path in workspace.rglob("*.sof") if path.name in sets}
    assert len(sets) == 2
    assert set(written) == set(sets)
    assert sorted(text.count("xsh-00-") for text in written.values()) == [1, 1]
    assert len(warnings) == 1


def test_a_split_soxs_nod_template_is_warned_about_too(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    frames = split_nod_template_frames({"VIS": VIS_EXPTIMES}, rawInstrument="SOXS")

    # ACT
    sets, warnings, _ = _prepare(tmp_path, log, monkeypatch, frames, rawInstrument="SOXS")

    # ASSERT
    assert len(sets) == 2
    assert len(warnings) == 1


def test_a_nod_template_with_arms_of_different_exposure_times_gives_no_warning(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    frames = split_nod_template_frames({"VIS": (1886.0, 1886.0), "UVB": (1980.0, 1980.0)})

    # ACT
    sets, warnings, _ = _prepare(tmp_path, log, monkeypatch, frames)

    # ASSERT
    assert len(sets) == 2
    assert warnings == []


def test_a_split_stare_template_gives_no_warning(log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE
    frames = split_nod_template_frames({"VIS": VIS_EXPTIMES}, dprTech=STARE_TECH)

    # ACT
    sets, warnings, _ = _prepare(tmp_path, log, monkeypatch, frames)

    # ASSERT
    assert len(sets) == 2
    assert warnings == []
