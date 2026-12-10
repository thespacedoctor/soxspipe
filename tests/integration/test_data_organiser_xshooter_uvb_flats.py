"""Integration contracts for the X-Shooter UVB master-flat SOF, which holds the flats of both UVB lamps (DY-2704).

The UVB master flat stitches a D2-lamp flat (`LAMP,DFLAT`) and a QTH-lamp flat (`LAMP,QFLAT`), each normalised against
the order table of its own lamp. `prep` must write one SOF with the flats of both lamps and an order table for each.
The SOXS SOFs must not change (DY-2664, decision 6).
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
from tests.factories.xshooter_frames import soxs_lamp_off_frames, xshooter_night_frames

pytestmark = pytest.mark.integration

D2_FLAT_TAG = "LAMP,DFLAT_UVB"
QTH_FLAT_TAG = "LAMP,QFLAT_UVB"
ORDER_TABLE_TAG = "ORDER_TAB_UVB"
# THE SETS `prep` GROUPED FROM THE SOXS VIS LAMP-OFF NIGHT BEFORE DY-2704: (SOF, RECIPE, DPR TYPE, DPR TECH, FRAMES)
SOXS_SETS = {
    (
        "20240102T002001_VIS_1X1_FAST_DISP_SOLUTION_THAR_PIN_ROW_10_0S_SOXS.sof",
        "disp_solution",
        "LAMP,WAVE",
        "IMAGE",
        1,
    ),
    (
        "20240102T003001_VIS_1X1_FAST_DISP_SOLUTION_THAR_PIN_ROW_10_0S_SOXS.sof",
        "disp_solution",
        "LAMP,WAVE",
        "IMAGE",
        1,
    ),
    (
        "20240102T003000_VIS_1X1_FAST_DISP_SOLUTION_THAR_PIN_ROW_10_0S_SOXS.sof",
        "disp_solution",
        "LAMP,WAVE",
        "ECHELLE,PINHOLE",
        1,
    ),
    ("20240102T000001_VIS_1X1_FAST_OLOC_VIS_FF_0_9X11_10_0S_SOXS.sof", "order_centres", "LAMP,FLAT", "IMAGE", 5),
    ("20240102T001001_VIS_1X1_FAST_OLOC_VIS_FF_PIN_ROW_10_0S_SOXS.sof", "order_centres", "LAMP,FLAT", "IMAGE", 1),
    (
        "20240102T001000_VIS_1X1_FAST_OLOC_VIS_FF_PIN_ROW_10_0S_SOXS.sof",
        "order_centres",
        "LAMP,FLAT",
        "ECHELLE,PINHOLE",
        1,
    ),
    ("20240102T000000_VIS_1X1_FAST_MFLAT_VIS_FF_0_9X11_10_0S_SOXS.sof", "mflat", "LAMP,FLAT", "ECHELLE,SLIT", 5),
    ("20240102T000001_VIS_1X1_FAST_MFLAT_VIS_FF_0_9X11_10_0S_SOXS.sof", "mflat", "LAMP,FLAT", "IMAGE", 5),
    (
        "20240102T002001_VIS_1X1_FAST_SPAT_SOLUTION_THAR_PIN_ROW_10_0S_SOXS.sof",
        "spat_solution",
        "LAMP,WAVE",
        "IMAGE",
        1,
    ),
    (
        "20240102T003001_VIS_1X1_FAST_SPAT_SOLUTION_THAR_PIN_ROW_10_0S_SOXS.sof",
        "spat_solution",
        "LAMP,WAVE",
        "IMAGE",
        1,
    ),
    (
        "20240102T002000_VIS_1X1_FAST_SPAT_SOLUTION_THAR_PIN_ROW_10_0S_SOXS.sof",
        "spat_solution",
        "LAMP,WAVE",
        "ECHELLE,MULTI-PINHOLE",
        1,
    ),
}


def _prepared_night(scratch: Path, log: Any, patch: pytest.MonkeyPatch, rawInstrument: str, frames) -> data_organiser:
    """Build a workspace that holds ``frames`` and run `prep` on it."""
    patch.setenv("HOME", str(scratch / "home"))
    organiser = workspace_organiser(scratch, log=log)
    organiser.conn, _ = organiser._get_or_create_db_connection()
    insert_frames(organiser.conn, frames)
    stub_prepare_inputs(organiser, patch, syncRawFrames=lambda: organiser._select_instrument(inst=rawInstrument))
    organiser.prepare(report=False)
    return organiser


def _prepared_workspace(factory: pytest.TempPathFactory, name: str, rawInstrument: str, frames) -> Path:
    """Prepare ``frames`` in a new workspace and return its folder."""
    scratch = factory.mktemp(name)
    with pytest.MonkeyPatch.context() as patch:
        organiser = _prepared_night(scratch, RecordingLogger(), patch, rawInstrument, frames)
        organiser.conn.close()
    return Path(organiser.rootDir)


@pytest.fixture(name="xsh_night", scope="module")
def xsh_night_fixture(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Prepare one complete X-Shooter night and return its workspace folder."""
    return _prepared_workspace(tmp_path_factory, "xsh_uvb_flats", "XSHOOTER", xshooter_night_frames("XSHOOTER"))


@pytest.fixture(name="soxs_night", scope="module")
def soxs_night_fixture(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Prepare the SOXS VIS lamp templates and return the workspace folder."""
    return _prepared_workspace(tmp_path_factory, "soxs_flats", "SOXS", soxs_lamp_off_frames())


def _sof_rows(workspace: Path, recipeMarker: str) -> pd.DataFrame:
    """Return the SOF map rows of the SOFs whose name holds ``recipeMarker``."""
    connection = sqlite3.connect(f"file:{workspace / 'soxspipe.db'}?mode=ro", uri=True)
    try:
        return pd.read_sql(
            "SELECT sof, file, tag FROM sof_map WHERE sof LIKE ? ORDER BY sof, file",
            con=connection,
            params=(f"%{recipeMarker}%",),
        )
    finally:
        connection.close()


def _arm_mflat_sofs(workspace: Path, arm: str) -> pd.DataFrame:
    """Return the SOF map rows of the master-flat SOFs of one arm."""
    rows = _sof_rows(workspace, "_MFLAT_")
    return rows[rows["sof"].str.contains(f"_{arm}_")]


def test_the_uvb_master_flat_sof_holds_the_flats_of_both_lamps(xsh_night) -> None:
    # ARRANGE
    rows = _arm_mflat_sofs(xsh_night, "UVB")

    # ACT
    sofs = set(rows["sof"])
    tags = rows["tag"].value_counts().to_dict()

    # ASSERT
    assert len(sofs) == 1, f"expected one UVB mflat SOF, found {sorted(sofs)}"
    assert tags[D2_FLAT_TAG] == 5
    assert tags[QTH_FLAT_TAG] == 5


def test_the_uvb_master_flat_sof_lists_the_order_table_of_each_lamp(xsh_night) -> None:
    # ARRANGE
    rows = _arm_mflat_sofs(xsh_night, "UVB")

    # ACT
    orderTables = sorted(rows.loc[rows["tag"] == ORDER_TABLE_TAG, "file"])

    # ASSERT
    assert len(orderTables) == 2, orderTables
    assert any("_UVB_LOW_D2_" in name for name in orderTables)
    assert any("_UVB_HIGH_" in name for name in orderTables)


def test_the_uvb_master_flat_sof_name_carries_both_lamps(xsh_night) -> None:
    # ARRANGE
    rows = _arm_mflat_sofs(xsh_night, "UVB")

    # ACT
    (sof,) = set(rows["sof"])

    # ASSERT
    assert "_MFLAT_UVB_LOW_D2_UVB_HIGH_" in sof


@pytest.mark.parametrize("arm", ["VIS", "NIR"])
def test_the_vis_and_nir_master_flat_sofs_keep_one_lamp_flat_type_and_one_order_table(xsh_night, arm) -> None:
    # ARRANGE
    rows = _arm_mflat_sofs(xsh_night, arm)

    # ACT
    sofs = set(rows["sof"])
    flatTags = set(rows.loc[rows["tag"].str.startswith("LAMP"), "tag"])
    orderTables = rows.loc[rows["tag"] == f"ORDER_TAB_{arm}", "file"]

    # ASSERT
    assert len(sofs) == 1
    assert flatTags == {f"LAMP,FLAT_{arm}"}
    assert len(orderTables) == 1


def test_the_soxs_sets_do_not_change(soxs_night) -> None:
    # ARRANGE
    connection = sqlite3.connect(f"file:{soxs_night / 'soxspipe.db'}?mode=ro", uri=True)

    # ACT
    try:
        rows = connection.execute(
            'SELECT sof, recipe, "eso dpr type", "eso dpr tech", counts FROM raw_frame_sets'
        ).fetchall()
    finally:
        connection.close()

    # ASSERT
    assert set(rows) == SOXS_SETS
    assert len(rows) == len(SOXS_SETS)
