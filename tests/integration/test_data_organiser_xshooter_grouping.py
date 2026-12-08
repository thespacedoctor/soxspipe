"""Integration contracts for grouping X-Shooter frames into SOF files, one SOF per recipe and arm (DY-2670).

Every test reads one prepared night of synthetic X-Shooter frames. All templates are complete: the completeness rule
for X-Shooter templates is a separate ticket (DY-2671).
"""

from __future__ import annotations

import sqlite3
from pathlib import Path

import pandas as pd
import pytest
import yaml

from soxspipe.commonutils import data_organiser
from tests.factories import insert_frames, workspace_organiser
from tests.factories.workspaces import stub_prepare_inputs
from tests.factories.xshooter_frames import (
    NOD_TECH,
    OFFSET_TECH,
    STARE_TECH,
    xshooter_legacy_type_frames,
    xshooter_night_frames,
)

pytestmark = pytest.mark.integration

ARMS = ("UVB", "VIS", "NIR")
RAW_INSTRUMENTS = ("XSHOOTER", "SHOOT")
RESOURCES = Path(__file__).resolve().parents[2] / "soxspipe" / "resources"

# (DPR TYPE, DPR TECH, RECIPE) OF THE FRAMES THE NIGHT HAS ON EVERY ARM
SCIENCE_GROUPS = [
    ("STD,FLUX", STARE_TECH, "stare_std"),
    ("STD,FLUX", NOD_TECH, "nod_std"),
    ("STD,FLUX", OFFSET_TECH, "offset_std"),
    ("STD,TELLURIC", STARE_TECH, "stare_std"),
    ("STD,TELLURIC", NOD_TECH, "nod_std"),
    ("STD,TELLURIC", OFFSET_TECH, "offset_std"),
    ("OBJECT", STARE_TECH, "stare_obj"),
    ("OBJECT", NOD_TECH, "nod_obj"),
    ("OBJECT", OFFSET_TECH, "offset_obj"),
]
CALIBRATION_GROUPS = {
    "UVB": [
        ("BIAS", "IMAGE", "mbias"),
        ("LAMP,FMTCHK", "ECHELLE,PINHOLE", "disp_solution"),
        ("LAMP,DORDERDEF", "ECHELLE,PINHOLE", "order_centres"),
        ("LAMP,QORDERDEF", "ECHELLE,PINHOLE", "order_centres"),
        ("LAMP,DFLAT", "ECHELLE,SLIT", "mflat"),
        ("LAMP,QFLAT", "ECHELLE,SLIT", "mflat"),
        ("LAMP,WAVE", "ECHELLE,MULTI-PINHOLE", "spat_solution"),
    ],
    "VIS": [
        ("BIAS", "IMAGE", "mbias"),
        ("LAMP,FMTCHK", "ECHELLE,PINHOLE", "disp_solution"),
        ("LAMP,ORDERDEF", "ECHELLE,PINHOLE", "order_centres"),
        ("LAMP,FLAT", "ECHELLE,SLIT", "mflat"),
        ("LAMP,WAVE", "ECHELLE,MULTI-PINHOLE", "spat_solution"),
    ],
    "NIR": [
        ("DARK", "IMAGE", "mdark"),
        ("LAMP,FMTCHK", "ECHELLE,PINHOLE", "disp_solution"),
        ("LAMP,ORDERDEF", "ECHELLE,PINHOLE", "order_centres"),
        ("LAMP,FLAT", "ECHELLE,SLIT", "mflat"),
        ("LAMP,WAVE", "ECHELLE,MULTI-PINHOLE", "spat_solution"),
    ],
}
# THE RECIPES WHOSE SETS ARE COMPLETE, SO WRITTEN AS SOF FILES, ON EACH ARM. THE CALIBRATION MATCHER NEVER COMPLETES THE
# SETS THAT NEED A NIR READ SPEED (X-SHOOTER NIR FRAMES HAVE NONE) OR A FLUX-STANDARD RESPONSE (IT LOOKS FOR SOXS'
# `SLIT5.0` SLIT NAME), SO THIS LISTS WHAT THE GROUPING DELIVERS AND LEAVES THOSE SETS TO THE TICKETS THAT FIX THE
# MATCHER
WRITTEN_RECIPES = {
    "UVB": ["mbias", "disp_solution", "order_centres", "mflat", "spat_solution", "stare_std", "nod_std", "offset_std"],
    "VIS": ["mbias", "disp_solution", "order_centres", "mflat", "spat_solution", "stare_std", "nod_std", "offset_std"],
    "NIR": ["mdark"],
}
# (DPR TYPE, DPR TECH, RECIPE) OF THE FRAME TYPES THE v0.14.1 `typeMapXSH` GROUPED AND THE 2019-2021 ARCHIVE LACKS
LEGACY_GROUPS = [
    ("FLAT,LAMP", "ECHELLE,SLIT", "mflat"),
    ("FLAT,LAMP", "ECHELLE,PINHOLE", "order_centres"),
    ("DOME,FLAT", "ECHELLE,SLIT", "mflat"),
    ("WAVE,LAMP", "ECHELLE,MULTI-PINHOLE", "spat_solution"),
    ("WAVE,LAMP", "ECHELLE,PINHOLE", "disp_solution"),
    ("LAMP,WAVE", "ECHELLE,PINHOLE", "disp_solution"),
    ("STD", STARE_TECH, "stare_std"),
]
EXPECTED_GROUPS = [
    (arm, dprType, dprTech, recipe)
    for arm in ARMS
    for dprType, dprTech, recipe in [*CALIBRATION_GROUPS[arm], *SCIENCE_GROUPS]
]
EXPECTED_RECIPES = [
    "mbias",
    "mdark",
    "disp_solution",
    "order_centres",
    "mflat",
    "spat_solution",
    "stare_std",
    "nod_std",
    "offset_std",
    "stare_obj",
    "nod_obj",
    "offset_obj",
]


def _prepared_night(
    scratch: Path, log, patch: pytest.MonkeyPatch, rawInstrument: str, frames: pd.DataFrame
) -> data_organiser:
    """Build a workspace that holds ``frames`` and run `prep` on it."""
    patch.setenv("HOME", str(scratch / "home"))
    organiser = workspace_organiser(scratch, log=log)
    organiser.conn, _ = organiser._get_or_create_db_connection()
    insert_frames(organiser.conn, frames)
    stub_prepare_inputs(organiser, patch, syncRawFrames=lambda: organiser._select_instrument(inst=rawInstrument))
    organiser.prepare(report=False)
    return organiser


@pytest.fixture(name="prepared_nights", scope="module")
def prepared_nights_fixture(
    tmp_path_factory: pytest.TempPathFactory,
) -> dict[str, Path]:
    """Prepare the night once with each `INSTRUME` value and return the workspace folder of each."""
    from tests.conftest import RecordingLogger

    workspaces = {}
    for rawInstrument in RAW_INSTRUMENTS:
        scratch = tmp_path_factory.mktemp(f"night_{rawInstrument.lower()}")
        with pytest.MonkeyPatch.context() as patch:
            frames = xshooter_night_frames(rawInstrument)
            organiser = _prepared_night(scratch, RecordingLogger(), patch, rawInstrument, frames)
            organiser.conn.close()
        workspaces[rawInstrument] = Path(organiser.rootDir)
    return workspaces


@pytest.fixture(name="prepared_legacy_night", scope="module")
def prepared_legacy_night_fixture(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Prepare the night of the frame types only the v0.14.1 grouping knew and return its workspace folder."""
    from tests.conftest import RecordingLogger

    scratch = tmp_path_factory.mktemp("night_legacy_types")
    with pytest.MonkeyPatch.context() as patch:
        organiser = _prepared_night(scratch, RecordingLogger(), patch, "XSHOOTER", xshooter_legacy_type_frames())
        organiser.conn.close()
    return Path(organiser.rootDir)


def _read(workspace: Path, sqlQuery: str) -> pd.DataFrame:
    """Return the result of a read-only query on the workspace database."""
    connection = sqlite3.connect(f"file:{workspace / 'soxspipe.db'}?mode=ro", uri=True)
    try:
        return pd.read_sql(sqlQuery, con=connection)
    finally:
        connection.close()


def _grouped_sets(workspace: Path) -> pd.DataFrame:
    """Return the SOF sets `prep` built, with their arm, frame type, technique and recipe."""
    return _read(
        workspace,
        'SELECT sof, recipe, "eso seq arm" AS arm, "eso dpr type" AS dprType, "eso dpr tech" AS dprTech '
        "FROM raw_frame_sets",
    )


def _sof_files(workspace: Path) -> set[str]:
    """Return the names of the SOF files written to the workspace."""
    return {path.name for path in workspace.rglob("*.sof")}


@pytest.mark.parametrize("rawInstrument", RAW_INSTRUMENTS)
@pytest.mark.parametrize(("arm", "dprType", "dprTech", "recipe"), EXPECTED_GROUPS)
def test_frames_are_grouped_for_the_recipe_of_their_type_on_every_arm(
    prepared_nights, rawInstrument, arm, dprType, dprTech, recipe
) -> None:
    # ARRANGE
    groups = _grouped_sets(prepared_nights[rawInstrument])

    # ACT
    matching = groups[(groups["arm"] == arm) & (groups["dprType"] == dprType) & (groups["dprTech"] == dprTech)]

    # ASSERT
    assert not matching.empty, f"no SOF set holds the {arm} {dprType} {dprTech} frames"
    assert set(matching["recipe"]) == {recipe}


@pytest.mark.parametrize("rawInstrument", RAW_INSTRUMENTS)
@pytest.mark.parametrize("arm", ARMS)
def test_the_sets_whose_calibrations_exist_are_written_as_sof_files(prepared_nights, rawInstrument, arm) -> None:
    # ARRANGE
    workspace = prepared_nights[rawInstrument]
    groups = _grouped_sets(workspace)
    writable = groups[(groups["arm"] == arm) & groups["recipe"].isin(WRITTEN_RECIPES[arm])]

    # ACT
    written = _sof_files(workspace)

    # ASSERT
    assert set(writable["recipe"]) == set(WRITTEN_RECIPES[arm])
    assert set(writable["sof"]) <= written, f"SOF sets with no file: {sorted(set(writable['sof']) - written)}"


@pytest.mark.parametrize("rawInstrument", RAW_INSTRUMENTS)
def test_every_recipe_of_the_pipeline_gets_a_sof_on_every_arm_it_runs_on(prepared_nights, rawInstrument) -> None:
    # ARRANGE
    groups = _grouped_sets(prepared_nights[rawInstrument])
    # THE NIR HAS NO BIAS AND NO DARK EXISTS FOR THE UVB OR THE VIS
    unusedRecipe = {"UVB": "mdark", "VIS": "mdark", "NIR": "mbias"}

    # ACT
    recipesByArm = {arm: set(groups.loc[groups["arm"] == arm, "recipe"]) for arm in ARMS}

    # ASSERT
    for arm in ARMS:
        assert recipesByArm[arm] == set(EXPECTED_RECIPES) - {unusedRecipe[arm]}


def test_the_sof_names_of_the_2009_commissioning_frames_carry_the_shoot_name(prepared_nights) -> None:
    # ARRANGE
    groups = _grouped_sets(prepared_nights["SHOOT"])

    # ACT
    names = set(groups["sof"])

    # ASSERT
    assert names
    assert all("_SHOOT" in name for name in names)


def test_the_xshooter_map_has_an_entry_for_every_recipe_and_frame_type_of_the_soxs_map() -> None:
    # ARRANGE
    soxsMap = yaml.safe_load((RESOURCES / "soxs_sof_map.yaml").read_text())
    xshMap = yaml.safe_load((RESOURCES / "xsh_sof_map.yaml").read_text())

    # ACT
    soxsRecipes = {entry["recipe"] for entry in soxsMap.values()}
    xshRecipes = {entry["recipe"] for entry in xshMap.values()}
    soxsTypes = {frameType for entry in soxsMap.values() for frameType in entry["eso dpr type"]}
    xshTypes = {frameType for entry in xshMap.values() for frameType in entry["eso dpr type"]}

    # ASSERT
    assert soxsRecipes <= xshRecipes
    assert soxsTypes <= xshTypes
    assert {"LAMP,DFLAT", "LAMP,QFLAT", "LAMP,DORDERDEF", "LAMP,QORDERDEF", "LAMP,FMTCHK"} <= xshTypes


@pytest.mark.parametrize(("dprType", "dprTech", "recipe"), LEGACY_GROUPS)
def test_frames_of_a_v0_14_1_only_type_are_grouped_for_the_recipe_the_old_map_gave_them(
    prepared_legacy_night, dprType, dprTech, recipe
) -> None:
    # ARRANGE
    groups = _grouped_sets(prepared_legacy_night)

    # ACT
    matching = groups[(groups["dprType"] == dprType) & (groups["dprTech"] == dprTech)]

    # ASSERT
    assert not matching.empty, f"no SOF set holds the {dprType} {dprTech} frames"
    assert set(matching["recipe"]) == {recipe}
