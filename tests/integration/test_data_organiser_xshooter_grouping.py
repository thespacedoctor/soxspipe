"""Integration contracts for grouping X-Shooter frames into SOF files, one SOF per recipe and arm (DY-2670).

Every test reads one prepared night of synthetic X-Shooter frames. All templates are complete: the frames of incomplete
templates have their own tests in `test_data_organiser_xshooter_completeness.py` (DY-2671).
"""

from __future__ import annotations

import sqlite3
from pathlib import Path
from typing import Any

import pandas as pd
import pytest
import yaml

from soxspipe.commonutils import data_organiser
from tests.conftest import RecordingLogger
from tests.factories import insert_frames, workspace_organiser
from tests.factories.workspaces import stub_prepare_inputs
from tests.factories.xshooter_frames import (
    GENOFFSET_TECH,
    NOD_TECH,
    OFFSET_TECH,
    STARE_TECH,
    soxs_lamp_off_frames,
    xshooter_legacy_type_frames,
    xshooter_night_frames,
    xshooter_wide_slit_standard_frames,
)

pytestmark = pytest.mark.integration

ARMS = ("UVB", "VIS", "NIR")
ANY_TECH = "*"
RAW_INSTRUMENTS = ("XSHOOTER", "SHOOT")
RESOURCES = Path(__file__).resolve().parents[2] / "soxspipe" / "resources"

# (DPR TYPE, DPR TECH, RECIPE) OF THE FRAMES THE NIGHT HAS ON EVERY ARM
SCIENCE_GROUPS = [
    ("STD,FLUX", STARE_TECH, "stare_std"),
    ("STD,FLUX", NOD_TECH, "nod_std"),
    ("STD,TELLURIC", STARE_TECH, "stare_std"),
    ("STD,TELLURIC", NOD_TECH, "nod_std"),
    ("OBJECT", STARE_TECH, "stare_obj"),
    ("OBJECT", NOD_TECH, "nod_obj"),
    ("OBJECT", OFFSET_TECH, "offset_obj"),
    ("OBJECT,ASYNC", STARE_TECH, "stare_obj"),
    ("OBJECT,ASYNC", NOD_TECH, "nod_obj"),
    ("OBJECT,ASYNC", OFFSET_TECH, "offset_obj"),
]
CALIBRATION_GROUPS = {
    "UVB": [
        ("BIAS", "IMAGE", "mbias"),
        ("LAMP,FMTCHK", "ECHELLE,PINHOLE", "disp_solution"),
        ("LAMP,DORDERDEF", "ECHELLE,PINHOLE", "order_centres"),
        ("LAMP,QORDERDEF", "ECHELLE,PINHOLE", "order_centres"),
        # THE QTH-LAMP FLATS (`LAMP,QFLAT`) JOIN THE SET OF THE D2-LAMP FLATS, WHICH TAKES THE TYPE OF ITS FIRST FRAME.
        # `test_data_organiser_xshooter_uvb_flats.py` CHECKS THAT SET (DY-2704)
        ("LAMP,DFLAT", "ECHELLE,SLIT", "mflat"),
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
# SETS THAT NEED A FLUX-STANDARD RESPONSE (IT LOOKS FOR SOXS' `SLIT5.0` SLIT NAME), SO THIS LISTS WHAT THE GROUPING
# DELIVERS AND LEAVES THOSE SETS TO THE TICKET THAT FIXES THE MATCHER: DY-2695
WRITTEN_RECIPES = {
    "UVB": ["mbias", "disp_solution", "order_centres", "mflat", "spat_solution", "stare_std", "nod_std"],
    "VIS": ["mbias", "disp_solution", "order_centres", "mflat", "spat_solution", "stare_std", "nod_std"],
    "NIR": ["mdark", "disp_solution", "order_centres", "mflat", "spat_solution", "stare_std", "nod_std"],
}
# (DPR TYPE, DPR TECH, RECIPE) OF THE FRAME TYPES THE v0.14.1 `typeMapXSH` GROUPED AND THE 2019-2021 ARCHIVE LACKS
LEGACY_GROUPS = [
    ("FLAT,LAMP", "ECHELLE,SLIT", "mflat"),
    ("FLAT,LAMP", "ECHELLE,PINHOLE", "order_centres"),
    ("WAVE,LAMP", "ECHELLE,MULTI-PINHOLE", "spat_solution"),
    ("WAVE,LAMP", "ECHELLE,PINHOLE", "disp_solution"),
    ("LAMP,WAVE", "ECHELLE,PINHOLE", "disp_solution"),
    ("STD", STARE_TECH, "stare_std"),
    ("STD", NOD_TECH, "nod_std"),
]
# THE NUMBER OF SETS THE `IMAGE` (LAMP-OFF) ROWS OF A FLAT OR ARC TYPE FORM FOR EACH RECIPE THAT LISTS `IMAGE`. EACH
# LAMP-OFF TEMPLATE FORMS ITS OWN SET PER RECIPE IT MATCHES: THE SLIT FLAT TEMPLATE FEEDS MFLAT AND ORDER_CENTRES, THE
# PINHOLE FLAT TEMPLATE ONLY ORDER_CENTRES, AND EVERY ARC TEMPLATE BOTH ARC RECIPES. A FRAME TYPE OF THE SAME SHAPE
# GIVES THE SAME COUNTS IN BOTH MAPS
FLAT_IMAGE_SETS = {"mflat": 1, "order_centres": 2}
TWO_ARC_TEMPLATE_IMAGE_SETS = {"disp_solution": 2, "spat_solution": 2}
ONE_ARC_TEMPLATE_IMAGE_SETS = {"disp_solution": 1, "spat_solution": 1}
IMAGE_ROUTES = [
    pytest.param("XSHOOTER", "FLAT,LAMP", FLAT_IMAGE_SETS, id="xsh-flat-lamp"),
    pytest.param("XSHOOTER", "WAVE,LAMP", TWO_ARC_TEMPLATE_IMAGE_SETS, id="xsh-wave-lamp"),
    pytest.param("XSHOOTER", "LAMP,WAVE", ONE_ARC_TEMPLATE_IMAGE_SETS, id="xsh-lamp-wave"),
    pytest.param("SOXS", "LAMP,FLAT", FLAT_IMAGE_SETS, id="soxs-lamp-flat"),
    pytest.param("SOXS", "LAMP,WAVE", TWO_ARC_TEMPLATE_IMAGE_SETS, id="soxs-lamp-wave"),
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
    "stare_obj",
    "nod_obj",
    "offset_obj",
]


def _prepared_night(
    scratch: Path, log: Any, patch: pytest.MonkeyPatch, rawInstrument: str, frames: pd.DataFrame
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
    scratch = tmp_path_factory.mktemp("night_legacy_types")
    with pytest.MonkeyPatch.context() as patch:
        organiser = _prepared_night(scratch, RecordingLogger(), patch, "XSHOOTER", xshooter_legacy_type_frames())
        organiser.conn.close()
    return Path(organiser.rootDir)


@pytest.fixture(name="prepared_soxs_lamp_off_night", scope="module")
def prepared_soxs_lamp_off_night_fixture(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Prepare the SOXS lamp templates that have lamp-off partners and return their workspace folder."""
    scratch = tmp_path_factory.mktemp("night_soxs_lamp_off")
    with pytest.MonkeyPatch.context() as patch:
        organiser = _prepared_night(scratch, RecordingLogger(), patch, "SOXS", soxs_lamp_off_frames())
        organiser.conn.close()
    return Path(organiser.rootDir)


@pytest.fixture(name="prepared_wide_slit_night", scope="module")
def prepared_wide_slit_night_fixture(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Prepare the night whose flux standard is on the wide slit and return its workspace folder."""
    scratch = tmp_path_factory.mktemp("night_wide_slit_standard")
    with pytest.MonkeyPatch.context() as patch:
        frames = xshooter_wide_slit_standard_frames("XSHOOTER")
        organiser = _prepared_night(scratch, RecordingLogger(), patch, "XSHOOTER", frames)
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


def _techniques_by_recipe_and_type(sofMap: dict[str, Any]) -> dict[tuple[str, str], frozenset[str]]:
    """Return the techniques of each (recipe, frame type) pair of a SOF map, `ANY_TECH` for a null technique."""
    techniques: dict[tuple[str, str], set[str]] = {}
    for entry in sofMap.values():
        for dprType in entry["eso dpr type"]:
            pair = (entry["recipe"], dprType)
            techniques.setdefault(pair, set()).update(entry["eso dpr tech"] or [ANY_TECH])
    return {pair: frozenset(techs) for pair, techs in techniques.items()}


SOXS_MAP_TECHNIQUES = _techniques_by_recipe_and_type(yaml.safe_load((RESOURCES / "soxs_sof_map.yaml").read_text()))
XSH_MAP_TECHNIQUES = _techniques_by_recipe_and_type(yaml.safe_load((RESOURCES / "xsh_sof_map.yaml").read_text()))
# WHERE THE X-SHOOTER MAP DIFFERS FROM THE SOXS MAP FOR A (RECIPE, FRAME TYPE) PAIR OF THE SOXS MAP (ITS TECHNIQUES, OR
# NONE WHEN THE PAIR IS ABSENT). X-SHOOTER FLATS HAVE ONLY THE SLIT TECHNIQUE, SO `LAMP,FLAT` TAKES ANY TECHNIQUE AND
# NEVER MAKES AN ORDER TABLE: THE ORDER DEFINITION FRAMES ARE `LAMP,ORDERDEF` (AND `LAMP,DORDERDEF`, `LAMP,QORDERDEF`).
# X-SHOOTER OFFSET FRAMES ARE `ECHELLE,SLIT,OFFSET` ONLY (`GENOFFSET` IS SOXS), AND `PREP` IGNORES THE `STD,SKY` FRAMES,
# SO THE X-SHOOTER MAP HAS NO ROW FOR THEM (DY-2696)
DOCUMENTED_XSH_DIFFERENCES = {
    ("mflat", "LAMP,FLAT"): frozenset({ANY_TECH}),
    ("order_centres", "LAMP,FLAT"): None,
    ("offset_obj", "OBJECT"): frozenset({OFFSET_TECH}),
    ("offset_obj", "OBJECT,ASYNC"): frozenset({OFFSET_TECH}),
    ("nod_std", "STD,SKY"): None,
    ("stare_std", "STD,SKY"): None,
}


@pytest.mark.parametrize(("recipe", "dprType"), sorted(SOXS_MAP_TECHNIQUES))
def test_the_xshooter_map_routes_each_recipe_and_frame_type_pair_of_the_soxs_map_like_the_soxs_map(
    recipe, dprType
) -> None:
    # ARRANGE
    expected = DOCUMENTED_XSH_DIFFERENCES.get((recipe, dprType), SOXS_MAP_TECHNIQUES[(recipe, dprType)])

    # ACT
    techniques = XSH_MAP_TECHNIQUES.get((recipe, dprType))

    # ASSERT
    assert techniques == expected


def test_the_xshooter_map_routes_the_uvb_and_format_check_frame_types_the_soxs_map_lacks() -> None:
    # ARRANGE
    xshOnlyTypes = {"LAMP,DFLAT", "LAMP,QFLAT", "LAMP,DORDERDEF", "LAMP,QORDERDEF", "LAMP,FMTCHK"}

    # ACT
    xshTypes = {dprType for _, dprType in XSH_MAP_TECHNIQUES}
    soxsTypes = {dprType for _, dprType in SOXS_MAP_TECHNIQUES}

    # ASSERT
    assert xshOnlyTypes <= xshTypes
    assert xshOnlyTypes.isdisjoint(soxsTypes)


def test_the_xshooter_map_has_no_row_for_a_frame_type_or_technique_no_xshooter_frame_carries() -> None:
    # ARRANGE
    unusedTypes = {"DOME,FLAT", "STD,SKY"}

    # ACT
    xshTypes = {dprType for _, dprType in XSH_MAP_TECHNIQUES}
    xshTechniques = set().union(*XSH_MAP_TECHNIQUES.values())

    # ASSERT
    assert unusedTypes.isdisjoint(xshTypes)
    assert GENOFFSET_TECH not in xshTechniques


@pytest.mark.parametrize("rawInstrument", RAW_INSTRUMENTS)
def test_frames_with_the_soxs_genoffset_technique_form_no_set(prepared_nights, rawInstrument) -> None:
    # ARRANGE
    workspace = prepared_nights[rawInstrument]
    genoffsetFrames = _read(
        workspace, "SELECT COUNT(*) AS n FROM raw_frames WHERE \"eso dpr tech\" = 'ECHELLE,SLIT,GENOFFSET'"
    )

    # ACT
    groups = _grouped_sets(workspace)

    # ASSERT
    assert genoffsetFrames["n"].iloc[0] > 0
    assert GENOFFSET_TECH not in set(groups["dprTech"])


@pytest.mark.parametrize("rawInstrument", RAW_INSTRUMENTS)
def test_the_offset_standard_frames_are_ignored_and_form_no_set(prepared_nights, rawInstrument) -> None:
    # ARRANGE: X-SHOOTER TAKES NO OFFSET STANDARDS, SO PREP IGNORES THE NIGHT'S OFFSET STANDARD FRAMES (DY-2729)
    workspace = prepared_nights[rawInstrument]
    offsetStandards = _read(
        workspace,
        "SELECT ignore FROM raw_frames WHERE \"eso dpr type\" LIKE 'STD%' AND \"eso dpr tech\" = 'ECHELLE,SLIT,OFFSET'",
    )

    # ACT
    groups = _grouped_sets(workspace)

    # ASSERT
    assert len(offsetStandards) > 0
    assert set(offsetStandards["ignore"]) == {1}
    assert groups[groups["dprType"].str.startswith("STD") & (groups["dprTech"] == OFFSET_TECH)].empty


def test_dome_flat_frames_form_no_set(prepared_legacy_night) -> None:
    # ARRANGE
    domeFrames = _read(
        prepared_legacy_night, "SELECT COUNT(*) AS n FROM raw_frames WHERE \"eso dpr type\" = 'DOME,FLAT'"
    )

    # ACT
    groups = _grouped_sets(prepared_legacy_night)

    # ASSERT
    assert domeFrames["n"].iloc[0] > 0
    assert "DOME,FLAT" not in set(groups["dprType"])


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


@pytest.mark.parametrize(("instrument", "dprType", "setsPerRecipe"), IMAGE_ROUTES)
def test_the_lamp_off_frames_of_a_type_form_sets_of_their_own_for_each_recipe_that_lists_image(
    prepared_legacy_night, prepared_soxs_lamp_off_night, instrument, dprType, setsPerRecipe
) -> None:
    # ARRANGE
    workspace = {"XSHOOTER": prepared_legacy_night, "SOXS": prepared_soxs_lamp_off_night}[instrument]
    groups = _grouped_sets(workspace)
    ofType = groups[groups["dprType"] == dprType]

    # ACT
    offSets = ofType[ofType["dprTech"] == "IMAGE"]
    onSets = ofType[ofType["dprTech"] != "IMAGE"]

    # ASSERT
    assert set(offSets["arm"]) == {"VIS"}
    assert offSets.groupby("recipe")["sof"].nunique().to_dict() == setsPerRecipe
    assert set(offSets["sof"]).isdisjoint(onSets["sof"])


@pytest.mark.parametrize("rawInstrument", RAW_INSTRUMENTS)
def test_the_nir_lamp_off_frames_form_no_set_of_their_own(prepared_nights, rawInstrument) -> None:
    # ARRANGE
    workspace = prepared_nights[rawInstrument]
    offFrames = _read(
        workspace,
        "SELECT COUNT(*) AS n FROM raw_frames WHERE \"eso seq arm\" = 'NIR' AND \"eso dpr tech\" = 'IMAGE' "
        "AND \"eso dpr type\" != 'DARK'",
    )

    # ACT
    groups = _grouped_sets(workspace)
    nirImageTypes = set(groups.loc[(groups["arm"] == "NIR") & (groups["dprTech"] == "IMAGE"), "dprType"])

    # ASSERT
    assert offFrames["n"].iloc[0] > 0
    assert nirImageTypes == {"DARK"}


@pytest.mark.parametrize("rawInstrument", RAW_INSTRUMENTS)
def test_the_sky_standard_frames_are_flagged_to_ignore_and_form_no_set(prepared_nights, rawInstrument) -> None:
    # ARRANGE
    workspace = prepared_nights[rawInstrument]

    # ACT
    groups = _grouped_sets(workspace)
    skyFrames = _read(workspace, "SELECT ignore FROM raw_frames WHERE \"eso dpr type\" = 'STD,SKY'")

    # ASSERT
    assert len(skyFrames.index) > 0
    assert (skyFrames["ignore"] == 1).all()
    assert "STD,SKY" not in set(groups["dprType"])


@pytest.mark.parametrize("arm", ARMS)
def test_a_science_set_is_written_once_a_wide_slit_flux_standard_has_a_response(prepared_wide_slit_night, arm) -> None:
    # ARRANGE
    sets = _grouped_sets(prepared_wide_slit_night)
    objectSets = sets[(sets["arm"] == arm) & (sets["recipe"] == "stare_obj")]

    # ACT
    written = _sof_files(prepared_wide_slit_night)

    # ASSERT
    assert len(objectSets) == 1
    assert set(objectSets["sof"]) <= written
