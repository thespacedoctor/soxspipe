"""Integration contracts for the product names `prep` predicts and the SOF names the recipes write them from (DY-2700).

A recipe names its products from its SOF name, so a SOF that lists the product of an earlier recipe must name the file
that recipe writes. X-Shooter SOF names once kept `DISP_SOLUTION` and `SPAT_SOLUTION` where the predicted product names
said `DSOL` and `SSOL`, so every `order_centres` run stopped on a file that did not exist.
"""

from __future__ import annotations

import sqlite3
from pathlib import Path

import pandas as pd
import pytest

from tests.conftest import RecordingLogger
from tests.factories import insert_frames, workspace_organiser
from tests.factories.workspaces import stub_prepare_inputs
from tests.factories.xshooter_frames import soxs_lamp_off_frames, xshooter_night_frames

pytestmark = pytest.mark.integration

RAW_INSTRUMENTS = ("XSHOOTER", "SHOOT")
# THE OBJECT OF THE X-SHOOTER STARE TEMPLATE THE FIXTURE RENAMES, AND THE NAME IT TAKES: A RECIPE TOKEN OF A SOF NAME
STARE_OBJECT = "AT2020xnd"
RECIPE_NAMED_OBJECT = "DISP_SOLUTION_SPAT_SOLUTION"
# (RECIPE, SOF NAME, PRODUCT FILE) OF THE SOXS ARCS: THE SHORT FORMS DSOL AND SSOL REPLACE THE RECIPE NAME AND THE LAMP
SOXS_ARC_PRODUCTS = [
    (
        "disp_solution",
        "20240102T003000_VIS_1X1_FAST_DSOL_PINHOLE_10_0S_SOXS.sof",
        "20240102T003000_VIS_1X1_FAST_DSOL_PINHOLE_10_0S_SOXS.fits",
    ),
    (
        "spat_solution",
        "20240102T002000_VIS_1X1_FAST_SSOL_MULTPIN_10_0S_SOXS.sof",
        "20240102T002000_VIS_1X1_FAST_SSOL_MULTPIN_10_0S_SOXS.fits",
    ),
    (
        "spat_solution",
        "20240102T002000_VIS_1X1_FAST_SSOL_MULTPIN_10_0S_SOXS.sof",
        "20240102T002000_VIS_1X1_FAST_SSOL_MULTPIN_10_0S_SOXS_IMAGE.fits",
    ),
]
# THE SUFFIXES OF THE PRODUCT FILES A RECIPE WRITES BESIDE ITS SOF NAME: THE DISPERSION SOLUTION IS ONE TABLE, THE
# SPATIAL SOLUTION A TABLE AND ITS IMAGE
WRITTEN_SUFFIXES = {"disp_solution": {".fits"}, "spat_solution": {".fits", "_IMAGE.fits"}}


def _prepared_night(scratch: Path, patch: pytest.MonkeyPatch, rawInstrument: str, frames: pd.DataFrame) -> Path:
    """Build a workspace that holds ``frames``, run `prep` on it and return the workspace folder."""
    patch.setenv("HOME", str(scratch / "home"))
    organiser = workspace_organiser(scratch, log=RecordingLogger())
    organiser.conn, _ = organiser._get_or_create_db_connection()
    insert_frames(organiser.conn, frames)
    stub_prepare_inputs(organiser, patch, syncRawFrames=lambda: organiser._select_instrument(inst=rawInstrument))
    organiser.prepare(report=False)
    organiser.conn.close()
    return Path(organiser.rootDir)


@pytest.fixture(name="prepared_xshooter_nights", scope="module")
def prepared_xshooter_nights_fixture(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Path]:
    """Prepare the X-Shooter night once with each `INSTRUME` value and return the workspace folder of each."""
    workspaces = {}
    for rawInstrument in RAW_INSTRUMENTS:
        scratch = tmp_path_factory.mktemp(f"night_{rawInstrument.lower()}")
        with pytest.MonkeyPatch.context() as patch:
            workspaces[rawInstrument] = _prepared_night(
                scratch, patch, rawInstrument, xshooter_night_frames(rawInstrument)
            )
    return workspaces


def _soxs_arc_frames() -> pd.DataFrame:
    """Return SOXS arc frames with the slit names SOXS writes (`PINHOLE`, `MULTPIN`) and no lamp-off frames."""
    allFrames = soxs_lamp_off_frames()
    frames = allFrames[allFrames["eso dpr tech"] != "IMAGE"]
    isMultiPinhole = frames["eso dpr tech"] == "ECHELLE,MULTI-PINHOLE"
    return frames.assign(slit=isMultiPinhole.map({True: "MULTPIN", False: "PINHOLE"}))


@pytest.fixture(name="prepared_soxs_night", scope="module")
def prepared_soxs_night_fixture(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Prepare SOXS arc templates, which make a disp_solution and a spat_solution SOF, and return the workspace."""
    scratch = tmp_path_factory.mktemp("night_soxs_arcs")
    with pytest.MonkeyPatch.context() as patch:
        return _prepared_night(scratch, patch, "SOXS", _soxs_arc_frames())


@pytest.fixture(name="prepared_recipe_named_object_night", scope="module")
def prepared_recipe_named_object_night_fixture(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Prepare an X-Shooter night whose stare object is named like the recipe tokens and return the workspace."""
    scratch = tmp_path_factory.mktemp("night_recipe_named_object")
    frames = xshooter_night_frames("XSHOOTER")
    renamed = frames.assign(object=frames["object"].replace(STARE_OBJECT, RECIPE_NAMED_OBJECT))
    with pytest.MonkeyPatch.context() as patch:
        return _prepared_night(scratch, patch, "XSHOOTER", renamed)


def _read(workspace: Path, sqlQuery: str, params: tuple[str, ...] = ()) -> pd.DataFrame:
    """Return the result of a read-only query on the workspace database."""
    connection = sqlite3.connect(f"file:{workspace / 'soxspipe.db'}?mode=ro", uri=True)
    try:
        return pd.read_sql(sqlQuery, con=connection, params=params)
    finally:
        connection.close()


def _predicted_product_names(workspace: Path, recipe: str) -> dict[str, set[str]]:
    """Return the product file names `prep` predicts for each SOF of ``recipe``."""
    products = _read(workspace, "SELECT sof, file FROM product_frames WHERE recipe = ?", (recipe,))
    return {sof: set(group["file"]) for sof, group in products.groupby("sof")}


def _written_product_names(sofName: str, recipe: str) -> set[str]:
    """Return the product file names the recipe writes for the SOF ``sofName``, which are named from the SOF name."""
    stem = sofName.removesuffix(".sof")
    return {stem + suffix for suffix in WRITTEN_SUFFIXES[recipe]}


@pytest.mark.parametrize("rawInstrument", RAW_INSTRUMENTS)
@pytest.mark.parametrize("recipe", sorted(WRITTEN_SUFFIXES))
def test_the_predicted_xshooter_product_names_are_the_names_the_recipe_writes(
    prepared_xshooter_nights, rawInstrument, recipe
) -> None:
    # ARRANGE
    predicted = _predicted_product_names(prepared_xshooter_nights[rawInstrument], recipe)

    # ACT
    written = {sof: _written_product_names(sof, recipe) for sof in predicted}

    # ASSERT
    assert predicted
    assert predicted == written


@pytest.mark.parametrize("rawInstrument", RAW_INSTRUMENTS)
@pytest.mark.parametrize("arm", ["UVB", "VIS"])
def test_an_xshooter_order_centres_sof_lists_a_disp_solution_product_the_recipe_writes(
    prepared_xshooter_nights, rawInstrument, arm
) -> None:
    # ARRANGE
    workspace = prepared_xshooter_nights[rawInstrument]
    dispSofs = _read(
        workspace,
        "SELECT DISTINCT sof FROM raw_frame_sets WHERE recipe = 'disp_solution' AND \"eso seq arm\" = ?",
        (arm,),
    )
    written = set().union(*(_written_product_names(sof, "disp_solution") for sof in dispSofs["sof"]))
    centresSofs = [path for path in workspace.rglob("*.sof") if f"_{arm}_" in path.name and "_OLOC_" in path.name]

    # ACT
    listed = {
        Path(line.split()[0]).name
        for sofPath in centresSofs
        for line in sofPath.read_text().splitlines()
        if line.split()[-1].startswith("DISP_TAB")
    }

    # ASSERT
    assert centresSofs
    assert listed
    assert listed <= written


def test_the_soxs_sof_names_and_product_paths_of_the_arcs_are_unchanged(prepared_soxs_night) -> None:
    # ARRANGE
    products = _read(
        prepared_soxs_night,
        "SELECT DISTINCT recipe, sof, file FROM product_frames "
        "WHERE recipe IN ('disp_solution', 'spat_solution') ORDER BY recipe, sof, file",
    )

    # ACT
    pinned = [tuple(row) for row in products.itertuples(index=False)]

    # ASSERT
    assert pinned == SOXS_ARC_PRODUCTS


def test_an_xshooter_object_named_like_a_recipe_keeps_its_name_in_the_science_sof(
    prepared_recipe_named_object_night,
) -> None:
    # ARRANGE
    sofs = _read(
        prepared_recipe_named_object_night,
        "SELECT DISTINCT sof FROM raw_frame_sets WHERE recipe = 'stare_obj'",
    )

    # ACT
    names = set(sofs["sof"])

    # ASSERT
    assert any(name.endswith(f"_{RECIPE_NAMED_OBJECT}.sof") for name in names), sorted(names)
