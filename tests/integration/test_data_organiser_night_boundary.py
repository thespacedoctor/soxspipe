"""Integration contract: darks on both sides of the night-start boundary get agreeing SOF and product paths (DY-1371).

The night of a frame is the UTC day that began 15 hours before it, so 15:00 UTC is the boundary. GitHub #409 reported
a NIR dark set taken on 2025-11-29 from 14:04 UTC whose SOF named its master dark under one night while the recipe
wrote it under the other, because the organiser and the recipe used different night offsets. DY-1235 gave both one
offset. A dark taken at 14:04 UTC on 2025-11-29 belongs to the night of 2025-11-28; one taken at 15:05 UTC belongs to
the night of 2025-11-29.

Each side holds a complete template: a SOXS mdark set must hold every exposure of its template, and keeping a template
that crosses the boundary in one set is DY-2679.
"""

from __future__ import annotations

import sqlite3
from pathlib import Path

import pandas as pd
import pytest
from astropy.io import fits
from astropy.time import Time, TimeDelta

from soxspipe.commonutils import toolkit
from tests.factories import harvestable_raw_fits, workspace_organiser

pytestmark = pytest.mark.integration

# THE NIR DARKS OF GITHUB #409: 600 S DARKS, ONE EVERY 610 S. THE FIRST TEMPLATE ENDS BEFORE 15:00 UTC AND THE SECOND
# STARTS AFTER IT
DARK_SECONDS = 600.0
EXPOSURE_STEP_SECONDS = 610.0
BEFORE_BOUNDARY_START = Time("2025-11-29T14:04:47.846", scale="utc")
BEFORE_BOUNDARY_COUNT = 6
AFTER_BOUNDARY_START = Time("2025-11-29T15:05:47.846", scale="utc")
AFTER_BOUNDARY_COUNT = 3
NIGHT_BEFORE = "2025-11-28"
NIGHT_AFTER = "2025-11-29"
CALENDAR_DATE = "2025-11-29"
SESSION = "base"
# A SOF NAME STARTS WITH THE TIME OF ITS EARLIEST FRAME, WHICH IS WHAT THE RECIPE DATES ITS PRODUCT FROM
BEFORE_BOUNDARY_SOF_PREFIX = "20251129T140447_"
AFTER_BOUNDARY_SOF_PREFIX = "20251129T150547_"


def _by_prefix(bySof: dict[str, object]) -> dict[str, object]:
    """Key ``bySof`` by the earliest-frame time that starts each SOF name."""
    return {sof.split("_")[0] + "_": value for sof, value in bySof.items()}


def _nir_dark(path: Path, obsTime: Time, templateStart: Time, exposureNumber: int, exposureCount: int) -> None:
    """Write a good NIR dark taken at ``obsTime``, exposure ``exposureNumber`` of a template of ``exposureCount``."""
    harvestable_raw_fits(path)
    with fits.open(path, mode="update") as hdus:
        header = hdus[0].header
        header["ESO SEQ ARM"] = "NIR"
        header["ESO DET3 CAM NAME"] = "NIR"
        header["ESO DPR TYPE"] = "DARK"
        header["ESO DPR TECH"] = "IMAGE"
        header["ESO DET SOFW MODE"] = "NORMAL"
        header["ESO INS TEMP217 VAL"] = 45.0
        header["ESO INS NISE SWSIM"] = False
        header["ESO INS NISE NAME"] = "BLANK"
        header["EXPTIME"] = DARK_SECONDS
        header["MJD-OBS"] = obsTime.mjd
        header["DATE-OBS"] = obsTime.isot
        header["ESO TPL ID"] = "SOXS_nir_cal_dark"
        header["ESO TPL START"] = templateStart.isot.split(".")[0]
        header["ESO TPL EXPNO"] = exposureNumber
        header["ESO TPL NEXP"] = exposureCount


def _write_template(rootPath: Path, start: Time, count: int) -> list[str]:
    """Write one dark template of ``count`` exposures from ``start`` and return the frame names."""
    names = []
    for index in range(count):
        obsTime = start + TimeDelta(index * EXPOSURE_STEP_SECONDS, format="sec")
        name = f"SOXS.{obsTime.isot}.fits"
        _nir_dark(rootPath / name, obsTime, start, index + 1, count)
        names.append(name)
    return names


@pytest.fixture(name="prepared_boundary_workspace")
def prepared_boundary_workspace_fixture(tmp_path, log, monkeypatch) -> tuple[Path, dict[str, list[str]]]:
    """Prepare a workspace with a dark template on each side of 15:00 UTC; return its root and the frames by night."""
    organiser = workspace_organiser(tmp_path, log=log)
    rootPath = Path(organiser.rootDir)
    framesByNight = {
        NIGHT_BEFORE: _write_template(rootPath, BEFORE_BOUNDARY_START, BEFORE_BOUNDARY_COUNT),
        NIGHT_AFTER: _write_template(rootPath, AFTER_BOUNDARY_START, AFTER_BOUNDARY_COUNT),
    }
    monkeypatch.chdir(rootPath)
    organiser.prepare(report=False)
    organiser.conn.close()
    return rootPath, framesByNight


def _mdark_products(rootPath: Path) -> pd.DataFrame:
    connection = sqlite3.connect(f"file:{rootPath / 'soxspipe.db'}?mode=ro", uri=True)
    try:
        return pd.read_sql(
            "SELECT sof, filepath FROM product_frames WHERE recipe = 'mdark' ORDER BY sof", con=connection
        )
    finally:
        connection.close()


def test_each_dark_sof_lists_its_own_night_side_of_the_boundary(prepared_boundary_workspace) -> None:
    # ARRANGE
    rootPath, framesByNight = prepared_boundary_workspace
    sofFolder = rootPath / "sessions" / SESSION / "sof"

    # ACT
    listed = {
        sofPath.name: sorted(Path(line.split()[0]).name for line in sofPath.read_text().splitlines())
        for sofPath in sofFolder.glob("*_MDARK_*.sof")
    }

    # ASSERT
    assert len(listed) == 2
    assert _by_prefix(listed) == {
        BEFORE_BOUNDARY_SOF_PREFIX: sorted(framesByNight[NIGHT_BEFORE]),
        AFTER_BOUNDARY_SOF_PREFIX: sorted(framesByNight[NIGHT_AFTER]),
    }


def test_the_predicted_master_dark_path_is_the_path_the_recipe_writes(prepared_boundary_workspace) -> None:
    # ARRANGE
    rootPath, _ = prepared_boundary_workspace
    products = _mdark_products(rootPath)
    sessionPath = (rootPath / "sessions" / SESSION).resolve()

    # ACT
    recipePaths = {
        sof: Path(toolkit.predict_product_path(sof, "soxs-mdark", rootDir=str(rootPath))[0]).resolve()
        for sof in products["sof"]
    }
    organiserPaths = {row.sof: (sessionPath / row.filepath).resolve() for row in products.itertuples()}

    # ASSERT
    assert len(products.index) == 2
    assert organiserPaths == recipePaths
    nights = {sof: path.relative_to(sessionPath / "reduced").parts[0] for sof, path in organiserPaths.items()}
    assert _by_prefix(nights) == {BEFORE_BOUNDARY_SOF_PREFIX: NIGHT_BEFORE, AFTER_BOUNDARY_SOF_PREFIX: NIGHT_AFTER}


def test_the_raw_frames_stay_in_the_calendar_date_folder(prepared_boundary_workspace) -> None:
    # ARRANGE
    rootPath, framesByNight = prepared_boundary_workspace

    # ACT
    rawFolders = {path.parent.name for path in (rootPath / "raw").rglob("SOXS.*.fits")}

    # ASSERT
    assert sum(len(names) for names in framesByNight.values()) == BEFORE_BOUNDARY_COUNT + AFTER_BOUNDARY_COUNT
    assert rawFolders == {CALENDAR_DATE}
