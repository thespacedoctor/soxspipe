"""The join finds the per-arm 2D files through ``product_frames`` and copies them beside its product (DY-2373).

The 2D files are real files written by the 2D writer, and the database is a real SQLite table. Nothing is mocked.
"""

from __future__ import annotations

import sqlite3
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from soxspipe.commonutils.file_checksum import md5_of_file
from soxspipe.commonutils.phase3_rectified_files import copy_rectified_files, find_rectified_sources, rectified_source
from soxspipe.commonutils.rectified_spectrum_file import PRODUCT_CATEGORY
from soxspipe.commonutils.spectrum_names import rectified_2d_pro_catg
from tests.factories.rectified_2d_files import NIR_FLUX, VIS_FLUX, rectified_2d_file

pytestmark = pytest.mark.unit

SESSION = "base"
NIGHT = "reduced/2026-01-01/soxs-stare"
VIS_FILE = "20260102T030405_VIS_STARE_OBJ_TARGET_SPECTRUM.fits"
VIS_SOF = "20260102T030405_VIS_STARE_OBJ_TARGET.sof"
NIR_SOF = "20260102T030405_NIR_STARE_OBJ_TARGET.sof"
STEM = "SOXS_20260102T030405_STARE_ph3"
SCALE = 2.0


@pytest.fixture(name="conn")
def _conn() -> sqlite3.Connection:
    conn = sqlite3.connect(":memory:")
    conn.execute(
        "CREATE TABLE product_frames (uuid INTEGER PRIMARY KEY AUTOINCREMENT, sof TEXT, recipe TEXT, file TEXT, "
        "filepath TEXT, `eso pro catg` TEXT)"
    )
    yield conn
    conn.close()


def _row(conn: sqlite3.Connection, sof: str, file: str, catg: str, recipe: str = "stare_obj") -> None:
    conn.execute(
        "INSERT INTO product_frames (sof, recipe, file, filepath, `eso pro catg`) VALUES (?, ?, ?, ?, ?)",
        (sof, recipe, file, f"./{NIGHT}/{file}", catg),
    )


def _arm_files(conn: sqlite3.Connection, root: Path, arm: str, sof: str) -> None:
    """Write the 2D files of an arm to the session folder of the workspace, and give them rows."""
    folder = root / "sessions" / SESSION / NIGHT
    stem = f"20260102T030405_{arm}_STARE_OBJ_TARGET"
    _row(conn, sof, f"{stem}_SPECTRUM.fits", f"SCI_SLIT_FLUX_{arm}")
    for isSkySubtracted, suffix in ((False, "_2D_NOSKYSUB"), (True, "_2D")):
        rectified_2d_file(folder / f"{stem}{suffix}.fits", arm, isSkySubtracted)
        _row(conn, sof, f"{stem}{suffix}.fits", rectified_2d_pro_catg(arm, isSkySubtracted))


def _sources(root: Path, arms: tuple[str, ...]) -> list[rectified_source]:
    """The sources of the arms, found through the database with the sky-subtracted file first."""
    sources = []
    for arm in arms:
        folder = root / "sessions" / SESSION / NIGHT
        stem = f"20260102T030405_{arm}_STARE_OBJ_TARGET"
        sources.append(rectified_source(folder / f"{stem}_2D.fits", arm, True))
        sources.append(rectified_source(folder / f"{stem}_2D_NOSKYSUB.fits", arm, False))
    return sources


def test_the_2d_files_of_an_arm_are_found_through_its_product_rows_sky_subtracted_first(
    tmp_path: Path, conn: sqlite3.Connection
) -> None:
    # ARRANGE
    _arm_files(conn, tmp_path, "VIS", VIS_SOF)

    # ACT
    sources, warnings = find_rectified_sources(conn, VIS_FILE, str(tmp_path), SESSION, "VIS")

    # ASSERT
    assert [(source.path.name, source.arm, source.isSkySubtracted) for source in sources] == [
        ("20260102T030405_VIS_STARE_OBJ_TARGET_2D.fits", "VIS", True),
        ("20260102T030405_VIS_STARE_OBJ_TARGET_2D_NOSKYSUB.fits", "VIS", False),
    ]
    assert all(source.path.is_file() for source in sources)
    assert warnings == []


def test_the_2d_files_of_another_sof_are_not_found(tmp_path: Path, conn: sqlite3.Connection) -> None:
    # ARRANGE
    _arm_files(conn, tmp_path, "VIS", VIS_SOF)
    _arm_files(conn, tmp_path, "NIR", NIR_SOF)

    # ACT
    sources, _ = find_rectified_sources(conn, VIS_FILE, str(tmp_path), SESSION, "VIS")

    # ASSERT
    assert {source.arm for source in sources} == {"VIS"}


def test_a_merged_spectrum_the_database_does_not_know_has_no_2d_files(tmp_path: Path, conn: sqlite3.Connection) -> None:
    # ACT
    sources, warnings = find_rectified_sources(conn, VIS_FILE, str(tmp_path), SESSION, "VIS")

    # ASSERT
    assert (sources, warnings) == ([], [])


def test_a_2d_row_whose_file_is_missing_gives_a_warning_and_no_source(tmp_path: Path, conn: sqlite3.Connection) -> None:
    # ARRANGE
    _arm_files(conn, tmp_path, "VIS", VIS_SOF)
    (tmp_path / "sessions" / SESSION / NIGHT / "20260102T030405_VIS_STARE_OBJ_TARGET_2D_NOSKYSUB.fits").unlink()

    # ACT
    sources, warnings = find_rectified_sources(conn, VIS_FILE, str(tmp_path), SESSION, "VIS")

    # ASSERT
    assert [source.isSkySubtracted for source in sources] == [True]
    assert len(warnings) == 1
    assert "_2D_NOSKYSUB.fits" in warnings[0]
    assert "not found" in warnings[0]


def test_a_single_arm_copy_takes_the_stem_of_the_product_and_the_new_name_as_its_origfile(tmp_path: Path) -> None:
    # ARRANGE
    sources = _sources(tmp_path, ("VIS",))
    for source in sources:
        rectified_2d_file(source.path, "VIS", source.isSkySubtracted)
    target = tmp_path / "product"
    target.mkdir()

    # ACT
    links = copy_rectified_files(sources, target, "SOXS_VIS_20260102T030405_STARE_ph3")

    # ASSERT
    assert [link.name for link in links] == [
        "SOXS_VIS_20260102T030405_STARE_ph3_2D.fits",
        "SOXS_VIS_20260102T030405_STARE_ph3_2D_NOSKYSUB.fits",
    ]
    for link in links:
        assert link.path == target / link.name
        assert fits.getheader(link.path, 0)["ORIGFILE"] == link.name
        assert link.category == PRODUCT_CATEGORY == "ANCILLARY.2DSPECTRUM"
        assert link.md5 == md5_of_file(link.path)


def test_a_single_arm_copy_leaves_the_flux_and_the_source_as_they_were(tmp_path: Path) -> None:
    # ARRANGE
    [source, _] = _sources(tmp_path, ("NIR",))
    rectified_2d_file(source.path, "NIR")
    before = source.path.read_bytes()
    target = tmp_path / "product"
    target.mkdir()

    # ACT
    [link] = copy_rectified_files([source], target, "SOXS_NIR_20260102T030405_STARE_ph3")

    # ASSERT
    assert fits.getdata(link.path, "FLUX")[1, 1] == pytest.approx(NIR_FLUX)
    assert source.path.read_bytes() == before


def test_a_joined_copy_adds_the_arm_to_the_name_and_scales_only_the_nir_flux_and_error(tmp_path: Path) -> None:
    # ARRANGE
    sources = _sources(tmp_path, ("VIS", "NIR"))
    for source in sources:
        rectified_2d_file(source.path, source.arm, source.isSkySubtracted)
    target = tmp_path / "product"
    target.mkdir()

    # ACT
    links = copy_rectified_files(sources, target, STEM, nirScale=SCALE)

    # ASSERT
    assert [link.name for link in links] == [
        f"{STEM}_VIS_2D.fits",
        f"{STEM}_VIS_2D_NOSKYSUB.fits",
        f"{STEM}_NIR_2D.fits",
        f"{STEM}_NIR_2D_NOSKYSUB.fits",
    ]
    with fits.open(links[0].path) as vis, fits.open(links[2].path) as nir, fits.open(sources[2].path) as nirSource:
        assert vis["FLUX"].data[1, 1] == pytest.approx(VIS_FLUX)
        assert nir["FLUX"].data[1, 1] == pytest.approx(NIR_FLUX * SCALE)
        assert nir["ERR"].data[1, 1] == pytest.approx(0.1 * NIR_FLUX * SCALE)
        assert nir["FLUX"].data[0, 0] == 0.0
        np.testing.assert_array_equal(nir["QUAL"].data, nirSource["QUAL"].data)
        assert nir["FLUX"].header["BUNIT"] == nirSource["FLUX"].header["BUNIT"]
        assert nir[0].header["ORIGFILE"] == links[2].name


def test_a_copied_file_has_a_valid_checksum_and_the_md5_of_what_was_written(tmp_path: Path) -> None:
    # ARRANGE
    [source, _] = _sources(tmp_path, ("NIR",))
    rectified_2d_file(source.path, "NIR")
    target = tmp_path / "product"
    target.mkdir()

    # ACT
    [link] = copy_rectified_files([source], target, STEM, nirScale=SCALE)

    # ASSERT
    with fits.open(link.path, checksum=True) as hdus:
        assert all(hdu.verify_checksum() == 1 for hdu in hdus)
    assert link.md5 == md5_of_file(link.path)
