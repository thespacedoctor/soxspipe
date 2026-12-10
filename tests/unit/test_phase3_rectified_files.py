"""The join finds the per-arm 2D files through ``product_frames`` and stages copies beside its product (DY-2373).

The 2D files are real files written by the 2D writer, and the database is a real SQLite table. Nothing is mocked.
"""

from __future__ import annotations

import errno
import os
import sqlite3
import stat
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from astropy.io import fits

from soxspipe.commonutils.phase3_rectified_files import (
    RectifiedFilesError,
    commit_rectified_files,
    discard_rectified_files,
    find_rectified_sources,
    rectified_source,
    stage_rectified_files,
)
from soxspipe.commonutils.rectified_spectrum_file import PRODUCT_CATEGORY
from soxspipe.commonutils.spectrum_names import rectified_2d_pro_catg
from tests.factories.rectified_2d_files import NIR_FLUX, VIS_FLUX, rectified_2d_file

pytestmark = pytest.mark.unit

SESSION = "base"
NIGHT = "reduced/2026-01-01/soxs-stare"
VIS_FILE = "20260102T030405_VIS_STARE_OBJ_TARGET_SPECTRUM.fits"
VIS_SOF = "20260102T030405_VIS_STARE_OBJ_TARGET.sof"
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


def _folder(root: Path) -> Path:
    return root / "sessions" / SESSION / NIGHT


def _row(conn: sqlite3.Connection, recipe: str, file: str, catg: str, filepath: str | None = None) -> None:
    conn.execute(
        "INSERT INTO product_frames (sof, recipe, file, filepath, `eso pro catg`) VALUES (?, ?, ?, ?, ?)",
        (VIS_SOF, recipe, file, filepath or f"./{NIGHT}/{file}", catg),
    )


def _arm_files(conn: sqlite3.Connection, root: Path, recipe: str = "stare_obj") -> None:
    """Write the VIS 2D files of a stare (both files) or another recipe (the sky-subtracted file) and give them rows."""
    stem = VIS_FILE.removesuffix("_SPECTRUM.fits")
    _row(conn, recipe, VIS_FILE, "SCI_SLIT_FLUX_VIS")
    kinds = [("_2D", True)] + ([("_2D_NOSKYSUB", False)] if recipe == "stare_obj" else [])
    for suffix, isSkySubtracted in kinds:
        rectified_2d_file(_folder(root) / f"{stem}{suffix}.fits", "VIS", isSkySubtracted)
        _row(conn, recipe, f"{stem}{suffix}.fits", rectified_2d_pro_catg("VIS", isSkySubtracted))


def _find(conn: sqlite3.Connection, root: Path) -> list[rectified_source]:
    return find_rectified_sources(conn, VIS_FILE, str(root), SESSION, "VIS")


def test_the_2d_files_of_a_stare_arm_are_found_through_its_product_rows_sky_subtracted_first(
    tmp_path: Path, conn: sqlite3.Connection
) -> None:
    # ARRANGE
    _arm_files(conn, tmp_path)

    # ACT
    sources = _find(conn, tmp_path)

    # ASSERT
    assert [(source.path.name, source.arm, source.isSkySubtracted) for source in sources] == [
        ("20260102T030405_VIS_STARE_OBJ_TARGET_2D.fits", "VIS", True),
        ("20260102T030405_VIS_STARE_OBJ_TARGET_2D_NOSKYSUB.fits", "VIS", False),
    ]
    assert all(source.path.is_file() for source in sources)


def test_a_nod_arm_needs_only_the_sky_subtracted_2d_file(tmp_path: Path, conn: sqlite3.Connection) -> None:
    # ARRANGE
    _arm_files(conn, tmp_path, recipe="nod_obj")

    # ACT
    sources = _find(conn, tmp_path)

    # ASSERT
    assert [source.isSkySubtracted for source in sources] == [True]


def test_a_stare_arm_with_no_row_for_the_unsubtracted_2d_file_is_an_error(
    tmp_path: Path, conn: sqlite3.Connection
) -> None:
    # ARRANGE
    _arm_files(conn, tmp_path)
    conn.execute("DELETE FROM product_frames WHERE `eso pro catg` = 'SCI_SLIT_FLUX_2D_NOSKYSUB_VIS'")

    # ACT / ASSERT
    with pytest.raises(RectifiedFilesError, match="SCI_SLIT_FLUX_2D_NOSKYSUB_VIS"):
        _find(conn, tmp_path)


def test_a_merged_spectrum_the_database_does_not_know_is_an_error(tmp_path: Path, conn: sqlite3.Connection) -> None:
    # ACT / ASSERT
    with pytest.raises(RectifiedFilesError, match="does not know"):
        _find(conn, tmp_path)


def test_a_2d_row_whose_file_is_missing_is_an_error(tmp_path: Path, conn: sqlite3.Connection) -> None:
    # ARRANGE
    _arm_files(conn, tmp_path)
    (_folder(tmp_path) / "20260102T030405_VIS_STARE_OBJ_TARGET_2D_NOSKYSUB.fits").unlink()

    # ACT / ASSERT
    with pytest.raises(RectifiedFilesError, match="_2D_NOSKYSUB.fits.*not found"):
        _find(conn, tmp_path)


def test_the_2d_files_of_another_sof_are_not_taken_for_the_arm(tmp_path: Path, conn: sqlite3.Connection) -> None:
    # ARRANGE
    _arm_files(conn, tmp_path, recipe="nod_obj")
    conn.execute("UPDATE product_frames SET sof = 'other.sof' WHERE `eso pro catg` = 'SCI_SLIT_FLUX_2D_VIS'")

    # ACT / ASSERT
    with pytest.raises(RectifiedFilesError, match="SCI_SLIT_FLUX_2D_VIS"):
        _find(conn, tmp_path)


@pytest.mark.parametrize("kind", ["absolute", "parent", "symlink"])
def test_a_2d_row_that_leaves_the_workspace_reduced_folder_or_is_a_link_is_an_error(
    tmp_path: Path, conn: sqlite3.Connection, kind: str
) -> None:
    # ARRANGE
    outside = rectified_2d_file(tmp_path / "outside" / "20260102T030405_VIS_STARE_OBJ_TARGET_2D.fits", "VIS")
    _row(conn, "nod_obj", VIS_FILE, "SCI_SLIT_FLUX_VIS")
    name = outside.name
    filepaths = {
        "absolute": str(outside),
        "parent": f"./{NIGHT}/../../../../../../outside/{name}",
        "symlink": f"./{NIGHT}/{name}",
    }
    if kind == "symlink":
        link = _folder(tmp_path) / name
        link.parent.mkdir(parents=True)
        link.symlink_to(outside)
    _row(conn, "nod_obj", name, "SCI_SLIT_FLUX_2D_VIS", filepaths[kind])

    # ACT / ASSERT
    with pytest.raises(RectifiedFilesError, match="not a safe path"):
        _find(conn, tmp_path)


def test_two_rows_for_one_required_2d_file_are_an_error(tmp_path: Path, conn: sqlite3.Connection) -> None:
    # ARRANGE
    _arm_files(conn, tmp_path)
    name = "20260102T030405_VIS_STARE_OBJ_TARGET_2D.fits"
    _row(conn, "stare_obj", name, "SCI_SLIT_FLUX_2D_VIS")

    # ACT / ASSERT
    with pytest.raises(RectifiedFilesError, match="2 product rows.*SCI_SLIT_FLUX_2D_VIS"):
        _find(conn, tmp_path)


def _sources(root: Path, arms: tuple[str, ...]) -> list[rectified_source]:
    """The sources of the arms, with the sky-subtracted file first for each, as their recipes leave them."""
    sources = []
    for arm in arms:
        for isSkySubtracted, suffix in ((True, "_2D"), (False, "_2D_NOSKYSUB")):
            path = rectified_2d_file(root / "arm_files" / f"{arm}{suffix}.fits", arm, isSkySubtracted)
            sources.append(rectified_source(path, arm, isSkySubtracted))
    return sources


@pytest.fixture(name="target")
def _target(tmp_path: Path) -> Path:
    folder = tmp_path / "product"
    folder.mkdir()
    return folder


def test_staged_single_arm_files_take_the_stem_of_the_product_and_are_not_in_place_until_committed(
    tmp_path: Path, target: Path
) -> None:
    # ARRANGE
    sources = _sources(tmp_path, ("VIS",))

    # ACT
    staged = stage_rectified_files(sources, target, "SOXS_VIS_20260102T030405_STARE_ph3")

    # ASSERT
    assert [file.name for file in staged] == [
        "SOXS_VIS_20260102T030405_STARE_ph3_2D.fits",
        "SOXS_VIS_20260102T030405_STARE_ph3_2D_NOSKYSUB.fits",
    ]
    assert all(file.category == PRODUCT_CATEGORY == "ANCILLARY.2DSPECTRUM" for file in staged)
    assert not any(file.path.exists() for file in staged)
    assert all(fits.getheader(file.stagedPath, 0)["ORIGFILE"] == file.name for file in staged)


def test_a_staged_file_whose_origfile_is_a_long_string_carries_the_longstrn_card(tmp_path: Path, target: Path) -> None:
    # ARRANGE
    longStem = "SOXS_VIS_20260102T030405_STARE_" + "A_VERY_LONG_OBJECT_NAME_" * 3 + "ph3"

    # ACT
    staged = stage_rectified_files(_sources(tmp_path, ("VIS",)), target, longStem)

    # ASSERT
    header = fits.getheader(staged[0].stagedPath, 0)
    assert header["ORIGFILE"] == staged[0].name
    assert header["LONGSTRN"] == "OGIP 1.0"


def test_a_committed_file_is_in_place_and_nothing_else_is_left_in_the_folder(tmp_path: Path, target: Path) -> None:
    # ARRANGE
    staged = stage_rectified_files(_sources(tmp_path, ("VIS",)), target, STEM)

    # ACT
    commit_rectified_files(staged)

    # ASSERT
    assert sorted(path.name for path in target.iterdir()) == [f"{STEM}_2D.fits", f"{STEM}_2D_NOSKYSUB.fits"]
    with fits.open(target / f"{STEM}_2D.fits", checksum=True) as hdus:
        assert all(hdu.verify_checksum() == 1 for hdu in hdus)
        assert hdus[0].header["ORIGFILE"] == f"{STEM}_2D.fits"
        assert hdus["FLUX"].data[1, 1] == pytest.approx(VIS_FLUX)


def test_a_staged_single_arm_nir_file_is_not_scaled_and_the_source_is_left_as_it_was(
    tmp_path: Path, target: Path
) -> None:
    # ARRANGE
    [source, _] = _sources(tmp_path, ("NIR",))
    before = source.path.read_bytes()

    # ACT
    [staged] = stage_rectified_files([source], target, STEM)

    # ASSERT
    assert fits.getdata(staged.stagedPath, "FLUX")[1, 1] == pytest.approx(NIR_FLUX)
    assert source.path.read_bytes() == before


def test_joined_files_carry_the_uvvis_and_nir_fields_in_the_order_of_the_associations(
    tmp_path: Path, target: Path
) -> None:
    # ARRANGE
    sources = _sources(tmp_path, ("NIR", "VIS"))

    # ACT
    staged = stage_rectified_files(sources, target, STEM, isJoined=True, nirScale=SCALE)

    # ASSERT
    assert [file.name for file in staged] == [
        f"{STEM}_UVVIS_2D.fits",
        f"{STEM}_NIR_2D.fits",
        f"{STEM}_UVVIS_2D_NOSKYSUB.fits",
        f"{STEM}_NIR_2D_NOSKYSUB.fits",
    ]


def test_joined_files_scale_only_the_nir_flux_and_error(tmp_path: Path, target: Path) -> None:
    # ARRANGE
    sources = _sources(tmp_path, ("VIS", "NIR"))

    # ACT
    uvvis, nir, *_ = stage_rectified_files(sources, target, STEM, isJoined=True, nirScale=SCALE)

    # ASSERT
    with fits.open(uvvis.stagedPath) as vis, fits.open(nir.stagedPath) as nirHdus, fits.open(sources[2].path) as raw:
        assert vis["FLUX"].data[1, 1] == pytest.approx(VIS_FLUX)
        assert nirHdus["FLUX"].data[1, 1] == pytest.approx(NIR_FLUX * SCALE)
        assert nirHdus["ERR"].data[1, 1] == pytest.approx(0.1 * NIR_FLUX * SCALE)
        assert nirHdus["FLUX"].data[0, 0] == 0.0
        np.testing.assert_array_equal(nirHdus["QUAL"].data, raw["QUAL"].data)
        assert nirHdus["FLUX"].header["BUNIT"] == raw["FLUX"].header["BUNIT"]
        assert nirHdus[0].header["ORIGFILE"] == nir.name


def test_a_joined_set_with_no_nir_scale_is_refused(tmp_path: Path, target: Path) -> None:
    # ACT / ASSERT
    with pytest.raises(ValueError, match="scale"):
        stage_rectified_files(_sources(tmp_path, ("VIS", "NIR")), target, STEM, isJoined=True)


def test_discarding_staged_files_leaves_the_files_already_in_place(tmp_path: Path, target: Path) -> None:
    # ARRANGE
    commit_rectified_files(stage_rectified_files(_sources(tmp_path, ("VIS",)), target, STEM))
    before = {path.name: path.read_bytes() for path in target.iterdir()}
    staged = stage_rectified_files(_sources(tmp_path, ("NIR",)), target, STEM, mayReplace=True)

    # ACT
    discard_rectified_files(staged)

    # ASSERT
    assert {path.name: path.read_bytes() for path in target.iterdir()} == before


def test_a_target_that_is_a_link_is_refused_and_its_destination_is_not_replaced(tmp_path: Path, target: Path) -> None:
    # ARRANGE
    outside = tmp_path / "outside.fits"
    outside.write_bytes(b"not a product file")
    (target / f"{STEM}_2D.fits").symlink_to(outside)

    # ACT / ASSERT
    with pytest.raises(RectifiedFilesError, match="link"):
        stage_rectified_files(_sources(tmp_path, ("VIS",)), target, STEM, mayReplace=True)
    assert outside.read_bytes() == b"not a product file"
    assert sorted(path.name for path in target.iterdir()) == [f"{STEM}_2D.fits"]


def test_a_target_that_exists_is_refused_unless_the_product_is_being_replaced(tmp_path: Path, target: Path) -> None:
    # ARRANGE
    (target / f"{STEM}_2D.fits").write_bytes(b"a file of another product")

    # ACT / ASSERT
    with pytest.raises(RectifiedFilesError, match="already exists"):
        stage_rectified_files(_sources(tmp_path, ("VIS",)), target, STEM)
    assert sorted(path.name for path in target.iterdir()) == [f"{STEM}_2D.fits"]


def test_a_committed_file_replaces_the_file_of_the_product_being_replaced(tmp_path: Path, target: Path) -> None:
    # ARRANGE
    (target / f"{STEM}_2D.fits").write_bytes(b"the old file")
    staged = stage_rectified_files(_sources(tmp_path, ("VIS",)), target, STEM, mayReplace=True)

    # ACT
    commit_rectified_files(staged)

    # ASSERT
    assert fits.getdata(target / f"{STEM}_2D.fits", "FLUX")[1, 1] == pytest.approx(VIS_FLUX)


def test_a_staged_name_that_is_taken_is_not_deleted_when_staging_fails(
    tmp_path: Path, target: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    monkeypatch.setattr("soxspipe.commonutils.phase3_rectified_files.uuid.uuid4", lambda: SimpleNamespace(hex="a" * 32))
    unrelated = target / f".{STEM}_2D.fits.{'a' * 32}.staged"
    unrelated.write_bytes(b"a hidden file of someone else")

    # ACT / ASSERT
    with pytest.raises(FileExistsError):
        stage_rectified_files(_sources(tmp_path, ("VIS",)), target, STEM)
    assert unrelated.read_bytes() == b"a hidden file of someone else"


def test_a_source_that_cannot_be_read_leaves_no_staged_file(tmp_path: Path, target: Path) -> None:
    # ARRANGE
    sources = _sources(tmp_path, ("VIS",))
    sources[1].path.write_bytes(b"not a FITS file")

    # ACT / ASSERT
    with pytest.raises(OSError):
        stage_rectified_files(sources, target, STEM)
    assert list(target.iterdir()) == []


def test_a_committed_file_has_no_exec_bit_when_the_umask_is_022(tmp_path: Path, target: Path) -> None:
    # ARRANGE
    staged = stage_rectified_files(_sources(tmp_path, ("VIS",)), target, STEM)
    oldMask = os.umask(0o022)

    # ACT
    try:
        commit_rectified_files(staged)
    finally:
        os.umask(oldMask)

    # ASSERT
    modes = [stat.S_IMODE((target / file.name).stat().st_mode) for file in staged]
    assert modes == [0o644, 0o644]


def test_an_error_when_the_staged_file_is_closed_leaves_no_temporary_file(
    tmp_path: Path, target: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    realFdopen = os.fdopen

    class FailsOnClose:
        def __init__(self, descriptor: int, mode: str) -> None:
            self.handle = realFdopen(descriptor, mode)

        def __enter__(self):
            return self.handle

        def __exit__(self, *_: object) -> None:
            self.handle.close()
            raise OSError(errno.ENOSPC, "No space left on device")

    monkeypatch.setattr(os, "fdopen", FailsOnClose)

    # ACT / ASSERT
    with pytest.raises(OSError, match="No space"):
        stage_rectified_files(_sources(tmp_path, ("VIS",)), target, STEM)
    assert list(target.iterdir()) == []
