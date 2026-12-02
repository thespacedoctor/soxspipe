"""The ``product_frames`` row of a join SOF, and the single-arm products that a joined product retires (DY-2372)."""

from __future__ import annotations

import shutil
import sqlite3
from pathlib import Path

import pytest

from soxspipe.commonutils.join_inputs import load_arm, sof_entry
from soxspipe.commonutils.join_product_rows import remove_orphan_products, set_product_rows
from soxspipe.commonutils.keyword_lookup import keyword_lookup
from soxspipe.commonutils.phase3_product import build_single_arm_product
from soxspipe.commonutils.phase3_product_writer import write_phase3_product
from soxspipe.commonutils.phase3_rectified_files import rectified_source
from tests.factories.join_spectra import NIR_STEP_KMS, VIS_STEP_KMS
from tests.factories.joined_keywords import merged_spectrum_file
from tests.factories.rectified_2d_files import rectified_2d_file
from tests.factories.settings import pipeline_settings

pytestmark = pytest.mark.unit

SESSION = "base"
JOIN_DIRECTORY = "reduced/2026-01-01/soxs-join"
DETECTORS = {
    "VIS": {"log-wavelength-step-kms": VIS_STEP_KMS},
    "NIR": {"log-wavelength-step-kms": NIR_STEP_KMS},
}
NEW_SOF = "20260102T030405_VISNIR_JOIN_STARE_TARGET.sof"
OLD_SOF = "20260102T030405_VIS_JOIN_STARE_TARGET.sof"
NEW_NAME = "SOXS_20260102T030405_STARE_ph3.fits"


@pytest.fixture(name="conn")
def _conn() -> sqlite3.Connection:
    conn = sqlite3.connect(":memory:")
    conn.execute(
        "CREATE TABLE product_frames (uuid INTEGER PRIMARY KEY AUTOINCREMENT, sof TEXT, recipe TEXT, file TEXT, "
        "filepath TEXT, complete INTEGER, `eso seq arm` TEXT, `eso pro catg` TEXT)"
    )
    yield conn
    conn.close()


def _row(
    conn: sqlite3.Connection,
    sof: str,
    file: str,
    complete: int,
    recipe: str = "join",
    filepath: str | None = None,
) -> None:
    conn.execute(
        "INSERT INTO product_frames (sof, recipe, file, filepath, complete, `eso seq arm`) "
        "VALUES (?, ?, ?, ?, ?, 'VIS')",
        (sof, recipe, file, filepath or f"./{JOIN_DIRECTORY}/{file}", complete),
    )


def _single_arm_product(tmp_path: Path, log: object, arm: str = "VIS", **overrides: object) -> Path:
    kw = keyword_lookup(log=log, settings={"instrument": "soxs"}).get
    path = merged_spectrum_file(tmp_path / f"{arm}_SPECTRUM.fits", arm, **overrides)
    loaded = load_arm(sof_entry(str(path), arm), DETECTORS, kw)
    product = build_single_arm_product(loaded, "STARE", kw)
    return write_phase3_product(product, tmp_path / "workspace" / JOIN_DIRECTORY, log, pipeline_settings(tmp_path))


def test_the_row_of_the_join_sof_takes_the_phase_3_file_name_and_keeps_its_folder(conn: sqlite3.Connection) -> None:
    # ARRANGE
    _row(conn, NEW_SOF, NEW_SOF.replace(".sof", ".fits"), 1)
    _row(conn, "other.sof", "other.fits", 1, recipe="stare_obj")

    # ACT
    set_product_rows(conn, NEW_SOF, [NEW_NAME])

    # ASSERT
    rows = conn.execute("SELECT sof, file, filepath FROM product_frames ORDER BY sof").fetchall()
    assert rows == [
        (NEW_SOF, NEW_NAME, f"./{JOIN_DIRECTORY}/{NEW_NAME}"),
        ("other.sof", "other.fits", f"./{JOIN_DIRECTORY}/other.fits"),
    ]


def test_a_retired_single_arm_product_of_the_same_frames_is_removed_with_its_preview_and_its_row(
    tmp_path: Path, log: object, conn: sqlite3.Connection
) -> None:
    # ARRANGE
    orphan = _single_arm_product(tmp_path, log)
    _row(conn, OLD_SOF, orphan.name, 0)
    _row(conn, NEW_SOF, NEW_NAME, 1)
    frames = {"SOXS.2026-01-02T03:04:05.678", "SOXS.2026-01-02T03:14:05.678", "SOXS.2026-01-02T03:04:16.678"}

    # ACT
    removed = remove_orphan_products(conn, str(tmp_path / "workspace"), None, NEW_NAME, frames)

    # ASSERT
    assert removed == [orphan.name]
    assert not orphan.exists()
    assert not list(orphan.parent.glob("*_preview.png"))
    assert conn.execute("SELECT sof FROM product_frames").fetchall() == [(NEW_SOF,)]


def test_a_retired_product_of_other_frames_is_left_alone(tmp_path: Path, log: object, conn: sqlite3.Connection) -> None:
    # ARRANGE
    other = _single_arm_product(tmp_path, log)
    _row(conn, OLD_SOF, other.name, 0)
    frames = {"SOXS.2030-01-01T00:00:00.000"}

    # ACT
    removed = remove_orphan_products(conn, str(tmp_path / "workspace"), None, NEW_NAME, frames)

    # ASSERT
    assert removed == []
    assert other.exists()
    assert conn.execute("SELECT COUNT(*) FROM product_frames").fetchone() == (1,)


def test_a_product_of_a_join_sof_that_is_still_planned_is_left_alone(
    tmp_path: Path, log: object, conn: sqlite3.Connection
) -> None:
    # ARRANGE
    current = _single_arm_product(tmp_path, log, arm="NIR")
    _row(conn, OLD_SOF, current.name, 1)
    frames = {"SOXS.2026-01-02T03:04:16.678", "SOXS.2026-01-02T03:14:16.678"}

    # ACT
    removed = remove_orphan_products(conn, str(tmp_path / "workspace"), None, NEW_NAME, frames)

    # ASSERT
    assert removed == []
    assert current.exists()


def test_a_retired_row_that_still_has_the_placeholder_name_or_no_file_is_left_alone(
    tmp_path: Path, conn: sqlite3.Connection
) -> None:
    # ARRANGE
    _row(conn, OLD_SOF, OLD_SOF.replace(".sof", ".fits"), 0)
    _row(conn, "gone.sof", "SOXS_VIS_20260102T030405_STARE_ph3.fits", 0)

    # ACT
    removed = remove_orphan_products(conn, str(tmp_path / "workspace"), None, NEW_NAME, {"SOXS.x"})

    # ASSERT
    assert removed == []
    assert conn.execute("SELECT COUNT(*) FROM product_frames").fetchone() == (2,)


def test_the_new_product_is_never_its_own_orphan(tmp_path: Path, log: object, conn: sqlite3.Connection) -> None:
    # ARRANGE
    product = _single_arm_product(tmp_path, log)
    _row(conn, NEW_SOF, product.name, 0)
    frames = {"SOXS.2026-01-02T03:04:05.678", "SOXS.2026-01-02T03:14:05.678"}

    # ACT
    removed = remove_orphan_products(conn, str(tmp_path / "workspace"), None, product.name, frames)

    # ASSERT
    assert removed == []
    assert product.exists()


def test_no_connection_removes_nothing(tmp_path: Path) -> None:
    # ACT / ASSERT
    assert remove_orphan_products(None, str(tmp_path), None, NEW_NAME, {"SOXS.x"}) == []


def test_a_retired_product_that_cannot_be_read_is_left_alone(tmp_path: Path, conn: sqlite3.Connection) -> None:
    # ARRANGE
    broken = tmp_path / "workspace" / JOIN_DIRECTORY / "SOXS_VIS_20260102T030405_STARE_ph3.fits"
    broken.parent.mkdir(parents=True)
    broken.write_text("not a fits file")
    _row(conn, OLD_SOF, broken.name, 0)

    # ACT
    removed = remove_orphan_products(conn, str(tmp_path / "workspace"), None, NEW_NAME, {"SOXS.x"})

    # ASSERT
    assert removed == []
    assert broken.exists()


FRAMES = {
    "SOXS.2026-01-02T03:04:05.678",
    "SOXS.2026-01-02T03:14:05.678",
    "SOXS.2026-01-02T03:04:16.678",
    "SOXS.2026-01-02T03:14:16.678",
}


def test_a_second_product_gets_its_own_row_with_the_data_of_the_join_row(conn: sqlite3.Connection) -> None:
    # ARRANGE
    _row(conn, NEW_SOF, NEW_SOF.replace(".sof", ".fits"), 1)

    # ACT
    set_product_rows(
        conn, NEW_SOF, ["SOXS_VIS_20260102T030405_STARE_ph3.fits", "SOXS_NIR_20260102T030405_STARE_ph3.fits"]
    )

    # ASSERT
    rows = conn.execute("SELECT sof, recipe, file, filepath, complete, `eso seq arm` FROM product_frames").fetchall()
    assert rows == [
        (
            NEW_SOF,
            "join",
            "SOXS_VIS_20260102T030405_STARE_ph3.fits",
            f"./{JOIN_DIRECTORY}/SOXS_VIS_20260102T030405_STARE_ph3.fits",
            1,
            "VIS",
        ),
        (
            NEW_SOF,
            "join",
            "SOXS_NIR_20260102T030405_STARE_ph3.fits",
            f"./{JOIN_DIRECTORY}/SOXS_NIR_20260102T030405_STARE_ph3.fits",
            1,
            "VIS",
        ),
    ]


def test_every_row_of_the_join_sof_gets_the_phase_3_product_category(conn: sqlite3.Connection) -> None:
    # ARRANGE
    _row(conn, NEW_SOF, NEW_SOF.replace(".sof", ".fits"), 1)
    conn.execute("UPDATE product_frames SET `eso pro catg` = 'PHASE3_SPECTRUM'")

    # ACT
    set_product_rows(
        conn, NEW_SOF, ["SOXS_VIS_20260102T030405_STARE_ph3.fits", "SOXS_NIR_20260102T030405_STARE_ph3.fits"]
    )

    # ASSERT
    assert conn.execute("SELECT DISTINCT `eso pro catg` FROM product_frames").fetchall() == [("SCIENCE.SPECTRUM",)]


def test_a_rerun_with_one_product_drops_the_row_of_the_second_product(conn: sqlite3.Connection) -> None:
    # ARRANGE
    _row(conn, NEW_SOF, NEW_SOF.replace(".sof", ".fits"), 1)
    set_product_rows(
        conn, NEW_SOF, ["SOXS_VIS_20260102T030405_STARE_ph3.fits", "SOXS_NIR_20260102T030405_STARE_ph3.fits"]
    )

    # ACT
    set_product_rows(conn, NEW_SOF, [NEW_NAME])

    # ASSERT
    assert conn.execute("SELECT file FROM product_frames").fetchall() == [(NEW_NAME,)]


def test_a_retired_sof_with_two_products_loses_both_files_and_both_rows(
    tmp_path: Path, log: object, conn: sqlite3.Connection
) -> None:
    # ARRANGE
    vis = _single_arm_product(tmp_path, log, arm="VIS")
    nir = _single_arm_product(tmp_path, log, arm="NIR")
    _row(conn, OLD_SOF, vis.name, 0)
    _row(conn, OLD_SOF, nir.name, 0)

    # ACT
    removed = remove_orphan_products(conn, str(tmp_path / "workspace"), None, NEW_NAME, FRAMES)

    # ASSERT
    assert sorted(removed) == sorted([vis.name, nir.name])
    assert not vis.exists()
    assert not nir.exists()
    assert conn.execute("SELECT COUNT(*) FROM product_frames").fetchone() == (0,)


def test_a_retired_product_with_an_absolute_path_outside_the_workspace_is_left_alone(
    tmp_path: Path, log: object, conn: sqlite3.Connection
) -> None:
    # ARRANGE
    product = _single_arm_product(tmp_path, log)
    outside = tmp_path / "elsewhere" / product.name
    outside.parent.mkdir()
    shutil.copy(product, outside)
    _row(conn, OLD_SOF, product.name, 0, filepath=str(outside))

    # ACT
    removed = remove_orphan_products(conn, str(tmp_path / "workspace"), None, NEW_NAME, FRAMES)

    # ASSERT
    assert removed == []
    assert outside.exists()
    assert conn.execute("SELECT COUNT(*) FROM product_frames").fetchone() == (1,)


def test_a_retired_product_with_a_parent_folder_path_is_left_alone(
    tmp_path: Path, log: object, conn: sqlite3.Connection
) -> None:
    # ARRANGE
    product = _single_arm_product(tmp_path, log)
    outside = tmp_path / "workspace" / "outside" / product.name
    outside.parent.mkdir()
    shutil.copy(product, outside)
    _row(conn, OLD_SOF, product.name, 0, filepath=f"./reduced/../outside/{product.name}")

    # ACT
    removed = remove_orphan_products(conn, str(tmp_path / "workspace"), None, NEW_NAME, FRAMES)

    # ASSERT
    assert removed == []
    assert outside.exists()
    assert product.exists()


def test_a_retired_product_behind_a_symbolic_link_out_of_the_workspace_is_left_alone(
    tmp_path: Path, log: object, conn: sqlite3.Connection
) -> None:
    # ARRANGE
    product = _single_arm_product(tmp_path, log)
    target = tmp_path / "elsewhere"
    shutil.move(product.parent, target)
    product.parent.symlink_to(target, target_is_directory=True)
    _row(conn, OLD_SOF, product.name, 0)

    # ACT
    removed = remove_orphan_products(conn, str(tmp_path / "workspace"), None, NEW_NAME, FRAMES)

    # ASSERT
    assert removed == []
    assert (target / product.name).exists()


def test_a_retired_row_that_names_another_file_than_its_path_is_left_alone(
    tmp_path: Path, log: object, conn: sqlite3.Connection
) -> None:
    # ARRANGE
    product = _single_arm_product(tmp_path, log)
    _row(conn, OLD_SOF, "SOXS_NIR_20260102T030405_STARE_ph3.fits", 0, filepath=f"./{JOIN_DIRECTORY}/{product.name}")

    # ACT
    removed = remove_orphan_products(conn, str(tmp_path / "workspace"), None, NEW_NAME, FRAMES)

    # ASSERT
    assert removed == []
    assert product.exists()


def test_only_the_known_ancillary_files_of_a_retired_product_are_deleted(
    tmp_path: Path, log: object, conn: sqlite3.Connection
) -> None:
    # ARRANGE
    orphan = _single_arm_product(tmp_path, log)
    note = orphan.with_name(f"{orphan.stem}_notes.txt")
    note.write_text("keep")
    _row(conn, OLD_SOF, orphan.name, 0)

    # ACT
    remove_orphan_products(conn, str(tmp_path / "workspace"), None, NEW_NAME, FRAMES)

    # ASSERT
    assert not orphan.exists()
    assert note.exists()


def test_the_rows_of_another_sof_with_an_ancillary_file_name_are_kept(
    tmp_path: Path, log: object, conn: sqlite3.Connection
) -> None:
    # ARRANGE
    orphan = _single_arm_product(tmp_path, log)
    preview = f"{orphan.stem}_preview.png"
    _row(conn, OLD_SOF, orphan.name, 0)
    _row(conn, OLD_SOF, preview, 0, filepath=f"./{JOIN_DIRECTORY}/{preview}")
    _row(conn, "other.sof", preview, 1, filepath=f"./{JOIN_DIRECTORY}/{preview}")

    # ACT
    remove_orphan_products(conn, str(tmp_path / "workspace"), None, NEW_NAME, FRAMES)

    # ASSERT
    assert conn.execute("SELECT sof, file FROM product_frames").fetchall() == [("other.sof", preview)]


def test_a_failed_row_delete_leaves_the_files_in_place(tmp_path: Path, log: object, conn: sqlite3.Connection) -> None:
    # ARRANGE
    orphan = _single_arm_product(tmp_path, log)
    _row(conn, OLD_SOF, orphan.name, 0)
    conn.execute("CREATE TRIGGER no_delete BEFORE DELETE ON product_frames BEGIN SELECT RAISE(ABORT, 'locked'); END")

    # ACT / ASSERT
    with pytest.raises(sqlite3.IntegrityError, match="locked"):
        remove_orphan_products(conn, str(tmp_path / "workspace"), None, NEW_NAME, FRAMES)
    assert orphan.exists()
    assert list(orphan.parent.glob("*_preview.png"))


def test_a_retired_single_arm_product_is_removed_with_the_2d_files_copied_beside_it(
    tmp_path: Path, log: object, conn: sqlite3.Connection
) -> None:
    # ARRANGE
    kw = keyword_lookup(log=log, settings={"instrument": "soxs"}).get
    merged = merged_spectrum_file(tmp_path / "VIS_SPECTRUM.fits", "VIS")
    loaded = load_arm(sof_entry(str(merged), "VIS"), DETECTORS, kw)
    product = build_single_arm_product(loaded, "STARE", kw)
    sources = [
        rectified_source(rectified_2d_file(tmp_path / "arm" / "VIS_2D.fits", "VIS"), "VIS", True),
        rectified_source(rectified_2d_file(tmp_path / "arm" / "VIS_2D_NOSKY.fits", "VIS", False), "VIS", False),
    ]
    orphan = write_phase3_product(
        product, tmp_path / "workspace" / JOIN_DIRECTORY, log, pipeline_settings(tmp_path), rectified=sources
    )
    _row(conn, OLD_SOF, orphan.name, 0)
    _row(conn, NEW_SOF, NEW_NAME, 1)
    frames = {"SOXS.2026-01-02T03:04:05.678", "SOXS.2026-01-02T03:14:05.678", "SOXS.2026-01-02T03:04:16.678"}

    # ACT
    remove_orphan_products(conn, str(tmp_path / "workspace"), None, NEW_NAME, frames)

    # ASSERT
    assert list(orphan.parent.iterdir()) == []
