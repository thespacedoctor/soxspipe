"""Writing a built Phase 3 product, and the checker as the verdict on the file (DY-2372).

The products are real: the merged spectra are written to files, built into Phase 3 products and written through the real
writer, and the Phase 3 checker reads the files back.
"""

from __future__ import annotations

import logging
import os
from dataclasses import replace
from pathlib import Path
from typing import TYPE_CHECKING

import pytest
from astropy.io import fits
from matplotlib.figure import Figure
from matplotlib.text import Text

from soxspipe.commonutils.file_checksum import md5_of_file
from soxspipe.commonutils.join_inputs import load_arm, sof_entry
from soxspipe.commonutils.keyword_lookup import keyword_lookup
from soxspipe.commonutils.phase3_check import FAILURE, check_phase3
from soxspipe.commonutils.phase3_preview import write_preview_png
from soxspipe.commonutils.phase3_product import build_joined_product, build_single_arm_product
from soxspipe.commonutils.phase3_product_writer import (
    Phase3CollisionError,
    Phase3RenameError,
    check_products_do_not_collide,
    failures_of,
    reject_failed_product,
    write_phase3_product,
)
from soxspipe.commonutils.phase3_rectified_files import RectifiedFilesError, rectified_source
from soxspipe.commonutils.spectrum_names import ancillary_file_names
from tests.factories.join_spectra import NIR_STEP_KMS, VIS_STEP_KMS, shipped_join_settings
from tests.factories.joined_keywords import merged_spectrum_file
from tests.factories.rectified_2d_files import NIR_FLUX, VIS_FLUX, rectified_2d_file
from tests.factories.settings import pipeline_settings

if TYPE_CHECKING:
    from soxspipe.commonutils.join_inputs import loaded_arm
    from soxspipe.commonutils.phase3_product import phase3_product

pytestmark = pytest.mark.unit

DETECTORS = {
    "VIS": {"log-wavelength-step-kms": VIS_STEP_KMS},
    "NIR": {"log-wavelength-step-kms": NIR_STEP_KMS},
}


PREVIEW_PLACEHOLDER = b"\x89PNG placeholder"


@pytest.fixture(autouse=True)
def _placeholder_preview(monkeypatch: pytest.MonkeyPatch) -> None:
    """Lay the preview figure out but write placeholder bytes in place of the rendered PNG.

    These tests need the preview file to exist and to have an MD5, not its pixels. The placeholder carries every
    text of the figure, so two previews of different products (for example a different OBJECT in the title) still
    differ byte for byte. The real PNG render is pinned in `tests/unit/test_phase3_preview.py`.
    """

    def _draw_and_write_placeholder(self: Figure, fname: object, *args: object, **kwargs: object) -> None:
        self.draw_without_rendering()
        texts = "\n".join(text.get_text() for text in self.findobj(Text))
        Path(fname).write_bytes(PREVIEW_PLACEHOLDER + texts.encode())

    monkeypatch.setattr(Figure, "savefig", _draw_and_write_placeholder)


@pytest.fixture(name="kw")
def _kw(log: object):
    return keyword_lookup(log=log, settings={"instrument": "soxs"}).get


@pytest.fixture(name="arms")
def _arms(tmp_path: Path, kw: object) -> dict[str, loaded_arm]:
    loaded = {}
    for arm in ("VIS", "NIR"):
        path = merged_spectrum_file(tmp_path / f"{arm}_SPECTRUM.fits", arm)
        loaded[arm] = load_arm(sof_entry(str(path), arm), DETECTORS, kw)
    return loaded


def _write(product, tmp_path: Path, log: object) -> Path:
    return write_phase3_product(product, tmp_path / "out", log, pipeline_settings(tmp_path))


@pytest.mark.parametrize("arm", ["VIS", "NIR"])
def test_a_single_arm_product_passes_the_phase_3_checker(
    tmp_path: Path, log: object, kw: object, arms, arm: str
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms[arm], "STARE", kw)

    # ACT
    path = _write(product, tmp_path, log)

    # ASSERT
    assert path.name == product.name
    assert failures_of(path, [arms[arm].path]) == []


def test_a_joined_product_passes_the_phase_3_checker_and_the_cross_check_against_its_arms(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE
    product = build_joined_product(arms["VIS"], arms["NIR"], shipped_join_settings(), "STARE", kw)

    # ACT
    path = _write(product, tmp_path, log)

    # ASSERT
    assert failures_of(path, [arms["VIS"].path, arms["NIR"].path]) == []


def test_the_preview_is_written_beside_the_product_and_linked_from_its_header(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)

    # ACT
    path = _write(product, tmp_path, log)

    # ASSERT
    header = fits.getheader(path, 0)
    assert header["ASSON1"] == path.name.replace(".fits", "_preview.png")
    assert header["ASSOC1"] == "ANCILLARY.PREVIEW"
    assert (path.parent / header["ASSON1"]).is_file()
    assert len(header["ASSOM1"]) == 32


@pytest.mark.parametrize("error", [OSError("disk full"), ValueError("bad value"), RuntimeError("odd")])
def test_a_failed_write_deletes_the_new_preview_whatever_the_error(
    tmp_path: Path, log: object, kw: object, arms, monkeypatch: pytest.MonkeyPatch, error: Exception
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)

    def fail(**_: object) -> None:
        raise error

    monkeypatch.setattr("soxspipe.commonutils.phase3_product_writer.write_fits_table_to_disk", fail)

    # ACT / ASSERT
    with pytest.raises(type(error)):
        _write(product, tmp_path, log)
    assert not list((tmp_path / "out").glob("*_preview.png"))


def test_a_failed_write_keeps_the_preview_of_the_product_it_failed_to_replace(
    tmp_path: Path, log: object, kw: object, arms, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    existing = _write(product, tmp_path, log)

    def fail(**_: object) -> None:
        raise OSError("disk full")

    monkeypatch.setattr("soxspipe.commonutils.phase3_product_writer.write_fits_table_to_disk", fail)

    # ACT / ASSERT
    with pytest.raises(OSError, match="disk full"):
        _write(product, tmp_path, log)
    assert (existing.parent / f"{existing.stem}_preview.png").is_file()


def test_a_product_with_a_different_first_frame_under_the_same_name_is_refused(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    existing = _write(product, tmp_path, log)
    before = existing.read_bytes()
    product.header["PROV1"] = "SOXS.2026-01-02T09:09:09.999"

    # ACT / ASSERT
    with pytest.raises(Phase3CollisionError, match="PROV1"):
        _write(product, tmp_path, log)
    assert existing.read_bytes() == before


def test_a_product_with_the_same_first_frame_under_the_same_name_replaces_the_file(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    existing = _write(product, tmp_path, log)
    product.header["SPEC_RES"] = 1234

    # ACT
    _write(product, tmp_path, log)

    # ASSERT
    assert fits.getheader(existing, 0)["SPEC_RES"] == 1234


def test_a_collision_on_the_second_of_two_products_is_found_before_any_product_is_written(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE: THE FILE OF ANOTHER OBSERVATION HOLDS THE NAME OF THE NIR PRODUCT, AND THE VIS NAME IS FREE
    vis = build_single_arm_product(arms["VIS"], "STARE", kw)
    nir = build_single_arm_product(arms["NIR"], "STARE", kw)
    existing = _write(nir, tmp_path, log)
    files = sorted(os.listdir(existing.parent))
    nir.header["PROV1"] = "SOXS.2026-01-02T09:09:09.999"

    # ACT / ASSERT
    with pytest.raises(Phase3CollisionError, match=existing.name):
        check_products_do_not_collide([vis, nir], existing.parent)
    assert sorted(os.listdir(existing.parent)) == files


def test_products_with_free_names_or_the_same_first_frame_do_not_collide(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE: THE VIS PRODUCT IS ON DISK FROM AN EARLIER RUN OF THE SAME OBSERVATION, THE NIR NAME IS FREE
    vis = build_single_arm_product(arms["VIS"], "STARE", kw)
    nir = build_single_arm_product(arms["NIR"], "STARE", kw)
    existing = _write(vis, tmp_path, log)
    files = sorted(os.listdir(existing.parent))

    # ACT
    check_products_do_not_collide([vis, nir], existing.parent)

    # ASSERT
    assert sorted(os.listdir(existing.parent)) == files


def test_a_failing_product_is_renamed_failed_and_loses_its_preview(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    path = _write(product, tmp_path, log)

    # ACT
    rejected = reject_failed_product(path, [tmp_path / "out"])

    # ASSERT
    assert rejected.name == product.name.replace("_ph3.fits", "_ph3_FAILED.fits")
    assert rejected.is_file()
    assert not path.exists()
    assert not list(path.parent.glob("*_preview.png"))


def _write_2d_files(path: Path) -> dict[str, bytes]:
    """Write the two 2D files beside a product and an unrelated file with the stem, and return their bytes by name."""
    contents = {}
    for name in (
        f"{path.stem}_2D.fits",
        f"{path.stem}_2D_NOSKYSUB.fits",
        f"{path.stem}_notes.txt",
    ):
        contents[name] = f"content of {name}".encode()
        (path.parent / name).write_bytes(contents[name])
    return contents


def test_a_failing_product_renames_its_2d_files_failed_with_it(tmp_path: Path, log: object, kw: object, arms) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    path = _write(product, tmp_path, log)
    contents = _write_2d_files(path)

    # ACT
    rejected = reject_failed_product(path, [tmp_path / "out"])

    # ASSERT
    folder = rejected.parent
    for name in (f"{path.stem}_2D.fits", f"{path.stem}_2D_NOSKYSUB.fits"):
        renamed = folder / name.replace("_ph3_2D", "_ph3_FAILED_2D")
        assert renamed.read_bytes() == contents[name]
        assert not (folder / name).exists()


def test_a_failing_product_leaves_the_files_that_are_not_its_ancillary_files_alone(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    path = _write(product, tmp_path, log)
    contents = _write_2d_files(path)
    other = f"{path.stem}_notes.txt"

    # ACT
    reject_failed_product(path, [tmp_path / "out"])

    # ASSERT
    assert (path.parent / other).read_bytes() == contents[other]


def test_the_failed_rename_does_not_rewrite_the_header_of_the_product(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    path = _write(product, tmp_path, log)
    before = path.read_bytes()

    # ACT
    rejected = reject_failed_product(path, [tmp_path / "out"])

    # ASSERT
    assert rejected.read_bytes() == before
    assert fits.getheader(rejected, 0)["ORIGFILE"] == product.name


def test_the_renamed_2d_files_are_found_under_the_failed_stem(tmp_path: Path, log: object, kw: object, arms) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    path = _write(product, tmp_path, log)
    _write_2d_files(path)

    # ACT
    rejected = reject_failed_product(path, [tmp_path / "out"])

    # ASSERT
    found = ancillary_file_names(rejected.stem, os.listdir(rejected.parent))
    assert found == [f"{rejected.stem}_2D.fits", f"{rejected.stem}_2D_NOSKYSUB.fits"]


def test_an_older_failed_file_stops_the_rename_before_any_file_changes(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    path = _write(product, tmp_path, log)
    contents = _write_2d_files(path)
    older = path.parent / f"{path.stem}_FAILED_2D.fits"
    older.write_bytes(b"from an earlier failure")
    before = sorted(os.listdir(path.parent))

    # ACT / ASSERT
    with pytest.raises(Phase3RenameError, match="already exists"):
        reject_failed_product(path, [tmp_path / "out"])
    assert sorted(os.listdir(path.parent)) == before
    assert older.read_bytes() == b"from an earlier failure"
    assert (path.parent / f"{path.stem}_2D.fits").read_bytes() == contents[f"{path.stem}_2D.fits"]


def test_an_older_failed_product_stops_the_rename_before_any_file_changes(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    path = _write(product, tmp_path, log)
    _write_2d_files(path)
    (path.parent / f"{path.stem}_FAILED.fits").write_bytes(b"from an earlier failure")
    before = sorted(os.listdir(path.parent))

    # ACT / ASSERT
    with pytest.raises(Phase3RenameError, match="already exists"):
        reject_failed_product(path, [tmp_path / "out"])
    assert sorted(os.listdir(path.parent)) == before


def test_an_ancillary_file_that_is_a_symlink_stops_the_rename_before_any_file_changes(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    path = _write(product, tmp_path, log)
    outside = tmp_path / "outside.fits"
    outside.write_bytes(b"not part of the product")
    (path.parent / f"{path.stem}_2D.fits").symlink_to(outside)
    before = sorted(os.listdir(path.parent))

    # ACT / ASSERT
    with pytest.raises(Phase3RenameError, match="symbolic link"):
        reject_failed_product(path, [tmp_path / "out"])
    assert sorted(os.listdir(path.parent)) == before
    assert outside.read_bytes() == b"not part of the product"


def test_a_rename_that_fails_midway_puts_back_the_files_it_had_renamed(
    tmp_path: Path, log: object, kw: object, arms, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    path = _write(product, tmp_path, log)
    contents = _write_2d_files(path)
    before = sorted(os.listdir(path.parent))
    realRename = Path.rename

    def failing_rename(source: Path, target: Path) -> Path:
        if source.name == path.name:
            raise OSError("disk full")
        return realRename(source, target)

    monkeypatch.setattr(Path, "rename", failing_rename)

    # ACT / ASSERT
    with pytest.raises(OSError, match="disk full"):
        reject_failed_product(path, [tmp_path / "out"])
    assert sorted(os.listdir(path.parent)) == before
    for name, content in contents.items():
        assert (path.parent / name).read_bytes() == content


def test_the_preview_is_not_deleted_when_the_rename_is_refused(tmp_path: Path, log: object, kw: object, arms) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    path = _write(product, tmp_path, log)
    (path.parent / f"{path.stem}_FAILED.fits").write_bytes(b"from an earlier failure")

    # ACT
    with pytest.raises(Phase3RenameError):
        reject_failed_product(path, [tmp_path / "out"])

    # ASSERT
    assert (path.parent / f"{path.stem}_preview.png").is_file()


def test_a_preview_that_cannot_be_deleted_is_a_warning_and_the_failed_path_is_still_returned(
    tmp_path: Path, log: object, kw: object, arms, monkeypatch: pytest.MonkeyPatch, caplog: pytest.LogCaptureFixture
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    path = _write(product, tmp_path, log)
    realUnlink = Path.unlink

    def failing_unlink(target: Path, missing_ok: bool = False) -> None:
        if target.name.endswith("_preview.png"):
            raise PermissionError("not allowed")
        realUnlink(target, missing_ok=missing_ok)

    monkeypatch.setattr(Path, "unlink", failing_unlink)

    # ACT
    with caplog.at_level("WARNING"):
        rejected = reject_failed_product(path, [tmp_path / "out"], logging.getLogger("reject-test"))

    # ASSERT
    assert rejected.name == path.name.replace("_ph3.fits", "_ph3_FAILED.fits")
    assert rejected.is_file()
    assert any(f"{path.stem}_preview.png" in record.getMessage() for record in caplog.records)


def _product_in_a_workspace_folder(
    tmp_path: Path, log: object, kw: object, arms, folder: Path
) -> tuple[Path, list[Path]]:
    """Write a product into ``folder`` and return its path and the ``reduced`` owner folders of the workspace."""
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    path = write_phase3_product(product, folder, log, pipeline_settings(tmp_path))
    return path, [tmp_path / "ws" / "reduced"]


def test_a_product_folder_that_is_a_symlink_stops_the_rename_before_any_file_changes(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE
    realFolder = tmp_path / "ws" / "reduced" / "real"
    realFolder.mkdir(parents=True)
    (tmp_path / "ws" / "reduced" / "linked").symlink_to(realFolder, target_is_directory=True)
    written, owners = _product_in_a_workspace_folder(tmp_path, log, kw, arms, realFolder)
    before = sorted(os.listdir(realFolder))

    # ACT / ASSERT
    with pytest.raises(Phase3RenameError, match="symbolic link"):
        reject_failed_product(tmp_path / "ws" / "reduced" / "linked" / written.name, owners)
    assert sorted(os.listdir(realFolder)) == before


def test_a_parent_of_the_product_folder_below_the_reduced_folder_that_is_a_symlink_stops_the_rename(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE
    realFolder = tmp_path / "ws" / "reduced" / "real" / "night"
    realFolder.mkdir(parents=True)
    (tmp_path / "ws" / "reduced" / "linked").symlink_to(tmp_path / "ws" / "reduced" / "real", target_is_directory=True)
    written, owners = _product_in_a_workspace_folder(tmp_path, log, kw, arms, realFolder)

    # ACT / ASSERT
    with pytest.raises(Phase3RenameError, match="symbolic link"):
        reject_failed_product(tmp_path / "ws" / "reduced" / "linked" / "night" / written.name, owners)
    assert written.is_file()


def test_a_reduced_folder_that_is_a_symlink_to_the_session_does_not_stop_the_rename(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE: THE `reduced` FOLDER OF A WORKSPACE IS A LINK TO THE REDUCED FOLDER OF ITS SESSION
    sessionReduced = tmp_path / "ws" / "sessions" / "base" / "reduced"
    (sessionReduced / "night").mkdir(parents=True)
    (tmp_path / "ws" / "reduced").symlink_to(sessionReduced, target_is_directory=True)
    written, owners = _product_in_a_workspace_folder(tmp_path, log, kw, arms, tmp_path / "ws" / "reduced" / "night")

    # ACT
    rejected = reject_failed_product(written, owners)

    # ASSERT
    assert rejected.name.endswith("_ph3_FAILED.fits")
    assert rejected.is_file()


def _tree_state(root: Path) -> dict[str, bytes | str]:
    """Every path below ``root`` with its bytes, or its target for a link, so that any change shows."""
    state: dict[str, bytes | str] = {}
    for folder, folders, files in os.walk(root):
        for name in folders + files:
            path = Path(folder) / name
            key = str(path.relative_to(root))
            if path.is_symlink():
                state[key] = f"-> {os.readlink(path)}"
            else:
                state[key] = path.read_bytes() if path.is_file() else b"<folder>"
    return state


def _plain_product_files(folder: Path, stem: str = "SOXS_20260102T030405_STARE_ph3") -> Path:
    """Write a product and its preview and 2D files as plain bytes, and return the product path."""
    folder.mkdir(parents=True, exist_ok=True)
    for name in (f"{stem}.fits", f"{stem}_preview.png", f"{stem}_2D.fits", f"{stem}_2D_NOSKYSUB.fits"):
        (folder / name).write_bytes(name.encode())
    return folder / f"{stem}.fits"


def test_a_product_path_with_a_dotdot_behind_a_symlink_is_refused_and_no_file_changes(tmp_path: Path) -> None:
    # ARRANGE: `lnk/..` IS `out`, NOT `reduced`, SO THE PATH NAMES A FILE OUTSIDE THE WORKSPACE
    reduced = tmp_path / "ws" / "reduced"
    reduced.mkdir(parents=True)
    (tmp_path / "out" / "y").mkdir(parents=True)
    (reduced / "lnk").symlink_to(tmp_path / "out" / "y", target_is_directory=True)
    realProduct = _plain_product_files(tmp_path / "out" / "x")
    _plain_product_files(reduced / "x")
    before = _tree_state(tmp_path)

    # ACT / ASSERT
    with pytest.raises(Phase3RenameError, match=r"\.\."):
        reject_failed_product(reduced / "lnk" / ".." / "x" / realProduct.name, [reduced])
    assert _tree_state(tmp_path) == before


def test_a_product_placed_directly_in_the_owner_folder_is_renamed(tmp_path: Path) -> None:
    # ARRANGE
    reduced = tmp_path / "ws" / "reduced"
    product = _plain_product_files(reduced)

    # ACT
    rejected = reject_failed_product(product, [reduced])

    # ASSERT
    assert rejected == reduced / product.name.replace("_ph3.fits", "_ph3_FAILED.fits")
    assert rejected.read_bytes() == product.name.encode()
    assert not product.exists()


def test_a_relative_product_path_is_renamed_and_returned_as_an_absolute_path(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    reduced = tmp_path / "ws" / "reduced"
    product = _plain_product_files(reduced / "night")
    monkeypatch.chdir(tmp_path / "ws")

    # ACT
    rejected = reject_failed_product(Path("reduced") / "night" / product.name, [Path("reduced")])

    # ASSERT
    assert rejected == reduced / "night" / product.name.replace("_ph3.fits", "_ph3_FAILED.fits")
    assert rejected.is_file()
    assert not product.exists()


def test_a_symlink_below_the_reduced_folder_that_points_outside_every_owner_is_refused(tmp_path: Path) -> None:
    # ARRANGE
    reduced = tmp_path / "ws" / "reduced"
    reduced.mkdir(parents=True)
    product = _plain_product_files(tmp_path / "elsewhere")
    (reduced / "escape").symlink_to(tmp_path / "elsewhere", target_is_directory=True)
    before = _tree_state(tmp_path)

    # ACT / ASSERT
    with pytest.raises(Phase3RenameError):
        reject_failed_product(reduced / "escape" / product.name, [reduced])
    assert _tree_state(tmp_path) == before


def test_a_joined_product_in_a_symlinked_folder_is_refused_and_no_file_changes(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE
    realFolder = tmp_path / "ws" / "reduced" / "real"
    (tmp_path / "ws" / "reduced" / "linked").parent.mkdir(parents=True)
    (tmp_path / "ws" / "reduced" / "linked").symlink_to(realFolder, target_is_directory=True)
    product = build_joined_product(arms["VIS"], arms["NIR"], shipped_join_settings(), "STARE", kw)
    written = write_phase3_product(
        product, realFolder, log, pipeline_settings(tmp_path), rectified=_rectified_sources(tmp_path, ("VIS", "NIR"))
    )
    assert len(ancillary_file_names(written.stem, os.listdir(realFolder))) == 5
    before = _tree_state(tmp_path)

    # ACT / ASSERT
    with pytest.raises(Phase3RenameError, match="symbolic link"):
        reject_failed_product(tmp_path / "ws" / "reduced" / "linked" / written.name, [tmp_path / "ws" / "reduced"])
    assert _tree_state(tmp_path) == before


def test_a_product_folder_outside_the_reduced_folders_stops_the_rename(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE
    written, _ = _product_in_a_workspace_folder(tmp_path, log, kw, arms, tmp_path / "elsewhere")

    # ACT / ASSERT
    with pytest.raises(Phase3RenameError, match="reduced folder"):
        reject_failed_product(written, [tmp_path / "ws" / "reduced"])
    assert written.is_file()


def test_the_renamed_product_has_no_origfile_failure_from_the_checker(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    path = _write(product, tmp_path, log)

    # ACT
    rejected = reject_failed_product(path, [tmp_path / "out"])

    # ASSERT
    assert not [f for f in check_phase3(rejected) if "ORIGFILE" in f.message]


def test_the_checker_failures_of_a_broken_product_are_listed(tmp_path: Path, log: object, kw: object, arms) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    del product.header["FLUXCAL"]
    path = _write(product, tmp_path, log)

    # ACT
    failures = failures_of(path, [arms["VIS"].path])

    # ASSERT
    assert any("FLUXCAL" in message for message in failures)
    assert [f for f in check_phase3(path) if f.severity == FAILURE]


def test_a_file_that_is_not_fits_under_the_name_of_the_product_is_not_replaced(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    target = tmp_path / "out" / product.name
    target.parent.mkdir()
    target.write_text("not a fits file")

    # ACT / ASSERT
    with pytest.raises(Phase3CollisionError, match="already exists"):
        _write(product, tmp_path, log)
    assert target.read_text() == "not a fits file"


def test_a_file_that_is_not_a_phase_3_product_cannot_be_renamed_failed(tmp_path: Path) -> None:
    # ARRANGE
    path = tmp_path / "VIS_SPECTRUM.fits"
    path.write_bytes(b"")

    # ACT / ASSERT
    with pytest.raises(ValueError, match="not a Phase 3 product"):
        reject_failed_product(path, [tmp_path])


def _rectified_sources(tmp_path: Path, arms: tuple[str, ...], isStare: bool = True) -> list[rectified_source]:
    """The 2D files of the arms as their recipes left them: the sky-subtracted file and, for stare, the other."""
    sources = []
    for arm in arms:
        for isSkySubtracted, suffix in ((True, "_2D"), (False, "_2D_NOSKYSUB")):
            if isSkySubtracted or isStare:
                path = rectified_2d_file(tmp_path / "arm_files" / f"{arm}{suffix}.fits", arm, isSkySubtracted)
                sources.append(rectified_source(path, arm, isSkySubtracted))
    return sources


def _write_with_2d(product: phase3_product, tmp_path: Path, log: object, sources: list[rectified_source]) -> Path:
    return write_phase3_product(product, tmp_path / "out", log, pipeline_settings(tmp_path), rectified=sources)


def _cards_of_fits_links(header: fits.Header) -> list[str]:
    """The category and md5 cards of every link but the preview (``ASSON1``), which a FITS file may not have."""
    return [key for key in header if key.startswith(("ASSOC", "ASSOM")) and key not in ("ASSOC1", "ASSOM1")]


def _folder_bytes(folder: Path) -> dict[str, bytes]:
    return {item.name: item.read_bytes() for item in folder.iterdir()}


def test_the_2d_files_of_a_single_arm_stare_product_are_linked_from_asson2_with_no_category_and_no_md5(
    tmp_path: Path, log: object, kw: object, arms: dict[str, loaded_arm]
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    sources = _rectified_sources(tmp_path, ("VIS",))

    # ACT
    path = _write_with_2d(product, tmp_path, log, sources)

    # ASSERT
    header = fits.getheader(path, 0)
    stem = path.stem
    assert [header[f"ASSON{index}"] for index in (1, 2, 3)] == [
        f"{stem}_preview.png",
        f"{stem}_2D.fits",
        f"{stem}_2D_NOSKYSUB.fits",
    ]
    assert header["ASSOC1"] == "ANCILLARY.PREVIEW"
    assert len(header["ASSOM1"]) == 32
    assert _cards_of_fits_links(header) == []
    assert "ASSON4" not in header
    assert failures_of(path, [arms["VIS"].path]) == []


def test_a_joined_stare_product_links_the_uvvis_and_nir_files_in_the_order_of_dy_2328_and_scales_the_nir_ones(
    tmp_path: Path, log: object, kw: object, arms: dict[str, loaded_arm]
) -> None:
    # ARRANGE
    product = build_joined_product(arms["VIS"], arms["NIR"], shipped_join_settings(), "STARE", kw)
    sources = _rectified_sources(tmp_path, ("VIS", "NIR"))

    # ACT
    path = _write_with_2d(product, tmp_path, log, sources)

    # ASSERT
    header = fits.getheader(path, 0)
    stem = path.stem
    assert [header[f"ASSON{index}"] for index in (2, 3, 4, 5)] == [
        f"{stem}_UVVIS_2D.fits",
        f"{stem}_NIR_2D.fits",
        f"{stem}_UVVIS_2D_NOSKYSUB.fits",
        f"{stem}_NIR_2D_NOSKYSUB.fits",
    ]
    assert header["ASSOC1"] == "ANCILLARY.PREVIEW"
    assert len(header["ASSOM1"]) == 32
    assert _cards_of_fits_links(header) == []
    scale = header["ESO QC NIR SCALE"]
    assert fits.getdata(path.parent / header["ASSON2"], "FLUX")[1, 1] == pytest.approx(VIS_FLUX)
    assert fits.getdata(path.parent / header["ASSON3"], "FLUX")[1, 1] == pytest.approx(NIR_FLUX * scale)
    assert fits.getdata(path.parent / header["ASSON3"], "ERR")[1, 1] == pytest.approx(0.1 * NIR_FLUX * scale)
    assert failures_of(path, [arms["VIS"].path, arms["NIR"].path]) == []


def test_a_joined_product_that_fails_the_checker_has_every_file_renamed_to_the_failed_stem(
    tmp_path: Path, log: object, kw: object, arms: dict[str, loaded_arm]
) -> None:
    # ARRANGE
    product = build_joined_product(arms["VIS"], arms["NIR"], shipped_join_settings(), "STARE", kw)
    del product.header["FLUXCAL"]
    path = _write_with_2d(product, tmp_path, log, _rectified_sources(tmp_path, ("VIS", "NIR")))
    stem = path.stem
    contents = _folder_bytes(path.parent)
    assert failures_of(path, [arms["VIS"].path, arms["NIR"].path])

    # ACT
    rejected = reject_failed_product(path, [tmp_path / "out"])

    # ASSERT
    expected = {
        f"{stem}_FAILED.fits": contents[f"{stem}.fits"],
        f"{stem}_FAILED_UVVIS_2D.fits": contents[f"{stem}_UVVIS_2D.fits"],
        f"{stem}_FAILED_NIR_2D.fits": contents[f"{stem}_NIR_2D.fits"],
        f"{stem}_FAILED_UVVIS_2D_NOSKYSUB.fits": contents[f"{stem}_UVVIS_2D_NOSKYSUB.fits"],
        f"{stem}_FAILED_NIR_2D_NOSKYSUB.fits": contents[f"{stem}_NIR_2D_NOSKYSUB.fits"],
    }
    assert rejected.name == f"{stem}_FAILED.fits"
    assert _folder_bytes(path.parent) == expected


def test_the_renamed_files_of_a_failed_joined_product_are_found_under_the_failed_stem(
    tmp_path: Path, log: object, kw: object, arms: dict[str, loaded_arm]
) -> None:
    # ARRANGE
    product = build_joined_product(arms["VIS"], arms["NIR"], shipped_join_settings(), "STARE", kw)
    path = _write_with_2d(product, tmp_path, log, _rectified_sources(tmp_path, ("VIS", "NIR")))

    # ACT
    rejected = reject_failed_product(path, [tmp_path / "out"])

    # ASSERT
    found = ancillary_file_names(rejected.stem, os.listdir(rejected.parent))
    assert found == sorted(
        f"{rejected.stem}_{field}{tag}.fits" for field in ("UVVIS", "NIR") for tag in ("_2D", "_2D_NOSKYSUB")
    )


def _spy_on_preview(monkeypatch: pytest.MonkeyPatch) -> list[dict[str, object]]:
    """Record the arguments of each ``write_preview_png`` call of the writer, and let the call go through."""
    calls: list[dict[str, object]] = []
    original = write_preview_png

    def spy(*args: object, **kwargs: object) -> object:
        calls.append({"args": args, "kwargs": kwargs})
        return original(*args, **kwargs)

    monkeypatch.setattr("soxspipe.commonutils.phase3_product_writer.write_preview_png", spy)
    return calls


def test_the_preview_is_given_the_original_sky_subtracted_2d_files_and_no_other(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object, kw: object, arms: dict[str, loaded_arm]
) -> None:
    # ARRANGE
    calls = _spy_on_preview(monkeypatch)
    product = build_joined_product(arms["VIS"], arms["NIR"], shipped_join_settings(), "STARE", kw)
    sources = _rectified_sources(tmp_path, ("VIS", "NIR"))

    # ACT
    _write_with_2d(product, tmp_path, log, sources)

    # ASSERT
    (call,) = calls
    previewSources = list(call["kwargs"]["rectified"])
    assert previewSources == [source for source in sources if source.isSkySubtracted]
    assert all(source.path.parent == tmp_path / "arm_files" for source in previewSources)
    assert len(previewSources) == 2


def test_the_preview_is_given_the_log_and_the_settings_of_the_writer(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object, kw: object, arms: dict[str, loaded_arm]
) -> None:
    # ARRANGE
    calls = _spy_on_preview(monkeypatch)
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    settings = pipeline_settings(tmp_path)

    # ACT
    write_phase3_product(product, tmp_path / "out", log, settings)

    # ASSERT
    (call,) = calls
    assert call["kwargs"]["log"] is log
    assert call["kwargs"]["settings"] is settings
    assert list(call["kwargs"]["rectified"]) == []


def test_the_preview_is_given_the_order_joins_of_the_writer(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object, kw: object, arms: dict[str, loaded_arm]
) -> None:
    # ARRANGE
    calls = _spy_on_preview(monkeypatch)
    product = build_single_arm_product(arms["VIS"], "STARE", kw)

    # ACT
    write_phase3_product(product, tmp_path / "out", log, pipeline_settings(tmp_path), orderJoins=(745.0, 850.0))

    # ASSERT
    (call,) = calls
    assert call["kwargs"]["orderJoins"] == (745.0, 850.0)


def test_the_preview_is_given_no_order_joins_when_the_writer_has_none(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object, kw: object, arms: dict[str, loaded_arm]
) -> None:
    # ARRANGE
    calls = _spy_on_preview(monkeypatch)
    product = build_single_arm_product(arms["VIS"], "STARE", kw)

    # ACT
    write_phase3_product(product, tmp_path / "out", log, pipeline_settings(tmp_path))

    # ASSERT
    (call,) = calls
    assert list(call["kwargs"]["orderJoins"]) == []


def test_asson1_and_assom1_match_the_preview_that_is_written_beside_a_product_with_2d_files(
    tmp_path: Path, log: object, kw: object, arms: dict[str, loaded_arm]
) -> None:
    # ARRANGE
    product = build_joined_product(arms["VIS"], arms["NIR"], shipped_join_settings(), "STARE", kw)
    sources = _rectified_sources(tmp_path, ("VIS", "NIR"))

    # ACT
    path = _write_with_2d(product, tmp_path, log, sources)

    # ASSERT
    header = fits.getheader(path, 0)
    preview = path.parent / header["ASSON1"]
    assert preview.name == f"{path.stem}_preview.png"
    assert header["ASSOM1"] == md5_of_file(preview)
    assert header["ASSOC1"] == "ANCILLARY.PREVIEW"


def test_a_joined_nod_product_links_only_the_two_sky_subtracted_files(
    tmp_path: Path, log: object, kw: object, arms: dict[str, loaded_arm]
) -> None:
    # ARRANGE
    product = build_joined_product(arms["VIS"], arms["NIR"], shipped_join_settings(), "NOD", kw)
    sources = _rectified_sources(tmp_path, ("VIS", "NIR"), isStare=False)

    # ACT
    path = _write_with_2d(product, tmp_path, log, sources)

    # ASSERT
    header = fits.getheader(path, 0)
    assert [header[f"ASSON{index}"] for index in (2, 3)] == [f"{path.stem}_UVVIS_2D.fits", f"{path.stem}_NIR_2D.fits"]
    assert "ASSON4" not in header


def test_a_product_with_no_2d_files_has_only_the_preview_association(
    tmp_path: Path, log: object, kw: object, arms: dict[str, loaded_arm]
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)

    # ACT
    path = _write_with_2d(product, tmp_path, log, [])

    # ASSERT
    assert "ASSON2" not in fits.getheader(path, 0)
    assert sorted(item.name for item in path.parent.iterdir()) == [path.name, f"{path.stem}_preview.png"]


def test_a_refused_product_leaves_the_2d_files_of_the_product_it_clashes_with(
    tmp_path: Path, log: object, kw: object, arms: dict[str, loaded_arm]
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    sources = _rectified_sources(tmp_path, ("VIS",))
    existing = _write_with_2d(product, tmp_path, log, sources)
    before = _folder_bytes(existing.parent)
    product.header["PROV1"] = "SOXS.2026-01-02T09:09:09.999"
    rectified_2d_file(sources[0].path, "NIR")

    # ACT / ASSERT
    with pytest.raises(Phase3CollisionError):
        _write_with_2d(product, tmp_path, log, sources)
    assert _folder_bytes(existing.parent) == before


def test_a_failed_write_deletes_the_new_2d_files_and_leaves_no_temporary_file(
    tmp_path: Path, log: object, kw: object, arms: dict[str, loaded_arm], monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    sources = _rectified_sources(tmp_path, ("VIS",))

    def fail(**_: object) -> None:
        raise OSError("disk full")

    monkeypatch.setattr("soxspipe.commonutils.phase3_product_writer.write_fits_table_to_disk", fail)

    # ACT / ASSERT
    with pytest.raises(OSError, match="disk full"):
        _write_with_2d(product, tmp_path, log, sources)
    assert list((tmp_path / "out").iterdir()) == []


def test_a_failed_replace_keeps_the_bytes_of_the_product_its_preview_and_every_2d_file_it_failed_to_replace(
    tmp_path: Path, log: object, kw: object, arms: dict[str, loaded_arm], monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    sources = _rectified_sources(tmp_path, ("VIS",))
    existing = _write_with_2d(product, tmp_path, log, sources)
    before = _folder_bytes(existing.parent)
    for source in sources:
        rectified_2d_file(source.path, "NIR", source.isSkySubtracted)
    product.header["OBJECT"] = "ANOTHER TARGET"

    def fail(**_: object) -> None:
        raise OSError("disk full")

    monkeypatch.setattr("soxspipe.commonutils.phase3_product_writer.write_fits_table_to_disk", fail)

    # ACT / ASSERT
    with pytest.raises(OSError, match="disk full"):
        _write_with_2d(product, tmp_path, log, sources)
    assert _folder_bytes(existing.parent) == before


def test_a_replaced_product_replaces_its_2d_files_too(
    tmp_path: Path, log: object, kw: object, arms: dict[str, loaded_arm]
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    sources = _rectified_sources(tmp_path, ("VIS",))
    existing = _write_with_2d(product, tmp_path, log, sources)
    for source in sources:
        rectified_2d_file(source.path, "NIR", source.isSkySubtracted)

    # ACT
    _write_with_2d(product, tmp_path, log, sources)

    # ASSERT
    assert fits.getdata(existing.parent / f"{existing.stem}_2D.fits", "FLUX")[1, 1] == pytest.approx(NIR_FLUX)
    assert sorted(item.name for item in existing.parent.iterdir()) == sorted(
        [existing.name, f"{existing.stem}_preview.png", f"{existing.stem}_2D.fits", f"{existing.stem}_2D_NOSKYSUB.fits"]
    )


def test_a_2d_file_of_another_product_under_the_name_of_a_new_product_is_refused_and_left_alone(
    tmp_path: Path, log: object, kw: object, arms: dict[str, loaded_arm]
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    sources = _rectified_sources(tmp_path, ("VIS",))
    stray = tmp_path / "out" / f"{Path(product.name).stem}_2D.fits"
    stray.parent.mkdir()
    stray.write_bytes(b"a file of another product")

    # ACT / ASSERT
    with pytest.raises(RectifiedFilesError, match="already exists"):
        _write_with_2d(product, tmp_path, log, sources)
    assert [item.name for item in stray.parent.iterdir()] == [stray.name]
    assert stray.read_bytes() == b"a file of another product"


def test_a_2d_target_that_is_a_link_is_refused_and_its_destination_is_not_replaced(
    tmp_path: Path, log: object, kw: object, arms: dict[str, loaded_arm]
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    sources = _rectified_sources(tmp_path, ("VIS",))
    outside = tmp_path / "outside.fits"
    outside.write_bytes(b"not a product file")
    link = tmp_path / "out" / f"{Path(product.name).stem}_2D.fits"
    link.parent.mkdir()
    link.symlink_to(outside)

    # ACT / ASSERT
    with pytest.raises(RectifiedFilesError, match="link"):
        _write_with_2d(product, tmp_path, log, sources)
    assert outside.read_bytes() == b"not a product file"
    assert [item.name for item in link.parent.iterdir()] == [link.name]


def test_a_joined_product_with_2d_files_and_no_nir_scale_row_is_refused_before_anything_is_written(
    tmp_path: Path, log: object, kw: object, arms: dict[str, loaded_arm]
) -> None:
    # ARRANGE
    product = replace(build_joined_product(arms["VIS"], arms["NIR"], shipped_join_settings(), "STARE", kw), qc=None)
    sources = _rectified_sources(tmp_path, ("VIS", "NIR"))

    # ACT / ASSERT
    with pytest.raises(ValueError, match="NIR SCALE"):
        _write_with_2d(product, tmp_path, log, sources)
    assert not (tmp_path / "out").exists() or list((tmp_path / "out").iterdir()) == []


def test_an_interrupt_during_the_write_leaves_no_new_file_and_no_temporary_file(
    tmp_path: Path, log: object, kw: object, arms: dict[str, loaded_arm], monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    sources = _rectified_sources(tmp_path, ("VIS",))

    def interrupt(**_: object) -> None:
        raise KeyboardInterrupt

    monkeypatch.setattr("soxspipe.commonutils.phase3_product_writer.write_fits_table_to_disk", interrupt)

    # ACT / ASSERT
    with pytest.raises(KeyboardInterrupt):
        _write_with_2d(product, tmp_path, log, sources)
    assert list((tmp_path / "out").iterdir()) == []


def test_a_failed_staging_of_a_replacement_keeps_the_old_preview(
    tmp_path: Path, log: object, kw: object, arms: dict[str, loaded_arm]
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    sources = _rectified_sources(tmp_path, ("VIS",))
    existing = _write_with_2d(product, tmp_path, log, sources)
    before = _folder_bytes(existing.parent)
    product.header["OBJECT"] = "ANOTHER TARGET"
    sources[1].path.write_bytes(b"not a FITS file")

    # ACT / ASSERT
    with pytest.raises(OSError):
        _write_with_2d(product, tmp_path, log, sources)
    assert _folder_bytes(existing.parent) == before


def test_a_failed_restore_of_the_preview_does_not_mask_the_error_or_skip_the_2d_cleanup(
    tmp_path: Path, log: object, kw: object, arms: dict[str, loaded_arm], monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    sources = _rectified_sources(tmp_path, ("VIS",))

    def fail(**_: object) -> None:
        raise OSError("disk full")

    def fail_restore(*_: object) -> None:
        raise PermissionError("preview is read only")

    monkeypatch.setattr("soxspipe.commonutils.phase3_product_writer.write_fits_table_to_disk", fail)
    monkeypatch.setattr("soxspipe.commonutils.phase3_product_writer._restore_preview", fail_restore)

    # ACT / ASSERT
    with pytest.raises(OSError, match="disk full"):
        write_phase3_product(product, tmp_path / "out", log, pipeline_settings(tmp_path), rectified=sources)
    assert [item.name for item in (tmp_path / "out").iterdir() if "_2D" in item.name] == []
    assert [message for level, message in log.messages if level == "warning" and "preview" in message]
