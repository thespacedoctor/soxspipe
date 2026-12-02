"""Writing a built Phase 3 product, and the checker as the verdict on the file (DY-2372).

The products are real: the merged spectra are written to files, built into Phase 3 products and written through the real
writer, and the Phase 3 checker reads the files back.
"""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import pytest
from astropy.io import fits

from soxspipe.commonutils.file_checksum import md5_of_file
from soxspipe.commonutils.join_inputs import load_arm, sof_entry
from soxspipe.commonutils.keyword_lookup import keyword_lookup
from soxspipe.commonutils.phase3_check import FAILURE, check_phase3
from soxspipe.commonutils.phase3_product import build_joined_product, build_single_arm_product
from soxspipe.commonutils.phase3_product_writer import (
    Phase3CollisionError,
    failures_of,
    reject_failed_product,
    write_phase3_product,
)
from soxspipe.commonutils.phase3_rectified_files import rectified_source
from tests.factories.join_spectra import NIR_STEP_KMS, VIS_STEP_KMS, shipped_join_settings
from tests.factories.joined_keywords import merged_spectrum_file
from tests.factories.rectified_2d_files import NIR_FLUX, VIS_FLUX, rectified_2d_file
from tests.factories.settings import pipeline_settings

pytestmark = pytest.mark.unit

DETECTORS = {
    "VIS": {"log-wavelength-step-kms": VIS_STEP_KMS},
    "NIR": {"log-wavelength-step-kms": NIR_STEP_KMS},
}


@pytest.fixture(name="kw")
def _kw(log: object):
    return keyword_lookup(log=log, settings={"instrument": "soxs"}).get


@pytest.fixture(name="arms")
def _arms(tmp_path: Path, kw: object):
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


def test_a_failing_product_is_renamed_failed_and_loses_its_preview(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    path = _write(product, tmp_path, log)

    # ACT
    rejected = reject_failed_product(path)

    # ASSERT
    assert rejected.name == product.name.replace("_ph3.fits", "_ph3_FAILED.fits")
    assert rejected.is_file()
    assert not path.exists()
    assert not list(path.parent.glob("*_preview.png"))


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
        reject_failed_product(path)


def _rectified_sources(tmp_path: Path, arms: tuple[str, ...]) -> list[rectified_source]:
    """The 2D files of the arms as their recipes left them: the sky-subtracted file and then the unsubtracted one."""
    sources = []
    for arm in arms:
        for isSkySubtracted, suffix in ((True, "_2D"), (False, "_2D_NOSKYSUB")):
            path = rectified_2d_file(tmp_path / "arm_files" / f"{arm}{suffix}.fits", arm, isSkySubtracted)
            sources.append(rectified_source(path, arm, isSkySubtracted))
    return sources


def _write_with_2d(product, tmp_path: Path, log: object, sources: list[rectified_source]) -> Path:
    return write_phase3_product(product, tmp_path / "out", log, pipeline_settings(tmp_path), rectified=sources)


def test_the_2d_files_of_a_single_arm_product_are_copied_and_linked_from_asson2_with_category_and_md5(
    tmp_path: Path, log: object, kw: object, arms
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
    assert header["ASSOC2"] == header["ASSOC3"] == "ANCILLARY.2DSPECTRUM"
    assert header["ASSOM2"] == md5_of_file(path.parent / header["ASSON2"])
    assert header["ASSOM3"] == md5_of_file(path.parent / header["ASSON3"])
    assert "ASSON4" not in header
    assert failures_of(path, [arms["VIS"].path]) == []


def test_a_joined_product_links_the_2d_files_of_both_arms_and_scales_the_nir_ones_by_its_nir_scale(
    tmp_path: Path, log: object, kw: object, arms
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
        f"{stem}_VIS_2D.fits",
        f"{stem}_VIS_2D_NOSKYSUB.fits",
        f"{stem}_NIR_2D.fits",
        f"{stem}_NIR_2D_NOSKYSUB.fits",
    ]
    assert {header[f"ASSOC{index}"] for index in (2, 3, 4, 5)} == {"ANCILLARY.2DSPECTRUM"}
    scale = header["ESO QC NIR SCALE"]
    assert fits.getdata(path.parent / header["ASSON2"], "FLUX")[1, 1] == pytest.approx(VIS_FLUX)
    assert fits.getdata(path.parent / header["ASSON4"], "FLUX")[1, 1] == pytest.approx(NIR_FLUX * scale)
    assert fits.getdata(path.parent / header["ASSON4"], "ERR")[1, 1] == pytest.approx(0.1 * NIR_FLUX * scale)
    assert failures_of(path, [arms["VIS"].path, arms["NIR"].path]) == []


def test_a_product_with_no_2d_files_has_only_the_preview_association(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)

    # ACT
    path = _write_with_2d(product, tmp_path, log, [])

    # ASSERT
    assert "ASSON2" not in fits.getheader(path, 0)
    assert sorted(item.name for item in path.parent.iterdir()) == [path.name, f"{path.stem}_preview.png"]


def test_a_refused_product_leaves_the_2d_files_of_the_product_it_clashes_with(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    sources = _rectified_sources(tmp_path, ("VIS",))
    existing = _write_with_2d(product, tmp_path, log, sources)
    before = {item.name: item.read_bytes() for item in existing.parent.iterdir()}
    product.header["PROV1"] = "SOXS.2026-01-02T09:09:09.999"
    sources[0].path.write_bytes(b"not the file that was linked")

    # ACT / ASSERT
    with pytest.raises(Phase3CollisionError):
        _write_with_2d(product, tmp_path, log, sources)
    assert {item.name: item.read_bytes() for item in existing.parent.iterdir()} == before


def test_a_failed_write_deletes_the_new_2d_files(
    tmp_path: Path, log: object, kw: object, arms, monkeypatch: pytest.MonkeyPatch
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


def test_a_failed_write_keeps_the_2d_files_of_the_product_it_failed_to_replace(
    tmp_path: Path, log: object, kw: object, arms, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    product = build_single_arm_product(arms["VIS"], "STARE", kw)
    sources = _rectified_sources(tmp_path, ("VIS",))
    existing = _write_with_2d(product, tmp_path, log, sources)

    def fail(**_: object) -> None:
        raise OSError("disk full")

    monkeypatch.setattr("soxspipe.commonutils.phase3_product_writer.write_fits_table_to_disk", fail)

    # ACT / ASSERT
    with pytest.raises(OSError, match="disk full"):
        _write_with_2d(product, tmp_path, log, sources)
    assert (existing.parent / f"{existing.stem}_2D.fits").is_file()
    assert (existing.parent / f"{existing.stem}_2D_NOSKYSUB.fits").is_file()


def test_a_joined_product_with_2d_files_and_no_nir_scale_row_is_refused_before_anything_is_written(
    tmp_path: Path, log: object, kw: object, arms
) -> None:
    # ARRANGE
    product = build_joined_product(arms["VIS"], arms["NIR"], shipped_join_settings(), "STARE", kw)
    product = replace(product, qc=None)
    sources = _rectified_sources(tmp_path, ("VIS", "NIR"))

    # ACT / ASSERT
    with pytest.raises(ValueError, match="NIR SCALE"):
        _write_with_2d(product, tmp_path, log, sources)
    assert not (tmp_path / "out").exists() or list((tmp_path / "out").iterdir()) == []
