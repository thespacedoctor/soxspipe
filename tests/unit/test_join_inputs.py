"""Reading a join SOF and loading the merged spectrum of each arm, with the reasons an arm fails (DY-2372)."""

from __future__ import annotations

from pathlib import Path

import pytest

from soxspipe.commonutils.join_inputs import JoinInputError, load_arm, read_join_sof, sof_entry
from soxspipe.commonutils.keyword_lookup import keyword_lookup
from tests.factories.join_spectra import NIR_STEP_KMS, VIS_STEP_KMS
from tests.factories.joined_keywords import VIS_EXPTIME_S, merged_spectrum_file

pytestmark = pytest.mark.unit

DETECTORS = {
    "VIS": {"log-wavelength-step-kms": VIS_STEP_KMS},
    "NIR": {"log-wavelength-step-kms": NIR_STEP_KMS},
}


@pytest.fixture(name="kw")
def _kw(log: object):
    return keyword_lookup(log=log, settings={"instrument": "soxs"}).get


def _sof(tmp_path: Path, *lines: str) -> Path:
    path = tmp_path / "20260102T030405_VISNIR_JOIN_STARE_TARGET.sof"
    path.write_text("\n".join(lines) + "\n")
    return path


def test_the_sof_lines_become_entries_with_the_arm_of_their_tag_in_file_order(tmp_path: Path) -> None:
    # ARRANGE
    sof = _sof(
        tmp_path, "./reduced/a/vis.fits SCI_SLIT_FLUX_VIS", "", "# NOTE", "./reduced/a/nir.fits SCI_SLIT_FLUX_NIR"
    )

    # ACT
    entries = read_join_sof(sof, str(tmp_path), session=None)

    # ASSERT
    assert entries == [
        sof_entry(str(tmp_path / "reduced/a/vis.fits"), "VIS"),
        sof_entry(str(tmp_path / "reduced/a/nir.fits"), "NIR"),
    ]


def test_a_session_name_puts_the_reduced_folder_under_the_session(tmp_path: Path) -> None:
    # ARRANGE
    sof = _sof(tmp_path, "./reduced/a/vis.fits SCI_SLIT_FLUX_VIS")

    # ACT
    [entry] = read_join_sof(sof, str(tmp_path), session="base")

    # ASSERT
    assert entry.path == str(tmp_path / "sessions/base/reduced/a/vis.fits")


@pytest.mark.parametrize(
    ("lines", "message"),
    [
        (["./reduced/a/vis.fits SCI_SLIT_FLUX_UVB"], "tag"),
        (["./reduced/a/vis.fits SCI_SLIT_FLUX_VIS", "./reduced/b/vis.fits SCI_SLIT_FLUX_VIS"], "twice"),
        (["./reduced/a/vis.fits"], "tag"),
        ([], "no merged spectrum"),
    ],
)
def test_a_sof_that_cannot_be_read_as_a_join_sof_is_refused(tmp_path: Path, lines: list[str], message: str) -> None:
    # ARRANGE
    sof = _sof(tmp_path, *lines)

    # ACT / ASSERT
    with pytest.raises(JoinInputError, match=message):
        read_join_sof(sof, str(tmp_path), session=None)


def test_a_good_merged_spectrum_loads_with_its_exposure_flux_calibration_and_grid_step(
    tmp_path: Path, kw: object
) -> None:
    # ARRANGE
    path = merged_spectrum_file(tmp_path / "vis.fits", "VIS")

    # ACT
    loaded = load_arm(sof_entry(str(path), "VIS"), DETECTORS, kw)

    # ASSERT
    assert loaded.reason is None
    assert loaded.arm == "VIS"
    assert loaded.spectrum.exposureS == VIS_EXPTIME_S
    assert loaded.spectrum.fluxCal == "ABSOLUTE"
    assert loaded.spectrum.stepKms == VIS_STEP_KMS
    assert loaded.header["OBJECT"] == "SYNTHETIC TARGET"


def test_a_binned_uv_vis_spectrum_takes_the_grid_step_of_its_binning(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    path = merged_spectrum_file(tmp_path / "vis.fits", "VIS", **{"ESO DET BINY": 2})

    # ACT
    loaded = load_arm(sof_entry(str(path), "VIS"), DETECTORS, kw)

    # ASSERT
    assert loaded.spectrum.stepKms == 2 * VIS_STEP_KMS


def test_a_missing_merged_spectrum_is_a_failed_arm(tmp_path: Path, kw: object) -> None:
    # ACT
    loaded = load_arm(sof_entry(str(tmp_path / "gone.fits"), "NIR"), DETECTORS, kw)

    # ASSERT
    assert loaded.spectrum is None
    assert "not found" in loaded.reason


def test_a_merged_spectrum_renamed_failed_is_a_failed_arm(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    path = merged_spectrum_file(tmp_path / "vis_SPECTRUM_FAILED.fits", "VIS")

    # ACT
    loaded = load_arm(sof_entry(str(path), "VIS"), DETECTORS, kw)

    # ASSERT
    assert loaded.spectrum is None
    assert "_FAILED" in loaded.reason


def test_a_file_that_is_not_a_fits_table_is_a_failed_arm(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    path = tmp_path / "vis.fits"
    path.write_text("not a fits file")

    # ACT
    loaded = load_arm(sof_entry(str(path), "VIS"), DETECTORS, kw)

    # ASSERT
    assert loaded.spectrum is None
    assert "cannot be read" in loaded.reason


@pytest.mark.parametrize("card", ["RA", "SPEC_RES", "ESO TPL START", "PROV1"])
def test_a_merged_spectrum_that_lacks_a_mandatory_card_is_a_failed_arm_that_names_the_card(
    tmp_path: Path, kw: object, card: str
) -> None:
    # ARRANGE
    path = merged_spectrum_file(tmp_path / "vis.fits", "VIS", **{card: None})

    # ACT
    loaded = load_arm(sof_entry(str(path), "VIS"), DETECTORS, kw)

    # ASSERT
    assert loaded.spectrum is None
    assert card in loaded.reason


def test_a_merged_spectrum_with_no_binning_card_is_a_failed_arm(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    path = merged_spectrum_file(tmp_path / "vis.fits", "VIS", **{"ESO DET BINY": None})

    # ACT
    loaded = load_arm(sof_entry(str(path), "VIS"), DETECTORS, kw)

    # ASSERT
    assert loaded.spectrum is None
    assert "binning" in loaded.reason
