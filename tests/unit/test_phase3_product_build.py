"""Building a Phase 3 product from the merged spectra of one or two arms, before it is written (DY-2372)."""

from __future__ import annotations

from pathlib import Path

import pytest

from soxspipe.commonutils.join_inputs import load_arm, sof_entry
from soxspipe.commonutils.join_spectra import JoinError
from soxspipe.commonutils.joined_keywords import JoinedKeywordError
from soxspipe.commonutils.keyword_lookup import keyword_lookup
from soxspipe.commonutils.phase3 import JOINED_MODE, PER_ARM_MODE
from soxspipe.commonutils.phase3_product import build_joined_product, build_single_arm_product
from soxspipe.commonutils.spectrum_names import phase3_product_file_name
from tests.factories.join_spectra import NIR_STEP_KMS, VIS_STEP_KMS, shipped_join_settings
from tests.factories.joined_keywords import merged_spectrum_file

pytestmark = pytest.mark.unit

DETECTORS = {
    "VIS": {"log-wavelength-step-kms": VIS_STEP_KMS},
    "NIR": {"log-wavelength-step-kms": NIR_STEP_KMS},
}


@pytest.fixture(name="kw")
def _kw(log: object):
    return keyword_lookup(log=log, settings={"instrument": "soxs"}).get


def _arm(tmp_path: Path, kw: object, arm: str, **overrides: object):
    path = merged_spectrum_file(tmp_path / f"{arm}.fits", arm, **overrides)
    loaded = load_arm(sof_entry(str(path), arm), DETECTORS, kw)
    assert loaded.reason is None
    return loaded


def test_a_single_arm_product_has_the_arm_in_its_name_and_the_per_arm_writer_mode(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    arm = _arm(tmp_path, kw, "VIS")

    # ACT
    product = build_single_arm_product(arm, "STARE", kw)

    # ASSERT
    assert product.name.startswith("SOXS_VIS_2")
    assert product.name.endswith("_STARE_ph3.fits")
    assert product.writerMode == PER_ARM_MODE
    assert product.arms == ("VIS",)


def test_a_single_arm_product_header_holds_the_cards_of_the_arm_the_projection_and_the_product(
    tmp_path: Path, kw: object
) -> None:
    # ARRANGE
    arm = _arm(tmp_path, kw, "NIR")

    # ACT
    product = build_single_arm_product(arm, "NOD", kw)

    # ASSERT
    assert product.header["OBJECT"] == "SYNTHETIC TARGET"
    assert product.header["PRODCATG"] == "SCIENCE.SPECTRUM"
    assert product.header["OBSTECH"] == "ECHELLE,SLIT,NODDING"
    assert product.header["SPEC_BIN"] > 0
    assert product.table.meta["APERTURE"] > 0
    assert product.table.meta["TITLE"].startswith("SYNTHETIC TARGET SOXS NIR spectrum 2")


@pytest.mark.parametrize(("arm", "percent"), [("VIS", 11.0), ("NIR", 8.0)])
def test_a_single_arm_product_has_the_measured_flux_error_of_its_arm(
    tmp_path: Path, kw: object, arm: str, percent: float
) -> None:
    # ARRANGE: THE MERGED SPECTRUM WAS REDUCED BEFORE THE FLUX ERROR WAS MEASURED, SO IT SAYS -2
    loaded = _arm(tmp_path, kw, arm, FLUXERR=-2.0)

    # ACT
    product = build_single_arm_product(loaded, "NOD", kw)

    # ASSERT
    assert (product.header["FLUXCAL"], product.header["FLUXERR"]) == ("ABSOLUTE", percent)


def test_a_joined_product_has_the_measured_flux_error_of_the_join(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    vis, nir = _arm(tmp_path, kw, "VIS"), _arm(tmp_path, kw, "NIR")

    # ACT
    product = build_joined_product(vis, nir, shipped_join_settings(), "STARE", kw)

    # ASSERT: 20 PERCENT, NOT THE LARGER OF THE TWO ARMS
    assert (product.header["FLUXCAL"], product.header["FLUXERR"]) == ("ABSOLUTE", 20.0)


def test_an_uncalibrated_single_arm_product_has_a_flux_error_of_minus_one_and_looks_up_no_measured_one(
    tmp_path: Path, kw: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    def refuse(*arguments: object) -> float:
        raise AssertionError("the measured flux error was looked up for a spectrum in counts")

    monkeypatch.setattr("soxspipe.commonutils.phase3_product.absolute_flux_error", refuse)
    loaded = _arm(tmp_path, kw, "VIS", FLUXCAL="UNCALIBRATED", FLUXERR=-1.0)

    # ACT
    product = build_single_arm_product(loaded, "STARE", kw)

    # ASSERT
    assert (product.header["FLUXCAL"], product.header["FLUXERR"]) == ("UNCALIBRATED", -1.0)


def test_a_joined_product_has_no_arm_in_its_name_and_the_joined_writer_mode(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    vis, nir = _arm(tmp_path, kw, "VIS"), _arm(tmp_path, kw, "NIR")

    # ACT
    product = build_joined_product(vis, nir, shipped_join_settings(), "STARE", kw)

    # ASSERT
    assert product.name.startswith("SOXS_2")
    assert product.name.endswith("_STARE_ph3.fits")
    assert "VIS" not in product.name
    assert product.writerMode == JOINED_MODE
    assert product.arms == ("VIS", "NIR")
    assert "EXPOSURE" in product.table.colnames


def test_a_joined_product_is_named_for_the_template_start_of_its_arms_not_for_the_mjd(
    tmp_path: Path, kw: object
) -> None:
    # ARRANGE
    start = {"ESO TPL START": "2026-03-04T05:06:07"}
    vis = _arm(tmp_path, kw, "VIS", **{"MJD-OBS": 61000.2}, **start)
    nir = _arm(tmp_path, kw, "NIR", **{"MJD-OBS": 61000.1}, **start)

    # ACT
    product = build_joined_product(vis, nir, shipped_join_settings(), "STARE", kw)

    # ASSERT
    assert product.name == phase3_product_file_name("20260304T050607", "STARE")


def test_a_single_arm_product_is_named_for_the_template_start_of_its_arm(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    vis = _arm(tmp_path, kw, "VIS", **{"MJD-OBS": 61000.2, "ESO TPL START": "2026-03-04T05:06:07.9"})

    # ACT
    product = build_single_arm_product(vis, "STARE", kw)

    # ASSERT
    assert product.name == phase3_product_file_name("20260304T050607", "STARE", arm="VIS")


def test_a_joined_product_holds_the_nir_scale_the_title_and_the_spectral_range(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    vis, nir = _arm(tmp_path, kw, "VIS"), _arm(tmp_path, kw, "NIR")

    # ACT
    product = build_joined_product(vis, nir, shipped_join_settings(), "OFFSET", kw)

    # ASSERT
    scale = product.qc.set_index("qc_name").loc["NIR SCALE", "qc_value"]
    assert scale == pytest.approx(2.0, rel=1e-6)
    assert product.table.meta["TITLE"].startswith("SYNTHETIC TARGET SOXS UV-VIS+NIR spectrum 2")
    assert product.table.meta["SPEC_BW"] > 0
    assert product.header["OBSTECH"] == "ECHELLE,SLIT,OFFSET"


def test_arms_that_cannot_be_joined_raise_the_join_error(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    vis = _arm(tmp_path, kw, "VIS", FLUXCAL="UNCALIBRATED")
    nir = _arm(tmp_path, kw, "NIR")

    # ACT / ASSERT
    with pytest.raises(JoinError):
        build_joined_product(vis, nir, shipped_join_settings(), "STARE", kw)


def test_a_slit_name_without_a_width_raises_the_error_that_names_the_arm(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    vis = _arm(tmp_path, kw, "VIS", **{"ESO INS VISE NAME": "BLANK"})

    # ACT / ASSERT
    with pytest.raises(JoinedKeywordError) as raised:
        build_single_arm_product(vis, "STARE", kw)
    assert raised.value.arm == "VIS"
