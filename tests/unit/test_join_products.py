"""Which Phase 3 products the arms of one join SOF give, and why an arm drops out (DY-2372)."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from astropy.units import UnitConversionError

from soxspipe.commonutils import join_products
from soxspipe.commonutils.join_inputs import load_arm, loaded_arm, sof_entry
from soxspipe.commonutils.join_products import build_products
from soxspipe.commonutils.join_settings import join_settings
from soxspipe.commonutils.joined_keywords import JoinedKeywordError
from soxspipe.commonutils.keyword_lookup import keyword_lookup
from soxspipe.commonutils.phase3_product import build_single_arm_product
from soxspipe.commonutils.phase3_spectrum import Phase3SpectrumError
from tests.factories.join_spectra import NIR_STEP_KMS, VIS_STEP_KMS, shipped_join_settings
from tests.factories.joined_keywords import merged_spectrum_file

pytestmark = pytest.mark.unit

# A JOIN THAT NEEDS MORE BINS IN THE SCALE WINDOWS THAN THE ARMS HAVE
TOO_STRICT_FOR_THE_SCALE_WINDOWS: join_settings = replace(shipped_join_settings(), minBins=10**6)

DETECTORS = {
    "VIS": {"log-wavelength-step-kms": VIS_STEP_KMS},
    "NIR": {"log-wavelength-step-kms": NIR_STEP_KMS},
}


@pytest.fixture(name="kw")
def _kw(log: object):
    return keyword_lookup(log=log, settings={"instrument": "soxs"}).get


def _good(tmp_path: Path, kw: object, arm: str, hasBackgroundCounts: bool = False, **overrides: object) -> loaded_arm:
    path = merged_spectrum_file(
        tmp_path / f"{arm}_SPECTRUM.fits", arm, hasBackgroundCounts=hasBackgroundCounts, **overrides
    )
    loaded = load_arm(sof_entry(str(path), arm), DETECTORS, kw)
    assert loaded.reason is None
    return loaded


def _failed(arm: str, reason: str = "The arm failed.") -> loaded_arm:
    return loaded_arm(arm, f"/missing/{arm}.fits", reason=reason)


def _build(arms: list[loaded_arm], kw: object):
    return build_products(arms, shipped_join_settings(), "STARE", kw)


def test_two_good_arms_give_one_joined_product(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    arms = [_good(tmp_path, kw, "VIS"), _good(tmp_path, kw, "NIR")]

    # ACT
    result = _build(arms, kw)

    # ASSERT
    assert [product.arms for product in result.products] == [("VIS", "NIR")]
    assert result.failed == {}


@pytest.mark.parametrize("good", ["VIS", "NIR"])
def test_one_good_arm_gives_a_single_arm_product_and_names_the_failed_arm(
    tmp_path: Path, kw: object, good: str
) -> None:
    # ARRANGE
    bad = "NIR" if good == "VIS" else "VIS"
    arms = [_good(tmp_path, kw, good), _failed(bad, "The merged spectrum was not found.")]

    # ACT
    result = _build(arms, kw)

    # ASSERT
    assert [product.arms for product in result.products] == [(good,)]
    assert result.failed == {bad: "The merged spectrum was not found."}


def test_a_sof_with_one_listed_arm_gives_a_single_arm_product(tmp_path: Path, kw: object) -> None:
    # ACT
    result = _build([_good(tmp_path, kw, "VIS")], kw)

    # ASSERT
    assert [product.arms for product in result.products] == [("VIS",)]
    assert result.failed == {}


def test_two_failed_arms_give_no_product(kw: object) -> None:
    # ACT
    result = _build([_failed("VIS"), _failed("NIR")], kw)

    # ASSERT
    assert result.products == ()
    assert set(result.failed) == {"VIS", "NIR"}


def test_an_uncalibrated_arm_next_to_an_absolute_arm_is_treated_as_failed(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    arms = [_good(tmp_path, kw, "VIS"), _good(tmp_path, kw, "NIR", FLUXCAL="UNCALIBRATED")]

    # ACT
    result = _build(arms, kw)

    # ASSERT
    assert [product.arms for product in result.products] == [("VIS",)]
    assert "UNCALIBRATED" in result.failed["NIR"]
    assert any("UNCALIBRATED" in warning for warning in result.warnings)


def test_two_uncalibrated_arms_each_give_a_single_arm_product(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    arms = [
        _good(tmp_path, kw, "VIS", FLUXCAL="UNCALIBRATED"),
        _good(tmp_path, kw, "NIR", FLUXCAL="UNCALIBRATED"),
    ]

    # ACT
    result = _build(arms, kw)

    # ASSERT
    assert [product.arms for product in result.products] == [("VIS",), ("NIR",)]
    assert {product.header["FLUXCAL"] for product in result.products} == {"UNCALIBRATED"}


def test_a_uv_vis_slit_with_no_width_drops_the_arm_and_the_nir_arm_gives_the_product(
    tmp_path: Path, kw: object
) -> None:
    # ARRANGE
    arms = [_good(tmp_path, kw, "VIS", **{"ESO INS VISE NAME": "BLANK"}), _good(tmp_path, kw, "NIR")]

    # ACT
    result = _build(arms, kw)

    # ASSERT
    assert [product.arms for product in result.products] == [("NIR",)]
    assert "slit" in result.failed["VIS"]


def test_two_arms_that_both_lack_a_slit_width_give_no_product(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    arms = [
        _good(tmp_path, kw, "VIS", **{"ESO INS VISE NAME": "BLANK"}),
        _good(tmp_path, kw, "NIR", **{"ESO INS NISE NAME": "BLANK"}),
    ]

    # ACT
    result = _build(arms, kw)

    # ASSERT
    assert result.products == ()
    assert set(result.failed) == {"VIS", "NIR"}


def test_an_arm_with_no_bin_that_holds_data_is_a_failed_arm(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    vis = _good(tmp_path, kw, "VIS")
    empty = vis.spectrum.spectrum.assign(FLUX=np.nan, FLUX_COUNTS=np.nan, ERR=np.nan, ERR_COUNTS=np.nan)
    arms = [replace(vis, spectrum=replace(vis.spectrum, spectrum=empty))]

    # ACT
    result = _build(arms, kw)

    # ASSERT
    assert result.products == ()
    assert "VIS" in result.failed


def _with_spectrum(arm: loaded_arm, spectrum: pd.DataFrame) -> loaded_arm:
    return replace(arm, spectrum=replace(arm.spectrum, spectrum=spectrum))


def test_two_good_arms_that_cannot_be_joined_fall_back_to_one_single_arm_product_each(
    tmp_path: Path, kw: object
) -> None:
    # ARRANGE
    arms = [_good(tmp_path, kw, "VIS"), _good(tmp_path, kw, "NIR")]

    # ACT
    result = build_products(arms, TOO_STRICT_FOR_THE_SCALE_WINDOWS, "STARE", kw)

    # ASSERT
    assert [product.arms for product in result.products] == [("VIS",), ("NIR",)]
    assert result.failed == {}


def test_the_fallback_warning_gives_the_join_error(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    arms = [_good(tmp_path, kw, "VIS"), _good(tmp_path, kw, "NIR")]

    # ACT
    result = build_products(arms, TOO_STRICT_FOR_THE_SCALE_WINDOWS, "STARE", kw)

    # ASSERT
    [warning] = result.warnings
    assert "single-arm" in warning
    assert "good bins in the scale windows" in warning
    assert str(10**6) in warning


def test_the_fallback_products_are_the_products_that_the_single_arm_path_builds(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    arms = [_good(tmp_path, kw, "VIS"), _good(tmp_path, kw, "NIR")]
    expected = [build_single_arm_product(arm, "STARE", kw) for arm in arms]

    # ACT
    result = build_products(arms, TOO_STRICT_FOR_THE_SCALE_WINDOWS, "STARE", kw)

    # ASSERT
    assert [product.name for product in result.products] == [product.name for product in expected]
    assert [dict(product.header) for product in result.products] == [dict(product.header) for product in expected]


def test_a_fallback_arm_that_cannot_make_a_single_arm_product_is_a_failed_arm(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    arms = [_good(tmp_path, kw, "VIS", **{"ESO INS VISE NAME": "BLANK"}), _good(tmp_path, kw, "NIR")]

    # ACT
    result = build_products(arms, shipped_join_settings(), "STARE", kw)

    # ASSERT
    assert [product.arms for product in result.products] == [("NIR",)]
    assert "slit" in result.failed["VIS"]
    assert any("cannot be joined" in warning for warning in result.warnings)


def test_arms_in_different_wavelength_frames_fall_back_to_single_arm_products(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    arms = [_good(tmp_path, kw, "VIS", SPECSYS="TOPOCENT"), _good(tmp_path, kw, "NIR", SPECSYS="BARYCENT")]

    # ACT
    result = build_products(arms, shipped_join_settings(), "STARE", kw)

    # ASSERT
    assert [product.arms for product in result.products] == [("VIS",), ("NIR",)]
    assert any("wavelength frames" in warning for warning in result.warnings)


def test_a_bad_exposure_time_on_one_arm_falls_back_and_the_single_arm_build_decides_that_arm(
    tmp_path: Path, kw: object
) -> None:
    # ARRANGE
    arms = [_good(tmp_path, kw, "VIS"), _good(tmp_path, kw, "NIR", EXPTIME=0.0)]

    # ACT
    result = build_products(arms, shipped_join_settings(), "STARE", kw)

    # ASSERT
    assert any("exposure time" in warning for warning in result.warnings)
    assert [product.arms for product in result.products] == [("VIS",), ("NIR",)]


def test_an_arm_that_lacks_a_column_falls_back_and_the_single_arm_build_fails_that_arm(
    tmp_path: Path, kw: object
) -> None:
    # ARRANGE
    nir = _good(tmp_path, kw, "NIR")
    arms = [_good(tmp_path, kw, "VIS"), _with_spectrum(nir, nir.spectrum.spectrum.drop(columns=["FLUX_COUNTS"]))]

    # ACT
    result = build_products(arms, shipped_join_settings(), "STARE", kw)

    # ASSERT
    assert any("lacks the column" in warning for warning in result.warnings)
    assert [product.arms for product in result.products] == [("VIS",)]
    assert "NIR" in result.failed


def test_an_arm_whose_wavelength_does_not_rise_falls_back_and_the_single_arm_build_decides_that_arm(
    tmp_path: Path, kw: object
) -> None:
    # ARRANGE
    nir = _good(tmp_path, kw, "NIR")
    arms = [_good(tmp_path, kw, "VIS"), _with_spectrum(nir, nir.spectrum.spectrum.iloc[::-1].reset_index(drop=True))]

    # ACT
    result = build_products(arms, shipped_join_settings(), "STARE", kw)

    # ASSERT
    assert any("strictly rising" in warning for warning in result.warnings)
    assert [product.arms for product in result.products] == [("VIS",)]
    assert "strictly rising" in result.failed["NIR"]


def test_arms_with_no_good_bin_for_snr_fall_back_and_the_single_arm_build_fails_both(
    tmp_path: Path, kw: object
) -> None:
    # ARRANGE: NO BIN OF EITHER ARM HAS ERR ABOVE 0, SO THE JOINED SNR HAS NO VALUE
    vis, nir = _good(tmp_path, kw, "VIS"), _good(tmp_path, kw, "NIR")
    arms = [_with_spectrum(arm, arm.spectrum.spectrum.assign(ERR=0.0)) for arm in (vis, nir)]

    # ACT
    result = build_products(arms, shipped_join_settings(), "STARE", kw)

    # ASSERT
    assert any("SNR" in warning for warning in result.warnings)
    assert result.products == ()
    assert set(result.failed) == {"VIS", "NIR"}


def test_an_error_that_is_not_of_the_join_step_is_not_turned_into_a_fallback(
    tmp_path: Path, kw: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: A UNIT CONVERSION ERROR IS A VALUE ERROR OF ASTROPY, NOT AN ERROR OF THE JOIN
    def broken(*_: object, **__: object) -> None:
        raise UnitConversionError("'erg' and 'm' are not convertible")

    monkeypatch.setattr(join_products, "build_joined_product", broken)
    arms = [_good(tmp_path, kw, "VIS"), _good(tmp_path, kw, "NIR")]

    # ACT / ASSERT
    with pytest.raises(UnitConversionError):
        build_products(arms, shipped_join_settings(), "STARE", kw)


def test_an_error_that_is_not_of_the_single_arm_build_is_not_turned_into_a_failed_arm(
    tmp_path: Path, kw: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE JOIN FAILS, AND THEN THE SINGLE-ARM BUILD RAISES AN ERROR THAT IS NO DATA ERROR
    def broken(*_: object, **__: object) -> None:
        raise UnitConversionError("'erg' and 'm' are not convertible")

    monkeypatch.setattr(join_products, "build_single_arm_product", broken)
    arms = [_good(tmp_path, kw, "VIS"), _good(tmp_path, kw, "NIR")]

    # ACT / ASSERT
    with pytest.raises(UnitConversionError):
        build_products(arms, TOO_STRICT_FOR_THE_SCALE_WINDOWS, "STARE", kw)


def test_a_template_start_that_is_not_a_time_falls_back_and_fails_each_arm_in_the_single_arm_build(
    tmp_path: Path, kw: object
) -> None:
    # ARRANGE
    arms = [_good(tmp_path, kw, arm, **{"ESO TPL START": "not a time"}) for arm in ("VIS", "NIR")]

    # ACT
    result = build_products(arms, shipped_join_settings(), "STARE", kw)

    # ASSERT
    assert result.products == ()
    assert set(result.failed) == {"VIS", "NIR"}
    assert "not a time" in result.failed["VIS"]
    assert any("cannot be joined" in warning and "not a time" in warning for warning in result.warnings)


def test_a_projection_error_of_the_joined_spectrum_falls_back_to_single_arm_products(
    tmp_path: Path, kw: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    def refused(*_: object, **__: object) -> None:
        raise Phase3SpectrumError("The spectrum has no bin with data, so there is no spectrum to write.")

    monkeypatch.setattr(join_products, "build_joined_product", refused)
    arms = [_good(tmp_path, kw, "VIS"), _good(tmp_path, kw, "NIR")]

    # ACT
    result = build_products(arms, shipped_join_settings(), "STARE", kw)

    # ASSERT
    assert [product.arms for product in result.products] == [("VIS",), ("NIR",)]
    assert any("no bin with data" in warning for warning in result.warnings)


@pytest.mark.parametrize("otherProblem", [{"EXPTIME": 0.0}, {"SPECSYS": "BARYCENT"}])
def test_arms_of_two_observations_fail_whatever_else_is_wrong_with_the_join(
    tmp_path: Path, kw: object, otherProblem: dict[str, object]
) -> None:
    # ARRANGE
    nirCards = {"ESO TPL START": "2026-01-02T09:09:09", **otherProblem}
    arms = [_good(tmp_path, kw, "VIS"), _good(tmp_path, kw, "NIR", **nirCards)]

    # ACT / ASSERT
    with pytest.raises(JoinedKeywordError, match="not of one observation") as raised:
        build_products(arms, TOO_STRICT_FOR_THE_SCALE_WINDOWS, "STARE", kw)
    assert raised.value.arm is None


def test_arms_of_two_observations_raise_the_keyword_error_with_no_arm(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    arms = [_good(tmp_path, kw, "VIS"), _good(tmp_path, kw, "NIR", **{"ESO TPL START": "2026-01-02T09:09:09"})]

    # ACT / ASSERT
    with pytest.raises(JoinedKeywordError) as raised:
        _build(arms, kw)
    assert raised.value.arm is None


def test_an_uncalibrated_stare_arm_gets_its_background_in_counts_from_the_qc_table_of_its_sof(
    tmp_path: Path, kw: object
) -> None:
    # ARRANGE
    import pandas as pd

    vis = _good(tmp_path, kw, "VIS", FLUXCAL="UNCALIBRATED")
    withSky = vis.spectrum.spectrum.assign(SKY_COUNTS=2.0)
    arm = replace(vis, spectrum=replace(vis.spectrum, spectrum=withSky))
    qc = pd.DataFrame({"qc_name": ["EXTRACT APERTURE WIDTH"], "qc_value": ["5"]})

    # ACT
    result = build_products([arm], shipped_join_settings(), "STARE", kw, {"VIS": qc})

    # ASSERT
    assert result.products[0].table["BGFLUX"][0] == pytest.approx(10.0)


def test_the_joined_product_carries_the_background_counts_of_both_arms_unscaled(tmp_path: Path, kw: object) -> None:
    # ARRANGE: THE FACTORY ARMS HAVE THE SKY COUNTS 36 AND A NIR SCALE OF 2
    arms = [_good(tmp_path, kw, "VIS", hasBackgroundCounts=True), _good(tmp_path, kw, "NIR", hasBackgroundCounts=True)]

    # ACT
    result = _build(arms, kw)

    # ASSERT
    table = result.products[0].table
    assert table.colnames[-1] == "BGFLUX_COUNTS"
    assert np.all(np.asarray(table["BGFLUX_COUNTS"][0]) == 36.0)
    assert np.asarray(table["BGFLUX"][0]).max() == pytest.approx(6.0)


def test_the_joined_product_has_no_background_counts_unless_both_arms_have_them(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    arms = [_good(tmp_path, kw, "VIS", hasBackgroundCounts=True), _good(tmp_path, kw, "NIR")]

    # ACT
    result = _build(arms, kw)

    # ASSERT
    assert "BGFLUX_COUNTS" not in result.products[0].table.colnames


def test_a_single_arm_product_carries_the_background_counts_of_its_arm(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    arms = [_good(tmp_path, kw, "VIS", hasBackgroundCounts=True), _failed("NIR")]

    # ACT
    result = _build(arms, kw)

    # ASSERT
    assert np.all(np.asarray(result.products[0].table["BGFLUX_COUNTS"][0]) == 36.0)


def test_an_uncalibrated_single_arm_product_has_no_background_counts(tmp_path: Path, kw: object) -> None:
    # ARRANGE
    arm = _good(tmp_path, kw, "VIS", hasBackgroundCounts=True, FLUXCAL="UNCALIBRATED")

    # ACT
    result = build_products([arm], shipped_join_settings(), "STARE", kw)

    # ASSERT
    assert "BGFLUX_COUNTS" not in result.products[0].table.colnames


def test_conflicting_aperture_widths_fail_that_arm_in_the_single_arm_build_and_the_other_arm_ships(
    tmp_path: Path, kw: object
) -> None:
    # ARRANGE
    vis = _good(tmp_path, kw, "VIS", FLUXCAL="UNCALIBRATED")
    withSky = vis.spectrum.spectrum.assign(SKY_COUNTS=2.0)
    visArm = _with_spectrum(vis, withSky)
    nirArm = _good(tmp_path, kw, "NIR", FLUXCAL="UNCALIBRATED")
    conflicting = pd.DataFrame({"qc_name": ["EXTRACT APERTURE WIDTH"] * 2, "qc_value": ["5", "7"]})

    # ACT
    result = build_products([visArm, nirArm], shipped_join_settings(), "STARE", kw, {"VIS": conflicting})

    # ASSERT
    assert [product.arms for product in result.products] == [("NIR",)]
    assert "2 different EXTRACT APERTURE WIDTH values" in result.failed["VIS"]
