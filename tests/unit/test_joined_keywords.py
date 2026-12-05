"""The joined spectrum takes its keywords from the two arms (DY-2369).

The arm headers are built like the headers of the per-arm merged spectra. The joined spectrum is the real output of
`join_spectra`, so the NIR scale factor in the QC rows is the one the join measured.
"""

from __future__ import annotations

import math
from dataclasses import replace
from typing import Any

import numpy as np
import pytest

from soxspipe.commonutils.joined_keywords import JoinedKeywordError, build_joined_keywords
from soxspipe.commonutils.keyword_lookup import keyword_lookup
from tests.factories.joined_keywords import arm_product_header, joined_pair

pytestmark = pytest.mark.unit

SECONDS_PER_DAY = 86400.0
DEGREES_PER_ARCSEC = 1.0 / 3600.0


@pytest.fixture(name="kw")
def _kw(log: Any) -> Any:
    return keyword_lookup(log=log, settings={"instrument": "soxs"}).get


@pytest.fixture(name="sharedJoined", scope="module")
def _shared_joined() -> Any:
    """The real join takes about 0.05 s, so build it once per module (once per xdist worker)."""
    return joined_pair()


@pytest.fixture(name="joined")
def _joined(sharedJoined: Any) -> Any:
    # THE DATACLASS IS FROZEN BUT ITS TABLE IS A MUTABLE DATA FRAME, SO EVERY TEST GETS ITS OWN COPY OF THE TABLE
    return replace(sharedJoined, table=sharedJoined.table.copy())


def _build(kw: Any, joined: Any, visOverrides: dict | None = None, nirOverrides: dict | None = None) -> Any:
    return build_joined_keywords(
        arm_product_header("VIS", **(visOverrides or {})),
        arm_product_header("NIR", **(nirOverrides or {})),
        joined,
        kw,
    )


def _extension(keywords: Any) -> dict[str, Any]:
    return {keyword: value for keyword, value, _ in keywords.extension}


def _qc(keywords: Any) -> dict[str, Any]:
    return dict(zip(keywords.qc["qc_name"], keywords.qc["qc_value"], strict=True))


def test_exptime_is_the_median_of_the_arms_and_texptime_the_maximum(kw: Any, joined: Any) -> None:
    # ARRANGE: THE ARMS EXPOSE FOR 1800 S AND 900 S AT THE SAME TIME, AS THE SOXS ARMS DO
    visOverrides = {"EXPTIME": 1800.0, "TEXPTIME": 1800.0}
    nirOverrides = {"EXPTIME": 900.0, "TEXPTIME": 900.0}

    # ACT
    header = _build(kw, joined, visOverrides, nirOverrides).header

    # ASSERT
    assert header["EXPTIME"] == pytest.approx(1350.0)
    assert header["TEXPTIME"] == pytest.approx(1800.0)


def test_the_observation_starts_with_the_earliest_arm_and_ends_with_the_latest(kw: Any, joined: Any) -> None:
    # ARRANGE: THE NIR ARM STARTS FIRST AND THE VIS ARM ENDS LAST, SO NEITHER ARM GIVES BOTH
    visOverrides = {"MJD-OBS": 61000.1005, "MJD-END": 61000.121}
    nirOverrides = {"MJD-OBS": 61000.1, "MJD-END": 61000.12}

    # ACT
    header = _build(kw, joined, visOverrides, nirOverrides).header

    # ASSERT
    assert header["MJD-OBS"] == pytest.approx(61000.1, abs=1e-9)
    assert header["MJD-END"] == pytest.approx(61000.121, abs=1e-9)


def test_ncombine_is_the_sum_over_both_arms(kw: Any, joined: Any) -> None:
    # ARRANGE
    visOverrides = {"NCOMBINE": 2}
    nirOverrides = {"NCOMBINE": 3}

    # ACT
    header = _build(kw, joined, visOverrides, nirOverrides).header

    # ASSERT
    assert header["NCOMBINE"] == 5
    assert isinstance(header["NCOMBINE"], int)


def test_provenance_lists_the_raw_frames_of_the_vis_arm_then_the_nir_arm(kw: Any, joined: Any) -> None:
    # ACT
    header = _build(kw, joined).header

    # ASSERT
    provenance = [header[f"PROV{index}"] for index in range(1, 5)]
    assert provenance == [
        "SOXS.2026-01-02T03:04:05.678",
        "SOXS.2026-01-02T03:14:05.678",
        "SOXS.2026-01-02T03:04:16.678",
        "SOXS.2026-01-02T03:14:16.678",
    ]
    assert "PROV5" not in header


def test_a_provenance_card_of_the_vis_arm_beyond_the_joined_list_does_not_survive(kw: Any, joined: Any) -> None:
    # ARRANGE: A VIS HEADER WITH 3 FRAMES AND A NIR HEADER WITH 1, SO THE LIST IS 4 LONG
    visOverrides = {"PROV3": "SOXS.2026-01-02T03:24:05.678", "NCOMBINE": 3}
    nirOverrides = {"PROV2": None, "NCOMBINE": 1}

    # ACT
    header = _build(kw, joined, visOverrides, nirOverrides).header

    # ASSERT
    assert [key for key in header if key.startswith("PROV")] == ["PROV1", "PROV2", "PROV3", "PROV4"]
    assert header["PROV4"] == "SOXS.2026-01-02T03:04:16.678"


def test_the_raw_frames_of_both_arms_are_listed_in_the_pro_rec1_raw_cards(kw: Any, joined: Any) -> None:
    # ACT
    header = _build(kw, joined).header

    # ASSERT
    names = [header[f"ESO PRO REC1 RAW{index} NAME"] for index in range(1, 5)]
    assert names[0] == "SOXS.2026-01-02T03:04:05.678.fits"
    assert names[2] == "SOXS.2026-01-02T03:04:16.678.fits"
    assert header["ESO PRO REC1 RAW3 CATG"] == "SCI_SLIT_FLUX_NIR"
    assert "ESO PRO REC1 RAW5 NAME" not in header


def test_observation_block_ids_are_the_distinct_ids_of_both_arms(kw: Any, joined: Any) -> None:
    # ARRANGE: THE ARMS SHARE ONE ID AND THE NIR ARM HAS A SECOND
    nirOverrides = {"OBID1": 42, "OBID2": 43}

    # ACT
    header = _build(kw, joined, nirOverrides=nirOverrides).header

    # ASSERT
    assert header["OBID1"] == 42
    assert header["OBID2"] == 43
    assert "OBID3" not in header


def test_one_programme_id_shared_by_the_arms_is_prog_id(kw: Any, joined: Any) -> None:
    # ACT
    header = _build(kw, joined).header

    # ASSERT
    assert header["PROG_ID"] == "115.ABCD.001"
    assert "PROGID1" not in header


def test_different_programme_ids_make_prog_id_multi_with_the_ids_listed(kw: Any, joined: Any) -> None:
    # ARRANGE
    nirOverrides = {"PROG_ID": "115.WXYZ.002"}

    # ACT
    header = _build(kw, joined, nirOverrides=nirOverrides).header

    # ASSERT
    assert header["PROG_ID"] == "MULTI"
    assert header["PROGID1"] == "115.ABCD.001"
    assert header["PROGID2"] == "115.WXYZ.002"


def test_an_arm_with_several_programmes_contributes_each_of_its_progid_cards(kw: Any, joined: Any) -> None:
    # ARRANGE: THE VIS ARM HAS 2 PROGRAMMES, ONE OF THEM THE PROGRAMME OF THE NIR ARM
    visOverrides = {"PROG_ID": "MULTI", "PROGID1": "115.ABCD.001", "PROGID2": "115.WXYZ.002"}
    nirOverrides = {"PROG_ID": "115.ABCD.001"}

    # ACT
    header = _build(kw, joined, visOverrides, nirOverrides).header

    # ASSERT
    assert header["PROG_ID"] == "MULTI"
    assert [header["PROGID1"], header["PROGID2"]] == ["115.ABCD.001", "115.WXYZ.002"]
    assert "PROGID3" not in header


def test_spec_res_is_the_mean_of_the_arms(kw: Any, joined: Any) -> None:
    # ARRANGE
    visOverrides = {"SPEC_RES": 5400}
    nirOverrides = {"SPEC_RES": 4001}

    # ACT
    header = _build(kw, joined, visOverrides, nirOverrides).header

    # ASSERT
    assert header["SPEC_RES"] == pytest.approx(4700.5, abs=1e-9)


def test_lamnlin_is_the_sum_and_lamrms_is_pooled_over_the_lines_of_both_arms(kw: Any, joined: Any) -> None:
    # ARRANGE: 100 LINES AT 0.004 NM AND 300 LINES AT 0.006 NM
    visOverrides = {"LAMRMS": 0.004, "LAMNLIN": 100}
    nirOverrides = {"LAMRMS": 0.006, "LAMNLIN": 300}

    # ACT
    header = _build(kw, joined, visOverrides, nirOverrides).header

    # ASSERT
    expected = math.sqrt((100 * 0.004**2 + 300 * 0.006**2) / 400)
    assert header["LAMNLIN"] == 400
    assert isinstance(header["LAMNLIN"], int)
    assert header["LAMRMS"] == pytest.approx(expected, rel=1e-12)


def test_spec_err_is_lamrms_over_the_root_of_lamnlin_of_the_joined_values(kw: Any, joined: Any) -> None:
    # ACT
    header = _build(kw, joined).header

    # ASSERT
    assert header["SPEC_ERR"] == pytest.approx(header["LAMRMS"] / math.sqrt(header["LAMNLIN"]), rel=1e-12)


@pytest.mark.parametrize(("visSye", "nirSye"), [(0.009, 0.005), (0.005, 0.009)])
def test_spec_sye_is_the_larger_of_the_arms(kw: Any, joined: Any, visSye: float, nirSye: float) -> None:
    # ARRANGE
    visOverrides = {"SPEC_SYE": visSye}
    nirOverrides = {"SPEC_SYE": nirSye}

    # ACT
    header = _build(kw, joined, visOverrides, nirOverrides).header

    # ASSERT
    assert header["SPEC_SYE"] == pytest.approx(0.009, abs=1e-12)


@pytest.mark.parametrize("missingArm", ["VIS", "NIR"])
@pytest.mark.parametrize("missingCard", ["LAMRMS", "LAMNLIN"])
def test_an_arm_with_no_line_statistics_leaves_the_three_accuracy_cards_out_with_a_warning(
    kw: Any, joined: Any, missingArm: str, missingCard: str
) -> None:
    # ARRANGE: THE VIS ARM HAS ITS VALUES IN THE HEADER, SO THE JOIN MUST NOT CARRY THEM ALONE
    overrides = {"visOverrides": None, "nirOverrides": None}
    overrides[f"{missingArm.lower()}Overrides"] = {missingCard: None}

    # ACT
    keywords = _build(kw, joined, **overrides)

    # ASSERT
    assert not [card for card in ("LAMRMS", "LAMNLIN", "SPEC_ERR") if card in keywords.header]
    assert any("LAMRMS" in warning and missingArm in warning for warning in keywords.warnings)


@pytest.mark.parametrize("missingArm", ["VIS", "NIR"])
def test_an_arm_with_no_spec_sye_leaves_it_out_with_a_warning(kw: Any, joined: Any, missingArm: str) -> None:
    # ARRANGE
    overrides = {"visOverrides": None, "nirOverrides": None}
    overrides[f"{missingArm.lower()}Overrides"] = {"SPEC_SYE": None}

    # ACT
    keywords = _build(kw, joined, **overrides)

    # ASSERT
    assert "SPEC_SYE" not in keywords.header
    assert any("SPEC_SYE" in warning and missingArm in warning for warning in keywords.warnings)


@pytest.mark.parametrize("missingArm", ["VIS", "NIR"])
def test_an_arm_with_no_spec_res_is_a_failed_arm(kw: Any, joined: Any, missingArm: str) -> None:
    # ARRANGE
    overrides = {"visOverrides": None, "nirOverrides": None}
    overrides[f"{missingArm.lower()}Overrides"] = {"SPEC_RES": None}

    # ACT
    with pytest.raises(JoinedKeywordError) as error:
        _build(kw, joined, **overrides)

    # ASSERT
    assert error.value.arm == missingArm
    assert "SPEC_RES" in str(error.value)


def _with_table(joined: Any, **columns: Any) -> Any:
    table = joined.table.copy()
    for name, values in columns.items():
        table[name] = values
    return replace(joined, table=table)


def test_wavelmin_and_wavelmax_are_the_ends_of_the_joined_wavelength_array(kw: Any, joined: Any) -> None:
    # ACT
    header = _build(kw, joined).header

    # ASSERT
    assert header["WAVELMIN"] == pytest.approx(joined.table["WAVE"].min(), abs=1e-9)
    assert header["WAVELMAX"] == pytest.approx(joined.table["WAVE"].max(), abs=1e-9)
    assert header["WAVELMIN"] < 710.0
    assert header["WAVELMAX"] > 990.0


def test_snr_is_the_median_of_flux_over_error_of_the_good_bins(kw: Any, joined: Any) -> None:
    # ARRANGE: 3 BINS AT SNR 10, 4 AT SNR 20, AND ONE BAD BIN WITH A HUGE RATIO THAT THE MEDIAN AND THE MEAN WOULD SEE
    size = len(joined.table)
    flux = np.full(size, 100.0)
    err = np.full(size, 5.0)
    err[: size // 2] = 10.0
    qual = np.zeros(size, dtype=np.int32)
    err[-1], qual[-1] = 1e-9, 1
    changed = _with_table(joined, FLUX=flux, ERR=err, QUAL=qual)

    # ACT
    header = _build(kw, changed).header

    # ASSERT
    expected = float(np.median(flux[:-1] / err[:-1]))
    assert header["SNR"] == pytest.approx(expected, abs=1e-9)


def test_snr_leaves_out_bins_with_no_error_even_when_their_quality_is_zero(kw: Any, joined: Any) -> None:
    # ARRANGE
    size = len(joined.table)
    err = np.full(size, 10.0)
    err[: size // 2 + 1] = 0.0
    changed = _with_table(joined, FLUX=np.full(size, 100.0), ERR=err)

    # ACT
    header = _build(kw, changed).header

    # ASSERT
    assert header["SNR"] == pytest.approx(10.0, abs=1e-9)


def test_a_negative_median_snr_is_written_as_zero(kw: Any, joined: Any) -> None:
    # ARRANGE: A FAINT TARGET WHOSE FLUX IS BELOW ZERO (DAVE, 2026-12-01: CLAMP AT 0, AS FOR EACH ARM)
    size = len(joined.table)
    changed = _with_table(joined, FLUX=np.full(size, -100.0), ERR=np.full(size, 10.0))

    # ACT
    header = _build(kw, changed).header

    # ASSERT
    assert header["SNR"] == 0.0


def test_a_joined_spectrum_with_no_good_bin_has_no_snr_and_cannot_be_made(kw: Any, joined: Any) -> None:
    # ARRANGE
    changed = _with_table(joined, QUAL=np.ones(len(joined.table), dtype=np.int32))

    # ACT
    with pytest.raises(JoinedKeywordError) as error:
        _build(kw, changed)

    # ASSERT
    assert error.value.arm is None
    assert "SNR" in str(error.value)


def test_instrume_is_soxs_whatever_the_arm_header_says(kw: Any, joined: Any) -> None:
    # ARRANGE
    visOverrides = {"INSTRUME": "SOXS_VIS"}

    # ACT
    header = _build(kw, joined, visOverrides).header

    # ASSERT
    assert header["INSTRUME"] == "SOXS"


def test_the_arms_in_different_wavelength_frames_cannot_be_joined(kw: Any, joined: Any) -> None:
    # ARRANGE
    nirOverrides = {"SPECSYS": "TOPOCENT"}

    # ACT
    with pytest.raises(JoinedKeywordError) as error:
        _build(kw, joined, nirOverrides=nirOverrides)

    # ASSERT
    assert error.value.arm is None
    assert "SPECSYS" in str(error.value)


def test_the_joined_spectrum_keeps_the_barycentric_frame_of_its_arms(kw: Any, joined: Any) -> None:
    # ACT
    header = _build(kw, joined).header

    # ASSERT
    assert header["SPECSYS"] == "BARYCENT"


def test_aperture_is_the_vis_slit_width_in_degrees_in_the_extension_and_the_nir_slit_is_a_qc(
    kw: Any, joined: Any
) -> None:
    # ARRANGE: A 1.0 ARCSEC VIS SLIT AND A 5.0 ARCSEC NIR SLIT, WITH THE JH SUFFIX THAT A NIR SLIT NAME CAN HAVE
    # ACT
    keywords = _build(kw, joined)

    # ASSERT
    assert _extension(keywords)["APERTURE"] == pytest.approx(1.0 * DEGREES_PER_ARCSEC, rel=1e-12)
    assert "APERTURE" not in keywords.header
    assert _qc(keywords)["NIR APERTURE"] == pytest.approx(5.0 * DEGREES_PER_ARCSEC, rel=1e-12)


def test_telapse_and_tmid_follow_from_the_joined_start_and_end(kw: Any, joined: Any) -> None:
    # ARRANGE: THE NIR ARM STARTS FIRST AND THE VIS ARM ENDS LAST
    visOverrides = {"MJD-OBS": 61000.1005, "MJD-END": 61000.121}
    nirOverrides = {"MJD-OBS": 61000.1, "MJD-END": 61000.12}

    # ACT
    extension = _extension(_build(kw, joined, visOverrides, nirOverrides))

    # ASSERT
    assert extension["TELAPSE"] == pytest.approx((61000.121 - 61000.1) * SECONDS_PER_DAY, abs=1e-4)
    assert extension["TMID"] == pytest.approx((61000.1 + 61000.121) / 2, abs=1e-9)


def test_the_extension_cards_are_not_in_the_primary_header(kw: Any, joined: Any) -> None:
    # ACT
    header = _build(kw, joined).header

    # ASSERT
    assert not [card for card in ("APERTURE", "TELAPSE", "TMID") if card in header]


@pytest.mark.parametrize("arm", ["VIS", "NIR"])
@pytest.mark.parametrize("slit", ["BLANK", "UNDEFINED", None])
def test_an_arm_with_no_usable_slit_is_a_failed_arm(kw: Any, joined: Any, arm: str, slit: str | None) -> None:
    # ARRANGE
    card = "ESO INS VISE NAME" if arm == "VIS" else "ESO INS NISE NAME"
    overrides = {"visOverrides": None, "nirOverrides": None}
    overrides[f"{arm.lower()}Overrides"] = {card: slit}

    # ACT
    with pytest.raises(JoinedKeywordError) as error:
        _build(kw, joined, **overrides)

    # ASSERT
    assert error.value.arm == arm


def test_the_nir_scale_and_its_error_are_the_ones_the_join_measured(kw: Any, joined: Any) -> None:
    # ACT
    qc = _qc(_build(kw, joined))

    # ASSERT
    assert qc["NIR SCALE"] == joined.scale.value
    assert qc["NIR SCALE ERR"] == joined.scale.error
    assert qc["NIR SCALE"] == pytest.approx(2.0, rel=1e-9)


def test_the_velocity_qcs_are_the_means_of_the_arms(kw: Any, joined: Any) -> None:
    # ARRANGE
    visOverrides = {"ESO QC VRAD BARYCOR": -23.94, "ESO QC VRAD HELICOR": -23.96}
    nirOverrides = {"ESO QC VRAD BARYCOR": -23.90, "ESO QC VRAD HELICOR": -23.92}

    # ACT
    qc = _qc(_build(kw, joined, visOverrides, nirOverrides))

    # ASSERT
    assert qc["VRAD BARYCOR"] == pytest.approx(-23.92, abs=1e-12)
    assert qc["VRAD HELICOR"] == pytest.approx(-23.94, abs=1e-12)


@pytest.mark.parametrize("missingArm", ["VIS", "NIR"])
def test_an_arm_with_no_velocity_leaves_the_velocity_qcs_out_with_a_warning(
    kw: Any, joined: Any, missingArm: str
) -> None:
    # ARRANGE
    overrides = {"visOverrides": None, "nirOverrides": None}
    overrides[f"{missingArm.lower()}Overrides"] = {"ESO QC VRAD BARYCOR": None}

    # ACT
    keywords = _build(kw, joined, **overrides)

    # ASSERT
    assert "VRAD BARYCOR" not in _qc(keywords)
    assert any("VRAD BARYCOR" in warning and missingArm in warning for warning in keywords.warnings)


def test_every_qc_row_goes_to_the_header(kw: Any, joined: Any) -> None:
    # ACT
    keywords = _build(kw, joined)

    # ASSERT
    assert list(keywords.qc["qc_name"]) == [
        "NIR SCALE",
        "NIR SCALE ERR",
        "NIR APERTURE",
        "VRAD BARYCOR",
        "VRAD HELICOR",
    ]
    assert keywords.qc["to_header"].all()


def test_a_texptime_longer_than_the_elapsed_time_of_the_observation_gives_a_warning(kw: Any, joined: Any) -> None:
    # ARRANGE: BOTH ARMS RUN FOR 100 S, YET ONE CLAIMS 4000 S ON TARGET
    start = 61000.1
    visOverrides = {"MJD-OBS": start, "MJD-END": start + 100.0 / SECONDS_PER_DAY, "TEXPTIME": 4000.0}
    nirOverrides = {"MJD-OBS": start, "MJD-END": start + 100.0 / SECONDS_PER_DAY, "TEXPTIME": 90.0}

    # ACT
    keywords = _build(kw, joined, visOverrides, nirOverrides)

    # ASSERT
    assert any("TEXPTIME" in warning and "TELAPSE" in warning for warning in keywords.warnings)


def test_a_texptime_within_the_elapsed_time_gives_no_warning(kw: Any, joined: Any) -> None:
    # ACT
    keywords = _build(kw, joined)

    # ASSERT
    assert keywords.warnings == ()


@pytest.mark.parametrize(("card", "nirValue"), [("ESO OBS ID", 43), ("ESO TPL START", "2026-01-02T05:00:00")])
def test_arms_of_different_observations_cannot_be_joined(kw: Any, joined: Any, card: str, nirValue: Any) -> None:
    # ARRANGE
    nirOverrides = {card: nirValue}

    # ACT
    with pytest.raises(JoinedKeywordError) as error:
        _build(kw, joined, nirOverrides=nirOverrides)

    # ASSERT
    assert error.value.arm is None
    assert card in str(error.value)


@pytest.mark.parametrize(("card", "nirValue"), [("ESO TEL TARG ALPHA", 123457.0), ("ESO TEL TARG DELTA", -270001.0)])
def test_arms_with_different_target_positions_are_joined_with_a_warning(
    kw: Any, joined: Any, card: str, nirValue: float
) -> None:
    # ARRANGE: A MOVING TARGET TAKES THE TEL TARG OF EACH ARM'S OWN FRAMES (DY-2393)
    nirOverrides = {card: nirValue}

    # ACT
    keywords = _build(kw, joined, nirOverrides=nirOverrides)

    # ASSERT
    assert any(card in warning for warning in keywords.warnings)
    assert keywords.header[card] == arm_product_header("VIS")[card]


def test_an_identity_card_that_only_one_arm_has_is_not_compared(kw: Any, joined: Any) -> None:
    # ARRANGE
    nirOverrides = {"ESO TPL START": None}

    # ACT
    header = _build(kw, joined, nirOverrides=nirOverrides).header

    # ASSERT
    assert header["ESO TPL START"] == "2026-01-02T03:04:05"


def test_the_header_is_a_copy_that_keeps_the_obs_tpl_and_tel_cards_of_the_vis_arm(kw: Any, joined: Any) -> None:
    # ARRANGE
    visHeader = arm_product_header("VIS")
    nirHeader = arm_product_header("NIR")
    before = visHeader.copy()

    # ACT
    header = build_joined_keywords(visHeader, nirHeader, joined, kw).header

    # ASSERT
    assert visHeader == before
    assert header["ESO OBS ID"] == 42
    assert header["ESO TPL START"] == "2026-01-02T03:04:05"
    assert header["ESO TEL TARG ALPHA"] == 123456.789
    assert (header["RA"], header["DEC"], header["OBJECT"]) == (150.1, -27.5, "SYNTHETIC TARGET")


def test_arms_with_no_lines_leave_the_pooled_accuracy_cards_out_with_a_warning(kw: Any, joined: Any) -> None:
    # ARRANGE: NO LINES IN EITHER SOLUTION, SO THE POOLED RMS WOULD DIVIDE BY 0
    overrides = {"LAMNLIN": 0}

    # ACT
    keywords = _build(kw, joined, overrides, overrides)

    # ASSERT
    assert not [card for card in ("LAMRMS", "LAMNLIN", "SPEC_ERR") if card in keywords.header]
    assert any("LAMNLIN" in warning for warning in keywords.warnings)


@pytest.mark.parametrize("value", [float("nan"), float("inf")])
def test_an_arm_card_that_is_not_finite_makes_the_arm_a_failed_arm(kw: Any, joined: Any, value: float) -> None:
    # ARRANGE: ASTROPY REFUSES A NON-FINITE VALUE ON WRITE, SO THE CARD IS SET BEHIND ITS BACK, AS A BAD READ COULD
    nirHeader = arm_product_header("NIR")
    nirHeader.cards["MJD-OBS"]._value = value

    # ACT
    with pytest.raises(JoinedKeywordError) as error:
        build_joined_keywords(arm_product_header("VIS"), nirHeader, joined, kw)

    # ASSERT
    assert error.value.arm == "NIR"
    assert "MJD-OBS" in str(error.value)


def test_telapse_is_rounded_to_a_millisecond(kw: Any, joined: Any) -> None:
    # ARRANGE: TIMES IN DAYS THAT GIVE AN ELAPSED TIME WITH NOISE BELOW THE MILLISECOND
    visOverrides = {"MJD-OBS": 61000.1, "MJD-END": 61000.121}
    nirOverrides = {"MJD-OBS": 61000.1005, "MJD-END": 61000.12}

    # ACT
    telapse = _extension(_build(kw, joined, visOverrides, nirOverrides))["TELAPSE"]

    # ASSERT
    assert telapse == round(telapse, 3)
    assert telapse == pytest.approx((61000.121 - 61000.1) * SECONDS_PER_DAY, abs=1e-3)
