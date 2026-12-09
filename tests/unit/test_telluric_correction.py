"""Contracts for the NIR telluric-line wavelength correction of a star spectrum (DY-2462)."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.telluric_correction import (
    APPLY_SETTING,
    LINE_LIST_FLOOR_NM,
    REPEATABILITY_SCATTER_NM,
    apply_telluric_correction,
    correction_wanted,
    fit_telluric_correction,
    record_correction_qcs,
)
from soxspipe.commonutils.telluric_shift import MIN_BAND_LINES, summarise_telluric_shift

pytestmark = pytest.mark.unit

# TWO ORDERS WITH A CONSTANT PIXEL SCALE EACH: ORDER 17 (0.0450 nm/px) AND ORDER 12 (0.0700 nm/px)
ORDER_SCALES_NM = {17: 0.045, 12: 0.070}
ORDER_RANGES_NM = {17: (920.0, 980.0), 12: (1420.0, 1480.0)}
BAND_ORDERS = {"H2O_940": 17, "H2O_1450": 12}
BAND_NAMES = ["H2O_940", "H2O_1130", "H2O_1450", "H2O_1800"]


def _orders() -> pd.DataFrame:
    frames = []
    for order, (start, end) in ORDER_RANGES_NM.items():
        wavelength = np.arange(start, end, ORDER_SCALES_NM[order])
        frames.append(
            pd.DataFrame(
                {
                    "order": order,
                    "wavelengthMean": wavelength,
                    "pixelScaleNm": ORDER_SCALES_NM[order],
                    "extractedFluxOptimal": 1000.0,
                }
            )
        )
    return pd.concat(frames, ignore_index=True)


def _line_list() -> pd.DataFrame:
    rows = []
    for band, order in BAND_ORDERS.items():
        start, _ = ORDER_RANGES_NM[order]
        for k in range(MIN_BAND_LINES + 1):
            rows.append({"BAND": band, "WAVELENGTH": start + 5.0 + 8.0 * k})
    # A BAND OUTSIDE BOTH ORDERS: IT IS NEITHER MEASURED NOR CORRECTED
    rows.append({"BAND": "H2O_1800", "WAVELENGTH": 1800.0})
    return pd.DataFrame(rows)


def _result(offsetPx: float, errorNm: float = 0.001, bands: dict | None = None) -> object:
    """the telluric-shift result of lines that each read ``offsetPx`` times the local pixel scale"""
    bands = BAND_ORDERS if bands is None else bands
    rows = []
    for band, order in bands.items():
        start, _ = ORDER_RANGES_NM[order]
        for k in range(MIN_BAND_LINES + 1):
            rows.append(
                {
                    "band": band,
                    "lineNm": start + 5.0 + 8.0 * k,
                    "shiftNm": offsetPx * ORDER_SCALES_NM[order] + (errorNm if k % 2 else -errorNm),
                    "errorNm": errorNm,
                    "depth": 0.3,
                    "sigmaNm": 0.1,
                    "order": order,
                }
            )
    columns = ["band", "lineNm", "shiftNm", "errorNm", "depth", "sigmaNm", "order"]
    return summarise_telluric_shift(pd.DataFrame(rows, columns=columns), BAND_NAMES)


def _weights(errorNm: np.ndarray) -> np.ndarray:
    return 1.0 / (errorNm**2 + LINE_LIST_FLOOR_NM**2)


def test_the_fit_recovers_a_constant_pixel_offset_from_bands_of_different_dispersion(log: object) -> None:
    # ARRANGE
    result = _result(offsetPx=2.5)

    # ACT
    correction = fit_telluric_correction(result, _orders(), _line_list(), log)

    # ASSERT
    assert correction.offsetPx == pytest.approx(2.5, abs=0.05)
    assert correction.bandShiftsNm["H2O_940"] == pytest.approx(2.5 * 0.045, abs=0.003)
    assert correction.bandShiftsNm["H2O_1450"] == pytest.approx(2.5 * 0.070, abs=0.004)


def test_the_offset_error_is_the_weighted_least_squares_error_with_the_line_list_floor(log: object) -> None:
    # ARRANGE
    result = _result(offsetPx=1.0)
    bands = result.bands.set_index("band").loc[["H2O_940", "H2O_1450"]]
    dispersions = np.array([0.045, 0.070])
    expected = 1.0 / np.sqrt(np.sum(_weights(bands["errorNm"].to_numpy()) * dispersions**2))

    # ACT
    correction = fit_telluric_correction(result, _orders(), _line_list(), log)

    # ASSERT
    assert correction.offsetErrorPx == pytest.approx(expected, rel=1e-6)


def test_one_measured_band_is_enough_for_a_correction(log: object) -> None:
    # ARRANGE
    result = _result(offsetPx=-1.5, bands={"H2O_1450": 12})

    # ACT
    correction = fit_telluric_correction(result, _orders(), _line_list(), log)

    # ASSERT
    assert correction.offsetPx == pytest.approx(-1.5, abs=0.05)
    assert correction.offsetErrorPx >= LINE_LIST_FLOOR_NM / 0.070


def test_no_measured_band_gives_no_correction(log: object) -> None:
    # ARRANGE
    result = _result(offsetPx=1.0, bands={})

    # ACT
    correction = fit_telluric_correction(result, _orders(), _line_list(), log)

    # ASSERT
    assert correction is None


def test_the_systematic_error_combines_the_offset_error_at_the_largest_dispersion_with_the_scatter(log: object) -> None:
    # ARRANGE
    result = _result(offsetPx=1.0)

    # ACT
    correction = fit_telluric_correction(result, _orders(), _line_list(), log)

    # ASSERT
    expected = np.hypot(correction.offsetErrorPx * max(ORDER_SCALES_NM.values()), REPEATABILITY_SCATTER_NM)
    assert correction.errorNm == pytest.approx(expected, rel=1e-9)


def test_a_band_with_no_catalogue_line_in_the_orders_gets_no_applied_shift(log: object) -> None:
    # ACT
    correction = fit_telluric_correction(_result(offsetPx=1.0), _orders(), _line_list(), log)

    # ASSERT
    assert "H2O_1800" not in correction.bandShiftsNm
    assert "H2O_1130" not in correction.bandShiftsNm


def test_applying_the_correction_subtracts_the_offset_times_each_pixel_scale_on_a_copy(log: object) -> None:
    # ARRANGE
    orders = _orders()
    before = orders.copy(deep=True)
    correction = fit_telluric_correction(_result(offsetPx=2.0), orders, _line_list(), log)

    # ACT
    corrected = apply_telluric_correction(orders, correction)

    # ASSERT
    pd.testing.assert_frame_equal(orders, before)
    expected = before["wavelengthMean"] - correction.offsetPx * before["pixelScaleNm"]
    np.testing.assert_allclose(corrected["wavelengthMean"], expected)
    pd.testing.assert_frame_equal(corrected.drop(columns="wavelengthMean"), before.drop(columns="wavelengthMean"))


def test_the_correction_removes_the_measured_line_shift_at_each_pixel_scale(log: object) -> None:
    # ARRANGE
    correction = fit_telluric_correction(_result(offsetPx=3.0, errorNm=0.0), _orders(), _line_list(), log)
    scales = np.array(list(ORDER_SCALES_NM.values()))

    # ACT
    added = correction.correction_nm(scales)

    # ASSERT
    np.testing.assert_allclose(3.0 * scales + added, 0.0, atol=1e-9)


def _qc() -> pd.DataFrame:
    return pd.DataFrame()


def _rows(qc: pd.DataFrame) -> pd.DataFrame:
    return qc.set_index("qc_name")


def test_an_applied_correction_records_the_header_flag_and_the_table_rows(log: object) -> None:
    # ARRANGE
    correction = fit_telluric_correction(_result(offsetPx=2.0), _orders(), _line_list(), log)

    # ACT
    qc = _rows(record_correction_qcs(_qc(), correction, "soxs-nod", "2026-01-11T04:07:44", "2026-12-09T12:00:00"))

    # ASSERT
    assert bool(qc.loc["TELL CORR", "qc_value"]) is True
    assert bool(qc.loc["TELL CORR", "to_header"]) is True
    assert qc.loc["TELL CORR PX", "qc_value"] == pytest.approx(correction.offsetPx, abs=1e-4)
    assert qc.loc["TELL CORR ERR", "qc_value"] == pytest.approx(correction.errorNm, abs=1e-5)
    assert qc.loc["TELL CORR H2O_940", "qc_value"] == pytest.approx(correction.bandShiftsNm["H2O_940"], abs=1e-5)
    tableOnly = [name for name in qc.index if name != "TELL CORR"]
    assert not qc.loc[tableOnly, "to_header"].astype(bool).any()


def test_no_correction_records_only_the_header_flag_as_false() -> None:
    # ACT
    qc = _rows(record_correction_qcs(_qc(), None, "soxs-nod", "2026-01-11T04:07:44", "2026-12-09T12:00:00"))

    # ASSERT
    assert list(qc.index) == ["TELL CORR"]
    assert bool(qc.loc["TELL CORR", "qc_value"]) is False
    assert bool(qc.loc["TELL CORR", "to_header"]) is True


@pytest.mark.parametrize(
    ("arm", "slit", "settings", "expected"),
    [
        ("NIR", "SLIT5.0", {APPLY_SETTING: True}, True),
        ("NIR", "SLIT5.0JH", {APPLY_SETTING: True}, True),
        ("NIR", "SLIT1.0", {APPLY_SETTING: True}, False),
        ("NIR", "SLIT0.5", {APPLY_SETTING: True}, False),
        ("NIR", None, {APPLY_SETTING: True}, False),
        ("VIS", "SLIT5.0", {APPLY_SETTING: True}, False),
        ("NIR", "SLIT5.0", {APPLY_SETTING: False}, False),
        ("NIR", "SLIT5.0", {}, False),
    ],
)
def test_the_correction_is_wanted_only_for_nir_in_the_5_arcsec_slit_with_the_setting_on(
    log: object, arm: str, slit: str | None, settings: dict, expected: bool
) -> None:
    # ACT
    isWanted, reason = correction_wanted(settings, arm, slit, log)

    # ASSERT
    assert isWanted is expected
    assert isinstance(reason, str) and reason


def test_a_setting_that_is_not_true_or_false_warns_and_applies_nothing(log: object) -> None:
    # ACT
    isWanted, _ = correction_wanted({APPLY_SETTING: "yes"}, "NIR", "SLIT5.0", log)

    # ASSERT
    assert isWanted is False
    warnings = [message for level, message in log.messages if level == "warning"]
    assert any(APPLY_SETTING in message and "'yes'" in message for message in warnings)


# SPEC_SYE OF A CORRECTED SPECTRUM (DY-2462)
SKY_ERROR_NM = 0.004


def _sye_qc(flags: list[bool], corrErrorsNm: list[float]) -> pd.DataFrame:
    rows = [{"qc_name": "SKY SHIFT O12 ERR", "qc_value": SKY_ERROR_NM}]
    rows += [{"qc_name": "TELL CORR", "qc_value": flag} for flag in flags]
    rows += [{"qc_name": "TELL CORR ERR", "qc_value": value} for value in corrErrorsNm]
    return pd.DataFrame(rows)


def _sye(qc: pd.DataFrame, log: object) -> float:
    from soxspipe.commonutils.wavelength_keywords import spec_sye_cards

    [(keyword, value, _)] = spec_sye_cards(qc, "NIR", log)
    assert keyword == "SPEC_SYE"
    return value


def test_spec_sye_of_a_corrected_spectrum_is_the_largest_correction_error(log: object) -> None:
    # ACT
    value = _sye(_sye_qc([True, True], [0.018, 0.021]), log)

    # ASSERT
    assert value == pytest.approx(0.021)


def test_spec_sye_of_an_uncorrected_spectrum_keeps_the_sky_shift_error(log: object) -> None:
    # ACT
    value = _sye(_sye_qc([False], []), log)

    # ASSERT
    assert value == pytest.approx(SKY_ERROR_NM)


def test_spec_sye_of_a_stack_with_corrected_and_uncorrected_extractions_takes_the_larger_error(log: object) -> None:
    # ACT
    value = _sye(_sye_qc([True, False], [0.002]), log)

    # ASSERT
    assert value == pytest.approx(SKY_ERROR_NM)


def test_spec_sye_of_a_corrected_spectrum_without_a_sky_shift_error_is_the_correction_error(log: object) -> None:
    # ARRANGE: NO SKY SHIFT O<N> ERR ROW, AS FOR AN ARM WITH NO UNTUNED VALUE
    qc = _sye_qc([True, False], [0.018]).iloc[1:]

    # ACT
    value = _sye(qc, log)

    # ASSERT
    assert value == pytest.approx(0.018)


def test_a_tell_corr_flag_written_as_text_is_read_as_its_meaning(log: object) -> None:
    # ARRANGE: THE STRING "False" IS TRUTHY, SO A bool() READ WOULD TAKE THE CORRECTION ERROR
    qc = _sye_qc(["False"], [0.018])

    # ACT
    value = _sye(qc, log)

    # ASSERT
    assert value == pytest.approx(SKY_ERROR_NM)


@pytest.mark.parametrize(
    ("flag", "isCorrected"),
    [
        (True, True),
        (np.True_, True),
        (1, True),
        ("True", True),
        ("T", True),
        (False, False),
        (np.False_, False),
        (0, False),
        ("False", False),
        ("F", False),
    ],
)
def test_the_tell_corr_flag_accepts_bools_numpy_bools_ones_and_zeros_and_t_or_f_text(
    log: object, flag: object, isCorrected: bool
) -> None:
    # ACT
    value = _sye(_sye_qc([flag], [0.018]), log)

    # ASSERT
    assert value == pytest.approx(0.018 if isCorrected else SKY_ERROR_NM)


# NON-FINITE FIT INPUTS (DY-2462 REVIEW)


def _with_band_shifts(result: object, shiftsNm: dict[str, float]) -> object:
    bands = result.bands.copy()
    for band, shiftNm in shiftsNm.items():
        bands.loc[bands["band"] == band, "shiftNm"] = shiftNm
    return replace(result, bands=bands)


def _warned(log: object) -> list[str]:
    return [message for level, message in log.messages if level == "warning"]


@pytest.mark.parametrize("pixelScaleNm", [np.nan, 0.0], ids=["nan-pixel-scale", "zero-pixel-scale"])
def test_a_pixel_scale_that_is_nan_or_zero_gives_no_correction_and_a_warning(log: object, pixelScaleNm: float) -> None:
    # ARRANGE
    orders = _orders().assign(pixelScaleNm=pixelScaleNm)

    # ACT
    correction = fit_telluric_correction(_result(offsetPx=2.0), orders, _line_list(), log)

    # ASSERT
    assert correction is None
    assert any("telluric" in message.lower() for message in _warned(log))


def test_a_nan_shift_in_every_band_gives_no_correction_and_a_warning(log: object) -> None:
    # ARRANGE
    result = _with_band_shifts(_result(offsetPx=2.0), {"H2O_940": np.nan, "H2O_1450": np.nan})

    # ACT
    correction = fit_telluric_correction(result, _orders(), _line_list(), log)

    # ASSERT
    assert correction is None
    assert any("telluric" in message.lower() for message in _warned(log))


def test_a_band_with_a_nan_shift_is_dropped_and_the_other_bands_still_fit(log: object) -> None:
    # ARRANGE
    result = _with_band_shifts(_result(offsetPx=2.5), {"H2O_940": np.nan})

    # ACT
    correction = fit_telluric_correction(result, _orders(), _line_list(), log)

    # ASSERT
    assert correction.offsetPx == pytest.approx(2.5, abs=0.05)
    assert np.isfinite(correction.errorNm)


def test_nan_pixel_scales_in_some_pixels_are_left_out_of_the_interpolation(log: object) -> None:
    # ARRANGE: EVERY THIRD PIXEL OF EVERY ORDER HAS NO PIXEL SCALE
    orders = _orders()
    orders.loc[orders.index % 3 == 0, "pixelScaleNm"] = np.nan

    # ACT
    correction = fit_telluric_correction(_result(offsetPx=2.5), orders, _line_list(), log)

    # ASSERT
    assert correction.offsetPx == pytest.approx(2.5, abs=0.05)
    assert all(np.isfinite(shiftNm) for shiftNm in correction.bandShiftsNm.values())
