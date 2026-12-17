"""Contracts for the rotator-flexure model: the shift of the sky lines against the arc by ABSROT (DY-2486).

The expected values are worked by hand from the ruling's coefficients (``F(theta) = c + a cos(theta) + b sin(theta)``),
not recomputed with the module's formula. NIR: c -3.17, a 2.64, b 2.09. VIS r: 0.213, -0.796, -1.485. VIS i: 0.55,
-1.115, -1.446.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

import soxspipe
from soxspipe.commonutils.rotator_flexure import (
    FLEXURE_RESIDUAL_WARNING_PX,
    drop_flexure_qcs,
    evaluate_flexure,
    flexure_check,
    flexure_coeffs,
    flexure_reference_order,
    flexure_switched_on,
    flexure_warning,
    load_flexure_models,
    model_for_order,
    predict_frame_px,
    predict_order_shifts,
    predict_px,
    record_flexure_qcs,
    rigid_flexure_correction,
    rotator_angle,
    shift_against_calibration_px,
    sky_measurement,
    weighted_median_px,
)

pytestmark = pytest.mark.unit

RESOURCES = Path(soxspipe.__file__).parent / "resources"
KEYWORDS = {
    "ABSROT": "ESO ADA ABSROT END",
    "ABSROT_START": "ESO ADA ABSROT START",
    "PAR_ANG_START": "ESO TEL PARANG START",
}
NIR = flexure_coeffs(c=-3.17, cos=2.64, sin=2.09, rmsPx=0.70)
VIS_R = flexure_coeffs(c=0.213, cos=-0.796, sin=-1.485, rmsPx=0.45)
VIS_I = flexure_coeffs(c=0.55, cos=-1.115, sin=-1.446, rmsPx=0.56)


def _shipped(instrument: str, arm: str) -> dict:
    return yaml.safe_load((RESOURCES / f"{instrument}_detector_parameters.yaml").read_text())[arm]


def _block(orders: dict) -> dict:
    return {"rotator-flexure-model": {"orders": orders}}


@pytest.mark.parametrize(
    ("angleDeg", "expectedPx"),
    [(0, -0.53), (90, -1.08), (-90, -5.26), (180, -5.81), (45, 0.1746)],
)
def test_nir_curve_gives_the_hand_worked_shift_at_each_angle(angleDeg: float, expectedPx: float) -> None:
    # ACT
    shiftPx = predict_px(NIR, angleDeg)

    # ASSERT
    assert shiftPx == pytest.approx(expectedPx, abs=1e-3)


@pytest.mark.parametrize(
    ("coeffs", "angleDeg", "expectedPx"),
    [(VIS_R, 0, -0.583), (VIS_R, 90, -1.272), (VIS_I, 0, -0.565), (VIS_I, 90, -0.896)],
)
def test_vis_curves_give_the_hand_worked_shift_at_0_and_90_degrees(
    coeffs: flexure_coeffs, angleDeg: float, expectedPx: float
) -> None:
    # ACT
    shiftPx = predict_px(coeffs, angleDeg)

    # ASSERT
    assert shiftPx == pytest.approx(expectedPx, abs=1e-3)


def test_night_arc_frame_predicts_the_phase_1_vis_shifts() -> None:
    # ARRANGE: FRAME 20260630T234357, SCIENCE 56.51255 deg AGAINST A NIGHT ARC AT -182.755815 deg

    # ACT
    rPx = shift_against_calibration_px(VIS_R, 56.51255, -182.755815)
    iPx = shift_against_calibration_px(VIS_I, 56.51255, -182.755815)

    # ASSERT
    assert rPx == pytest.approx(-2.401, abs=1e-3)
    assert iPx == pytest.approx(-2.865, abs=1e-3)


def test_daytime_calibration_reference_is_zero_not_the_curve_at_park() -> None:
    # ACT
    shiftPx = shift_against_calibration_px(NIR, 90, None)

    # ASSERT: F(90) - 0, NOT F(90) - F(0) = -0.55
    assert shiftPx == pytest.approx(-1.08, abs=1e-3)


def test_differential_shift_is_the_curve_difference_between_science_and_arc() -> None:
    # ACT
    shiftPx = shift_against_calibration_px(NIR, 90, 85.5)

    # ASSERT
    assert shiftPx == pytest.approx(-0.2007, abs=1e-4)


def test_differential_shift_wraps_across_plus_and_minus_180_degrees() -> None:
    # ACT
    shiftPx = shift_against_calibration_px(NIR, 179, -179)

    # ASSERT
    assert shiftPx == pytest.approx(0.073, abs=1e-3)


def test_shipped_vis_block_loads_the_r_and_i_curves_from_the_61_arc_fits() -> None:
    # ACT
    models = load_flexure_models(_shipped("soxs", "VIS"))

    # ASSERT
    assert models == {1: VIS_R, 4: VIS_I}


def test_shipped_nir_block_loads_one_arm_wide_curve() -> None:
    # ACT
    models = load_flexure_models(_shipped("soxs", "NIR"))

    # ASSERT
    assert models == {"all": NIR}


@pytest.mark.parametrize("arm", ["UVB", "VIS", "NIR"])
def test_xshooter_parameters_have_no_model(arm: str) -> None:
    # ACT
    models = load_flexure_models(_shipped("xsh", arm))

    # ASSERT
    assert models is None


def test_vis_has_no_model_for_u_or_g() -> None:
    # ARRANGE
    models = load_flexure_models(_shipped("soxs", "VIS"))

    # ACT
    found = {order: model_for_order(models, order) for order in (1, 2, 3, 4)}

    # ASSERT
    assert found == {1: VIS_R, 2: None, 3: None, 4: VIS_I}


def test_nir_arm_wide_curve_serves_every_order() -> None:
    # ARRANGE
    models = load_flexure_models(_shipped("soxs", "NIR"))

    # ACT
    found = {model_for_order(models, order) for order in (10, 17, 24)}

    # ASSERT
    assert found == {NIR}


def test_no_models_gives_no_model_for_an_order() -> None:
    # ACT
    found = model_for_order(None, 4)

    # ASSERT
    assert found is None


def test_order_that_is_not_a_number_has_no_model() -> None:
    # ARRANGE
    models = load_flexure_models(_shipped("soxs", "VIS"))

    # ACT
    found = model_for_order(models, "all")

    # ASSERT
    assert found is None


def test_model_for_an_order_given_as_a_numpy_integer_is_found() -> None:
    # ARRANGE
    import numpy as np

    models = load_flexure_models(_shipped("soxs", "VIS"))

    # ACT
    found = model_for_order(models, np.int64(4))

    # ASSERT
    assert found == VIS_I


@pytest.mark.parametrize(
    "orders",
    [
        {1: {"c": 0.1, "cos": 0.2, "rms_px": 0.3}},
        {1: {"c": "x", "cos": 0.2, "sin": 0.3, "rms_px": 0.3}},
        {1: {"c": float("nan"), "cos": 0.2, "sin": 0.3, "rms_px": 0.3}},
        {1: {"c": 0.1, "cos": 0.2, "sin": 0.3, "rms_px": 0.0}},
        {1: {"c": 0.1, "cos": 0.2, "sin": 0.3, "rms_px": -1.0}},
        {},
        {"nonsense": {"c": 0.1, "cos": 0.2, "sin": 0.3, "rms_px": 0.3}},
    ],
)
def test_malformed_block_raises_value_error(orders: dict) -> None:
    # ACT / ASSERT
    with pytest.raises(ValueError, match="rotator-flexure-model"):
        load_flexure_models(_block(orders))


def test_block_that_is_not_a_mapping_raises_value_error() -> None:
    # ACT / ASSERT
    with pytest.raises(ValueError, match="rotator-flexure-model"):
        load_flexure_models({"rotator-flexure-model": [1, 2]})


@pytest.mark.parametrize(
    ("header", "expected"),
    [
        ({"ESO ADA ABSROT END": 56.5, "ESO TEL PARANG START": -85.9}, 56.5),
        ({"ESO ADA ABSROT END": -182.75}, -182.75),
        ({"ESO ADA ABSROT END": 0.0, "ESO TEL PARANG START": 0.0}, None),
        ({"ESO ADA ABSROT END": float("nan")}, None),
        ({}, None),
    ],
)
def test_rotator_angle_is_the_usable_absrot_or_none(header: dict, expected: float | None) -> None:
    # ACT
    angle = rotator_angle(header, KEYWORDS.__getitem__)

    # ASSERT
    assert angle == expected


def test_weighted_median_of_equal_weights_is_the_plain_median() -> None:
    # ACT
    median = weighted_median_px([sky_measurement(shiftPx, 5) for shiftPx in (4.0, 1.0, 3.0, 2.0)])

    # ASSERT
    assert median == pytest.approx(2.5)


def test_weighted_median_follows_the_orders_with_most_lines() -> None:
    # ARRANGE: THE 9-LINE ORDER HOLDS MORE THAN HALF THE LINES

    # ACT
    median = weighted_median_px([sky_measurement(0.0, 1), sky_measurement(10.0, 9)])

    # ASSERT
    assert median == pytest.approx(10.0)


def test_weighted_median_splits_a_tie_at_half_the_lines() -> None:
    # ACT
    median = weighted_median_px([sky_measurement(1.0, 2), sky_measurement(3.0, 2)])

    # ASSERT
    assert median == pytest.approx(2.0)


def test_weighted_median_ignores_orders_with_no_lines() -> None:
    # ACT
    median = weighted_median_px([sky_measurement(99.0, 0), sky_measurement(-1.0, 4)])

    # ASSERT
    assert median == pytest.approx(-1.0)


def test_weighted_median_of_nothing_is_none() -> None:
    # ACT / ASSERT
    assert weighted_median_px([]) is None
    assert weighted_median_px([sky_measurement(1.0, 0)]) is None


def _models(arm: str) -> dict:
    return load_flexure_models(_shipped("soxs", arm))


def _kw(alias: str) -> str:
    return KEYWORDS[alias]


def test_nir_frame_against_a_daytime_arc_is_checked_against_the_curve_with_reference_zero() -> None:
    # ARRANGE: SCIENCE AT 90 deg, DAYTIME ARC WITH NO ABSROT. HAND VALUE F(90) = -3.17 + 2.09 = -1.08
    samples = [sky_measurement(-1.5, 40), sky_measurement(-1.3, 10)]

    # ACT
    check, reason = evaluate_flexure(_models("NIR"), 10, samples, {"ESO ADA ABSROT END": 90.0}, {}, _kw)

    # ASSERT
    assert reason is None
    assert check.predictedPx == pytest.approx(-1.08, abs=1e-3)
    assert check.residualPx == pytest.approx(-0.42, abs=1e-3)


def test_vis_frame_is_checked_with_order_i_against_a_night_arc() -> None:
    # ARRANGE: FRAME 20260630T234357, i SKY SHIFT -3.053 px, PHASE 1 PREDICTION -2.866 px
    science = {"ESO ADA ABSROT END": 56.51255, "ESO TEL PARANG START": -85.9}
    arc = {"ESO ADA ABSROT END": -182.755815, "ESO TEL PARANG START": 20.0}

    # ACT
    check, reason = evaluate_flexure(_models("VIS"), 4, [sky_measurement(-3.053, 30)], science, arc, _kw)

    # ASSERT
    assert reason is None
    assert check.predictedPx == pytest.approx(-2.865, abs=1e-3)
    assert check.residualPx == pytest.approx(-0.188, abs=1e-3)


def test_frame_without_a_usable_absrot_gets_no_check_and_a_reason() -> None:
    # ACT
    check, reason = evaluate_flexure(_models("NIR"), 10, [sky_measurement(-1.5, 40)], {}, {}, _kw)

    # ASSERT
    assert check is None
    assert "ABSROT" in reason


def test_frame_with_no_sky_measured_shift_gets_a_prediction_and_no_residual() -> None:
    # ACT
    check, reason = evaluate_flexure(_models("NIR"), 10, [], {"ESO ADA ABSROT END": 90.0}, {}, _kw)

    # ASSERT
    assert reason is None
    assert check.predictedPx == pytest.approx(-1.08, abs=1e-3)
    assert check.residualPx is None


def test_order_without_a_model_gets_no_check_and_a_reason() -> None:
    # ACT
    check, reason = evaluate_flexure(
        _models("VIS"), 2, [sky_measurement(-1.0, 9)], {"ESO ADA ABSROT END": 90.0}, {}, _kw
    )

    # ASSERT
    assert check is None
    assert "order 2" in reason


def test_recording_a_check_appends_the_two_cards_to_the_qc_table() -> None:
    # ACT
    qc = record_flexure_qcs(pd.DataFrame(), "soxs-stare", "2026-01-22T03:21:00", flexure_check(-1.08, -0.42))

    # ASSERT
    rows = qc.set_index("qc_name")
    assert list(rows.index) == ["SKY FLEX PRED PX", "SKY FLEX RESID PX"]
    assert rows.loc["SKY FLEX PRED PX", "qc_value"] == -1.08
    assert rows.loc["SKY FLEX RESID PX", "qc_value"] == -0.42
    assert set(rows["qc_unit"]) == {"px"}
    assert rows["to_header"].all()
    assert set(rows["soxspipe_recipe"]) == {"soxs-stare"}


def test_recording_a_second_check_replaces_the_first_rows() -> None:
    # ARRANGE
    qc = pd.DataFrame({"qc_name": ["RON"], "qc_value": [1.0]})
    qc = record_flexure_qcs(qc, "soxs-nod", "2026-01-22T03:21:00", flexure_check(-1.08, -0.42))

    # ACT
    qc = record_flexure_qcs(qc, "soxs-nod", "2026-01-22T03:21:00", flexure_check(-2.0, 0.5))

    # ASSERT
    values = dict(zip(qc["qc_name"], qc["qc_value"], strict=True))
    assert values == {"RON": 1.0, "SKY FLEX PRED PX": -2.0, "SKY FLEX RESID PX": 0.5}
    assert len(qc) == 3


def test_recorded_values_are_rounded_to_a_thousandth_of_a_pixel() -> None:
    # ACT
    qc = record_flexure_qcs(pd.DataFrame(), "soxs-stare", "2026-01-22T03:21:00", flexure_check(-1.0804, 0.12349))

    # ASSERT
    assert list(qc["qc_value"]) == [-1.08, 0.123]


@pytest.mark.parametrize("residualPx", [2.5, -2.5])
def test_residual_above_the_limit_gives_a_warning_naming_both_values(residualPx: float) -> None:
    # ACT
    message = flexure_warning(flexure_check(-1.0, residualPx))

    # ASSERT
    assert f"{residualPx:+.2f}" in message
    assert "-1.00" in message


@pytest.mark.parametrize("residualPx", [FLEXURE_RESIDUAL_WARNING_PX, -1.9, 0.0])
def test_residual_up_to_the_limit_gives_no_warning(residualPx: float) -> None:
    # ACT / ASSERT
    assert flexure_warning(flexure_check(-1.0, residualPx)) is None


def test_the_residual_limit_is_2_px() -> None:
    # ASSERT
    assert FLEXURE_RESIDUAL_WARNING_PX == 2.0


@pytest.mark.parametrize(
    ("settings", "expected"),
    [({}, True), ({"apply-flexure-model": True}, True), ({"apply-flexure-model": False}, False)],
)
def test_the_setting_switches_the_model_on_unless_it_is_false(settings: dict, expected: bool) -> None:
    # ACT / ASSERT
    assert flexure_switched_on(settings) is expected


@pytest.mark.parametrize("value", ["yes", 1, None])
def test_a_setting_that_is_not_true_or_false_is_rejected(value: object) -> None:
    # ACT / ASSERT
    with pytest.raises(ValueError, match="apply-flexure-model"):
        flexure_switched_on({"apply-flexure-model": value})


def test_calibration_with_the_placeholder_angle_counts_as_a_daytime_arc() -> None:
    # ARRANGE: THE 0/0 PLACEHOLDER OF SOME NIGHT ARCS IS NOT AN ANGLE, SO THE REFERENCE IS 0 AND NOT F(0)
    arc = {"ESO ADA ABSROT END": 0.0, "ESO TEL PARANG START": 0.0}

    # ACT
    check, reason = evaluate_flexure(
        _models("NIR"), 10, [sky_measurement(-1.5, 40)], {"ESO ADA ABSROT END": 90.0}, arc, _kw
    )

    # ASSERT
    assert reason is None
    assert check.predictedPx == pytest.approx(-1.08, abs=1e-3)


def test_vis_is_checked_on_order_i_and_every_other_arm_on_all_orders() -> None:
    # ACT / ASSERT
    assert flexure_reference_order("VIS") == 4
    assert flexure_reference_order("vis") == 4
    assert flexure_reference_order("NIR") is None


def test_dropping_the_flexure_rows_keeps_every_other_row() -> None:
    # ARRANGE
    qc = pd.DataFrame({"qc_name": ["RON", "SKY FLEX PRED PX", "SKY FLEX RESID PX"], "qc_value": [1.0, -1.0, 0.5]})

    # ACT
    kept = drop_flexure_qcs(qc)

    # ASSERT
    assert list(kept["qc_name"]) == ["RON"]


def test_dropping_flexure_rows_from_a_table_without_names_changes_nothing() -> None:
    # ACT
    kept = drop_flexure_qcs(pd.DataFrame())

    # ASSERT
    assert kept.empty


def test_recording_a_check_without_a_residual_replaces_both_rows_with_the_prediction() -> None:
    # ARRANGE
    qc = record_flexure_qcs(pd.DataFrame(), "soxs-nod", "2026-01-22T03:21:00", flexure_check(-1.08, -0.42))

    # ACT
    qc = record_flexure_qcs(qc, "soxs-nod", "2026-01-22T03:21:00", flexure_check(-2.0, None))

    # ASSERT
    assert dict(zip(qc["qc_name"], qc["qc_value"], strict=True)) == {"SKY FLEX PRED PX": -2.0}


def test_a_check_without_a_residual_gives_no_warning() -> None:
    # ACT / ASSERT
    assert flexure_warning(flexure_check(-5.0, None)) is None


def test_order_shifts_are_the_prediction_the_wavelength_shift_and_the_model_rms() -> None:
    # ARRANGE: ORDER 1 RISES IN WAVELENGTH WITH PIXEL AND ORDER 4 FALLS. F_r(90) = -1.272, F_i(90) = -0.896 px
    dispersions = {1: 0.05, 2: -0.025, 4: -0.04}

    # ACT
    shifts, reason = predict_order_shifts(_models("VIS"), [1, 2, 4], dispersions, {"ESO ADA ABSROT END": 90.0}, {}, _kw)

    # ASSERT: THE CORRECTION IS MINUS DISPERSION TIMES THE MOTION, AND u (2) HAS NO CURVE
    assert reason is None
    assert set(shifts) == {1, 4}
    assert shifts[1].shiftPx == pytest.approx(-1.272, abs=1e-3)
    assert shifts[1].shiftNm == pytest.approx(0.0636, abs=1e-4)
    assert shifts[1].errorNm == pytest.approx(0.0225)
    assert shifts[4].shiftNm == pytest.approx(-0.03584, abs=1e-5)
    assert shifts[4].errorNm == pytest.approx(0.0224)


def test_order_shifts_leave_out_an_order_with_no_dispersion() -> None:
    # ACT
    shifts, _ = predict_order_shifts(_models("NIR"), [10, 11], {11: -0.05}, {"ESO ADA ABSROT END": 90.0}, {}, _kw)

    # ASSERT
    assert set(shifts) == {11}


def test_frame_without_a_usable_absrot_gets_no_order_shifts_and_a_reason() -> None:
    # ACT
    shifts, reason = predict_order_shifts(_models("NIR"), [10], {10: -0.05}, {}, {}, _kw)

    # ASSERT
    assert shifts == {}
    assert "ABSROT" in reason


@pytest.mark.parametrize(
    "scalesNm",
    [[0.052] * 5, [0.050, 0.051, 0.052, 0.053, 0.054], [np.nan, 0.052, 0.0, 0.052, -1.0], [np.nan] * 5],
    ids=["4% above the dispersion", "varying along the order", "some unusable", "none usable"],
)
def test_the_shift_applied_at_the_order_centre_is_the_recorded_shift(scalesNm: list[float]) -> None:
    # ARRANGE
    wavelengths = [1000.0, 1005.0, 1010.0, 1015.0, 1020.0]
    correction = rigid_flexure_correction(14, -1.08, wavelengths, -0.05, scalesNm)

    # ACT
    applied = correction.correction_nm(wavelengths, scalesNm)

    # ASSERT: -(-0.05 nm/px) * -1.08 px = -0.054 nm
    assert correction.shift_nm == pytest.approx(-0.054)
    assert applied[2] == pytest.approx(correction.shift_nm)


@pytest.mark.filterwarnings("error")
@pytest.mark.parametrize("wavelengths", [[np.nan, np.nan], [np.inf, np.nan], [np.nan, 1000.0], []])
def test_an_order_with_too_few_finite_wavelengths_gets_a_finite_geometry(wavelengths: list[float]) -> None:
    # ACT
    correction = rigid_flexure_correction(14, -1.08, wavelengths, -0.05, [0.05] * len(wavelengths))

    # ASSERT
    assert np.isfinite([correction.geometry.centreNm, correction.geometry.halfRangeNm]).all()
    finite = np.isfinite(wavelengths)
    applied = correction.correction_nm(np.array(wavelengths)[finite], None)
    assert applied == pytest.approx(-0.054)


def test_a_calibration_header_that_cannot_be_read_gives_no_prediction() -> None:
    # ARRANGE: AN EMPTY HEADER IS A DAYTIME ARC, A MISSING ONE IS UNKNOWN
    models = _models("NIR")
    science = {"ESO ADA ABSROT END": 90.0}

    # ACT
    shiftPx, reason = predict_frame_px(models, 14, science, None, _kw)

    # ASSERT
    assert shiftPx is None
    assert "arc header could not be read" in reason
