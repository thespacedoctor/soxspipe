"""The pure parts of the sky-shift uncertainty of an order (DY-2359).

The uncertainty of the shift applied to a VIS order depends on where the shift came from. These tests cover the
formulas and the detector-parameter reads behind them. The per-order QCs that use them are tested with the extraction.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from soxspipe.commonutils.sky_shift_error import (
    ATTACHED_ARC_KEY,
    NIR_FIT_BASIS,
    NIR_OFFSET_BASIS,
    NIR_UNTUNED_BASIS,
    NIR_VELOCITY_BASIS,
    NIR_VELOCITY_OFFSET_BASIS,
    SKY_SHIFT_ERROR_QC_PATTERN,
    SOURCE_GLOBAL,
    SOURCE_OWN_OFFSET,
    SOURCE_OWN_SEED,
    UNTUNED_KEY,
    median_standard_error_nm,
    nir_shift_error_for,
    sky_shift_error_qc_name,
    uncertainty_of_untuned_order_nm,
)
from soxspipe.commonutils.ug_wavelength_transfer import (
    MIN_MEASURED_SIGMA_PX,
    combine_r_shift_px,
    combine_r_sigma_px,
    load_ug_rms_px,
)
from tests.unit._horne_vis_scene import vis_parameters

pytestmark = pytest.mark.unit


def test_the_standard_error_of_the_median_is_the_scatter_times_1_2533_over_root_n() -> None:
    # ACT
    error = median_standard_error_nm(scatterNm=0.01, nLines=25)

    # ASSERT
    assert error == pytest.approx(1.2533 * 0.01 / 5, rel=1e-4)


def test_the_combined_sigma_is_the_inverse_variance_sigma_of_the_measurement_and_the_prediction() -> None:
    # ACT
    sigma = combine_r_sigma_px(measuredSigmaPx=0.2, predictionSigmaPx=0.364)

    # ASSERT
    assert sigma == pytest.approx(1 / math.sqrt(1 / 0.2**2 + 1 / 0.364**2))
    assert sigma < 0.2


def test_the_combined_sigma_uses_the_floored_measurement_sigma_that_weights_the_combined_shift() -> None:
    # ARRANGE: THE COMBINED SHIFT FLOORS A MEASUREMENT SIGMA BELOW MIN_MEASURED_SIGMA_PX, AND THE SIGMA MUST AGREE
    tiny = MIN_MEASURED_SIGMA_PX / 100

    # ACT
    sigma = combine_r_sigma_px(measuredSigmaPx=tiny, predictionSigmaPx=0.364)

    # ASSERT
    assert sigma == pytest.approx(1 / math.sqrt(1 / MIN_MEASURED_SIGMA_PX**2 + 1 / 0.364**2))
    weightMeasured = 1 / MIN_MEASURED_SIGMA_PX**2
    weightPredicted = 1 / 0.364**2
    assert sigma**2 == pytest.approx(1 / (weightMeasured + weightPredicted))
    assert combine_r_shift_px(1.0, tiny, 0.0, 0.364) == pytest.approx(
        weightMeasured / (weightMeasured + weightPredicted)
    )


def test_the_u_and_g_rms_come_from_the_leave_one_night_out_values_of_the_design() -> None:
    # ACT
    rms = load_ug_rms_px(vis_parameters())

    # ASSERT
    assert rms == {2: 0.96, 3: 1.14}


def test_an_arm_without_a_transfer_block_has_no_u_and_g_rms() -> None:
    # ACT
    rms = load_ug_rms_px({})

    # ASSERT
    assert rms is None


@pytest.mark.parametrize("bad", [None, "fast", 0.0, -1.0, float("nan"), float("inf")])
def test_an_unusable_u_and_g_rms_raises(bad: object) -> None:
    # ARRANGE
    orders = {
        2: {"m": 1.0, "cos": 1.0, "sin": 1.0, "rms_px": bad},
        3: {"m": 1.0, "cos": 1.0, "sin": 1.0, "rms_px": 1.0},
    }

    # ACT AND ASSERT
    with pytest.raises(ValueError, match="rms_px"):
        load_ug_rms_px({"ug-wavelength-transfer": {"orders": orders}})


def test_a_missing_u_and_g_rms_raises() -> None:
    # ARRANGE
    orders = {2: {"m": 1.0, "cos": 1.0, "sin": 1.0}, 3: {"m": 1.0, "cos": 1.0, "sin": 1.0, "rms_px": 1.0}}

    # ACT AND ASSERT
    with pytest.raises(ValueError, match="rms_px"):
        load_ug_rms_px({"ug-wavelength-transfer": {"orders": orders}})


@pytest.mark.parametrize(("kind", "expected"), [(UNTUNED_KEY, 0.0754), (ATTACHED_ARC_KEY, 0.0051)])
def test_an_untuned_vis_order_takes_the_per_arm_yaml_value(kind: str, expected: float) -> None:
    # ACT
    error = uncertainty_of_untuned_order_nm(vis_parameters(), kind)

    # ASSERT
    assert error == expected


@pytest.mark.parametrize("block", [{}, {"sky-shift-uncertainty-nm": {"untuned": 0.1}}])
def test_an_arm_without_the_requested_yaml_value_has_none(block: dict) -> None:
    # ACT
    error = uncertainty_of_untuned_order_nm(block, ATTACHED_ARC_KEY)

    # ASSERT
    assert error is None


@pytest.mark.parametrize("bad", [None, "slow", 0.0, -0.1, float("nan")])
def test_an_unusable_yaml_value_raises(bad: object) -> None:
    # ACT AND ASSERT
    with pytest.raises(ValueError, match="untuned"):
        uncertainty_of_untuned_order_nm({"sky-shift-uncertainty-nm": {"untuned": bad}}, UNTUNED_KEY)


@pytest.mark.parametrize("order", [1, 15, np.int64(4)])
def test_the_error_qc_name_is_found_again_by_its_pattern(order: object) -> None:
    # ACT
    name = sky_shift_error_qc_name(order)

    # ASSERT
    assert name == f"SKY SHIFT O{int(order)} ERR"
    assert SKY_SHIFT_ERROR_QC_PATTERN.fullmatch(name)


@pytest.mark.parametrize(
    "other", ["SKY SHIFT O4", "SKY SHIFT O4 PX", "SKY SHIFT O4 SRC", "TELL SHIFT ERR", "SKY SHIFT OX ERR"]
)
def test_the_pattern_matches_no_other_qc(other: str) -> None:
    # ASSERT
    assert SKY_SHIFT_ERROR_QC_PATTERN.fullmatch(other) is None


# THE NIR FORMULAS (DY-2360, DY-2307)

OFFSET_ERROR_PX = 0.04
FIT_RMS_PX = 0.2
DISPERSION_NM_PER_PX = -0.05
NIR_UNTUNED_NM = 0.2191


def test_a_nir_order_with_its_own_offset_has_the_standard_error_of_that_offset_times_the_dispersion() -> None:
    # ACT
    error = nir_shift_error_for(SOURCE_OWN_OFFSET, OFFSET_ERROR_PX, DISPERSION_NM_PER_PX, FIT_RMS_PX, NIR_UNTUNED_NM)

    # ASSERT
    assert error.basis == NIR_OFFSET_BASIS
    assert error.valueNm == pytest.approx(OFFSET_ERROR_PX * abs(DISPERSION_NM_PER_PX))


def test_a_nir_order_with_its_own_offset_does_not_need_the_fit_rms() -> None:
    # ACT
    error = nir_shift_error_for(SOURCE_OWN_OFFSET, OFFSET_ERROR_PX, DISPERSION_NM_PER_PX, None, NIR_UNTUNED_NM)

    # ASSERT
    assert error.basis == NIR_OFFSET_BASIS


@pytest.mark.parametrize("source", [SOURCE_GLOBAL, SOURCE_OWN_SEED])
def test_a_nir_order_with_no_offset_of_its_own_has_the_fit_rms_times_the_dispersion_with_no_root_of_n(
    source: str,
) -> None:
    # ACT: THE ORDER'S OWN OFFSET ERROR, IF IT HAD ONE, IS NOT USED
    error = nir_shift_error_for(source, OFFSET_ERROR_PX, DISPERSION_NM_PER_PX, FIT_RMS_PX, NIR_UNTUNED_NM)

    # ASSERT
    assert error.basis == NIR_FIT_BASIS
    assert error.valueNm == pytest.approx(FIT_RMS_PX * abs(DISPERSION_NM_PER_PX))


def test_a_nir_order_whose_rms_is_the_velocity_fits_has_the_velocity_basis_and_the_same_value() -> None:
    # ACT
    error = nir_shift_error_for(
        SOURCE_GLOBAL, None, DISPERSION_NM_PER_PX, FIT_RMS_PX, NIR_UNTUNED_NM, isVelocityRms=True
    )

    # ASSERT
    assert error.basis == NIR_VELOCITY_BASIS
    assert error.valueNm == pytest.approx(FIT_RMS_PX * abs(DISPERSION_NM_PER_PX))


def test_a_velocity_order_with_an_offset_error_adds_it_in_quadrature_to_the_velocity_fit_rms() -> None:
    # ACT
    error = nir_shift_error_for(
        SOURCE_GLOBAL, OFFSET_ERROR_PX, DISPERSION_NM_PER_PX, FIT_RMS_PX, NIR_UNTUNED_NM, isVelocityRms=True
    )

    # ASSERT
    assert error.basis == NIR_VELOCITY_OFFSET_BASIS
    assert error.valueNm == pytest.approx(math.hypot(FIT_RMS_PX, OFFSET_ERROR_PX) * abs(DISPERSION_NM_PER_PX))


def test_a_pooled_fit_rms_order_ignores_an_offset_error_it_does_not_own() -> None:
    # ACT
    error = nir_shift_error_for(SOURCE_GLOBAL, OFFSET_ERROR_PX, DISPERSION_NM_PER_PX, FIT_RMS_PX, NIR_UNTUNED_NM)

    # ASSERT
    assert error.basis == NIR_FIT_BASIS
    assert error.valueNm == pytest.approx(FIT_RMS_PX * abs(DISPERSION_NM_PER_PX))


def test_an_own_offset_order_keeps_the_offset_basis_whatever_the_rms_is() -> None:
    # ACT
    error = nir_shift_error_for(
        SOURCE_OWN_OFFSET, OFFSET_ERROR_PX, DISPERSION_NM_PER_PX, FIT_RMS_PX, NIR_UNTUNED_NM, isVelocityRms=True
    )

    # ASSERT
    assert error.basis == NIR_OFFSET_BASIS


def test_a_nir_order_with_its_own_offset_but_no_offset_error_takes_the_fit_rms() -> None:
    # ACT
    error = nir_shift_error_for(SOURCE_OWN_OFFSET, None, DISPERSION_NM_PER_PX, FIT_RMS_PX, NIR_UNTUNED_NM)

    # ASSERT
    assert error.basis == NIR_FIT_BASIS
    assert error.valueNm == pytest.approx(FIT_RMS_PX * abs(DISPERSION_NM_PER_PX))


@pytest.mark.parametrize("fitRmsPx", [None, float("nan")])
@pytest.mark.parametrize("source", [None, SOURCE_GLOBAL, SOURCE_OWN_SEED])
def test_a_nir_order_with_no_fit_rms_or_no_shift_has_the_untuned_value(
    source: str | None, fitRmsPx: float | None
) -> None:
    # ACT
    error = nir_shift_error_for(source, None, DISPERSION_NM_PER_PX, fitRmsPx, NIR_UNTUNED_NM)

    # ASSERT
    assert error.valueNm == NIR_UNTUNED_NM
    assert error.basis == NIR_UNTUNED_BASIS


def test_a_nir_order_with_no_shift_has_the_untuned_value_even_with_a_fit_rms() -> None:
    # ACT
    error = nir_shift_error_for(None, None, None, FIT_RMS_PX, NIR_UNTUNED_NM)

    # ASSERT
    assert error.valueNm == NIR_UNTUNED_NM


def test_a_nir_order_that_needs_the_untuned_value_of_an_arm_without_one_has_no_error() -> None:
    # ACT
    error = nir_shift_error_for(None, None, None, None, None)

    # ASSERT
    assert error is None
