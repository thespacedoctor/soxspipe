"""The static wavelength ramp at the red ends of NIR orders 13 and 14 (DY-2473).

The numbers are the ones of the phase 1 report: a ramp of +0.040 A/nm beyond 1549.097 nm in order 13 reads +0.64 A at
1565.0 nm, and +0.016 A/nm beyond 1436.499 nm in order 14 reads +0.27 A at 1453.6 nm.
"""

from __future__ import annotations

import numpy as np
import pytest
from astropy.io import fits

from soxspipe.commonutils.wavelength_ramp import (
    order_end_ramp,
    polynomial_wavelengths_nm,
    ramp_cards,
    ramp_correction_angstrom,
    ramps_from_header,
    read_ramp_settings,
)

pytestmark = pytest.mark.unit

REPORT_RAMPS = {13: order_end_ramp(1549.097, 0.040), 14: order_end_ramp(1436.499, 0.016)}
REPORT_ORDERS = {
    13: {"joint-nm": 1549.097, "slope-angstrom-per-nm": 0.040},
    14: {"joint-nm": 1436.499, "slope-angstrom-per-nm": 0.016},
}
REPORT_SETTINGS = {"apply": True, "orders": REPORT_ORDERS}


def test_order_13_reads_0_64_angstrom_higher_at_its_red_end() -> None:
    # ACT
    correction = ramp_correction_angstrom([13], [1565.0], REPORT_RAMPS)

    # ASSERT
    assert correction[0] == pytest.approx(0.64, abs=0.005)


def test_order_14_reads_0_27_angstrom_higher_at_its_red_end() -> None:
    # ACT
    correction = ramp_correction_angstrom([14], [1453.6], REPORT_RAMPS)

    # ASSERT
    assert correction[0] == pytest.approx(0.27, abs=0.005)


def test_the_ramp_is_zero_up_to_its_joint() -> None:
    # ACT
    correction = ramp_correction_angstrom([13, 13, 14, 14], [1436.5, 1549.097, 1400.0, 1436.499], REPORT_RAMPS)

    # ASSERT
    assert correction.tolist() == [0.0, 0.0, 0.0, 0.0]


def test_an_order_without_a_ramp_is_not_corrected() -> None:
    # ACT
    correction = ramp_correction_angstrom([12, 15], [1565.0, 1453.6], REPORT_RAMPS)

    # ASSERT
    assert correction.tolist() == [0.0, 0.0]


def test_no_ramps_leave_every_wavelength_as_it_is() -> None:
    # ACT
    wavelengths = polynomial_wavelengths_nm([13, 14], [1565.0, 1453.6], {})

    # ASSERT
    assert wavelengths.tolist() == [1565.0, 1453.6]


def test_the_polynomial_wavelength_of_a_true_wavelength_beyond_the_joint_is_lower() -> None:
    # ARRANGE
    # TRUE = POLY + 0.004 * (POLY - 1549.097), SO TRUE 1565.0 IS POLY 1549.097 + 15.903 / 1.004

    # ACT
    wavelengths = polynomial_wavelengths_nm([13], [1565.0], REPORT_RAMPS)

    # ASSERT
    assert wavelengths[0] == pytest.approx(1564.9366, abs=1e-4)


def test_the_polynomial_wavelengths_take_the_ramp_back_off() -> None:
    # ARRANGE
    orders = np.array([13, 13, 13, 14, 14, 12])
    polynomialNm = np.array([1500.0, 1549.097, 1565.0, 1436.0, 1453.6, 1560.0])
    trueNm = polynomialNm + ramp_correction_angstrom(orders, polynomialNm, REPORT_RAMPS) / 10

    # ACT
    recovered = polynomial_wavelengths_nm(orders, trueNm, REPORT_RAMPS)

    # ASSERT
    np.testing.assert_allclose(recovered, polynomialNm, rtol=0, atol=1e-9)


def test_a_negative_slope_reads_lower_beyond_the_joint_and_is_taken_back_off() -> None:
    # ARRANGE: THE DY-2507 ORDER 14 RAMP, -0.001 A/NM BEYOND XE I 1438.496 NM
    ramps = {14: order_end_ramp(1438.496, -0.001)}
    polynomialNm = np.array([1436.0, 1438.496, 1451.496])

    # ACT
    correction = ramp_correction_angstrom([14, 14, 14], polynomialNm, ramps)
    recovered = polynomial_wavelengths_nm([14, 14, 14], polynomialNm + correction / 10, ramps)

    # ASSERT
    np.testing.assert_allclose(correction, [0.0, 0.0, -0.013], rtol=0, atol=1e-12)
    np.testing.assert_allclose(recovered, polynomialNm, rtol=0, atol=1e-9)


def test_the_cards_of_a_ramp_read_back_from_a_header() -> None:
    # ARRANGE
    header = fits.Header()
    for keyword, value, comment in ramp_cards(REPORT_RAMPS):
        header[f"HIERARCH {keyword}"] = (value, comment)

    # ACT
    ramps = ramps_from_header(header)

    # ASSERT
    assert ramps == REPORT_RAMPS


def test_a_header_without_ramp_cards_gives_no_ramps() -> None:
    # ACT
    ramps = ramps_from_header(fits.Header({"ORIGIN": "ESO"}))

    # ASSERT
    assert ramps == {}


def test_a_header_with_half_a_ramp_raises() -> None:
    # ARRANGE
    header = fits.Header()
    header["HIERARCH ESO PRO WLRAMP13 JOINT"] = 1549.097

    # ACT AND ASSERT
    with pytest.raises(ValueError, match="order 13"):
        ramps_from_header(header)


def test_the_settings_of_the_report_give_the_report_ramps() -> None:
    # ACT
    ramps = read_ramp_settings(REPORT_SETTINGS)

    # ASSERT
    assert ramps == REPORT_RAMPS


def test_a_missing_ramp_block_gives_no_ramps() -> None:
    # ACT AND ASSERT
    assert read_ramp_settings(None) == {}
    assert read_ramp_settings({}) == {}


def test_apply_false_switches_the_ramps_off_whatever_the_orders_hold() -> None:
    # ACT
    ramps = read_ramp_settings({"apply": False, "orders": REPORT_ORDERS})

    # ASSERT
    assert ramps == {}


def test_a_block_without_apply_applies_its_orders() -> None:
    # ACT
    ramps = read_ramp_settings({"orders": REPORT_ORDERS})

    # ASSERT
    assert ramps == REPORT_RAMPS


def test_an_order_number_written_as_text_is_read_as_a_whole_number() -> None:
    # ACT
    ramps = read_ramp_settings({"apply": True, "orders": {"13": REPORT_ORDERS[13]}})

    # ASSERT
    assert ramps == {13: REPORT_RAMPS[13]}


def _on(orders: object) -> dict:
    return {"apply": True, "orders": orders}


@pytest.mark.parametrize(
    ("block", "message"),
    [
        ([13], "mapping"),
        ({"apply": "yes", "orders": REPORT_ORDERS}, "apply"),
        ({"apply": True, "orders": REPORT_ORDERS, "extra": 1}, "extra"),
        (_on([13]), "orders"),
        (_on({"thirteen": REPORT_ORDERS[13]}), "order"),
        (_on({13: {"joint-nm": 1549.097}}), "slope-angstrom-per-nm"),
        (_on({13: {"joint-nm": 1549.097, "slope-angstrom-per-nm": 0.04, "extra": 1}}), "extra"),
        (_on({13: {"joint-nm": float("nan"), "slope-angstrom-per-nm": 0.04}}), "joint-nm"),
        (_on({13: {"joint-nm": 1549.097, "slope-angstrom-per-nm": "steep"}}), "slope-angstrom-per-nm"),
        (_on({13: {"joint-nm": 1549.097, "slope-angstrom-per-nm": 25.0}}), "slope-angstrom-per-nm"),
    ],
)
def test_a_ramp_setting_that_cannot_be_applied_raises(block: object, message: str) -> None:
    # ACT AND ASSERT
    with pytest.raises(ValueError, match=message):
        read_ramp_settings(block)
