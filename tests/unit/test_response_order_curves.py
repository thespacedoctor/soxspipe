"""The response product stores the order curves measured on the flux standard (DY-2717)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from soxspipe.commonutils.order_blaze_curves import CURVES_EXTNAME, collect_curve_samples, read_order_curves
from soxspipe.commonutils.response_function import response_function
from tests.factories.order_curves import nir_like_orders, order_24_tilt
from tests.unit.test_response_function_public import _response_writer

pytestmark = pytest.mark.unit

CURVE_SETTINGS = {"order-join-levels": {"nir": {"reference-order": None, "curve-orders": [24]}}}


def _response(tmp_path: Path, log: object, settings: dict, samples=()) -> response_function:
    response = _response_writer(tmp_path, log)
    response.arm = "NIR"
    response.settings = {"instrument": "soxs", **settings}
    response.orderCurveSamples = tuple(samples)
    response.std_wavelength_to_abs_flux = lambda wavelength: np.full(np.shape(wavelength), 2.0)
    return response


def _write(response: response_function) -> str:
    return response.write_response_function_to_file(wavelength=np.array([800.0, 850.0]), response=np.ones(2))


def test_the_response_product_stores_the_curve_of_the_listed_order(tmp_path: Path, log: object) -> None:
    # ARRANGE
    samples = collect_curve_samples(nir_like_orders(), [23, 24], (24,))
    response = _response(tmp_path, log, CURVE_SETTINGS, samples)

    # ACT
    response._record_order_curves(lambda wavelength: np.full(np.shape(wavelength), 3.0))
    filePath = _write(response)

    # ASSERT
    curves = read_order_curves(filePath)
    assert list(curves) == [24]
    assert curves[24].factor_at(np.array([837.5])) == pytest.approx(1.0 / order_24_tilt(np.array([837.5])), rel=0.01)


def test_a_listed_order_with_no_samples_stores_an_empty_table_with_a_warning(tmp_path: Path, log: object) -> None:
    # ARRANGE
    response = _response(tmp_path, log, CURVE_SETTINGS)

    # ACT
    response._record_order_curves(lambda wavelength: np.ones(np.shape(wavelength)))
    filePath = _write(response)

    # ASSERT
    with fits.open(filePath) as hdul:
        assert len(hdul[CURVES_EXTNAME].data) == 0
    warnings = [message for level, message in log.messages if level == "warning"]
    assert any("order 24" in message for message in warnings)


def test_an_arm_that_lists_no_order_writes_no_curves(tmp_path: Path, log: object) -> None:
    # ARRANGE
    response = _response(tmp_path, log, {})

    # ACT
    response._record_order_curves(lambda wavelength: np.ones(np.shape(wavelength)))
    filePath = _write(response)

    # ASSERT
    with fits.open(filePath) as hdul:
        assert CURVES_EXTNAME not in hdul
