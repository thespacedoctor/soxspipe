"""The response product stores the order curves measured on the flux standard (DY-2717)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from soxspipe.commonutils.order_blaze_curves import CURVES_EXTNAME, collect_curve_samples, read_order_curves
from soxspipe.commonutils.response_function import response_function
from tests.factories.order_curves import UNIT_COUNTS, nir_like_orders, order_24_tilt
from tests.unit.test_response_function_public import _response_writer

pytestmark = pytest.mark.unit

CURVE_SETTINGS = {"order-join-levels": {"nir": {"reference-order": None, "curve-orders": [24]}}}


def _response(tmp_path: Path, log: object, settings: dict, samples=(), dispersionBinning: int = 1) -> response_function:
    response = _response_writer(tmp_path, log)
    response.arm = "NIR"
    response.settings = {"instrument": "soxs", **settings}
    response.orderCurveSamples = tuple(samples)
    response.std_wavelength_to_abs_flux = lambda wavelength: np.full(np.shape(wavelength), 2.0)
    response.texp = 10.0
    response.dispersionBinning = dispersionBinning
    return response


def _write(response: response_function) -> str:
    return response.write_response_function_to_file(wavelength=np.array([800.0, 850.0]), response=np.ones(2))


@pytest.mark.parametrize("dispersionBinning", [1, 2])
def test_the_response_product_stores_the_absolute_curve_of_the_listed_order(
    tmp_path: Path, log: object, dispersionBinning: int
) -> None:
    # ARRANGE: RESPONSE 3, CATALOGUE 2, 10 S EXPOSURES, SO THE CALIBRATED FLUX IS COUNTS x 3 / (10 x BINNING x 2)
    samples = collect_curve_samples(nir_like_orders(), [23, 24], (24,))
    response = _response(tmp_path, log, CURVE_SETTINGS, samples, dispersionBinning)

    # ACT
    response._record_order_curves(lambda wavelength: np.full(np.shape(wavelength), 3.0))
    filePath = _write(response)

    # ASSERT
    curves = read_order_curves(filePath)
    assert list(curves) == [24]
    probe = np.array([837.5])
    calibrated = UNIT_COUNTS * order_24_tilt(probe) * 3.0 / (10.0 * dispersionBinning * 2.0)
    assert curves[24].factor_at(probe) == pytest.approx(1.0 / calibrated, rel=0.01)


def test_a_science_frame_with_its_own_exposure_and_binning_calibrates_to_the_catalogue(
    tmp_path: Path, log: object
) -> None:
    # ARRANGE: A 10 S UNBINNED STANDARD WHOSE UNTILTED COUNTS CALIBRATE EXACTLY TO ITS CATALOGUE (RESPONSE 3), AND A
    # 30 S SCIENCE FRAME BINNED BY 2 WHOSE ORDER 24 HAS THE SAME TILT
    catalogue = UNIT_COUNTS * 3.0 / 10.0
    response = _response(tmp_path, log, CURVE_SETTINGS, collect_curve_samples(nir_like_orders(), [23, 24], (24,)))
    response.std_wavelength_to_abs_flux = lambda wavelength: np.full(np.shape(wavelength), catalogue)
    response._record_order_curves(lambda wavelength: np.full(np.shape(wavelength), 3.0))
    curve = response.orderCurves[24]
    scienceTexp, scienceBinning = 30.0, 2
    probe = np.array([812.5, 822.5, 837.5])
    scienceCounts = catalogue * scienceTexp * scienceBinning / 3.0 * order_24_tilt(probe)

    # ACT
    flux = scienceCounts * curve.factor_at(probe) * 3.0 / (scienceTexp * scienceBinning)

    # ASSERT
    assert flux == pytest.approx(catalogue, rel=0.01)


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
