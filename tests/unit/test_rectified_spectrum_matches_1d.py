"""A slit row of the calibrated 2D spectrum equals the 1D flux calibration of the same counts (DY-2365).

The 2D spectrum reads the response through ``load_response_factors`` and applies it through the 1D formula, so a row of
it is what the 1D calibration gives the same merged counts, wavelength by wavelength.
"""

from __future__ import annotations

import numpy as np
import pytest

from soxspipe.commonutils.flux_calibration import load_response_factors
from soxspipe.commonutils.qual_bits import QUAL_NO_DATA
from soxspipe.commonutils.rectified_spectrum import RectifiedOrder, flux_calibrate_rectified, merge_rectified_orders
from tests.factories import merged_spectrum
from tests.factories.flux_calibration import EXPOSURE_TIME, RESPONSE, WAVES, calibrate_spectrum, write_response
from tests.factories.stacks import unclipped_counts

pytestmark = pytest.mark.unit

STEP_KMS = 17.83
PIXEL_NM = 0.05
SLIT_ROWS = 3


def _order(start: float, count: int, level: float) -> RectifiedOrder:
    return RectifiedOrder(
        wavelength=start + PIXEL_NM * np.arange(count),
        flux=np.full((SLIT_ROWS, count), level) * (1.0 + np.arange(SLIT_ROWS)[:, None]),
        variance=np.full((SLIT_ROWS, count), 25.0),
        pixelScale=np.full(count, PIXEL_NM),
        **unclipped_counts((SLIT_ROWS, count)),
    )


def test_a_slit_row_of_the_calibrated_2d_spectrum_is_the_1d_calibration_of_its_counts(
    tmp_path, log, monkeypatch
) -> None:
    # ARRANGE: TWO ORDERS INSIDE THE 500 TO 600 NM OF THE RESPONSE CURVE, WHICH RISES FROM 7 TO 8
    merged = merge_rectified_orders(
        {2: _order(560.0, 600, 400.0), 1: _order(510.0, 1100, 100.0)}, {"2-1": 562.0}, STEP_KMS
    )
    (tmp_path / "two_d").mkdir()
    responsePath = write_response(tmp_path / "two_d", WAVES, RESPONSE)
    response = load_response_factors(str(responsePath), merged.wavelength, log)
    row = 1

    # ACT
    twoD = flux_calibrate_rectified(merged, response, 1.0, EXPOSURE_TIME)
    oneD = calibrate_spectrum(
        tmp_path,
        log,
        monkeypatch,
        merged_spectrum(merged.wavelength, merged.flux[row], merged.variance[row]),
    )

    # ASSERT: FLUX AND ERR AT EVERY BIN WITH DATA, AND THE RESPONSE REALLY CHANGES ALONG THE ROW
    hasData = (merged.qual[row] & QUAL_NO_DATA) == 0
    assert hasData.sum() > 1000
    np.testing.assert_allclose(twoD.flux[row][hasData], np.asarray(oneD["FLUX"])[hasData], rtol=1e-5)
    np.testing.assert_allclose(twoD.err[row][hasData], np.asarray(oneD["ERR"])[hasData], rtol=1e-5)
    assert twoD.flux[row][hasData].std() > 0.0
