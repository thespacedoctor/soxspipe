"""The factors of the 1D flux calibration come from one function that the 2D spectrum shares (DY-2367)."""

from __future__ import annotations

import numpy as np
import pytest

from soxspipe.commonutils.flux_calibration import calibration_factors, load_response_factors
from tests.factories.flux_calibration import RESPONSE, WAVES, write_response

pytestmark = pytest.mark.unit

WAVELENGTHS = np.array([520.0, 550.0, 580.0])


def test_a_nir_spectrum_has_the_response_factors_and_no_extinction_correction(tmp_path, log) -> None:
    # ARRANGE
    responsePath = str(write_response(tmp_path, WAVES, RESPONSE))

    # ACT
    response, extinction = calibration_factors(WAVELENGTHS, responsePath, "extinction.fits", 1.3, "NIR", log)

    # ASSERT
    np.testing.assert_allclose(response, load_response_factors(responsePath, WAVELENGTHS, log))
    assert extinction == 1.0


def test_a_vis_spectrum_has_the_extinction_factors_of_its_airmass(tmp_path, log, monkeypatch) -> None:
    # ARRANGE
    responsePath = str(write_response(tmp_path, WAVES, RESPONSE))
    calls: list[tuple[object, str, float]] = []

    def fake_extinction(wavelengths: object, path: str, airmass: float) -> np.ndarray:
        calls.append((wavelengths, path, airmass))
        return np.array([1.1, 1.2, 1.3])

    monkeypatch.setattr("soxspipe.commonutils.toolkit.extinction_correction_factor", fake_extinction)

    # ACT
    _, extinction = calibration_factors(WAVELENGTHS, responsePath, "extinction.fits", 1.3, "VIS", log)

    # ASSERT
    np.testing.assert_array_equal(extinction, [1.1, 1.2, 1.3])
    assert calls[0][1:] == ("extinction.fits", 1.3)
    np.testing.assert_array_equal(calls[0][0], WAVELENGTHS)


def test_a_vis_spectrum_with_no_airmass_cannot_be_corrected_for_extinction(tmp_path, log) -> None:
    # ARRANGE
    responsePath = str(write_response(tmp_path, WAVES, RESPONSE))

    # ACT, ASSERT
    with pytest.raises(ValueError, match="No airmass is known for this VIS spectrum"):
        calibration_factors(WAVELENGTHS, responsePath, "extinction.fits", None, "VIS", log)


def test_the_calibrator_hands_over_what_it_used_as_one_bundle_for_the_2d_spectrum() -> None:
    # ARRANGE: A CALIBRATOR OF A BINNED VIS SPECTRUM, WITH THE HEADER THAT CARRIES THE BINNING
    from astropy.io import fits

    from soxspipe.commonutils.rectified_frame import RectifiedCalibration
    from tests.factories.flux_calibration import KEYWORDS, bare_flux_calibration

    calibrator = bare_flux_calibration(
        responseFunction="RESP.fits",
        extinctionPath="extinction.fits",
        airmass=1.4,
        exptime=60.0,
        arm="VIS",
        header=fits.Header({"ESO DET BINY": 2}),
        kw=KEYWORDS.__getitem__,
    )

    # ACT
    bundle = calibrator.rectified_calibration()

    # ASSERT
    assert bundle == RectifiedCalibration(
        responseFunction="RESP.fits",
        extinctionPath="extinction.fits",
        airmass=1.4,
        exposureTime=60.0,
        arm="VIS",
        binning=2,
    )
