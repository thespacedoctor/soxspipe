"""The 2D spectrum has an ``AWAV-LOG`` (air wavelength, nm) by ``SLIT`` (arcsec) WCS that reproduces its grid (DY-2366).

The wavelength axis is the log-wavelength grid of the 1D spectrum: bin ``k`` sits at ``1000 * exp(k * step / c)`` nm.
Scaling every wavelength by ``1 + v / c`` for the barycentric correction scales ``CRVAL1`` and ``CDELT1`` by the same
factor, so the ratio of the two, and so the log grid, does not change.
"""

from __future__ import annotations

import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS

from soxspipe.commonutils.barycentric_correction import barycentric_correction
from soxspipe.commonutils.log_wavelength_grid import grid_wavelength
from soxspipe.commonutils.rectified_spectrum_file import rectified_wcs_cards

pytestmark = pytest.mark.unit

FIRST_INDEX = -12000
COLUMNS = 400
VIS_STEP_KMS = 17.83
NIR_STEP_KMS = 13.16
SLIT_STEP_ARCSEC = 0.272
GRID_TOLERANCE = 1e-9
METRES_TO_NM = 1e9


def _header(
    firstIndex: int = FIRST_INDEX,
    stepKms: float = VIS_STEP_KMS,
    slitRows: int = 45,
    slitStepArcsec: float = SLIT_STEP_ARCSEC,
    correction: barycentric_correction | None = None,
) -> fits.Header:
    """Return a header that holds the WCS cards of a spectrum."""
    header = fits.Header()
    for keyword, value, comment in rectified_wcs_cards(firstIndex, stepKms, slitRows, slitStepArcsec, correction):
        header[keyword] = (value, comment)
    return header


def _wavelengths_nm(header: fits.Header, columns: int = COLUMNS) -> np.ndarray:
    """Return the wavelength (nm) that astropy gives to the first pixel of every column."""
    pixels = np.arange(columns)
    world = WCS(header).all_pix2world(pixels, np.zeros(columns), 0)
    return world[0] * METRES_TO_NM


def _correction(velocityKms: float) -> barycentric_correction:
    """Return a correction with the given barycentric velocity."""
    return barycentric_correction(barycentricKms=velocityKms, heliocentricKms=velocityKms - 0.01, midpointMjd=61000.5)


def test_the_wavelength_axis_is_air_log_wavelength_in_nm() -> None:
    # ARRANGE, ACT
    header = _header()

    # ASSERT
    assert header["CTYPE1"] == "AWAV-LOG"
    assert header["CUNIT1"] == "nm"


@pytest.mark.parametrize("stepKms", [VIS_STEP_KMS, NIR_STEP_KMS, VIS_STEP_KMS * 2])
def test_astropy_wcs_gives_the_grid_wavelengths_back(stepKms: float) -> None:
    # ARRANGE
    header = _header(stepKms=stepKms)
    expected = grid_wavelength(FIRST_INDEX + np.arange(COLUMNS), stepKms)

    # ACT
    wavelengths = _wavelengths_nm(header)

    # ASSERT
    np.testing.assert_allclose(wavelengths, expected, rtol=GRID_TOLERANCE, atol=0)


def test_the_first_column_is_pixel_1_at_the_wavelength_of_the_first_bin() -> None:
    # ARRANGE, ACT
    header = _header()

    # ASSERT
    assert header["CRPIX1"] == 1.0
    assert header["CRVAL1"] == pytest.approx(float(grid_wavelength(FIRST_INDEX, VIS_STEP_KMS)), rel=1e-15)


def test_the_ratio_of_cdelt1_to_crval1_is_the_step_as_a_fraction_of_the_speed_of_light() -> None:
    # ARRANGE
    header = _header()

    # ACT
    ratio = header["CDELT1"] / header["CRVAL1"]

    # ASSERT
    assert ratio == pytest.approx(VIS_STEP_KMS / 299792.458, rel=1e-15)


def test_a_barycentric_correction_scales_crval1_and_cdelt1_and_keeps_their_ratio() -> None:
    # ARRANGE
    correction = _correction(23.456)
    plain = _header()

    # ACT
    scaled = _header(correction=correction)

    # ASSERT
    factor = correction.wavelengthFactor
    assert scaled["CRVAL1"] == pytest.approx(plain["CRVAL1"] * factor, rel=1e-15)
    assert scaled["CDELT1"] == pytest.approx(plain["CDELT1"] * factor, rel=1e-15)
    assert scaled["CDELT1"] / scaled["CRVAL1"] == pytest.approx(plain["CDELT1"] / plain["CRVAL1"], rel=1e-15)


def test_a_barycentric_wcs_gives_every_grid_wavelength_times_one_plus_v_over_c() -> None:
    # ARRANGE
    correction = _correction(-27.9)
    header = _header(correction=correction)
    expected = grid_wavelength(FIRST_INDEX + np.arange(COLUMNS), VIS_STEP_KMS) * correction.wavelengthFactor

    # ACT
    wavelengths = _wavelengths_nm(header)

    # ASSERT
    np.testing.assert_allclose(wavelengths, expected, rtol=GRID_TOLERANCE, atol=0)


def test_the_frame_is_barycentric_with_a_correction_and_topocentric_without() -> None:
    # ARRANGE, ACT
    barycentric = _header(correction=_correction(12.0))
    topocentric = _header()

    # ASSERT
    assert barycentric["SPECSYS"] == "BARYCENT"
    assert topocentric["SPECSYS"] == "TOPOCENT"


def test_the_slit_axis_is_linear_arcsec_centred_on_the_middle_of_the_rows() -> None:
    # ARRANGE
    header = _header(slitRows=45)

    # ACT
    slit = WCS(header).all_pix2world(np.zeros(45), np.arange(45), 0)[1]

    # ASSERT
    assert header["CTYPE2"] == "SLIT"
    assert header["CUNIT2"] == "arcsec"
    assert header["CDELT2"] == SLIT_STEP_ARCSEC
    np.testing.assert_allclose(slit, (np.arange(45) - 22) * SLIT_STEP_ARCSEC, atol=1e-12)


def test_an_even_number_of_slit_rows_has_no_row_at_the_slit_centre() -> None:
    # ARRANGE
    header = _header(slitRows=44)

    # ACT
    slit = WCS(header).all_pix2world(np.zeros(44), np.arange(44), 0)[1]

    # ASSERT
    np.testing.assert_allclose(slit, (np.arange(44) - 21.5) * SLIT_STEP_ARCSEC, atol=1e-12)
    np.testing.assert_allclose(slit + slit[::-1], 0, atol=1e-12)


def test_a_grid_that_is_not_a_grid_step_wide_raises() -> None:
    # ARRANGE, ACT, ASSERT
    with pytest.raises(ValueError, match="slit step"):
        _header(slitStepArcsec=0.0)
    with pytest.raises(ValueError, match="step"):
        _header(stepKms=-1.0)
    with pytest.raises(ValueError, match="slit rows"):
        _header(slitRows=0)
