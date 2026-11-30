"""The 2D spectrum is written as ``FLUX``, ``ERR`` and ``QUAL`` images in the ESO ``HDUCLASS`` layout (DY-2366).

The primary HDU holds no data. Every image has the same shape and the same WCS. ``FLUX`` and ``ERR`` keep ``BUNIT``,
the electrons of an uncalibrated run or the flux unit of the calibrated 1D spectrum. ``QUAL`` has none. The file is
written with the arm's log-wavelength grid and the slit grid, and the wavelength axis is scaled by the barycentric
correction of the 1D spectrum when there is one.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from astropy import units as u
from astropy.io import fits
from astropy.wcs import WCS

from soxspipe.commonutils.barycentric_correction import barycentric_correction, velocity_cards
from soxspipe.commonutils.log_wavelength_grid import grid_wavelength
from soxspipe.commonutils.qual_bits import QUAL_MASKED_PIXEL, QUAL_NO_DATA, QUAL_STACK_REJECTED
from soxspipe.commonutils.rectified_spectrum import RectifiedSpectrum
from soxspipe.commonutils.rectified_spectrum_file import rectified_hdulist, write_rectified_spectrum

pytestmark = pytest.mark.unit

FIRST_INDEX = -12000
STEP_KMS = 17.83
SLIT_STEP_ARCSEC = 0.272
SLIT_ROWS = 7
BINS = 12
CALIBRATED_UNIT = "erg.cm**(-2).s**(-1).angstrom**(-1)"
COUNTS_UNIT = "count"
EXTENSION_NAMES = ["FLUX", "ERR", "QUAL"]
WCS_KEYWORDS = (
    "CTYPE1",
    "CUNIT1",
    "CRPIX1",
    "CRVAL1",
    "CDELT1",
    "CTYPE2",
    "CUNIT2",
    "CRPIX2",
    "CRVAL2",
    "CDELT2",
    "SPECSYS",
)


def _spectrum(isCalibrated: bool = True) -> RectifiedSpectrum:
    """Return a 2D spectrum of 7 slit rows by 12 bins, with one bin of each bit set."""
    shape = (SLIT_ROWS, BINS)
    qual = np.zeros(shape, dtype=np.int32)
    qual[0, 0] = QUAL_NO_DATA
    qual[1, 1] = QUAL_MASKED_PIXEL
    qual[2, 2] = QUAL_STACK_REJECTED
    flux = 1.0e-16 * (1 + np.arange(SLIT_ROWS * BINS, dtype=float).reshape(shape))
    err = 0.1 * flux
    flux[0, 0] = err[0, 0] = 0.0
    return RectifiedSpectrum(
        firstIndex=FIRST_INDEX,
        wavelength=grid_wavelength(FIRST_INDEX + np.arange(BINS), STEP_KMS),
        flux=flux,
        err=err,
        qual=qual,
        isCalibrated=isCalibrated,
        joinWavelengths=(),
    )


def _primary() -> fits.Header:
    """Return the header of the Phase 3 product the 2D spectrum goes with, with an ``EXTNAME`` that must not stay."""
    header = fits.Header()
    header["OBJECT"] = "AT2026abc"
    header["EXTNAME"] = "SPECTRUM"
    return header


def _correction() -> barycentric_correction:
    """Return a barycentric correction of 21.5 km/s."""
    return barycentric_correction(barycentricKms=21.5, heliocentricKms=21.49, midpointMjd=61000.5)


def _build(
    spectrum: RectifiedSpectrum | None = None,
    header: fits.Header | None = None,
    correction: barycentric_correction | None = None,
    filePath: str = "SOXS_20260112T012345_STARE_ph3_2D.fits",
) -> fits.HDUList:
    """Return the HDU list of the default spectrum."""
    return rectified_hdulist(
        spectrum or _spectrum(),
        header if header is not None else _primary(),
        filePath,
        STEP_KMS,
        SLIT_STEP_ARCSEC,
        correction,
    )


def test_the_file_has_an_empty_primary_then_the_flux_err_and_qual_images() -> None:
    # ARRANGE, ACT
    hdus = _build()

    # ASSERT
    assert [hdu.name for hdu in hdus] == ["PRIMARY", *EXTENSION_NAMES]
    assert hdus[0].data is None
    assert hdus[0].header["NAXIS"] == 0
    assert all(isinstance(hdu, fits.ImageHDU) for hdu in hdus[1:])


def test_the_images_hold_the_flux_the_error_and_the_bits_of_the_spectrum() -> None:
    # ARRANGE
    spectrum = _spectrum()

    # ACT
    hdus = _build(spectrum)

    # ASSERT
    np.testing.assert_array_equal(hdus["FLUX"].data, spectrum.flux)
    np.testing.assert_array_equal(hdus["ERR"].data, spectrum.err)
    np.testing.assert_array_equal(hdus["QUAL"].data, spectrum.qual)
    assert hdus["FLUX"].data.dtype == np.float64
    assert hdus["QUAL"].data.dtype == np.int32
    assert hdus["FLUX"].data.shape == (SLIT_ROWS, BINS)


def test_every_image_has_the_hduclass_cards_of_its_kind() -> None:
    # ARRANGE, ACT
    hdus = _build()

    # ASSERT
    for name, kind in zip(EXTENSION_NAMES, ["DATA", "ERROR", "QUALITY"], strict=True):
        header = hdus[name].header
        assert header["HDUCLASS"] == "ESO"
        assert header["HDUDOC"] == "SDP"
        assert header["HDUVERS"] == "SDP version 8"
        assert header["HDUCLAS1"] == "IMAGE"
        assert header["HDUCLAS2"] == kind


def test_the_error_is_a_root_mean_square_and_the_quality_holds_32_bit_flags() -> None:
    # ARRANGE, ACT
    hdus = _build()

    # ASSERT
    assert hdus["ERR"].header["HDUCLAS3"] == "RMSE"
    assert hdus["QUAL"].header["HDUCLAS3"] == "FLAG32BIT"
    assert "HDUCLAS3" not in hdus["FLUX"].header


def test_each_image_points_to_the_other_two_and_never_to_itself() -> None:
    # ARRANGE, ACT
    hdus = _build()

    # ASSERT
    assert hdus["FLUX"].header["ERRDATA"] == "ERR"
    assert hdus["FLUX"].header["QUALDATA"] == "QUAL"
    assert "SCIDATA" not in hdus["FLUX"].header
    assert hdus["ERR"].header["SCIDATA"] == "FLUX"
    assert hdus["ERR"].header["QUALDATA"] == "QUAL"
    assert "ERRDATA" not in hdus["ERR"].header
    assert hdus["QUAL"].header["SCIDATA"] == "FLUX"
    assert hdus["QUAL"].header["ERRDATA"] == "ERR"
    assert "QUALDATA" not in hdus["QUAL"].header


def test_a_calibrated_spectrum_has_the_flux_unit_on_flux_and_err_and_none_on_qual() -> None:
    # ARRANGE, ACT
    hdus = _build(_spectrum(isCalibrated=True))

    # ASSERT
    assert hdus["FLUX"].header["BUNIT"] == CALIBRATED_UNIT
    assert hdus["ERR"].header["BUNIT"] == CALIBRATED_UNIT
    assert "BUNIT" not in hdus["QUAL"].header


def test_an_uncalibrated_spectrum_is_in_counts_that_are_electrons() -> None:
    # ARRANGE, ACT
    hdus = _build(_spectrum(isCalibrated=False))

    # ASSERT
    assert hdus["FLUX"].header["BUNIT"] == COUNTS_UNIT
    assert hdus["ERR"].header["BUNIT"] == COUNTS_UNIT
    assert "BUNIT" not in hdus["QUAL"].header


@pytest.mark.parametrize("isCalibrated", [True, False])
def test_the_bunit_is_a_unit_that_astropy_parses_as_a_fits_unit(isCalibrated: bool) -> None:
    # ARRANGE
    hdus = _build(_spectrum(isCalibrated=isCalibrated))

    # ACT
    units = [u.Unit(hdus[name].header["BUNIT"], format="fits") for name in ("FLUX", "ERR")]

    # ASSERT
    assert units[0] == units[1]
    assert units[0].is_equivalent(u.ct if not isCalibrated else u.Unit("erg / (s cm2 Angstrom)"))


def test_the_three_images_have_the_same_wcs() -> None:
    # ARRANGE, ACT
    hdus = _build(correction=_correction())

    # ASSERT
    reference = {keyword: hdus["FLUX"].header[keyword] for keyword in WCS_KEYWORDS}
    assert reference["CTYPE1"] == "AWAV-LOG"
    for name in ("ERR", "QUAL"):
        assert {keyword: hdus[name].header[keyword] for keyword in WCS_KEYWORDS} == reference


def test_the_wcs_of_the_flux_image_gives_the_grid_wavelengths_and_the_slit_rows() -> None:
    # ARRANGE
    spectrum = _spectrum()
    hdus = _build(spectrum)

    # ACT
    wcs = WCS(hdus["FLUX"].header)
    wavelengths, slit = wcs.all_pix2world(np.arange(BINS), np.full(BINS, 3), 0)

    # ASSERT
    np.testing.assert_allclose(wavelengths * 1e9, spectrum.wavelength, rtol=1e-9, atol=0)
    np.testing.assert_allclose(slit, 0.0, atol=1e-12)


def test_the_wcs_of_a_science_spectrum_is_scaled_by_the_barycentric_velocity_of_the_1d_spectrum() -> None:
    # ARRANGE
    spectrum = _spectrum()
    correction = _correction()
    hdus = _build(spectrum, correction=correction)

    # ACT
    wavelengths = WCS(hdus["FLUX"].header).all_pix2world(np.arange(BINS), np.zeros(BINS), 0)[0] * 1e9

    # ASSERT
    np.testing.assert_allclose(wavelengths, spectrum.wavelength * correction.wavelengthFactor, rtol=1e-9, atol=0)
    assert hdus["FLUX"].header["SPECSYS"] == "BARYCENT"


def test_the_primary_header_names_the_product_and_the_flux_calibration() -> None:
    # ARRANGE, ACT
    calibrated = _build(_spectrum(isCalibrated=True))[0].header
    uncalibrated = _build(_spectrum(isCalibrated=False))[0].header

    # ASSERT
    assert calibrated["PRODCATG"] == "ANCILLARY.2DSPECTRUM"
    assert calibrated["ORIGFILE"] == "SOXS_20260112T012345_STARE_ph3_2D.fits"
    assert calibrated["FLUXCAL"] == "ABSOLUTE"
    assert uncalibrated["FLUXCAL"] == "UNCALIBRATED"


def test_the_primary_header_keeps_the_cards_it_was_given_and_loses_the_extname() -> None:
    # ARRANGE
    header = _primary()

    # ACT
    primary = _build(header=header)[0].header

    # ASSERT
    assert primary["OBJECT"] == "AT2026abc"
    assert "EXTNAME" not in primary
    assert header["EXTNAME"] == "SPECTRUM"
    assert "PRODCATG" not in header


def test_a_science_spectrum_has_the_barycentric_frame_and_velocity_cards_in_the_primary_header() -> None:
    # ARRANGE
    correction = _correction()

    # ACT
    primary = _build(correction=correction)[0].header

    # ASSERT
    assert primary["SPECSYS"] == "BARYCENT"
    for keyword, value, _ in velocity_cards(correction):
        assert primary[f"HIERARCH {keyword}"] == value


def test_a_spectrum_with_no_correction_is_topocentric_and_keeps_the_velocity_cards_it_was_given() -> None:
    # ARRANGE
    header = _primary()
    header["HIERARCH ESO QC VRAD BARYCOR"] = 20.0

    # ACT
    primary = _build(header=header)[0].header

    # ASSERT
    assert primary["SPECSYS"] == "TOPOCENT"
    assert primary["HIERARCH ESO QC VRAD BARYCOR"] == 20.0


def test_the_primary_header_drops_the_associations_and_table_cards_of_the_product_header() -> None:
    # ARRANGE
    header = _primary()
    header["ASSON1"] = "SOXS_20260112T012345_STARE_ph3_preview.png"
    header["ASSOC1"] = "ANCILLARY.PREVIEW"
    header["ASSOM2"] = "d41d8cd98f00b204e9800998ecf8427e"
    header["TFIELDS"] = 3
    header["TTYPE1"] = "WAVE"
    header["TFORM1"] = "1D"
    header["TUNIT1"] = "nm"
    header["TUCD1"] = "em.wl;obs.atmos"
    header["TUTYP1"] = "Spectrum.Data.SpectralAxis.Value"
    header["TDMIN1"] = 350.0
    header["TDMAX1"] = 2400.0
    header["NELEM"] = 1000
    header["VOCLASS"] = "SPECTRUM v2.0"
    header["VOPUB"] = "ESO/SAF"
    header["THEAP"] = 0
    header["TLMIN1"] = 0
    header["TELAPSE"] = 3600.0
    header["TEXPTIME"] = 3000.0
    header["TELESCOP"] = "ESO-NTT"
    header["TMID"] = 60000.5
    header["NCOMBINE"] = 2
    header["PROV1"] = "SOXS.2026-01-12T01:23:45.678.fits"
    header["SPEC_BIN"] = 0.01
    header["WAVELMIN"] = 350.0
    header["WAVELMAX"] = 2400.0

    # ACT
    primary = _build(header=header)[0].header

    # ASSERT
    dropped = [
        "ASSON1", "ASSOC1", "ASSOM2", "TFIELDS", "TTYPE1", "TFORM1", "TUNIT1", "TUCD1", "TUTYP1", "TDMIN1",
        "TDMAX1", "NELEM", "VOCLASS", "VOPUB", "THEAP", "TLMIN1", "SPEC_BIN",
    ]  # fmt: skip
    assert [keyword for keyword in dropped if keyword in primary] == []
    assert primary["OBJECT"] == "AT2026abc"
    assert primary["WAVELMIN"] == 350.0
    assert primary["WAVELMAX"] == 2400.0
    kept = {"TELAPSE": 3600.0, "TEXPTIME": 3000.0, "TELESCOP": "ESO-NTT", "TMID": 60000.5, "NCOMBINE": 2}
    assert {keyword: primary[keyword] for keyword in kept} == kept
    assert primary["PROV1"].startswith("SOXS.")
    assert header["ASSON1"].endswith("preview.png")


def test_a_stale_frame_in_the_given_header_is_replaced() -> None:
    # ARRANGE
    header = _primary()
    header["SPECSYS"] = "BARYCENT"

    # ACT
    primary = _build(header=header)[0].header

    # ASSERT
    assert primary["SPECSYS"] == "TOPOCENT"


def test_a_step_that_does_not_belong_to_the_wavelength_grid_raises() -> None:
    # ARRANGE
    spectrum = _spectrum()

    # ACT, ASSERT
    with pytest.raises(ValueError, match="grid"):
        rectified_hdulist(spectrum, _primary(), "x_2D.fits", STEP_KMS * 2, SLIT_STEP_ARCSEC)


def test_a_spectrum_with_a_nan_raises() -> None:
    # ARRANGE
    spectrum = _spectrum()
    flux = spectrum.flux.copy()
    flux[2, 3] = np.nan
    spectrum = RectifiedSpectrum(**{**spectrum.__dict__, "flux": flux})

    # ACT, ASSERT
    with pytest.raises(ValueError, match="not finite"):
        _build(spectrum)


def test_images_that_differ_in_shape_raise() -> None:
    # ARRANGE
    spectrum = _spectrum()
    spectrum = RectifiedSpectrum(**{**spectrum.__dict__, "err": spectrum.err[:, :-1]})

    # ACT, ASSERT
    with pytest.raises(ValueError, match="shape"):
        _build(spectrum)


def test_a_wavelength_axis_of_another_length_than_the_images_raises() -> None:
    # ARRANGE
    spectrum = _spectrum()
    spectrum = RectifiedSpectrum(**{**spectrum.__dict__, "wavelength": spectrum.wavelength[:-1]})

    # ACT, ASSERT
    with pytest.raises(ValueError, match="wavelengths"):
        _build(spectrum)


def test_the_written_file_reads_back_with_astropy(tmp_path: Path) -> None:
    # ARRANGE
    spectrum = _spectrum()
    correction = _correction()
    path = tmp_path / "SOXS_20260112T012345_STARE_ph3_2D.fits"

    # ACT
    write_rectified_spectrum(spectrum, _primary(), path, STEP_KMS, SLIT_STEP_ARCSEC, correction)

    # ASSERT
    with fits.open(path) as hdus:
        assert [hdu.name for hdu in hdus] == ["PRIMARY", *EXTENSION_NAMES]
        assert hdus[0].header["ORIGFILE"] == path.name
        assert hdus[0].header["PRODCATG"] == "ANCILLARY.2DSPECTRUM"
        np.testing.assert_array_equal(hdus["FLUX"].data, spectrum.flux)
        np.testing.assert_array_equal(hdus["ERR"].data, spectrum.err)
        np.testing.assert_array_equal(hdus["QUAL"].data, spectrum.qual)
        assert hdus["QUAL"].header["BITPIX"] == 32
        assert hdus["FLUX"].header["BITPIX"] == -64
        assert hdus["FLUX"].header["BUNIT"] == CALIBRATED_UNIT
        assert hdus["ERR"].header["HDUCLAS3"] == "RMSE"
        wavelengths = WCS(hdus["FLUX"].header).all_pix2world(np.arange(BINS), np.zeros(BINS), 0)[0] * 1e9
        np.testing.assert_allclose(wavelengths, spectrum.wavelength * correction.wavelengthFactor, rtol=1e-9, atol=0)
        assert hdus["FLUX"].verify_checksum() == 1


def test_a_second_write_replaces_the_file_and_leaves_no_partial_file(tmp_path: Path) -> None:
    # ARRANGE
    path = tmp_path / "SOXS_20260112T012345_STARE_ph3_2D.fits"
    write_rectified_spectrum(_spectrum(isCalibrated=False), _primary(), path, STEP_KMS, SLIT_STEP_ARCSEC)

    # ACT
    write_rectified_spectrum(_spectrum(isCalibrated=True), _primary(), path, STEP_KMS, SLIT_STEP_ARCSEC)

    # ASSERT
    with fits.open(path) as hdus:
        assert hdus["FLUX"].header["BUNIT"] == CALIBRATED_UNIT
    assert [entry.name for entry in tmp_path.glob("*.fits")] == [path.name]
    assert list(tmp_path.glob(".*.partial")) == []
