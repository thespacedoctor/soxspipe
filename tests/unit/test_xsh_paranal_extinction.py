"""Contracts for the Paranal extinction curve that X-Shooter flux calibration reads (DY-2673)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
import yaml
from astropy.io import fits

import soxspipe
from soxspipe.commonutils.toolkit import extinction_correction_factor

pytestmark = pytest.mark.unit

RESOURCES_DIR = Path(soxspipe.__file__).parent / "resources"
XSH_STATIC_DIR = RESOURCES_DIR / "static_calibrations" / "xsh"
PARANAL_FILE = "extinction_paranal.fits"
LASILLA_FILE = "extinction_lasilla.fits"
XSH_ARMS = ["UVB", "VIS", "NIR"]

# THE ESO ATMOS_EXT_UVB TABLE (ORIGFILE XS_GEXT_091001B_UVB.fits, SHIPPED BY ESO AS xsh_paranal_extinct_model_uvb.fits)
# AT THREE WAVELENGTHS, IN MAG/AIRMASS
ESO_PARANAL_CURVE_NM_MAG = [(400.0, 0.33314684), (500.0, 0.1564593), (700.0, 0.05752356)]
CURVE_TOLERANCE_MAG = 1e-3
# AN EXTINCTION OF m MAG/AIRMASS AT AIRMASS X DIMS A SPECTRUM BY A FACTOR 10**(POGSON_FACTOR * m * X)
POGSON_FACTOR = 0.4
# THE CURVE MUST REACH THE BLUE END OF THE UVB (300 nm) AND THE RED END OF THE VIS (ABOUT 1000 nm), IN ANGSTROM
MIN_COVERED_START_ANGSTROM = 3000
MIN_COVERED_END_ANGSTROM = 10990


def _arm_parameters(instrument: str) -> dict:
    return yaml.safe_load((RESOURCES_DIR / f"{instrument}_detector_parameters.yaml").read_text())


@pytest.mark.parametrize("arm", XSH_ARMS)
def test_xsh_arm_names_the_paranal_extinction_file(arm: str) -> None:
    # ARRANGE
    parameters = _arm_parameters("xsh")

    # ACT
    extinctionFile = parameters[arm]["extinction"]

    # ASSERT
    assert extinctionFile == PARANAL_FILE


@pytest.mark.parametrize("arm", ["VIS", "NIR"])
def test_soxs_arm_keeps_the_lasilla_extinction_file(arm: str) -> None:
    # ARRANGE
    parameters = _arm_parameters("soxs")

    # ACT
    extinctionFile = parameters[arm]["extinction"]

    # ASSERT
    assert extinctionFile == LASILLA_FILE


def test_paranal_extinction_file_has_the_layout_of_the_lasilla_file() -> None:
    # ARRANGE / ACT
    with fits.open(XSH_STATIC_DIR / PARANAL_FILE) as paranal, fits.open(XSH_STATIC_DIR / LASILLA_FILE) as lasilla:
        paranalLayout = [type(hdu).__name__ for hdu in paranal]
        lasillaLayout = [type(hdu).__name__ for hdu in lasilla]
        paranalColumns = [(column.name, column.format) for column in paranal[1].columns]
        lasillaColumns = [(column.name, column.format) for column in lasilla[1].columns]
        paranalPrimaryDtype = paranal[0].data.dtype
        lasillaPrimaryDtype = lasilla[0].data.dtype

    # ASSERT
    assert paranalLayout == lasillaLayout
    assert paranalColumns == lasillaColumns
    assert paranalPrimaryDtype == lasillaPrimaryDtype


def test_paranal_extinction_wavelengths_are_increasing_angstrom_covering_the_uvb_and_vis() -> None:
    # ARRANGE / ACT
    with fits.open(XSH_STATIC_DIR / PARANAL_FILE) as hdus:
        waveAngstrom = np.asarray(hdus[1].data["WAVE"], dtype=float)
        magPerAirmass = np.asarray(hdus[1].data["MAG_AIRMASS"], dtype=float)

    # ASSERT
    assert np.all(np.diff(waveAngstrom) > 0)
    assert waveAngstrom[0] <= MIN_COVERED_START_ANGSTROM
    assert waveAngstrom[-1] >= MIN_COVERED_END_ANGSTROM
    assert np.all(np.isfinite(magPerAirmass))
    assert np.all(magPerAirmass > 0)


def test_paranal_extinction_file_records_its_eso_source() -> None:
    # ARRANGE / ACT
    with fits.open(XSH_STATIC_DIR / PARANAL_FILE) as hdus:
        header = hdus[1].header
        history = " ".join(str(line) for line in header["HISTORY"])

    # ASSERT
    assert "LA_SILLA" in history
    assert "xsh_aerosol_par_interp_uvb.fits" in history
    assert header["HIERARCH ESO PRO CATG"] == "ATMOS_EXT_UVB"
    assert header["ORIGFILE"] == "XS_GEXT_091001B_UVB.fits"
    assert header["ARCFILE"] == "M.SHOOT.2019-04-04T09:50:26.620.fits"
    assert header["SRCMD5"] == "77071ceb0f6df740ab30e853bb8c2444"
    assert header["SRCCHKSM"] == "oADAq493oAA9o399"
    assert header["SRCDMD5"] == "127f77fd815204958285517e8b21a214"


@pytest.mark.parametrize(("waveNm", "magPerAirmass"), ESO_PARANAL_CURVE_NM_MAG)
@pytest.mark.parametrize("arm", XSH_ARMS)
def test_xsh_arm_extinction_correction_follows_the_paranal_curve(arm: str, waveNm: float, magPerAirmass: float) -> None:
    # ARRANGE
    airmass = 1.5
    extinctionFile = _arm_parameters("xsh")[arm]["extinction"]
    extinctionPath = XSH_STATIC_DIR / extinctionFile

    # ACT
    factor = extinction_correction_factor(np.array([waveNm]), str(extinctionPath), airmass)[0]

    # ASSERT
    assert np.log10(factor) / POGSON_FACTOR / airmass == pytest.approx(magPerAirmass, abs=CURVE_TOLERANCE_MAG)


def test_paranal_curve_differs_from_the_lasilla_curve_in_the_visible() -> None:
    # ARRANGE
    wave = np.array([500.0])
    paranalPath = str(XSH_STATIC_DIR / PARANAL_FILE)
    lasillaPath = str(XSH_STATIC_DIR / LASILLA_FILE)

    # ACT
    paranalFactor = extinction_correction_factor(wave, paranalPath, 1.0)[0]
    lasillaFactor = extinction_correction_factor(wave, lasillaPath, 1.0)[0]

    # ASSERT
    assert paranalFactor > lasillaFactor
