"""The real-data stare gate reads the order joins of a rectified 2D spectrum from its FITS files (DY-2654)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from tests.real_data.join_trace import CHECKED, read_join_traces

pytestmark = pytest.mark.integration

SLIT_ROWS = 21
SLIT_STEP_ARCSEC = 0.329
COLUMNS = 2000
WAVE_START_NM = 500.0
WAVE_STEP_NM = 0.05
OBJECT_SIGMA_ARCSEC = 0.6


def _write_2d(path: Path, objectCentre: float) -> None:
    slit = (np.arange(SLIT_ROWS) - SLIT_ROWS // 2) * SLIT_STEP_ARCSEC
    flux = np.repeat(
        (100.0 * np.exp(-0.5 * ((slit - objectCentre) / OBJECT_SIGMA_ARCSEC) ** 2))[:, None], COLUMNS, axis=1
    )
    fluxHdu = fits.ImageHDU(flux, name="FLUX")
    for key, value in {
        "CTYPE1": "AWAV",
        "CRVAL1": WAVE_START_NM,
        "CDELT1": WAVE_STEP_NM,
        "CRPIX1": 1.0,
        "CTYPE2": "SLIT",
        "CRVAL2": 0.0,
        "CDELT2": SLIT_STEP_ARCSEC,
        "CRPIX2": SLIT_ROWS // 2 + 1.0,
    }.items():
        fluxHdu.header[key] = value
    qualHdu = fits.ImageHDU(np.zeros(flux.shape, dtype=np.int32), name="QUAL")
    fits.HDUList([fits.PrimaryHDU(), fluxHdu, qualHdu]).writeto(path)


def _write_extracted_orders(path: Path) -> None:
    # THE TABLE IS NOT SORTED BY WAVELENGTH, AS THE RECIPE WRITES IT ORDER BY ORDER
    orders = np.array([2, 2, 3, 3])
    wave = np.array([548.0, 600.0, 500.0, 552.0])
    table = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="order", format="J", array=orders),
            fits.Column(name="wavelengthMean", format="D", array=wave),
        ]
    )
    fits.HDUList([fits.PrimaryHDU(), table]).writeto(path)


def test_reads_the_join_from_the_2d_and_extracted_orders_files(tmp_path: Path) -> None:
    # ARRANGE
    twoDPath = tmp_path / "STEM_2D.fits"
    extractedPath = tmp_path / "STEM_EXTRACTED_ORDERS.fits"
    _write_2d(twoDPath, objectCentre=0.3)
    _write_extracted_orders(extractedPath)

    # ACT
    joins = read_join_traces(twoDPath, extractedPath)

    # ASSERT
    assert [join.label for join in joins] == ["3-2@550.0"]
    assert joins[0].bluePeak == pytest.approx(0.3, abs=0.05)
    assert joins[0].offset == pytest.approx(0.0, abs=0.01)
    assert joins[0].status == CHECKED
