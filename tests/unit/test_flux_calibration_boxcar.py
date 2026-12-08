"""The FLUX_BOXCAR column of a flux-calibrated spectrum: the robust boxcar counts, calibrated like FLUX (DY-1339)."""

from __future__ import annotations

import numpy as np
import pytest

from soxspipe.commonutils.qual_bits import QUAL_NO_DATA
from tests.factories import merged_spectrum
from tests.factories.flux_calibration import calibrate_spectrum

pytestmark = pytest.mark.unit

FLUX = [20.0, 40.0]
VARIANCE = [16.0, 64.0]
BOXCAR = [30.0, 50.0]
# THE EXPOSURE TIME OF THE FACTORY IS 10 s AND ITS RESPONSE IS 7 AND 8
UNIT_RESPONSE_FACTORS = np.array([7e-17 / 10, 8e-17 / 10])


def test_flux_boxcar_is_the_boxcar_counts_calibrated_through_the_response_factors(tmp_path, log, monkeypatch) -> None:
    # ARRANGE
    spectrum = merged_spectrum([500.0, 600.0], FLUX, VARIANCE, boxcar=BOXCAR)

    # ACT
    table = calibrate_spectrum(tmp_path, log, monkeypatch, spectrum)

    # ASSERT
    np.testing.assert_allclose(table["FLUX_BOXCAR"], np.array(BOXCAR) * UNIT_RESPONSE_FACTORS, rtol=1e-14, atol=0)


@pytest.mark.parametrize(
    ("arm", "binning", "extinction"),
    [("NIR", 1, None), ("VIS", 1, np.array([1.5, 2.0])), ("VIS", 2, np.array([1.5, 2.0]))],
    ids=["nir", "vis-extinction", "vis-binned-extinction"],
)
def test_flux_boxcar_is_scaled_by_exactly_the_factors_of_the_flux(
    tmp_path, log, monkeypatch, arm, binning, extinction
) -> None:
    # ARRANGE
    spectrum = merged_spectrum([500.0, 600.0], FLUX, VARIANCE, boxcar=BOXCAR)

    # ACT
    table = calibrate_spectrum(tmp_path, log, monkeypatch, spectrum, arm=arm, binning=binning, extinction=extinction)

    # ASSERT: FLUX_BOXCAR / FLUX_BOXCAR_COUNTS AND FLUX / FLUX_COUNTS ARE THE SAME FACTOR AT EVERY WAVELENGTH
    boxcarFactor = np.asarray(table["FLUX_BOXCAR"]) / np.asarray(table["FLUX_BOXCAR_COUNTS"], dtype=float)
    fluxFactor = np.asarray(table["FLUX"]) / np.asarray(table["FLUX_COUNTS"], dtype=float)
    np.testing.assert_allclose(boxcarFactor, fluxFactor, rtol=1e-14, atol=0)


def test_the_boxcar_columns_follow_the_flux_columns_they_belong_to(tmp_path, log, monkeypatch) -> None:
    # ARRANGE
    spectrum = merged_spectrum([500.0, 600.0], FLUX, VARIANCE, [2.5, 2.5], boxcar=BOXCAR)

    # ACT
    table = calibrate_spectrum(tmp_path, log, monkeypatch, spectrum)

    # ASSERT: THE EXISTING COLUMNS KEEP THEIR ORDER AND EACH BOXCAR COLUMN SITS AFTER ITS OPTIMAL COUNTERPART
    assert list(table.columns) == [
        "WAVE",
        "FLUX",
        "ERR",
        "FLUX_BOXCAR",
        "FLUX_COUNTS",
        "ERR_COUNTS",
        "FLUX_BOXCAR_COUNTS",
        "SKY_COUNTS",
        "SNR",
    ]
    np.testing.assert_array_equal(table["FLUX_BOXCAR_COUNTS"], np.array(BOXCAR, dtype=np.float32))


def test_no_flux_boxcar_when_the_spectrum_has_no_boxcar_counts(tmp_path, log, monkeypatch) -> None:
    # ARRANGE: A SPECTRUM FROM AN EARLIER RELEASE, OR A NOD OR OFFSET STACK READ BACK FROM AN OLD FILE
    spectrum = merged_spectrum([500.0, 600.0], FLUX, VARIANCE)

    # ACT
    table = calibrate_spectrum(tmp_path, log, monkeypatch, spectrum)

    # ASSERT
    assert "FLUX_BOXCAR" not in table.columns
    assert "FLUX_BOXCAR_COUNTS" not in table.columns


def test_flux_boxcar_is_nan_outside_the_response_range_and_zero_in_a_no_data_bin(tmp_path, log, monkeypatch) -> None:
    # ARRANGE: THE RESPONSE COVERS 500 AND 600 NM ONLY. THE BIN AT 800 NM HAS NO DATA (QUAL BIT 1), THE ONE AT 700 NM
    # HAS
    spectrum = merged_spectrum(
        [500.0, 600.0, 700.0, 800.0],
        [20.0, 40.0, 30.0, 0.0],
        [16.0, 64.0, 25.0, 0.0],
        qual=[0, 0, 0, QUAL_NO_DATA],
        boxcar=[30.0, 50.0, 35.0, 0.0],
    )

    # ACT
    table = calibrate_spectrum(tmp_path, log, monkeypatch, spectrum, responseWave=[500.0, 600.0])

    # ASSERT
    assert np.isfinite(table["FLUX_BOXCAR"][:2]).all()
    assert np.isnan(table["FLUX_BOXCAR"][2])
    assert table["FLUX_BOXCAR"][3] == 0.0
