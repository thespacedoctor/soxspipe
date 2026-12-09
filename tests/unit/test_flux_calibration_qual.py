"""The flux calibration carries QUAL and leaves out the bins with ``QUAL_NO_DATA`` (DY-2352).

A bin with ``QUAL_NO_DATA`` has no data: its flux and error are 0. The calibration keeps them 0, even where its factors
are NaN.
"""

from __future__ import annotations

import numpy as np
import pytest

from soxspipe.commonutils.qual_bits import QUAL_MASKED_PIXEL, QUAL_NO_DATA, QUAL_SLIT_EDGE
from tests.factories import merged_spectrum
from tests.factories.flux_calibration import EXPOSURE_TIME, calibrate_spectrum

pytestmark = pytest.mark.unit


# THE RESPONSE CURVE COVERS 500 AND 600 NM ONLY, SO A BIN AT 700 NM HAS A NAN RESPONSE FACTOR
WAVES = [500.0, 600.0, 700.0]
RESPONSE_RANGE = [500.0, 600.0]
FLUX = [20.0, 40.0, 0.0]
VARIANCE = [16.0, 64.0, 0.0]
SKY = [3.0, 5.0, 0.0]


def _calibrate(tmp_path, log, monkeypatch, qual, flux=FLUX, waves=WAVES):
    spectrum = merged_spectrum(waves, flux, VARIANCE[: len(waves)], SKY[: len(waves)], qual=qual)
    return calibrate_spectrum(tmp_path, log, monkeypatch, spectrum, responseWave=RESPONSE_RANGE)


def test_the_calibrated_table_carries_the_qual_column_after_the_snr(tmp_path, log, monkeypatch):
    # ARRANGE
    spectrum = merged_spectrum([500.0, 600.0], [20.0, 40.0], [16.0, 64.0], [3.0, 5.0], qual=[0, QUAL_MASKED_PIXEL])

    # ACT
    table = calibrate_spectrum(tmp_path, log, monkeypatch, spectrum)

    # ASSERT
    assert list(table.columns)[-2:] == ["SNR", "QUAL"]
    assert list(table["QUAL"]) == [0, QUAL_MASKED_PIXEL]
    assert np.issubdtype(np.asarray(table["QUAL"]).dtype, np.integer)


def test_a_spectrum_without_a_qual_column_gets_none_from_the_calibration(tmp_path, log, monkeypatch):
    # ARRANGE: AN X-SHOOTER SPECTRUM, OR A FILE FROM BEFORE DY-2352
    spectrum = merged_spectrum([500.0, 600.0], [20.0, 40.0], [16.0, 64.0], [3.0, 5.0])

    # ACT
    table = calibrate_spectrum(tmp_path, log, monkeypatch, spectrum)

    # ASSERT
    assert "QUAL" not in table.columns


def test_a_bin_with_no_data_bit_outside_the_response_range_keeps_flux_and_error_zero_not_nan(
    tmp_path, log, monkeypatch
):
    # ARRANGE: THE BIN AT 700 NM HAS NO DATA AND NO RESPONSE FACTOR
    # ACT
    table = _calibrate(tmp_path, log, monkeypatch, qual=[0, 0, QUAL_NO_DATA])

    # ASSERT
    assert table["FLUX"][2] == 0.0
    assert table["ERR"][2] == 0.0
    assert table["QUAL"][2] == QUAL_NO_DATA
    assert np.isfinite(np.asarray(table["FLUX"][:2])).all()


def test_a_bin_with_data_outside_the_response_range_is_still_nan(tmp_path, log, monkeypatch):
    # ARRANGE: ONLY QUAL_NO_DATA LEAVES A BIN OUT. THIS BIN HAS DATA BUT NO RESPONSE FACTOR
    # ACT
    table = _calibrate(tmp_path, log, monkeypatch, qual=[0, 0, 0], flux=[20.0, 40.0, 30.0])

    # ASSERT
    assert np.isnan(table["FLUX"][2])
    assert np.isnan(table["ERR"][2])


def test_the_bits_other_than_no_data_bit_do_not_stop_a_bin_from_being_calibrated(tmp_path, log, monkeypatch):
    # ARRANGE
    # ACT
    table = _calibrate(tmp_path, log, monkeypatch, qual=[QUAL_MASKED_PIXEL, QUAL_SLIT_EDGE, QUAL_NO_DATA])

    # ASSERT
    # THE RESPONSE OF THIS CURVE IS FLAT AT 7
    np.testing.assert_allclose(table["FLUX"][:2], [20 / EXPOSURE_TIME * 7e-17, 40 / EXPOSURE_TIME * 7e-17], rtol=1e-14)
    assert list(table["QUAL"]) == [QUAL_MASKED_PIXEL, QUAL_SLIT_EDGE, QUAL_NO_DATA]


def test_a_bin_with_no_data_bit_and_other_bits_is_left_out_too(tmp_path, log, monkeypatch):
    # ARRANGE
    # ACT
    table = _calibrate(tmp_path, log, monkeypatch, qual=[0, 0, QUAL_NO_DATA | QUAL_MASKED_PIXEL])

    # ASSERT
    assert table["FLUX"][2] == 0.0
    assert table["ERR"][2] == 0.0
