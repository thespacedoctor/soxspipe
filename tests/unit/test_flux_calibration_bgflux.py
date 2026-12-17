"""The BGFLUX column of a flux-calibrated stare spectrum: the subtracted sky, calibrated like FLUX (DY-2351)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.background_flux import APERTURE_WIDTH_QC_NAME
from soxspipe.commonutils.qual_bits import QUAL_NO_DATA
from tests.factories import merged_spectrum, qc_row
from tests.factories.flux_calibration import calibrate_spectrum

pytestmark = pytest.mark.unit

FLUX = [20.0, 40.0]
VARIANCE = [16.0, 64.0]
FLAT_SKY = [2.5, 2.5]
APERTURE_WIDTH = 12
# THE EXPOSURE TIME OF THE FACTORY IS 10 s AND ITS RESPONSE IS 7 AND 8
UNIT_RESPONSE_FACTORS = np.array([7e-17 / 10, 8e-17 / 10])


def _aperture_qc(width: object = APERTURE_WIDTH) -> pd.DataFrame:
    return qc_row(
        recipeName="soxs-stare", name=APERTURE_WIDTH_QC_NAME, value=width, unit="px", comment="aperture width"
    )


def test_bgflux_of_a_flat_sky_is_the_sky_times_the_aperture_width_calibrated_like_the_flux(
    tmp_path, log, monkeypatch
) -> None:
    # ARRANGE
    spectrum = merged_spectrum([500.0, 600.0], FLUX, VARIANCE, FLAT_SKY)

    # ACT
    table = calibrate_spectrum(tmp_path, log, monkeypatch, spectrum, qc=_aperture_qc())

    # ASSERT: 2.5 e- PER PIXEL OVER 12 PIXELS IS 30 e-, PASSED THROUGH THE RESPONSE FACTORS OF THE FLUX
    np.testing.assert_allclose(table["BGFLUX"], 30.0 * UNIT_RESPONSE_FACTORS, rtol=1e-14, atol=0)


def test_bgflux_counts_is_the_sky_times_the_aperture_width_with_no_binning_or_calibration(
    tmp_path, log, monkeypatch
) -> None:
    # ARRANGE: A BINNED VIS SPECTRUM WITH EXTINCTION, SO ANY DIVISION BY THE BINNING OR ANY FACTOR WOULD SHOW
    spectrum = merged_spectrum([500.0, 600.0], FLUX, VARIANCE, [2.5, 4.0])

    # ACT
    table = calibrate_spectrum(
        tmp_path, log, monkeypatch, spectrum, arm="VIS", binning=2, extinction=np.array([1.5, 2.0]), qc=_aperture_qc()
    )

    # ASSERT: 2.5 AND 4.0 e- PER PIXEL OVER 12 PIXELS, ON THE BASIS OF FLUX_COUNTS
    np.testing.assert_allclose(table["BGFLUX_COUNTS"], [30.0, 48.0], rtol=1e-14, atol=0)


def test_bgflux_counts_of_a_bin_with_no_data_is_zero(tmp_path, log, monkeypatch) -> None:
    # ARRANGE
    spectrum = merged_spectrum(
        [500.0, 600.0, 700.0], [20.0, 40.0, 0.0], [16.0, 64.0, 0.0], [2.5, 2.5, 2.5], qual=[0, 0, QUAL_NO_DATA]
    )

    # ACT
    table = calibrate_spectrum(tmp_path, log, monkeypatch, spectrum, responseWave=[500.0, 600.0], qc=_aperture_qc())

    # ASSERT
    assert list(table["BGFLUX_COUNTS"]) == [30.0, 30.0, 0.0]


def test_bgflux_counts_is_finite_where_the_response_does_not_reach(tmp_path, log, monkeypatch) -> None:
    # ARRANGE: THE RESPONSE CURVE COVERS 500 AND 600 NM ONLY, SO BGFLUX IS NAN AT 700 NM
    spectrum = merged_spectrum([500.0, 700.0], FLUX, VARIANCE, FLAT_SKY)

    # ACT
    table = calibrate_spectrum(tmp_path, log, monkeypatch, spectrum, qc=_aperture_qc())

    # ASSERT
    assert np.isnan(table["BGFLUX"][1])
    assert table["BGFLUX_COUNTS"][1] == 30.0


@pytest.mark.parametrize("hasSkyModel", [False, True], ids=["no-aperture-width", "aperture-width"])
def test_bgflux_counts_exists_exactly_when_bgflux_does(tmp_path, log, monkeypatch, hasSkyModel) -> None:
    # ARRANGE
    spectrum = merged_spectrum([500.0, 600.0], FLUX, VARIANCE, FLAT_SKY)

    # ACT
    table = calibrate_spectrum(tmp_path, log, monkeypatch, spectrum, qc=_aperture_qc() if hasSkyModel else None)

    # ASSERT
    assert ("BGFLUX_COUNTS" in table.columns) == ("BGFLUX" in table.columns) == hasSkyModel


def test_bgflux_sits_between_err_and_the_count_columns_and_its_counts_come_last(tmp_path, log, monkeypatch) -> None:
    # ARRANGE
    spectrum = merged_spectrum([500.0, 600.0], FLUX, VARIANCE, FLAT_SKY)

    # ACT
    table = calibrate_spectrum(tmp_path, log, monkeypatch, spectrum, qc=_aperture_qc())

    # ASSERT
    assert list(table.columns) == [
        "WAVE",
        "FLUX",
        "ERR",
        "BGFLUX",
        "FLUX_COUNTS",
        "ERR_COUNTS",
        "SKY_COUNTS",
        "SNR",
        "BGFLUX_COUNTS",
    ]


def test_bgflux_counts_comes_after_the_boxcar_columns(tmp_path, log, monkeypatch) -> None:
    # ARRANGE
    spectrum = merged_spectrum([500.0, 600.0], FLUX, VARIANCE, FLAT_SKY, boxcar=[19.0, 41.0])

    # ACT
    table = calibrate_spectrum(tmp_path, log, monkeypatch, spectrum, qc=_aperture_qc())

    # ASSERT
    assert list(table.columns)[-3:] == ["FLUX_BOXCAR", "FLUX_BOXCAR_COUNTS", "BGFLUX_COUNTS"]


@pytest.mark.parametrize(
    ("arm", "binning", "extinction"),
    [("NIR", 1, None), ("VIS", 1, np.array([1.5, 2.0])), ("VIS", 2, np.array([1.5, 2.0]))],
    ids=["nir", "vis-extinction", "vis-binned-extinction"],
)
def test_bgflux_is_scaled_by_exactly_the_factors_of_the_flux(
    tmp_path, log, monkeypatch, arm, binning, extinction
) -> None:
    # ARRANGE
    spectrum = merged_spectrum([500.0, 600.0], FLUX, VARIANCE, [2.5, 4.0])

    # ACT
    table = calibrate_spectrum(
        tmp_path, log, monkeypatch, spectrum, arm=arm, binning=binning, extinction=extinction, qc=_aperture_qc()
    )

    # ASSERT: BGFLUX / (SKY * WIDTH) AND FLUX / FLUX_COUNTS ARE THE SAME FACTOR AT EVERY WAVELENGTH
    skyCounts = np.asarray(table["SKY_COUNTS"], dtype=float) * APERTURE_WIDTH
    bgFactor = np.asarray(table["BGFLUX"]) / skyCounts
    fluxFactor = np.asarray(table["FLUX"]) / np.asarray(table["FLUX_COUNTS"], dtype=float)
    np.testing.assert_allclose(bgFactor, fluxFactor, rtol=1e-14, atol=0)


def test_bgflux_is_nan_where_the_flux_is_outside_the_response_range(tmp_path, log, monkeypatch) -> None:
    # ARRANGE: THE RESPONSE CURVE COVERS 500 AND 600 NM ONLY
    spectrum = merged_spectrum([500.0, 700.0], FLUX, VARIANCE, FLAT_SKY)

    # ACT
    table = calibrate_spectrum(tmp_path, log, monkeypatch, spectrum, qc=_aperture_qc())

    # ASSERT
    assert np.isfinite(table["BGFLUX"][0])
    assert np.isnan(table["BGFLUX"][1])
    assert np.isnan(table["FLUX"][1])


def test_no_bgflux_when_the_spectrum_has_no_sky_model(tmp_path, log, monkeypatch) -> None:
    # ARRANGE: A NOD OR OFFSET SPECTRUM HAS NO SKY_COUNTS EVEN IF THE QC TABLE HOLDS AN APERTURE WIDTH
    spectrum = merged_spectrum([500.0, 600.0], FLUX, VARIANCE, asTable=True)

    # ACT
    table = calibrate_spectrum(tmp_path, log, monkeypatch, spectrum, qc=_aperture_qc())

    # ASSERT
    assert "BGFLUX" not in table.columns
    assert "BGFLUX_COUNTS" not in table.columns


def test_no_bgflux_when_the_extraction_subtracted_no_sky_model(tmp_path, log, monkeypatch) -> None:
    # ARRANGE: THE EXTRACTION RECORDS NO APERTURE WIDTH WHEN IT HAD NO SKY MODEL
    spectrum = merged_spectrum([500.0, 600.0], FLUX, VARIANCE, [0.0, 0.0])

    # ACT
    table = calibrate_spectrum(tmp_path, log, monkeypatch, spectrum)

    # ASSERT
    assert "BGFLUX" not in table.columns
    assert "BGFLUX_COUNTS" not in table.columns


def test_an_xshooter_spectrum_keeps_its_columns_and_gets_no_bgflux(tmp_path, log, monkeypatch) -> None:
    # ARRANGE
    spectrum = merged_spectrum([500.0, 600.0], FLUX, VARIANCE, FLAT_SKY, hasVarianceColumn=True)

    # ACT
    table = calibrate_spectrum(tmp_path, log, monkeypatch, spectrum, settings={"instrument": "xsh"}, qc=_aperture_qc())

    # ASSERT
    assert "BGFLUX" not in table.columns
    assert "BGFLUX_COUNTS" not in table.columns


def test_bgflux_of_a_bin_with_no_data_outside_the_response_range_is_zero_not_nan(tmp_path, log, monkeypatch) -> None:
    # ARRANGE: THE RESPONSE COVERS 500 AND 600 NM ONLY, AND THE BIN AT 700 NM HAS NO DATA (QUAL_NO_DATA, DY-2352)
    spectrum = merged_spectrum(
        [500.0, 600.0, 700.0], [20.0, 40.0, 0.0], [16.0, 64.0, 0.0], [2.5, 2.5, 0.0], qual=[0, 0, QUAL_NO_DATA]
    )

    # ACT
    table = calibrate_spectrum(tmp_path, log, monkeypatch, spectrum, responseWave=[500.0, 600.0], qc=_aperture_qc())

    # ASSERT
    assert table["BGFLUX"][2] == 0.0
    assert np.isfinite(np.asarray(table["BGFLUX"][:2])).all()
