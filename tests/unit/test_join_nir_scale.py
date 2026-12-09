"""The NIR scale factor is the clipped-median ratio of the UV-VIS flux to the NIR flux in the overlap windows (DY-2368).

Bins with any ``QUAL`` bit, bins in a telluric region and bins with no finite flux are left out. The two arms sit on
their own grids, so the ratio is one of two medians and not a ratio of bins.
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pandas as pd
import pytest
import scipy.stats

from soxspipe.commonutils.join_settings import join_settings
from soxspipe.commonutils.join_spectra import JoinError, arm_spectrum, measure_nir_scale, nir_scale
from soxspipe.commonutils.qual_bits import QUAL_MASKED_PIXEL, QUAL_NO_DATA, QUAL_SLIT_EDGE
from tests.factories.join_spectra import (
    NIR_STEP_KMS,
    VIS_STEP_KMS,
    calibrated_arm_spectrum,
    shipped_join_settings,
)

pytestmark = pytest.mark.unit

STACK_REJECTED = 8
# 1 / PHI^-1(3/4), THE MAD-TO-SIGMA FACTOR OF A NORMAL DISTRIBUTION, AS ASTROPY'S mad_std USES IT
MAD_TO_SIGMA = 1.0 / scipy.stats.norm.ppf(0.75)


@pytest.fixture(name="joinSettings")
def _join_settings():
    return shipped_join_settings()


def _scale(vis: pd.DataFrame, nir: pd.DataFrame, settings: join_settings) -> nir_scale:
    visArm = arm_spectrum(vis, "VIS", VIS_STEP_KMS, 1800.0)
    nirArm = arm_spectrum(nir, "NIR", NIR_STEP_KMS, 900.0)
    return measure_nir_scale(visArm, nirArm, settings)


def _vis(flux=100.0):
    return calibrated_arm_spectrum(700.0, 900.0, VIS_STEP_KMS, flux)


def _nir(flux=50.0):
    return calibrated_arm_spectrum(780.0, 1000.0, NIR_STEP_KMS, flux)


def _wave_in(wave, windows):
    return np.any([(wave >= lower) & (wave <= upper) for lower, upper in windows], axis=0)


def _in_windows(spectrum, windows):
    return _wave_in(spectrum["WAVE"].to_numpy(), windows)


def test_the_scale_is_the_vis_median_over_the_nir_median_when_the_arms_are_flat(joinSettings) -> None:
    # ARRANGE
    vis, nir = _vis(100.0), _nir(50.0)

    # ACT
    scale = _scale(vis, nir, joinSettings)

    # ASSERT
    assert scale.value == pytest.approx(2.0)


def test_flux_outside_the_windows_does_not_change_the_scale(joinSettings) -> None:
    # ARRANGE: THE UV-VIS FLUX IS 5000 BELOW 790 NM, AND THE NIR FLUX IS 1 ABOVE 860 NM
    vis = _vis(lambda wave: np.where(wave < 790, 5000.0, 100.0))
    nir = _nir(lambda wave: np.where(wave > 860, 1.0, 50.0))

    # ACT
    scale = _scale(vis, nir, joinSettings)

    # ASSERT
    assert scale.value == pytest.approx(2.0)


def test_one_window_measures_the_scale_over_that_window_only(joinSettings) -> None:
    # ARRANGE: THE RATIO IS 2 IN 836-846 NM AND 4 ELSEWHERE IN THE OVERLAP
    oneWindow = replace(joinSettings, scaleWindowsNm=((836.0, 846.0),))
    vis = _vis(100.0)
    nir = _nir(lambda wave: np.where((wave >= 836) & (wave <= 846), 50.0, 25.0))

    # ACT
    scale = _scale(vis, nir, oneWindow)

    # ASSERT
    assert scale.value == pytest.approx(2.0)
    assert scale.visBinCount == int(_in_windows(vis, oneWindow.scaleWindowsNm).sum())
    assert scale.nirBinCount == int(_in_windows(nir, oneWindow.scaleWindowsNm).sum())


def test_two_windows_measure_the_scale_over_the_bins_of_both(joinSettings) -> None:
    # ARRANGE: THE RATIO IS 2 IN BOTH WINDOWS AND 4 ELSEWHERE IN THE OVERLAP
    windows = ((806.0, 810.0), (836.0, 846.0))
    twoWindows = replace(joinSettings, scaleWindowsNm=windows)
    vis = _vis(100.0)
    nir = _nir(lambda wave: np.where(_wave_in(wave, windows), 50.0, 25.0))

    # ACT
    scale = _scale(vis, nir, twoWindows)

    # ASSERT
    assert scale.value == pytest.approx(2.0)
    for spectrum, count in ((vis, scale.visBinCount), (nir, scale.nirBinCount)):
        perWindow = [int(_in_windows(spectrum, (window,)).sum()) for window in windows]
        assert min(perWindow) > 0
        assert count == sum(perWindow)


@pytest.mark.parametrize("bit", [QUAL_NO_DATA, QUAL_MASKED_PIXEL, QUAL_SLIT_EDGE, STACK_REJECTED])
def test_a_bin_with_any_qual_bit_is_left_out_of_the_scale(joinSettings, bit: int) -> None:
    # ARRANGE: HALF THE UV-VIS BINS IN THE WINDOWS CARRY THE BIT AND A FLUX OF 0 (QUAL_NO_DATA IS FLUX 0) OR 1000
    vis, nir = _vis(100.0), _nir(50.0)
    flagged = np.flatnonzero(_in_windows(vis, joinSettings.scaleWindowsNm))[::2]
    vis.loc[flagged, "QUAL"] = bit
    vis.loc[flagged, "FLUX"] = 0.0 if bit == QUAL_NO_DATA else 1000.0

    # ACT
    scale = _scale(vis, nir, joinSettings)

    # ASSERT
    assert scale.value == pytest.approx(2.0)


def test_a_bin_in_a_telluric_region_is_left_out_of_both_arms(joinSettings) -> None:
    # ARRANGE: THE WINDOW HOLDS A TELLURIC REGION THAT TAKES MOST OF ITS BINS, AND BOTH ARMS ARE ABSORBED IN IT
    wideSettings = replace(joinSettings, scaleWindowsNm=((795.0, 850.0),), telluricRegionsNm=((800.0, 845.0),))
    vis = _vis(lambda wave: np.where((wave >= 800) & (wave <= 845), 10.0, 100.0))
    nir = _nir(lambda wave: np.where((wave >= 800) & (wave <= 845), 1000.0, 50.0))

    # ACT
    scale = _scale(vis, nir, wideSettings)

    # ASSERT
    assert scale.value == pytest.approx(2.0)


def test_a_bin_with_no_finite_flux_is_left_out_of_the_scale(joinSettings) -> None:
    # ARRANGE: THE FLUX CALIBRATION GIVES NAN OUTSIDE THE RESPONSE RANGE
    vis, nir = _vis(100.0), _nir(50.0)
    nir.loc[np.flatnonzero(_in_windows(nir, joinSettings.scaleWindowsNm))[::2], "FLUX"] = np.nan

    # ACT
    scale = _scale(vis, nir, joinSettings)

    # ASSERT
    assert scale.value == pytest.approx(2.0)


def test_the_clip_removes_a_large_fraction_of_outliers_that_would_move_the_median(joinSettings) -> None:
    # ARRANGE: 40 % OF THE UV-VIS BINS IN THE WINDOWS READ 200, THE REST SPREAD OVER 100 +- 1
    vis, nir = _vis(100.0), _nir(50.0)
    inWindows = np.flatnonzero(_in_windows(vis, joinSettings.scaleWindowsNm))
    vis.loc[inWindows, "FLUX"] = 100.0 + ((np.arange(inWindows.size) % 7) - 3) / 3.0
    vis.loc[inWindows[: int(0.4 * inWindows.size)], "FLUX"] = 200.0

    # ACT
    scale = _scale(vis, nir, joinSettings)

    # ASSERT
    assert scale.value == pytest.approx(2.0, abs=0.006)


def test_flux_with_no_spread_keeps_every_bin_instead_of_clipping_to_the_median(joinSettings) -> None:
    # ARRANGE: MORE THAN HALF THE UV-VIS BINS IN THE WINDOWS READ 100, SO THE MAD IS 0, AND THE REST READ 120
    vis, nir = _vis(100.0), _nir(50.0)
    inWindows = np.flatnonzero(_in_windows(vis, joinSettings.scaleWindowsNm))
    vis.loc[inWindows[int(0.55 * inWindows.size) :], "FLUX"] = 120.0

    # ACT
    scale = _scale(vis, nir, joinSettings)

    # ASSERT
    assert scale.visBinCount == inWindows.size


def test_zero_clip_iterations_leave_the_flux_unclipped(joinSettings) -> None:
    # ARRANGE: THE SAME OUTLIERS AS THE CLIP TEST, WITH THE CLIP SWITCHED OFF
    vis, nir = _vis(100.0), _nir(50.0)
    inWindows = np.flatnonzero(_in_windows(vis, joinSettings.scaleWindowsNm))
    vis.loc[inWindows, "FLUX"] = 100.0 + ((np.arange(inWindows.size) % 7) - 3) / 3.0
    vis.loc[inWindows[: int(0.4 * inWindows.size)], "FLUX"] = 200.0
    unclipped = np.median(vis["FLUX"].to_numpy()[inWindows]) / 50.0

    # ACT
    scale = _scale(vis, nir, replace(joinSettings, clipIterations=0))

    # ASSERT
    assert scale.value == pytest.approx(unclipped)


def test_the_scale_refuses_arms_that_are_not_a_vis_arm_then_a_nir_arm(joinSettings) -> None:
    # ARRANGE: THE ARMS ARE GIVEN THE WRONG WAY ROUND
    visArm = arm_spectrum(_vis(), "NIR", VIS_STEP_KMS, 1800.0)
    nirArm = arm_spectrum(_nir(), "VIS", NIR_STEP_KMS, 900.0)

    # ACT / ASSERT
    with pytest.raises(JoinError, match="VIS"):
        measure_nir_scale(visArm, nirArm, joinSettings)


def test_the_scale_error_is_zero_for_flat_arms(joinSettings) -> None:
    # ARRANGE / ACT
    scale = _scale(_vis(100.0), _nir(50.0), joinSettings)

    # ASSERT
    assert scale.error == 0.0


def test_the_scale_error_propagates_the_mad_standard_error_of_each_median(joinSettings) -> None:
    # ARRANGE: THE UV-VIS FLUX ALTERNATES BETWEEN 99 AND 101 FROM BIN TO BIN, WITH NO CLIPPED BIN
    vis, nir = _vis(100.0), _nir(50.0)
    inWindows = np.flatnonzero(_in_windows(vis, joinSettings.scaleWindowsNm))
    vis.loc[inWindows, "FLUX"] = 100.0 + np.where(np.arange(inWindows.size) % 2 == 0, -1.0, 1.0)
    values = vis["FLUX"].to_numpy()[inWindows]
    median = np.median(values)
    standardError = MAD_TO_SIGMA * np.median(np.abs(values - median)) / np.sqrt(values.size)

    # ACT
    scale = _scale(vis, nir, joinSettings)

    # ASSERT
    assert scale.value == pytest.approx(median / 50.0)
    assert scale.error == pytest.approx(scale.value * standardError / median)


def test_the_scale_reports_how_many_bins_each_arm_gave(joinSettings) -> None:
    # ARRANGE
    vis, nir = _vis(), _nir()

    # ACT
    scale = _scale(vis, nir, joinSettings)

    # ASSERT
    assert scale.visBinCount == int(_in_windows(vis, joinSettings.scaleWindowsNm).sum())
    assert scale.nirBinCount == int(_in_windows(nir, joinSettings.scaleWindowsNm).sum())


def test_an_arm_with_too_few_bins_in_the_windows_fails_the_join(joinSettings) -> None:
    # ARRANGE: THE NIR ARM STARTS AT 840 NM, WHICH LEAVES A FEW BINS OF THE SECOND WINDOW
    vis = _vis()
    nir = calibrated_arm_spectrum(849.9, 1000.0, NIR_STEP_KMS, 50.0)
    strict = replace(joinSettings, minBins=50)

    # ACT / ASSERT
    with pytest.raises(JoinError, match="NIR"):
        _scale(vis, nir, strict)


def test_a_median_flux_that_is_not_positive_fails_the_join(joinSettings) -> None:
    # ARRANGE
    nir = _nir(-5.0)

    # ACT / ASSERT
    with pytest.raises(JoinError, match="positive"):
        _scale(_vis(), nir, joinSettings)


def test_the_scale_does_not_change_the_input_spectra(joinSettings) -> None:
    # ARRANGE
    vis, nir = _vis(), _nir()
    visBefore, nirBefore = vis.copy(), nir.copy()

    # ACT
    _scale(vis, nir, joinSettings)

    # ASSERT
    assert vis.equals(visBefore)
    assert nir.equals(nirBefore)
