"""The joined spectrum cuts the arms at a NIR bin edge, scales the NIR flux and sets ``EXPOSURE`` (DY-2368).

Each arm keeps its own log-wavelength grid. The spectra are built like the output of the flux calibration (plain
columns, ``QUAL`` as an integer), on the real grids of the two arms.
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from soxspipe.commonutils.join_spectra import JoinError, arm_spectrum, join_spectra
from soxspipe.commonutils.log_wavelength_grid import SPEED_OF_LIGHT_KMS, grid_wavelength, snap_to_edge_index
from soxspipe.commonutils.phase3 import FLUXCAL_UNCALIBRATED
from soxspipe.commonutils.qual_bits import QUAL_MASKED_PIXEL, QUAL_NO_DATA
from tests.factories.join_spectra import (
    BACKGROUND_COUNTS,
    BOXCAR_FRACTION,
    NIR_STEP_KMS,
    VIS_STEP_KMS,
    calibrated_arm_spectrum,
    shipped_join_settings,
)

pytestmark = pytest.mark.unit

VIS_EXPOSURE_S = 1800.0
NIR_EXPOSURE_S = 900.0


@pytest.fixture(name="joinSettings")
def _join_settings():
    return shipped_join_settings()


def _vis_arm(
    visFlux: float = 100.0,
    hasBackground: bool = False,
    exposure: float = VIS_EXPOSURE_S,
    hasBoxcar: bool = False,
    hasBackgroundCounts: bool = False,
    **kwargs: str,
) -> arm_spectrum:
    spectrum = calibrated_arm_spectrum(
        700.0,
        900.0,
        VIS_STEP_KMS,
        visFlux,
        hasBackground=hasBackground,
        hasBoxcar=hasBoxcar,
        hasBackgroundCounts=hasBackgroundCounts,
    )
    return arm_spectrum(spectrum, "VIS", VIS_STEP_KMS, exposure, **kwargs)


def _nir_arm(
    nirFlux: float = 50.0,
    hasBackground: bool = False,
    exposure: float = NIR_EXPOSURE_S,
    hasBoxcar: bool = False,
    hasBackgroundCounts: bool = False,
    **kwargs: str,
) -> arm_spectrum:
    spectrum = calibrated_arm_spectrum(
        780.0,
        1000.0,
        NIR_STEP_KMS,
        nirFlux,
        hasBackground=hasBackground,
        hasBoxcar=hasBoxcar,
        hasBackgroundCounts=hasBackgroundCounts,
    )
    return arm_spectrum(spectrum, "NIR", NIR_STEP_KMS, exposure, **kwargs)


def test_the_cut_sits_on_a_nir_bin_edge_within_half_a_bin_of_the_setting(joinSettings) -> None:
    # ARRANGE
    vis, nir = _vis_arm(), _nir_arm()

    # ACT
    joined = join_spectra(vis, nir, joinSettings)

    # ASSERT: AN EDGE IS AN INTEGER NUMBER OF STEPS FROM THE GRID ORIGIN, PLUS A HALF
    edgePosition = np.log(joined.cutWavelengthNm / 1000.0) / (NIR_STEP_KMS / SPEED_OF_LIGHT_KMS) + 0.5
    assert edgePosition == pytest.approx(round(edgePosition), abs=1e-9)
    halfBinNm = joinSettings.joinWavelengthNm * 0.5 * NIR_STEP_KMS / SPEED_OF_LIGHT_KMS
    assert abs(joined.cutWavelengthNm - joinSettings.joinWavelengthNm) <= halfBinNm * (1 + 1e-9)


def test_a_different_join_wavelength_moves_the_cut(joinSettings) -> None:
    # ARRANGE
    vis, nir = _vis_arm(), _nir_arm()

    # ACT
    joined = join_spectra(vis, nir, replace(joinSettings, joinWavelengthNm=840.0))

    # ASSERT
    assert abs(joined.cutWavelengthNm - 840.0) < 0.1


def test_the_scale_is_the_same_wherever_the_cut_is_inside_a_scale_window(joinSettings) -> None:
    # ARRANGE: THE SHIPPED UPPER WINDOW CONTAINS THE SHIPPED CUT
    vis, nir = _vis_arm(visFlux=100.0), _nir_arm(nirFlux=80.0)
    upperLow, upperHigh = joinSettings.scaleWindowsNm[-1]
    assert upperLow < joinSettings.joinWavelengthNm < upperHigh

    # ACT
    atShippedCut = join_spectra(vis, nir, joinSettings)
    belowWindow = join_spectra(vis, nir, replace(joinSettings, joinWavelengthNm=upperLow - 5.0))

    # ASSERT
    assert atShippedCut.scale.value == pytest.approx(belowWindow.scale.value, rel=0, abs=0)
    assert atShippedCut.scale.nirBinCount == belowWindow.scale.nirBinCount


def test_the_joined_wavelengths_are_the_vis_bins_below_the_cut_then_the_nir_bins_above_it(joinSettings) -> None:
    # ARRANGE
    vis, nir = _vis_arm(), _nir_arm()

    # ACT
    joined = join_spectra(vis, nir, joinSettings)

    # ASSERT: EACH ARM KEEPS ITS OWN GRID, SO THE WAVELENGTHS ARE THOSE OF THE ARMS
    wave = joined.table["WAVE"].to_numpy()
    visWave = vis.spectrum["WAVE"].to_numpy()
    nirWave = nir.spectrum["WAVE"].to_numpy()
    nirBinCount = int((nirWave >= joined.cutWavelengthNm).sum())
    assert np.array_equal(wave[-nirBinCount:], nirWave[nirWave >= joined.cutWavelengthNm])
    visPart = wave[:-nirBinCount]
    assert np.array_equal(visPart, visWave[: visPart.size])
    assert visPart.size > 0


def test_the_joined_wavelength_increases_strictly_across_the_cut(joinSettings) -> None:
    # ARRANGE
    vis, nir = _vis_arm(), _nir_arm()

    # ACT
    joined = join_spectra(vis, nir, joinSettings)

    # ASSERT
    assert (np.diff(joined.table["WAVE"].to_numpy()) > 0).all()


def test_no_joined_bin_takes_flux_from_both_arms(joinSettings) -> None:
    # ARRANGE: THE FLUX IS 100 IN THE UV-VIS ARM AND 50 IN THE NIR ARM, BEFORE THE SCALE OF 2
    vis, nir = _vis_arm(), _nir_arm()

    # ACT
    joined = join_spectra(vis, nir, joinSettings)

    # ASSERT: THE BINS BELOW THE CUT END AT OR BELOW IT, AND THE BINS ABOVE IT START AT OR ABOVE IT
    wave = joined.table["WAVE"].to_numpy()
    isNir = wave >= joined.cutWavelengthNm
    visUpperEdge = wave[~isNir] * np.exp(0.5 * VIS_STEP_KMS / SPEED_OF_LIGHT_KMS)
    nirLowerEdge = wave[isNir] * np.exp(-0.5 * NIR_STEP_KMS / SPEED_OF_LIGHT_KMS)
    assert (visUpperEdge <= joined.cutWavelengthNm * (1 + 1e-12)).all()
    assert (nirLowerEdge >= joined.cutWavelengthNm * (1 - 1e-12)).all()


def test_the_first_nir_bin_starts_at_the_cut(joinSettings) -> None:
    # ARRANGE
    vis, nir = _vis_arm(), _nir_arm()

    # ACT
    joined = join_spectra(vis, nir, joinSettings)

    # ASSERT: THE CUT IS THE LOWER EDGE OF BIN m, AND THE GRID POINT OF BIN m IS THE FIRST NIR WAVELENGTH
    edgeIndex = snap_to_edge_index(joined.cutWavelengthNm, NIR_STEP_KMS)
    wave = joined.table["WAVE"].to_numpy()
    firstNir = wave[wave >= joined.cutWavelengthNm][0]
    assert firstNir == grid_wavelength(edgeIndex, NIR_STEP_KMS)


def test_the_nir_flux_and_error_are_scaled_and_the_vis_flux_and_error_are_not(joinSettings) -> None:
    # ARRANGE
    vis, nir = _vis_arm(100.0), _nir_arm(50.0)

    # ACT
    joined = join_spectra(vis, nir, joinSettings)

    # ASSERT
    table = joined.table
    isNir = table["WAVE"].to_numpy() >= joined.cutWavelengthNm
    assert joined.scale.value == pytest.approx(2.0)
    assert np.allclose(table["FLUX"].to_numpy()[~isNir], 100.0)
    assert np.allclose(table["ERR"].to_numpy()[~isNir], 10.0)
    assert np.allclose(table["FLUX"].to_numpy()[isNir], 100.0)
    assert np.allclose(table["ERR"].to_numpy()[isNir], 10.0)


def test_the_scale_is_not_put_into_the_error_or_the_counts(joinSettings) -> None:
    # ARRANGE: THE NIR ERROR IS 10 % OF ITS FLUX, SO THE SCALED ERROR IS 10 % OF THE SCALED FLUX AND NOTHING MORE
    vis, nir = _vis_arm(100.0), _nir_arm(50.0)

    # ACT
    joined = join_spectra(vis, nir, joinSettings)

    # ASSERT
    table = joined.table
    isNir = table["WAVE"].to_numpy() >= joined.cutWavelengthNm
    assert np.allclose(table["ERR"].to_numpy()[isNir] / table["FLUX"].to_numpy()[isNir], 0.1)
    assert np.allclose(table["FLUX_COUNTS"].to_numpy()[isNir], 25.0)
    assert np.allclose(table["ERR_COUNTS"].to_numpy()[isNir], 2.5)
    assert np.allclose(table["FLUX_COUNTS"].to_numpy()[~isNir], 50.0)


def test_a_bin_with_no_data_stays_flux_zero_and_error_zero_after_the_scale(joinSettings) -> None:
    # ARRANGE
    vis, nir = _vis_arm(), _nir_arm()
    nirSpectrum = nir.spectrum
    nirSpectrum.loc[nirSpectrum.index[-3:], ["FLUX", "ERR", "QUAL"]] = [0.0, 0.0, QUAL_NO_DATA]

    # ACT
    joined = join_spectra(vis, nir, joinSettings)

    # ASSERT
    last = joined.table.iloc[-3:]
    assert (last["FLUX"] == 0).all()
    assert (last["ERR"] == 0).all()
    assert (last["QUAL"] == QUAL_NO_DATA).all()


def test_the_qual_column_is_carried_from_each_arm_unchanged(joinSettings) -> None:
    # ARRANGE
    vis, nir = _vis_arm(), _nir_arm()
    vis.spectrum.loc[vis.spectrum.index[10], "QUAL"] = QUAL_MASKED_PIXEL
    nir.spectrum.loc[nir.spectrum.index[-2], "QUAL"] = QUAL_MASKED_PIXEL

    # ACT
    joined = join_spectra(vis, nir, joinSettings)

    # ASSERT
    qual = joined.table["QUAL"].to_numpy()
    assert qual[10] == QUAL_MASKED_PIXEL
    assert qual[-2] == QUAL_MASKED_PIXEL
    assert (qual != 0).sum() == 2


def test_the_background_column_is_scaled_with_the_nir_flux_and_kept_when_both_arms_have_it(joinSettings) -> None:
    # ARRANGE
    vis, nir = _vis_arm(hasBackground=True), _nir_arm(hasBackground=True)

    # ACT
    joined = join_spectra(vis, nir, joinSettings)

    # ASSERT: THE FACTORY SKY IS 3 IN BOTH ARMS, SO THE NIR SKY IS 6 AFTER THE SCALE OF 2
    isNir = joined.table["WAVE"].to_numpy() >= joined.cutWavelengthNm
    assert list(joined.table.columns).index("BGFLUX") == list(joined.table.columns).index("QUAL") + 1
    assert np.allclose(joined.table["BGFLUX"].to_numpy()[~isNir], 3.0)
    assert np.allclose(joined.table["BGFLUX"].to_numpy()[isNir], 6.0)


@pytest.mark.parametrize(("visHas", "nirHas"), [(True, False), (False, True), (False, False)])
def test_the_background_column_is_left_out_unless_both_arms_have_it(joinSettings, visHas, nirHas) -> None:
    # ARRANGE
    vis, nir = _vis_arm(hasBackground=visHas), _nir_arm(hasBackground=nirHas)

    # ACT
    joined = join_spectra(vis, nir, joinSettings)

    # ASSERT
    assert "BGFLUX" not in joined.table.columns


def test_the_boxcar_flux_is_scaled_with_the_nir_flux_and_the_boxcar_counts_are_left_out(joinSettings) -> None:
    # ARRANGE
    vis, nir = _vis_arm(hasBoxcar=True), _nir_arm(hasBoxcar=True)

    # ACT
    joined = join_spectra(vis, nir, joinSettings)

    # ASSERT: THE BOXCAR IS 0.8 OF THE FLUX IN BOTH ARMS, SO IT IS 0.8 OF THE JOINED FLUX, AND THE NIR SCALE IS 2
    isNir = joined.table["WAVE"].to_numpy() >= joined.cutWavelengthNm
    flux = joined.table["FLUX"].to_numpy()
    boxcar = joined.table["FLUX_BOXCAR"].to_numpy()
    assert np.allclose(boxcar, flux * BOXCAR_FRACTION)
    assert np.allclose(boxcar[~isNir], 100.0 * BOXCAR_FRACTION)
    assert np.allclose(boxcar[isNir], 50.0 * BOXCAR_FRACTION * 2.0)
    assert "FLUX_BOXCAR_COUNTS" not in joined.table.columns


@pytest.mark.parametrize(("visHas", "nirHas"), [(True, False), (False, True), (False, False)])
def test_the_boxcar_flux_is_left_out_unless_both_arms_have_it(joinSettings, visHas, nirHas) -> None:
    # ARRANGE
    vis, nir = _vis_arm(hasBoxcar=visHas), _nir_arm(hasBoxcar=nirHas)

    # ACT
    joined = join_spectra(vis, nir, joinSettings)

    # ASSERT
    assert "FLUX_BOXCAR" not in joined.table.columns


def test_the_boxcar_flux_does_not_change_the_scale_or_the_other_columns(joinSettings) -> None:
    # ARRANGE
    plain = join_spectra(_vis_arm(), _nir_arm(), joinSettings)

    # ACT
    withBoxcar = join_spectra(_vis_arm(hasBoxcar=True), _nir_arm(hasBoxcar=True), joinSettings)

    # ASSERT
    assert withBoxcar.scale == plain.scale
    assert withBoxcar.table.drop(columns="FLUX_BOXCAR").equals(plain.table)


def test_the_joined_table_holds_the_phase_3_columns_in_order(joinSettings) -> None:
    # ARRANGE
    vis, nir = _vis_arm(hasBackground=True), _nir_arm(hasBackground=True)

    # ACT
    joined = join_spectra(vis, nir, joinSettings)

    # ASSERT
    assert list(joined.table.columns) == [
        "WAVE",
        "FLUX",
        "ERR",
        "QUAL",
        "BGFLUX",
        "FLUX_COUNTS",
        "ERR_COUNTS",
        "EXPOSURE",
    ]


def test_the_boxcar_flux_is_the_last_column_of_the_joined_table(joinSettings) -> None:
    # ARRANGE
    vis, nir = _vis_arm(hasBackground=True, hasBoxcar=True), _nir_arm(hasBackground=True, hasBoxcar=True)

    # ACT
    joined = join_spectra(vis, nir, joinSettings)

    # ASSERT
    assert list(joined.table.columns) == [
        "WAVE",
        "FLUX",
        "ERR",
        "QUAL",
        "BGFLUX",
        "FLUX_COUNTS",
        "ERR_COUNTS",
        "EXPOSURE",
        "FLUX_BOXCAR",
    ]


def test_the_background_counts_are_carried_from_both_arms_and_the_nir_scale_is_not_applied(joinSettings) -> None:
    # ARRANGE
    vis, nir = _vis_arm(hasBackgroundCounts=True), _nir_arm(hasBackgroundCounts=True)

    # ACT
    joined = join_spectra(vis, nir, joinSettings)

    # ASSERT: THE NIR SCALE IS 2, AND THE SKY COUNTS ARE ON THE BASIS OF FLUX_COUNTS, WHICH IT DOES NOT SCALE
    assert joined.scale.value == pytest.approx(2.0)
    assert np.all(joined.table["BGFLUX_COUNTS"].to_numpy() == BACKGROUND_COUNTS)


@pytest.mark.parametrize(("visHas", "nirHas"), [(True, False), (False, True), (False, False)])
def test_the_background_counts_are_left_out_unless_both_arms_have_them(joinSettings, visHas, nirHas) -> None:
    # ARRANGE
    vis, nir = _vis_arm(hasBackgroundCounts=visHas), _nir_arm(hasBackgroundCounts=nirHas)

    # ACT
    joined = join_spectra(vis, nir, joinSettings)

    # ASSERT
    assert "BGFLUX_COUNTS" not in joined.table.columns


def test_the_background_counts_are_the_last_column_of_the_joined_table(joinSettings) -> None:
    # ARRANGE
    vis = _vis_arm(hasBackground=True, hasBoxcar=True, hasBackgroundCounts=True)
    nir = _nir_arm(hasBackground=True, hasBoxcar=True, hasBackgroundCounts=True)

    # ACT
    joined = join_spectra(vis, nir, joinSettings)

    # ASSERT
    assert list(joined.table.columns) == [
        "WAVE",
        "FLUX",
        "ERR",
        "QUAL",
        "BGFLUX",
        "FLUX_COUNTS",
        "ERR_COUNTS",
        "EXPOSURE",
        "FLUX_BOXCAR",
        "BGFLUX_COUNTS",
    ]


def test_the_exposure_of_each_bin_is_the_exposure_of_the_arm_it_comes_from(joinSettings) -> None:
    # ARRANGE
    vis, nir = _vis_arm(exposure=VIS_EXPOSURE_S), _nir_arm(exposure=NIR_EXPOSURE_S)

    # ACT
    joined = join_spectra(vis, nir, joinSettings)

    # ASSERT
    isNir = joined.table["WAVE"].to_numpy() >= joined.cutWavelengthNm
    exposure = joined.table["EXPOSURE"].to_numpy()
    assert np.array_equal(exposure[~isNir], np.full((~isNir).sum(), VIS_EXPOSURE_S))
    assert np.array_equal(exposure[isNir], np.full(isNir.sum(), NIR_EXPOSURE_S))


def test_a_scale_outside_the_acceptable_range_gives_a_warning_and_is_still_applied(joinSettings) -> None:
    # ARRANGE: A SCALE OF 4
    vis, nir = _vis_arm(100.0), _nir_arm(25.0)

    # ACT
    joined = join_spectra(vis, nir, joinSettings)

    # ASSERT
    assert len(joined.warnings) == 1
    assert "NIR scale" in joined.warnings[0]
    isNir = joined.table["WAVE"].to_numpy() >= joined.cutWavelengthNm
    assert np.allclose(joined.table["FLUX"].to_numpy()[isNir], 100.0)


@pytest.mark.parametrize("nirFlux", [100.0 / 0.71, 100.0 / 1.29])
def test_a_scale_inside_the_acceptable_range_gives_no_warning(joinSettings, nirFlux: float) -> None:
    # ARRANGE
    vis, nir = _vis_arm(100.0), _nir_arm(nirFlux)

    # ACT
    joined = join_spectra(vis, nir, joinSettings)

    # ASSERT
    assert joined.warnings == ()


@pytest.mark.parametrize("nirFlux", [100.0 / 0.69, 100.0 / 1.31])
def test_a_scale_just_outside_the_acceptable_range_gives_a_warning(joinSettings, nirFlux: float) -> None:
    # ARRANGE
    vis, nir = _vis_arm(100.0), _nir_arm(nirFlux)

    # ACT
    joined = join_spectra(vis, nir, joinSettings)

    # ASSERT
    assert len(joined.warnings) == 1


def test_the_join_does_not_change_the_input_spectra(joinSettings) -> None:
    # ARRANGE
    vis, nir = _vis_arm(), _nir_arm()
    visBefore, nirBefore = vis.spectrum.copy(), nir.spectrum.copy()

    # ACT
    join_spectra(vis, nir, joinSettings)

    # ASSERT
    assert vis.spectrum.equals(visBefore)
    assert nir.spectrum.equals(nirBefore)


@pytest.mark.parametrize("uncalibratedArm", ["vis", "nir"])
def test_an_uncalibrated_arm_cannot_be_joined(joinSettings, uncalibratedArm: str) -> None:
    # ARRANGE
    vis = _vis_arm(fluxCal=FLUXCAL_UNCALIBRATED if uncalibratedArm == "vis" else "ABSOLUTE")
    nir = _nir_arm(fluxCal=FLUXCAL_UNCALIBRATED if uncalibratedArm == "nir" else "ABSOLUTE")

    # ACT / ASSERT
    with pytest.raises(JoinError, match="UNCALIBRATED"):
        join_spectra(vis, nir, joinSettings)


@pytest.mark.parametrize("missing", ["FLUX", "ERR", "QUAL", "FLUX_COUNTS", "ERR_COUNTS", "WAVE"])
def test_an_arm_that_lacks_a_needed_column_fails_the_join_and_names_the_column(joinSettings, missing: str) -> None:
    # ARRANGE
    vis = _vis_arm()
    nir = _nir_arm()
    nir = arm_spectrum(nir.spectrum.drop(columns=[missing]), "NIR", NIR_STEP_KMS, NIR_EXPOSURE_S)

    # ACT / ASSERT
    with pytest.raises(JoinError, match=missing):
        join_spectra(vis, nir, joinSettings)


def test_an_arm_whose_wavelength_does_not_increase_fails_the_join(joinSettings) -> None:
    # ARRANGE
    vis = _vis_arm()
    vis.spectrum.loc[vis.spectrum.index[5], "WAVE"] = vis.spectrum["WAVE"].iloc[4]

    # ACT / ASSERT
    with pytest.raises(JoinError, match="VIS"):
        join_spectra(vis, _nir_arm(), joinSettings)


def test_a_cut_that_leaves_an_arm_with_no_bin_fails_the_join(joinSettings) -> None:
    # ARRANGE: THE UV-VIS ARM STARTS ABOVE THE CUT
    vis = arm_spectrum(calibrated_arm_spectrum(860.0, 900.0, VIS_STEP_KMS), "VIS", VIS_STEP_KMS, VIS_EXPOSURE_S)

    # ACT / ASSERT
    with pytest.raises(JoinError, match="VIS"):
        join_spectra(vis, _nir_arm(), joinSettings)


@pytest.mark.parametrize("exposure", [0.0, -1.0, float("nan")])
def test_an_exposure_that_is_not_positive_fails_the_join(joinSettings, exposure: float) -> None:
    # ARRANGE / ACT / ASSERT
    with pytest.raises(JoinError, match="exposure"):
        join_spectra(_vis_arm(exposure=exposure), _nir_arm(), joinSettings)


def test_an_arm_name_other_than_vis_or_nir_is_refused_when_the_arm_is_made() -> None:
    # ARRANGE / ACT / ASSERT
    with pytest.raises(JoinError, match="UVIS"):
        arm_spectrum(calibrated_arm_spectrum(700.0, 900.0, VIS_STEP_KMS), "UVIS", VIS_STEP_KMS, VIS_EXPOSURE_S)


def test_the_arms_given_the_wrong_way_round_fail_the_join(joinSettings) -> None:
    # ARRANGE
    vis, nir = _vis_arm(), _nir_arm()

    # ACT / ASSERT
    with pytest.raises(JoinError, match="VIS"):
        join_spectra(nir, vis, joinSettings)
