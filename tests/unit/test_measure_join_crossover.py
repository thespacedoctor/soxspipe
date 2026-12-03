"""*tests for the developer script that finds the S/N crossover of the UV-VIS and NIR merged spectra*

The measurement is pure: the tests feed it synthetic spectra whose S/N curves cross at a known wavelength, so each
expected crossover is known without a reduction.
"""

from __future__ import annotations

import re
from collections.abc import Callable
from pathlib import Path

import numpy as np
import pytest
import yaml
from astropy.io import fits
from astropy.table import Table

import soxspipe
from tests.unit._tools_loader import load_tool

crossover_tool = load_tool("measure_join_crossover")

pytestmark = pytest.mark.unit

LIGHT_SPEED_KMS = 299792.458
# THE MEASURED GRID STEPS OF soxs_detector_parameters.yaml (DY-2348)
VIS_STEP_KMS = 17.83
NIR_STEP_KMS = 13.16
OVERLAP_START_NM = 780.0
OVERLAP_END_NM = 860.0
TRUE_CROSSOVER_NM = 820.0
TOLERANCE_NM = 1.5

SHIPPED_SETTINGS = Path(soxspipe.__file__).parent / "soxs_default_settings.yaml"

SnrCurve = Callable[[np.ndarray], np.ndarray]


def _log_grid(startNm: float, endNm: float, stepKms: float) -> np.ndarray:
    """*wavelengths from start to end with a constant velocity step*"""
    count = int(np.log(endNm / startNm) * LIGHT_SPEED_KMS / stepKms)
    return startNm * np.exp(np.arange(count) * stepKms / LIGHT_SPEED_KMS)


def _spectrum(
    startNm: float, endNm: float, stepKms: float, snr: SnrCurve, flagged: np.ndarray | None = None
) -> crossover_tool.Spectrum:
    """*a spectrum whose S/N follows a curve: unit error, flux equal to the S/N*"""
    wave = _log_grid(startNm, endNm, stepKms)
    qual = np.zeros(wave.size, dtype=int) if flagged is None else flagged(wave).astype(int)
    return crossover_tool.Spectrum(wave=wave, flux=snr(wave), err=np.ones(wave.size), qual=qual)


def _falling(wave: np.ndarray) -> np.ndarray:
    """*the UV-VIS S/N: 40 at 780 nm falling to 0 at 860 nm, so it crosses a rising curve at 820 nm*"""
    return 40.0 - 0.5 * (wave - OVERLAP_START_NM)


def _rising(wave: np.ndarray) -> np.ndarray:
    """*the NIR S/N: 0 at 780 nm rising to 40 at 860 nm*"""
    return 0.5 * (wave - OVERLAP_START_NM)


def _measure(vis: crossover_tool.Spectrum, nir: crossover_tool.Spectrum, **options: object):
    return crossover_tool.find_crossover(vis, nir, **options)


def test_finds_the_wavelength_where_the_rising_nir_curve_meets_the_falling_vis_curve() -> None:
    # ARRANGE
    vis = _spectrum(700.0, 860.0, VIS_STEP_KMS, _falling)
    nir = _spectrum(780.0, 1000.0, NIR_STEP_KMS, _rising)

    # ACT
    result = _measure(vis, nir, smoothNm=5.0)

    # ASSERT
    assert result.status == "crossover"
    assert result.crossoverNm == pytest.approx(TRUE_CROSSOVER_NM, abs=TOLERANCE_NM)


def test_reports_the_s_n_of_each_arm_at_the_cut_wavelength() -> None:
    # ARRANGE
    vis = _spectrum(700.0, 860.0, VIS_STEP_KMS, _falling)
    nir = _spectrum(780.0, 1000.0, NIR_STEP_KMS, _rising)

    # ACT
    result = _measure(vis, nir, smoothNm=5.0, cutNm=822.0)

    # ASSERT
    assert result.visSnrAtCut == pytest.approx(_falling(np.array([822.0]))[0], abs=0.5)
    assert result.nirSnrAtCut == pytest.approx(_rising(np.array([822.0]))[0], abs=0.5)


def test_picks_the_crossing_after_which_the_nir_stays_above_when_there_are_several() -> None:
    # ARRANGE: A NARROW NIR BUMP AT 795 nm (A TELLURIC-LIKE EXCURSION) ADDS TWO CROSSINGS BEFORE THE LAST ONE
    def bumped_nir(wave: np.ndarray) -> np.ndarray:
        bump = 60.0 * np.exp(-0.5 * ((wave - 795.0) / 2.0) ** 2)
        return _rising(wave) + bump

    vis = _spectrum(700.0, 860.0, VIS_STEP_KMS, _falling)
    nir = _spectrum(780.0, 1000.0, NIR_STEP_KMS, bumped_nir)

    # ACT
    result = _measure(vis, nir, smoothNm=1.0)

    # ASSERT
    assert len(result.crossingsNm) >= 3
    assert result.crossoverNm == pytest.approx(TRUE_CROSSOVER_NM, abs=TOLERANCE_NM)


def test_says_the_nir_is_better_throughout_when_it_never_falls_below_the_vis() -> None:
    # ARRANGE
    vis = _spectrum(700.0, 860.0, VIS_STEP_KMS, lambda wave: np.full(wave.size, 5.0))
    nir = _spectrum(780.0, 1000.0, NIR_STEP_KMS, lambda wave: np.full(wave.size, 20.0))

    # ACT
    result = _measure(vis, nir, smoothNm=5.0)

    # ASSERT
    assert result.status == "nir_above_throughout"
    assert result.crossoverNm is None


def test_says_the_vis_is_better_throughout_when_the_nir_never_catches_up() -> None:
    # ARRANGE
    vis = _spectrum(700.0, 860.0, VIS_STEP_KMS, lambda wave: np.full(wave.size, 20.0))
    nir = _spectrum(780.0, 1000.0, NIR_STEP_KMS, lambda wave: np.full(wave.size, 5.0))

    # ACT
    result = _measure(vis, nir, smoothNm=5.0)

    # ASSERT
    assert result.status == "vis_above_throughout"
    assert result.crossoverNm is None


def test_leaves_out_flagged_bins() -> None:
    # ARRANGE: THE FLAGGED NIR BINS BELOW 815 nm CARRY A HUGE S/N THAT WOULD MOVE THE CROSSING TO THE START
    def huge_below_815(wave: np.ndarray) -> np.ndarray:
        return np.where(wave < 815.0, 500.0, _rising(wave))

    vis = _spectrum(700.0, 860.0, VIS_STEP_KMS, _falling)
    nir = _spectrum(780.0, 1000.0, NIR_STEP_KMS, huge_below_815, flagged=lambda wave: wave < 815.0)

    # ACT
    result = _measure(vis, nir, smoothNm=2.0)

    # ASSERT
    assert result.crossoverNm == pytest.approx(TRUE_CROSSOVER_NM, abs=TOLERANCE_NM)


def test_finds_the_crossover_through_noise_by_smoothing() -> None:
    # ARRANGE: THE PER-BIN S/N SCATTERS BY 8, THE SMOOTHING WINDOW HOLDS ABOUT 400 BINS
    generator = np.random.default_rng(2379)
    vis = _spectrum(700.0, 860.0, VIS_STEP_KMS, _falling)
    nir = _spectrum(780.0, 1000.0, NIR_STEP_KMS, _rising)
    noisyVis = crossover_tool.Spectrum(vis.wave, vis.flux + generator.normal(0, 8.0, vis.wave.size), vis.err, vis.qual)
    noisyNir = crossover_tool.Spectrum(nir.wave, nir.flux + generator.normal(0, 8.0, nir.wave.size), nir.err, nir.qual)

    # ACT
    result = _measure(noisyVis, noisyNir, smoothNm=10.0)

    # ASSERT
    assert result.crossoverNm == pytest.approx(TRUE_CROSSOVER_NM, abs=3.0)


def test_normalising_to_one_velocity_width_removes_the_bin_size_difference() -> None:
    # ARRANGE: BOTH ARMS DELIVER THE SAME S/N PER km/s, SO PER-BIN S/N IS HIGHER FOR THE WIDER VIS BINS
    def per_kms(stepKms: float, curve: SnrCurve) -> SnrCurve:
        return lambda wave: curve(wave) * np.sqrt(stepKms / crossover_tool.REFERENCE_STEP_KMS)

    vis = _spectrum(700.0, 860.0, VIS_STEP_KMS, per_kms(VIS_STEP_KMS, _falling))
    nir = _spectrum(780.0, 1000.0, NIR_STEP_KMS, per_kms(NIR_STEP_KMS, _rising))

    # ACT
    perBin = _measure(vis, nir, smoothNm=5.0)
    normalised = _measure(vis, nir, smoothNm=5.0, normalise=True)

    # ASSERT
    assert normalised.crossoverNm == pytest.approx(TRUE_CROSSOVER_NM, abs=TOLERANCE_NM)
    assert perBin.crossoverNm > normalised.crossoverNm + 2.0


def test_raises_when_the_arms_do_not_overlap() -> None:
    # ARRANGE
    vis = _spectrum(500.0, 700.0, VIS_STEP_KMS, _falling)
    nir = _spectrum(900.0, 1000.0, NIR_STEP_KMS, _rising)

    # ACT AND ASSERT
    with pytest.raises(crossover_tool.ToolError, match="overlap"):
        _measure(vis, nir, smoothNm=5.0)


def test_summarises_crossovers_with_median_and_scaled_mad() -> None:
    # ARRANGE
    values = [810.0, 815.0, 820.0, 825.0, 900.0]

    # ACT
    median, scatter = crossover_tool.summarise(values)

    # ASSERT
    assert median == 820.0
    assert scatter == pytest.approx(1.4826 * 5.0)


def _write_spectrum_file(path: Path, spectrum: crossover_tool.Spectrum) -> None:
    table = Table(
        {"WAVE": spectrum.wave, "FLUX": spectrum.flux, "ERR": spectrum.err, "QUAL": spectrum.qual.astype(np.int32)}
    )
    fits.HDUList([fits.PrimaryHDU(), fits.table_to_hdu(table)]).writeto(path)


def test_reads_a_merged_spectrum_file_and_prints_the_crossover(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # ARRANGE
    visPath = tmp_path / "vis_SPECTRUM.fits"
    nirPath = tmp_path / "nir_SPECTRUM.fits"
    _write_spectrum_file(visPath, _spectrum(700.0, 860.0, VIS_STEP_KMS, _falling))
    _write_spectrum_file(nirPath, _spectrum(780.0, 1000.0, NIR_STEP_KMS, _rising))

    # ACT
    status = crossover_tool.main([str(visPath), str(nirPath), "--smooth-nm", "5"])

    # ASSERT
    output = capsys.readouterr().out
    assert status == 0
    assert "vis_SPECTRUM.fits" in output
    assert "median crossover per bin" in output
    assert "median best cut" in output
    assert re.search(r"8(19|20|21)\.\d", output)


def test_refuses_an_odd_number_of_files(tmp_path: Path) -> None:
    # ARRANGE
    path = tmp_path / "vis_SPECTRUM.fits"
    _write_spectrum_file(path, _spectrum(700.0, 860.0, VIS_STEP_KMS, _falling))

    # ACT AND ASSERT
    with pytest.raises(crossover_tool.ToolError, match="pairs"):
        crossover_tool.main([str(path)])


def test_writes_one_figure_per_pair_when_given_a_plot_folder(tmp_path: Path) -> None:
    # ARRANGE
    visPath = tmp_path / "vis_SPECTRUM.fits"
    nirPath = tmp_path / "nir_SPECTRUM.fits"
    _write_spectrum_file(visPath, _spectrum(700.0, 860.0, VIS_STEP_KMS, _falling))
    _write_spectrum_file(nirPath, _spectrum(780.0, 1000.0, NIR_STEP_KMS, _rising))
    plotDir = tmp_path / "figures"

    # ACT
    crossover_tool.main([str(visPath), str(nirPath), "--plot-dir", str(plotDir)])

    # ASSERT
    assert [path.name for path in plotDir.iterdir()] == ["vis_SPECTRUM.png"]


def test_names_the_missing_column_of_a_spectrum_file(tmp_path: Path) -> None:
    # ARRANGE
    path = tmp_path / "bad_SPECTRUM.fits"
    fits.HDUList([fits.PrimaryHDU(), fits.table_to_hdu(Table({"WAVE": [1.0, 2.0]}))]).writeto(path)

    # ACT AND ASSERT
    with pytest.raises(crossover_tool.ToolError, match="FLUX"):
        crossover_tool.read_spectrum(path)


def test_reports_a_nir_that_falls_below_the_vis_at_the_end_of_the_overlap() -> None:
    # ARRANGE: THE NIR IS ABOVE THE VIS ONLY IN THE MIDDLE OF THE OVERLAP
    vis = _spectrum(700.0, 860.0, VIS_STEP_KMS, lambda wave: np.where(wave < 840.0, 10.0, 30.0))
    nir = _spectrum(780.0, 1000.0, NIR_STEP_KMS, lambda wave: np.full(wave.size, 20.0))

    # ACT
    result = _measure(vis, nir, smoothNm=2.0)

    # ASSERT
    assert result.status == "nir_below_at_overlap_end"
    assert result.crossoverNm is None
    assert len(result.crossingsNm) == 1


def test_best_cut_is_the_wavelength_that_maximises_the_s_n_of_the_joined_spectrum() -> None:
    # ARRANGE
    vis = _spectrum(700.0, 860.0, VIS_STEP_KMS, _falling)
    nir = _spectrum(780.0, 1000.0, NIR_STEP_KMS, _rising)

    # ACT
    result = _measure(vis, nir, smoothNm=5.0, cutNm=TRUE_CROSSOVER_NM)

    # ASSERT
    assert result.bestCutNm == pytest.approx(TRUE_CROSSOVER_NM, abs=TOLERANCE_NM)
    assert result.lossAtCut == pytest.approx(0.0, abs=0.005)


def test_best_cut_ignores_a_crossing_that_does_not_last() -> None:
    # ARRANGE: THE NIR IS ABOVE THE VIS ONLY IN THE MIDDLE OF THE OVERLAP, SO THE FIRST CROSSING IS NOT THE BEST CUT
    vis = _spectrum(700.0, 860.0, VIS_STEP_KMS, lambda wave: np.where(wave < 840.0, 10.0, 30.0))
    nir = _spectrum(780.0, 1000.0, NIR_STEP_KMS, lambda wave: np.full(wave.size, 20.0))

    # ACT
    result = _measure(vis, nir, smoothNm=2.0)

    # ASSERT
    assert result.bestCutNm == pytest.approx(780.0, abs=TOLERANCE_NM)


def test_reports_the_fraction_of_s_n_lost_by_a_cut_away_from_the_best_cut() -> None:
    # ARRANGE
    vis = _spectrum(700.0, 860.0, VIS_STEP_KMS, _falling)
    nir = _spectrum(780.0, 1000.0, NIR_STEP_KMS, _rising)

    # ACT
    atBest = _measure(vis, nir, smoothNm=5.0, cutNm=TRUE_CROSSOVER_NM)
    farAway = _measure(vis, nir, smoothNm=5.0, cutNm=850.0)

    # ASSERT
    assert farAway.lossAtCut > atBest.lossAtCut + 0.1


def test_reads_the_count_columns_of_an_uncalibrated_spectrum(tmp_path: Path) -> None:
    # ARRANGE: AN UNCALIBRATED MERGED SPECTRUM HAS FLUX_COUNTS AND ERR_COUNTS IN PLACE OF FLUX AND ERR
    path = tmp_path / "std_SPECTRUM.fits"
    table = Table(
        {
            "WAVE": [500.0, 501.0],
            "FLUX_COUNTS": [10.0, 12.0],
            "ERR_COUNTS": [1.0, 2.0],
            "QUAL": np.zeros(2, dtype=np.int32),
        }
    )
    fits.HDUList([fits.PrimaryHDU(), fits.table_to_hdu(table)]).writeto(path)

    # ACT
    spectrum = crossover_tool.read_spectrum(path)

    # ASSERT
    assert spectrum.flux.tolist() == [10.0, 12.0]
    assert spectrum.err.tolist() == [1.0, 2.0]


def _uniform_spectrum(startNm: float, endNm: float, stepNm: float, snr: SnrCurve) -> crossover_tool.Spectrum:
    """*a spectrum on a uniform wavelength grid whose bin centres sit half a step off the round wavelengths*

    A symmetric window on this grid holds as many bins on each side of its centre, so the median of a straight S/N
    curve is exactly the value at the centre and a crossing can be checked to 0.01 nm.
    """
    wave = np.arange(startNm + stepNm / 2.0, endNm, stepNm)
    return crossover_tool.Spectrum(wave, snr(wave), np.ones(wave.size), np.zeros(wave.size))


def test_gives_the_crossover_to_a_hundredth_of_a_nanometre_on_a_straight_s_n_curve() -> None:
    # ARRANGE: THE VIS S/N FALLS FROM 40 AT 840 nm TO 0 AT 850 nm, WHERE THE VIS SPECTRUM ENDS. THE NIR S/N IS 24
    vis = _uniform_spectrum(700.0, 850.0, 0.05, lambda wave: np.clip(40.0 - 4.0 * (wave - 840.0), None, 40.0))
    nir = _uniform_spectrum(780.0, 1000.0, 0.05, lambda wave: np.full(wave.size, 24.0))

    # ACT
    result = _measure(vis, nir, smoothNm=4.0)

    # ASSERT
    assert result.crossoverNm == pytest.approx(844.0, abs=0.01)


def test_does_not_use_a_window_that_runs_past_the_end_of_an_arm() -> None:
    # ARRANGE: THE SAME FALLING VIS S/N, BUT THE NIR S/N OF 12 MEETS IT AT 847 nm, 3 nm FROM THE END OF THE VIS
    # SPECTRUM. A WINDOW OF 10 nm THERE HOLDS ONLY THE VIS BINS BELOW THE END, WHICH BIASES THE MEDIAN HIGH
    vis = _uniform_spectrum(700.0, 850.0, 0.05, lambda wave: np.clip(40.0 - 4.0 * (wave - 840.0), None, 40.0))
    nir = _uniform_spectrum(780.0, 1000.0, 0.05, lambda wave: np.full(wave.size, 12.0))

    # ACT
    result = _measure(vis, nir, smoothNm=10.0)

    # ASSERT
    assert result.crossoverNm is None
    assert np.nanmax(result.grid[np.isfinite(result.visSnr)]) == pytest.approx(844.5)


def test_finds_a_crossing_that_sits_exactly_on_a_grid_point() -> None:
    # ARRANGE: THE VIS S/N STEPS FROM 20 TO 0 AT 830 nm AND THE NIR S/N IS 10. THE WINDOW OF 1 nm AT 830 nm HOLDS HALF
    # EACH, SO THE SMOOTHED VIS S/N IS 10 THERE: THE DIFFERENCE IS 0 AT THE GRID POINT 830.0 nm
    vis = _uniform_spectrum(780.0, 860.0, 0.05, lambda wave: np.where(wave < 830.0, 20.0, 0.0))
    nir = _uniform_spectrum(780.0, 900.0, 0.05, lambda wave: np.full(wave.size, 10.0))

    # ACT
    result = _measure(vis, nir, smoothNm=1.0)

    # ASSERT
    assert result.crossoverNm == pytest.approx(830.0, abs=0.01)
    assert result.crossingsNm == pytest.approx((830.0,), abs=0.01)


def test_does_not_count_a_difference_that_only_touches_zero_as_a_crossing() -> None:
    # ARRANGE: THE NIR S/N DIPS TO THE VIS S/N AT ONE GRID POINT AND STAYS BELOW IT
    grid = np.array([10.0, 10.5, 11.0, 11.5])
    difference = np.array([-1.0, 0.0, -1.0, -2.0])

    # ACT
    crossings = crossover_tool._crossings(grid, difference)

    # ASSERT
    assert crossings == ()


def test_puts_a_crossing_between_two_grid_points_where_the_difference_jumps_over_zero() -> None:
    # ARRANGE
    grid = np.array([10.0, 10.5, 11.0, 11.5])
    difference = np.array([-1.0, -1.0, 1.0, 1.0])

    # ACT
    crossings = crossover_tool._crossings(grid, difference)

    # ASSERT
    assert crossings == pytest.approx((10.75,), abs=0.01)


def test_raises_when_no_grid_point_has_a_full_window_in_both_arms() -> None:
    # ARRANGE: THE OVERLAP IS 6 nm WIDE AND THE WINDOW IS 10 nm
    vis = _spectrum(700.0, 786.0, VIS_STEP_KMS, _falling)
    nir = _spectrum(780.0, 1000.0, NIR_STEP_KMS, _rising)

    # ACT AND ASSERT
    with pytest.raises(crossover_tool.ToolError, match="no point"):
        _measure(vis, nir, smoothNm=10.0)


def test_reports_no_s_n_at_a_cut_outside_the_overlap_and_the_loss_of_an_all_vis_or_all_nir_join() -> None:
    # ARRANGE
    vis = _spectrum(700.0, 860.0, VIS_STEP_KMS, _falling)
    nir = _spectrum(780.0, 1000.0, NIR_STEP_KMS, _rising)

    # ACT
    below = _measure(vis, nir, smoothNm=5.0, cutNm=750.0)
    above = _measure(vis, nir, smoothNm=5.0, cutNm=950.0)

    # ASSERT
    assert np.isnan(below.nirSnrAtCut)
    assert np.isfinite(below.visSnrAtCut)
    assert np.isnan(above.visSnrAtCut)
    assert np.isfinite(above.nirSnrAtCut)
    assert below.lossAtCut > 0.2
    assert above.lossAtCut > 0.2


def test_reports_no_loss_fraction_when_the_best_summed_s_n_is_not_positive() -> None:
    # ARRANGE: BOTH ARMS HAVE A NEGATIVE S/N EVERYWHERE
    vis = _spectrum(700.0, 860.0, VIS_STEP_KMS, lambda wave: np.full(wave.size, -5.0))
    nir = _spectrum(780.0, 1000.0, NIR_STEP_KMS, lambda wave: np.full(wave.size, -3.0))

    # ACT
    result = _measure(vis, nir, smoothNm=5.0)

    # ASSERT
    assert np.isnan(result.lossAtCut)


def test_scales_the_s_n_to_one_velocity_width_with_the_step_of_the_data() -> None:
    # ARRANGE: A SPECTRUM WITH THE NIR GRID STEP AND A S/N OF 10 PER BIN
    nir = _spectrum(780.0, 1000.0, NIR_STEP_KMS, lambda wave: np.full(wave.size, 10.0))
    points = np.array([850.0])

    # ACT
    normalised = crossover_tool.smoothed_snr(nir, points, 10.0, normalise=True)

    # ASSERT
    assert normalised[0] == pytest.approx(10.0 * np.sqrt(crossover_tool.REFERENCE_STEP_KMS / NIR_STEP_KMS), rel=1e-3)


def test_leaves_out_a_bin_whose_quality_is_not_a_number() -> None:
    # ARRANGE: A FLOAT QUALITY COLUMN WITH NAN ON THE BINS BELOW 815 nm, WHICH CARRY A HUGE S/N
    nir = _spectrum(780.0, 1000.0, NIR_STEP_KMS, lambda wave: np.where(wave < 815.0, 500.0, _rising(wave)))
    quality = np.where(nir.wave < 815.0, np.nan, 0.0)
    flagged = crossover_tool.Spectrum(nir.wave, nir.flux, nir.err, quality)
    vis = _spectrum(700.0, 860.0, VIS_STEP_KMS, _falling)

    # ACT
    result = _measure(vis, flagged, smoothNm=2.0)

    # ASSERT
    assert result.crossoverNm == pytest.approx(TRUE_CROSSOVER_NM, abs=TOLERANCE_NM)


def test_keeps_a_not_a_number_quality_as_not_a_number_when_reading_a_file(tmp_path: Path) -> None:
    # ARRANGE
    path = tmp_path / "float_quality_SPECTRUM.fits"
    table = Table({"WAVE": [500.0, 501.0], "FLUX": [1.0, 2.0], "ERR": [1.0, 1.0], "QUAL": [0.0, np.nan]})
    fits.HDUList([fits.PrimaryHDU(), fits.table_to_hdu(table)]).writeto(path)

    # ACT
    spectrum = crossover_tool.read_spectrum(path)

    # ASSERT
    assert spectrum.qual[0] == 0
    assert np.isnan(spectrum.qual[1])


def test_names_the_missing_wave_or_quality_column(tmp_path: Path) -> None:
    # ARRANGE
    path = tmp_path / "no_quality_SPECTRUM.fits"
    table = Table({"WAVE": [500.0, 501.0], "FLUX": [1.0, 2.0], "ERR": [1.0, 1.0]})
    fits.HDUList([fits.PrimaryHDU(), fits.table_to_hdu(table)]).writeto(path)

    # ACT AND ASSERT
    with pytest.raises(crossover_tool.ToolError, match="QUAL"):
        crossover_tool.read_spectrum(path)


def test_names_the_file_it_cannot_read(tmp_path: Path) -> None:
    # ARRANGE
    path = tmp_path / "missing_SPECTRUM.fits"

    # ACT AND ASSERT
    with pytest.raises(crossover_tool.ToolError, match="cannot read"):
        crossover_tool.read_spectrum(path)


def test_prints_the_s_n_at_the_cut_and_the_loss_for_both_measures(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # ARRANGE
    vis = _spectrum(700.0, 860.0, VIS_STEP_KMS, _falling)
    nir = _spectrum(780.0, 1000.0, NIR_STEP_KMS, _rising)
    visPath = tmp_path / "vis_SPECTRUM.fits"
    nirPath = tmp_path / "nir_SPECTRUM.fits"
    _write_spectrum_file(visPath, vis)
    _write_spectrum_file(nirPath, nir)
    perBin = _measure(vis, nir, smoothNm=5.0, cutNm=810.0)
    normalised = _measure(vis, nir, smoothNm=5.0, cutNm=810.0, normalise=True)

    # ACT
    crossover_tool.main([str(visPath), str(nirPath), "--smooth-nm", "5", "--cut-nm", "810"])

    # ASSERT: THE COLUMNS AFTER THE FILE NAME ARE THE TWO CROSSOVERS, THE TWO BEST CUTS, THEN PER BIN AND PER 50 km/s
    # S/N OF EACH ARM AT THE CUT AND THE LOSS
    lines = capsys.readouterr().out.splitlines()
    header = lines[0]
    for column in ("VIS S/N", "NIR S/N", "loss", "VIS S/N50", "NIR S/N50", "loss50"):
        assert column in header
    cells = lines[1].split()
    assert cells[0] == "vis_SPECTRUM.fits"
    expected = [
        perBin.crossoverNm,
        normalised.crossoverNm,
        perBin.bestCutNm,
        normalised.bestCutNm,
        perBin.visSnrAtCut,
        perBin.nirSnrAtCut,
        100.0 * perBin.lossAtCut,
        normalised.visSnrAtCut,
        normalised.nirSnrAtCut,
        100.0 * normalised.lossAtCut,
    ]
    printed = [float(cell.rstrip("%")) for cell in cells[1:11]]
    assert printed == pytest.approx(expected, abs=0.06)
    assert perBin.visSnrAtCut > perBin.nirSnrAtCut
    assert normalised.visSnrAtCut != pytest.approx(perBin.visSnrAtCut, abs=0.5)


def test_the_script_defaults_to_the_shipped_cut_and_a_window_that_reaches_it() -> None:
    # ARRANGE
    settings = yaml.safe_load(SHIPPED_SETTINGS.read_text())["soxs-join"]

    # ACT
    parser = crossover_tool.build_parser()
    arguments = parser.parse_args(["vis.fits", "nir.fits"])

    # ASSERT: THE VIS ARM ENDS AT ABOUT 850 nm, SO THE WINDOW CAN BE 2 * (850 - CUT) AT MOST
    assert arguments.cut_nm == pytest.approx(settings["join-wavelength-nm"])
    assert arguments.smooth_nm <= 2.0 * (849.0 - arguments.cut_nm)


def test_best_cut_crosses_a_gap_in_the_grid_half_way_and_counts_it_as_nothing() -> None:
    # ARRANGE: NO GRID POINT BETWEEN 3 AND 10, WHERE THE UV-VIS S/N ENDS AND THE NIR S/N STARTS
    grid = np.array([1.0, 2.0, 3.0, 10.0, 11.0])
    visSnr = np.array([5.0, 5.0, 5.0, 0.0, 0.0])
    nirSnr = np.array([0.0, 0.0, 0.0, 5.0, 5.0])

    # ACT
    bestCutNm, lossAtCut = crossover_tool._best_cut(grid, visSnr, nirSnr, 2.5)

    # ASSERT: THE BEST SUM IS 25 AND A CUT AT 2.5 GIVES 20
    assert bestCutNm == pytest.approx(6.5)
    assert lossAtCut == pytest.approx(0.2)


def test_puts_the_sustained_crossover_where_the_crossings_function_puts_it_when_the_difference_is_zero_at_a_point() -> (
    None
):
    # ARRANGE: -1, 0, +3: THE ZERO POINT IS SKIPPED AND THE CROSSING IS INTERPOLATED BETWEEN THE NEIGHBOURS
    grid = np.array([829.5, 830.0, 830.5])
    difference = np.array([-1.0, 0.0, 3.0])

    # ACT
    status, crossover = crossover_tool._sustained_crossover(grid, difference)
    crossings = crossover_tool._crossings(grid, difference)

    # ASSERT
    assert status == crossover_tool.STATUS_CROSSOVER
    assert crossover == pytest.approx(829.75)
    assert crossings == pytest.approx((829.75,))


def test_a_difference_that_only_touches_zero_is_not_a_sustained_crossover() -> None:
    # ARRANGE: THE NIR S/N REACHES THE VIS S/N AT ONE POINT AND STAYS ABOVE IT
    grid = np.array([829.5, 830.0, 830.5])
    difference = np.array([2.0, 0.0, 3.0])

    # ACT
    status, crossover = crossover_tool._sustained_crossover(grid, difference)

    # ASSERT
    assert status == crossover_tool.STATUS_NIR_ABOVE
    assert crossover is None
