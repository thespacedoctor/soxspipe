"""Tests for the overlays of the merged-spectrum QC plot: the telluric bands, the Savitzky-Golay smoothing and the
legend handles."""

from __future__ import annotations

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pytest
from astropy import units as u
from astropy.table import Column, MaskedColumn

from soxspipe.commonutils.merged_spectrum_qc_overlays import (
    SAVGOL_MIN_WINDOW_BINS,
    SAVGOL_POLYORDER,
    SKYLINE_ALPHA,
    SPECTRUM_COLOUR_CALIBRATED,
    SPECTRUM_COLOUR_UNCALIBRATED,
    TELLURIC_BANDS_NM,
    merged_qc_legend_handles,
    savgol_smooth,
    shade_telluric_bands,
    to_float_array,
)

pytestmark = pytest.mark.unit


@pytest.fixture(autouse=True)
def close_figures() -> None:
    yield
    plt.close("all")


def _noisy_line(n: int = 400) -> np.ndarray:
    rng = np.random.default_rng(1)
    return np.sin(np.linspace(0.0, 6.0, n)) + rng.normal(0.0, 0.3, n)


def _window_of(n: int) -> int:
    """The window the smoothing uses for ``n`` bins, found from the filter's response to a single spike."""
    spike = np.zeros(n)
    spike[n // 2] = 1.0
    response = savgol_smooth(spike)
    return int(np.count_nonzero(response))


def test_smoothing_keeps_the_nan_gaps_of_the_input() -> None:
    # ARRANGE
    flux = _noisy_line()
    flux[100:110] = np.nan
    flux[250] = np.nan

    # ACT
    smoothed = savgol_smooth(flux)

    # ASSERT
    assert np.array_equal(np.isnan(smoothed), np.isnan(flux))
    assert np.isfinite(smoothed[np.isfinite(flux)]).all()


def test_smoothing_does_not_change_its_input() -> None:
    # ARRANGE
    flux = _noisy_line()
    flux[10] = np.nan
    before = flux.copy()

    # ACT
    smoothed = savgol_smooth(flux)

    # ASSERT
    assert np.array_equal(flux, before, equal_nan=True)
    assert smoothed is not flux


def test_smoothing_a_noisy_line_reduces_its_scatter() -> None:
    # ARRANGE
    flux = _noisy_line()

    # ACT
    smoothed = savgol_smooth(flux)

    # ASSERT
    assert np.std(np.diff(smoothed)) < 0.5 * np.std(np.diff(flux))


@pytest.mark.parametrize("makeColumn", [Column, MaskedColumn])
def test_smoothing_reads_the_value_of_a_unit_column_without_the_unit(makeColumn: type) -> None:
    # ARRANGE
    flux = _noisy_line()
    column = makeColumn(flux, unit=u.electron)

    # ACT
    smoothed = savgol_smooth(column)

    # ASSERT
    assert isinstance(smoothed, np.ndarray)
    assert not hasattr(smoothed, "unit")
    assert smoothed == pytest.approx(savgol_smooth(flux), nan_ok=True)


def test_smoothing_a_quantity_returns_a_plain_float_array() -> None:
    # ARRANGE
    quantity = _noisy_line() * u.electron

    # ACT
    smoothed = savgol_smooth(quantity)

    # ASSERT
    assert type(smoothed) is np.ndarray
    assert smoothed.dtype == float


def test_smoothing_a_masked_value_leaves_a_gap() -> None:
    # ARRANGE
    column = MaskedColumn(_noisy_line(), unit=u.electron, mask=np.arange(400) == 50)

    # ACT
    smoothed = savgol_smooth(column)

    # ASSERT
    assert np.isnan(smoothed[50])
    assert np.isfinite(np.delete(smoothed, 50)).all()


def test_smoothing_a_spectrum_with_fewer_finite_bins_than_the_window_is_all_nan() -> None:
    # ARRANGE
    flux = np.full(30, np.nan)
    flux[: SAVGOL_MIN_WINDOW_BINS - 1] = 1.0

    # ACT
    smoothed = savgol_smooth(flux)

    # ASSERT
    assert smoothed.shape == flux.shape
    assert np.isnan(smoothed).all()


@pytest.mark.parametrize("n", [50, 400, 1000, 5000, 20001])
def test_the_smoothing_window_is_odd_and_at_least_the_minimum(n: int) -> None:
    # ACT
    window = _window_of(n)

    # ASSERT
    assert window % 2 == 1
    assert window >= SAVGOL_MIN_WINDOW_BINS
    assert window > SAVGOL_POLYORDER


def test_the_smoothing_window_grows_with_the_length_of_the_spectrum() -> None:
    # ACT / ASSERT
    assert _window_of(20001) > _window_of(400)


def _panel(xMin: float, xMax: float) -> matplotlib.axes.Axes:
    fig, panel = plt.subplots()
    panel.set_xlim(xMin, xMax)
    return panel


def test_shading_draws_only_the_bands_that_overlap_the_wavelength_range() -> None:
    # ARRANGE
    panel = _panel(700.0, 800.0)

    # ACT
    drawn = shade_telluric_bands(panel, 700.0, 800.0)

    # ASSERT
    expected = [label for label, lower, upper in TELLURIC_BANDS_NM if upper > 700.0 and lower < 800.0]
    assert drawn
    assert len(panel.patches) == len(expected) == 2
    assert [text.get_text() for text in panel.texts] == expected


def test_shading_draws_nothing_and_says_so_when_no_band_is_in_range() -> None:
    # ARRANGE
    panel = _panel(500.0, 600.0)

    # ACT
    drawn = shade_telluric_bands(panel, 500.0, 600.0)

    # ASSERT
    assert drawn is False
    assert len(panel.patches) == 0
    assert len(panel.texts) == 0


def test_shading_puts_the_bands_behind_the_spectrum() -> None:
    # ARRANGE
    panel = _panel(700.0, 800.0)

    # ACT
    shade_telluric_bands(panel, 700.0, 800.0)

    # ASSERT
    assert all(patch.get_zorder() == 0 for patch in panel.patches)


def test_shading_does_not_move_the_axis_limits() -> None:
    # ARRANGE
    panel = _panel(700.0, 800.0)
    panel.set_ylim(-3.0, 9.0)

    # ACT
    shade_telluric_bands(panel, 700.0, 800.0)

    # ASSERT
    assert panel.get_xlim() == pytest.approx((700.0, 800.0))
    assert panel.get_ylim() == pytest.approx((-3.0, 9.0))


def test_a_band_label_sits_in_the_part_of_its_band_that_is_in_view() -> None:
    # ARRANGE
    panel = _panel(720.0, 800.0)

    # ACT
    shade_telluric_bands(panel, 720.0, 800.0)

    # ASSERT
    waterLabel = next(text for text in panel.texts if text.get_text() == "H$_2$O")
    assert waterLabel.get_position()[0] == pytest.approx((720.0 + 735.0) / 2)


def test_the_telluric_bands_are_ordered_labelled_and_in_air_nanometres() -> None:
    # ASSERT
    lowers = [lower for _, lower, _ in TELLURIC_BANDS_NM]
    assert lowers == sorted(lowers)
    assert all(lower < upper for _, lower, upper in TELLURIC_BANDS_NM)
    assert {label for label, _, _ in TELLURIC_BANDS_NM} == {"O$_2$ A", "O$_2$ B", "H$_2$O", "CO$_2$"}


def _labels(handles: list) -> list[str]:
    return [handle.get_label() for handle in handles]


def test_the_legend_handles_come_in_a_fixed_order_with_everything_present() -> None:
    # ACT
    handles = merged_qc_legend_handles(
        hasSmoothed=True,
        hasTellurics=True,
        hasJoins=True,
        hasCalibrationSkylines=True,
        hasOtherSkylines=True,
        hasMasked=True,
        spectrumColour="#2aa198",
    )

    # ASSERT
    assert _labels(handles) == [
        "spectrum",
        "Savitzky-Golay smoothed",
        "telluric band",
        "order join",
        "calibration skyline",
        "skyline",
        "masked (no data)",
    ]


def test_the_legend_lists_the_excluded_cells_in_orange_after_the_masked_cells() -> None:
    # ACT
    handles = merged_qc_legend_handles(
        hasSmoothed=False,
        hasTellurics=False,
        hasJoins=False,
        hasCalibrationSkylines=False,
        hasOtherSkylines=False,
        hasMasked=True,
        hasExcluded=True,
        spectrumColour="black",
    )

    # ASSERT
    assert _labels(handles) == ["spectrum", "masked (no data)", "masked pixel (not extracted)"]
    assert tuple(handles[-1].get_facecolor()) == matplotlib.colors.to_rgba("orange")


def test_the_legend_has_no_excluded_entry_unless_asked_for() -> None:
    # ACT
    handles = merged_qc_legend_handles(
        hasSmoothed=False,
        hasTellurics=False,
        hasJoins=False,
        hasCalibrationSkylines=False,
        hasOtherSkylines=False,
        hasMasked=True,
        spectrumColour="black",
    )

    # ASSERT
    assert "masked pixel (not extracted)" not in _labels(handles)


def test_the_legend_has_only_the_spectrum_and_the_smoothed_line_when_nothing_else_is_drawn() -> None:
    # ACT
    handles = merged_qc_legend_handles(
        hasSmoothed=True,
        hasTellurics=False,
        hasJoins=False,
        hasCalibrationSkylines=False,
        hasOtherSkylines=False,
        hasMasked=False,
        spectrumColour="#dc322f",
    )

    # ASSERT
    assert _labels(handles) == ["spectrum", "Savitzky-Golay smoothed"]


@pytest.mark.parametrize(
    ("flag", "label"),
    [
        ("hasTellurics", "telluric band"),
        ("hasJoins", "order join"),
        ("hasCalibrationSkylines", "calibration skyline"),
        ("hasOtherSkylines", "skyline"),
        ("hasMasked", "masked (no data)"),
    ],
)
def test_each_optional_legend_entry_appears_only_when_its_flag_is_set(flag: str, label: str) -> None:
    # ARRANGE
    flags = {
        "hasSmoothed": True,
        "hasTellurics": False,
        "hasJoins": False,
        "hasCalibrationSkylines": False,
        "hasOtherSkylines": False,
        "hasMasked": False,
    }

    # ACT
    withoutFlag = merged_qc_legend_handles(spectrumColour="black", **flags)
    withFlag = merged_qc_legend_handles(spectrumColour="black", **{**flags, flag: True})

    # ASSERT
    assert label not in _labels(withoutFlag)
    assert _labels(withFlag) == ["spectrum", "Savitzky-Golay smoothed", label]


def test_the_spectrum_handle_takes_the_colour_of_the_spectrum_line() -> None:
    # ACT
    handles = merged_qc_legend_handles(
        hasSmoothed=True,
        hasTellurics=False,
        hasJoins=False,
        hasCalibrationSkylines=False,
        hasOtherSkylines=False,
        hasMasked=False,
        spectrumColour="#dc322f",
    )

    # ASSERT
    assert handles[0].get_color() == "#dc322f"


def test_the_skyline_handles_are_more_visible_than_the_skylines_on_the_plot() -> None:
    # ACT
    handles = merged_qc_legend_handles(
        hasSmoothed=True,
        hasTellurics=False,
        hasJoins=False,
        hasCalibrationSkylines=True,
        hasOtherSkylines=True,
        hasMasked=False,
        spectrumColour="black",
    )

    # ASSERT
    skylineHandles = [handle for handle in handles if "skyline" in handle.get_label()]
    assert len(skylineHandles) == 2
    assert all(handle.get_alpha() > SKYLINE_ALPHA for handle in skylineHandles)
    assert [handle.get_color() for handle in skylineHandles] == ["blue", "grey"]


def test_two_runs_split_by_a_long_gap_are_each_smoothed_on_their_own() -> None:
    # ARRANGE
    flux = _noisy_line()
    flux[150:300] = np.nan
    firstRun, secondRun = flux[:150].copy(), flux[300:].copy()

    # ACT
    smoothed = savgol_smooth(flux)

    # ASSERT
    assert smoothed[:150] == pytest.approx(savgol_smooth(firstRun))
    assert smoothed[300:] == pytest.approx(savgol_smooth(secondRun))
    assert np.isnan(smoothed[150:300]).all()


def test_a_run_shorter_than_the_window_stays_nan_and_is_not_bridged() -> None:
    # ARRANGE
    flux = _noisy_line()
    flux[100] = np.nan
    flux[103] = np.nan
    short = slice(101, 103)

    # ACT
    smoothed = savgol_smooth(flux)

    # ASSERT
    assert np.isnan(smoothed[short]).all()
    assert np.isfinite(smoothed[:100]).all()
    assert np.isfinite(smoothed[104:]).all()
    assert smoothed[:100] == pytest.approx(savgol_smooth(flux[:100]))


def test_to_float_array_strips_units_and_turns_masked_values_into_nan() -> None:
    # ARRANGE
    column = MaskedColumn([1.0, 2.0, 3.0], unit=u.electron, mask=[False, True, False])

    # ACT
    values = to_float_array(column)

    # ASSERT
    assert type(values) is np.ndarray
    assert values.dtype == float
    assert values[0] == 1.0
    assert np.isnan(values[1])
    assert values[2] == 3.0


@pytest.mark.parametrize("values", [[1, 2, 3], np.array([1, 2, 3]), [1, 2, 3] * u.electron])
def test_to_float_array_returns_a_new_float_array_for_any_array_like(values: object) -> None:
    # ACT
    converted = to_float_array(values)

    # ASSERT
    assert converted.dtype == float
    assert converted.tolist() == [1.0, 2.0, 3.0]


def test_the_spectrum_colours_are_named_constants_for_the_two_kinds_of_plot() -> None:
    # ASSERT
    assert SPECTRUM_COLOUR_UNCALIBRATED == "#dc322f"
    assert SPECTRUM_COLOUR_CALIBRATED == "#2aa198"


def test_the_smoothed_legend_entry_is_left_out_when_nothing_was_smoothed() -> None:
    # ACT
    handles = merged_qc_legend_handles(
        hasSmoothed=False,
        hasTellurics=False,
        hasJoins=False,
        hasCalibrationSkylines=False,
        hasOtherSkylines=False,
        hasMasked=False,
        spectrumColour="black",
    )

    # ASSERT
    assert _labels(handles) == ["spectrum"]
