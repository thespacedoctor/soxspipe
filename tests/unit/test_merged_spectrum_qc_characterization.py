"""Characterization tests freezing the current rendering behaviour of
`plot_merged_spectrum_qc` in `soxspipe/commonutils/toolkit.py`, ahead of the DY-79 split of
that function into smaller helpers.

These tests pin current behaviour, including behaviour that looks like a
defect (noted inline as BUG-LIKE). They pin the matplotlib artists produced
-- figure sizes, axes, line data, colours, text and axis limits -- by spying
on `matplotlib.pyplot.figure` and inspecting the closed-but-inspectable
`Figure` objects it returns. The PDF output and the savefig/clf/close call
sequence are pinned in `tests/unit/test_toolkit_characterization.py`.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from astropy import units as u
from astropy.stats import sigma_clip, sigma_clipped_stats
from astropy.table import Column, MaskedColumn, Table
from matplotlib.backends.backend_agg import FigureCanvasAgg

from soxspipe.commonutils import toolkit
from soxspipe.commonutils.merged_spectrum_qc_overlays import (
    CALIBRATION_SKYLINE_ALPHA,
    SKYLINE_ALPHA,
    SKYLINE_LINEWIDTH,
    SPECTRUM_COLOUR_CALIBRATED,
    SPECTRUM_COLOUR_UNCALIBRATED,
    savgol_smooth,
)
from tests.unit._plot_spies import draw_instead_of_saving, probe_on_savefig, spy_figures
from tests.unit._qc_plot_builders import call_plot_merged_spectrum_qc, stub_merged_skylines, synthetic_merged_orders

pytestmark = pytest.mark.unit


@pytest.fixture(autouse=True)
def _no_pdf_write(monkeypatch: pytest.MonkeyPatch) -> None:
    """No test here reads the QC PDF, so lay the figure out without writing it. The real PDF write is pinned in
    `tests/unit/test_toolkit_characterization.py`."""
    draw_instead_of_saving(monkeypatch)


def _expected_flux_ylims(flux: np.ndarray) -> tuple[tuple[float, float], tuple[float, float]]:
    """Independently recompute the top-panel and middle-panel ylims from the
    same sigma-clip/sigma-clipped-stats calls the production code uses."""
    arrayMask = sigma_clip(flux, sigma_lower=3, sigma_upper=15.0, maxiters=1, cenfunc="mean", stdfunc="std")
    _, _, std = sigma_clipped_stats(flux, sigma=5.0, stdfunc="std", cenfunc="mean", maxiters=3)
    topYlim = (arrayMask.min() - 3 * std, arrayMask.max() + 3 * std)
    middleYlim = (max(arrayMask.min() * 0.5, 0), arrayMask.max() * 2)
    return topYlim, middleYlim


def _expected_snr_ylim(snr: np.ndarray) -> tuple[float, float]:
    """The SNR y limit comes from the smoothed SNR, because that is the line the panel draws."""
    mean, _, std = sigma_clipped_stats(savgol_smooth(snr), sigma=5.0, stdfunc="std", cenfunc="mean", maxiters=3)
    return (0.0, mean + 4 * std)


@pytest.mark.parametrize("fluxCalibrated", [False, True])
def test_plot_merged_spectrum_qc_figure_layout_size_dpi_and_axis_order(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch, fluxCalibrated: bool
) -> None:
    """The figure is 14x10in at 180dpi, with axes created in top/middle/bottom(SNR)/sky order. A flux-calibrated
    plot with no 2D spectrum has no middle row, so it has three axes."""
    figures = spy_figures(monkeypatch)
    stub_merged_skylines(monkeypatch)
    merged = synthetic_merged_orders()

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged, fluxCalibrated=fluxCalibrated)

    figure = figures[-1]
    assert tuple(figure.get_size_inches()) == (14.0, 10.0)
    assert figure.dpi == 180
    if fluxCalibrated:
        assert len(figure.axes) == 3
        top, bottom, sky = figure.axes
    else:
        assert len(figure.axes) == 4
        top, middle, bottom, sky = figure.axes
        assert middle.get_yscale() == "log"
    assert sky.get_yscale() == "log"
    assert bottom.get_ylabel() == "SNR"
    assert sky.get_ylabel() == "sky flux ($e^{-}$)"


@pytest.mark.parametrize("fluxCalibrated", [False, True])
def test_plot_merged_spectrum_qc_xlim_matches_wave_range_on_every_panel(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch, fluxCalibrated: bool
) -> None:
    figures = spy_figures(monkeypatch)
    stub_merged_skylines(monkeypatch)
    merged = synthetic_merged_orders()

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged, fluxCalibrated=fluxCalibrated)

    for axis in figures[-1].axes:
        assert axis.get_xlim() == pytest.approx((500.0, 600.0), rel=1e-12)


def test_plot_merged_spectrum_qc_wave_as_quantity_column_raises_type_error(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    """NOT PRACTICAL AS A `.value`-BRANCH CHARACTERIZATION TEST: a pandas
    column of per-row `astropy.units.Quantity` scalars (the shape the
    `try: ...min().value` fallback appears to defend against) cannot reach
    that fallback at all -- `ax.plot()` itself raises `TypeError` while
    building the line path, before any `set_xlim()` call runs. Pinned as a
    crash, not a `.value` codepath."""
    stub_merged_skylines(monkeypatch)
    merged = synthetic_merged_orders()
    merged["WAVE"] = pd.Series([value * u.nm for value in merged["WAVE"]])

    # THE TypeError FIRES AFTER THE FIGURE IS CREATED BUT BEFORE THE FUNCTION'S
    # OWN plt.close("all"), SO CLOSE IT HERE TO KEEP LATER TESTS ISOLATED
    try:
        with pytest.raises(TypeError):
            call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged)
    finally:
        plt.close("all")


def test_plot_merged_spectrum_qc_accepts_the_quantity_backed_columns_of_an_extracted_spectrum(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The stare recipe plots the merged spectrum straight from the extractor, whose columns are Quantity arrays
    stored in a float64 column, not a column of per-row Quantity scalars."""
    figures = spy_figures(monkeypatch)
    stub_merged_skylines(monkeypatch)
    plain = synthetic_merged_orders()
    merged = pd.DataFrame()
    merged["WAVE"] = plain["WAVE"].values * u.nm
    merged["FLUX_COUNTS"] = plain["FLUX_COUNTS"].values * u.electron
    merged["SNR"] = plain["SNR"].values * u.electron**0.5
    merged["SKY_COUNTS"] = plain["SKY_COUNTS"].values * u.electron

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged)

    assert figures[-1].axes[0].get_xlim() == pytest.approx((500.0, 600.0), rel=1e-12)


@pytest.mark.parametrize("fluxCalibrated", [False, True])
def test_plot_merged_spectrum_qc_ylim_and_yscale_pin_sigma_clipped_statistics(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch, fluxCalibrated: bool
) -> None:
    figures = spy_figures(monkeypatch)
    stub_merged_skylines(monkeypatch)
    merged = synthetic_merged_orders()

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged, fluxCalibrated=fluxCalibrated)

    if fluxCalibrated:
        top, bottom, sky = figures[-1].axes
    else:
        top, middle, bottom, sky = figures[-1].axes
    expectedTopYlim, expectedMiddleYlim = _expected_flux_ylims(merged["FLUX_COUNTS"].to_numpy())
    assert top.get_ylim() == pytest.approx(expectedTopYlim, rel=1e-12)
    if not fluxCalibrated:
        assert middle.get_ylim() == pytest.approx(expectedMiddleYlim, rel=1e-12)
        assert middle.get_yscale() == "log"

    expectedBottomYlim = _expected_snr_ylim(merged["SNR"].to_numpy())
    assert bottom.get_ylim() == pytest.approx(expectedBottomYlim, rel=1e-12)

    expectedSkyYlim = (10.0, merged["SKY_COUNTS"].max() * 1.1)
    assert sky.get_ylim() == pytest.approx(expectedSkyYlim, rel=1e-12)
    assert sky.get_yscale() == "log"


def test_plot_merged_spectrum_qc_sky_panel_has_no_line_and_pinned_default_ylim_when_sky_counts_absent(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    """When `SKY_COUNTS` is absent, the sky flux line is never drawn and the
    axis keeps matplotlib's own autoscaled default for an empty log-scale
    axis (recorded here as a literal, since it is not derived from the
    input data at all)."""
    figures = spy_figures(monkeypatch)
    stub_merged_skylines(monkeypatch)
    merged = synthetic_merged_orders(includeSky=False)

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged, orderJoins=False)

    sky = figures[-1].axes[3]
    # ONLY THE TWO SKYLINE AXVLINES ARE PRESENT; NO SKY-FLUX LINE IS DRAWN
    assert len(sky.lines) == 2
    assert sky.get_ylim() == pytest.approx((0.8912509381337456, 11.220184543019636), rel=1e-9)


@pytest.mark.parametrize(
    ("fluxCalibrated", "expectedLabelSuffix", "expectedTopColour", "expectedSkyColour"),
    [
        (False, "flux ($e^{-}$)", "#dc322f", "#859900"),
        (True, "flux (erg s$^{-1}$ cm$^{-2}$ $\\AA^{-1}$)", "#2aa198", "#2aa198"),
    ],
)
def test_plot_merged_spectrum_qc_labels_title_and_line_colours(
    tmp_path: Path,
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    fluxCalibrated: bool,
    expectedLabelSuffix: str,
    expectedTopColour: str,
    expectedSkyColour: str,
) -> None:
    figures = spy_figures(monkeypatch)
    stub_merged_skylines(monkeypatch)
    merged = synthetic_merged_orders()

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged, fluxCalibrated=fluxCalibrated)

    top, *_, bottom, sky = figures[-1].axes
    assert top.get_ylabel() == expectedLabelSuffix
    assert top.get_title() == "Optimally Extracted Order-Merged Object Spectrum (VIS)\nsynthetic"
    assert bottom.get_xlabel() == "wavelength (nm)"

    topFluxLine = top.lines[0]
    assert topFluxLine.get_color() == expectedTopColour
    skyFluxLine = sky.lines[0]
    assert skyFluxLine.get_color() == expectedSkyColour
    snrLine = bottom.lines[0]
    assert snrLine.get_color() == "black"


def _snr_text_for(monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object, qcTable: pd.DataFrame, arm: str) -> str:
    figures = spy_figures(monkeypatch)
    stub_merged_skylines(monkeypatch)

    call_plot_merged_spectrum_qc(
        monkeypatch, tmp_path, log, synthetic_merged_orders(), qcTable=qcTable, orderJoins=False, arm=arm
    )

    bottom = figures[-1].axes[2]
    snrTexts = [text for text in bottom.texts if ":" in text.get_text()]
    assert len(snrTexts) == 1
    return snrTexts[0].get_text()


def test_plot_merged_spectrum_qc_snr_text_lists_soxs_vis_orders_blue_to_red_with_their_bands(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    """GLOBAL comes first, then the VIS orders by wavelength (u, g, r, i), each labelled with its trace number
    and band; duplicate `(qc_name, qc_order)` rows keep the *last* occurrence's value."""
    qcTable = pd.DataFrame(
        {
            "qc_name": [
                "SNR MEDIAN",
                "SNR MEDIAN O4",
                "SNR MEDIAN O1",
                "SNR MEDIAN O3",
                "SNR MEDIAN O2",
                "SNR MEDIAN O3",
            ],
            "qc_order": [np.nan, 4, 1, 3, 2, 3],
            # THE SECOND O3 ROW (VALUE 9.0) MUST WIN OVER THE FIRST (5.0)
            "qc_value": [6.0, 4.0, 3.0, 5.0, 1.0, 9.0],
        }
    )

    text = _snr_text_for(monkeypatch, tmp_path, log, qcTable, arm="VIS")

    assert text == "GLOBAL: 6\n2 (u): 1\n3 (g): 9\n1 (r): 3\n4 (i): 4"


def test_plot_merged_spectrum_qc_snr_text_lists_other_arm_orders_by_number(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    qcTable = pd.DataFrame(
        {
            "qc_name": ["SNR MEDIAN", "SNR MEDIAN O12", "SNR MEDIAN O11"],
            "qc_order": [np.nan, 12, 11],
            "qc_value": [6.0, 5.0, 7.0],
        }
    )

    text = _snr_text_for(monkeypatch, tmp_path, log, qcTable, arm="NIR")

    assert text == "GLOBAL: 6\n11: 7\n12: 5"


def test_plot_merged_spectrum_qc_snr_text_absent_when_qc_table_is_false(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    figures = spy_figures(monkeypatch)
    stub_merged_skylines(monkeypatch)
    merged = synthetic_merged_orders()

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged, qcTable=False, orderJoins=False)

    bottom = figures[-1].axes[2]
    assert len(bottom.texts) == 0


def test_plot_merged_spectrum_qc_snr_text_absent_when_no_snr_median_rows(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    figures = spy_figures(monkeypatch)
    stub_merged_skylines(monkeypatch)
    merged = synthetic_merged_orders()
    qcTable = pd.DataFrame({"qc_name": ["OTHER"], "qc_order": ["GLOBAL"], "qc_value": [1.0]})

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged, qcTable=qcTable, orderJoins=False)

    bottom = figures[-1].axes[2]
    assert len(bottom.texts) == 0


def test_plot_merged_spectrum_qc_order_joins_draw_axvline_and_text_on_the_top_panel_only(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Each order join draws a dashed black `axvline` and an "ORDER JOIN" text on the top panel only, with the text
    placed at `(v + 5, 0.9 * ylim[1])` using the top panel's ylim at that point."""
    figures = spy_figures(monkeypatch)
    stub_merged_skylines(monkeypatch)
    merged = synthetic_merged_orders()

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged, orderJoins={"11-12": 550.0})

    top, middle, bottom, sky = figures[-1].axes
    expectedTopYlim, _ = _expected_flux_ylims(merged["FLUX_COUNTS"].to_numpy())

    joinLines = [line for line in top.lines if line.get_linestyle() == "--"]
    assert len(joinLines) == 1
    assert joinLines[0].get_color() == "black"
    assert joinLines[0].get_xdata()[0] == pytest.approx(550.0)
    joinTexts = [text for text in top.texts if text.get_text() == "ORDER JOIN"]
    assert len(joinTexts) == 1
    x, y = joinTexts[0].get_position()
    assert x == pytest.approx(555.0)
    assert y == pytest.approx(0.9 * expectedTopYlim[1], rel=1e-12)

    for panel in (middle, bottom, sky):
        assert not any(line.get_linestyle() == "--" for line in panel.lines)
        assert not any(text.get_text() == "ORDER JOIN" for text in panel.texts)


def test_plot_merged_spectrum_qc_skylines_isolated_vs_other_colour_and_alpha(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Isolated skylines draw faint blue lines (alpha 0.08, unchanged) and non-isolated ones draw grey lines at
    `SKYLINE_ALPHA`. Neither carries a label of its own: the figure legend uses proxy handles."""
    figures = spy_figures(monkeypatch)
    monkeypatch.setattr(
        toolkit,
        "get_skylines_dataframe",
        lambda log, settings, arm: pd.DataFrame({"WAVELENGTH": [520.0, 540.0], "ISOLATED": [True, False]}),
    )
    merged = synthetic_merged_orders()

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged, orderJoins=False)

    top = figures[-1].axes[0]
    isolatedLine = next(line for line in top.lines if line.get_xdata()[0] == pytest.approx(520.0))
    otherLine = next(line for line in top.lines if line.get_xdata()[0] == pytest.approx(540.0))
    assert isolatedLine.get_color() == "blue"
    assert isolatedLine.get_alpha() == CALIBRATION_SKYLINE_ALPHA == 0.08
    assert isolatedLine.get_linewidth() == otherLine.get_linewidth() == SKYLINE_LINEWIDTH
    assert otherLine.get_color() == "grey"
    assert otherLine.get_alpha() == SKYLINE_ALPHA == 0.25
    assert isolatedLine.get_label().startswith("_child")
    assert otherLine.get_label().startswith("_child")

    middle = figures[-1].axes[1]
    middleIsolatedLine = next(line for line in middle.lines if line.get_xdata()[0] == pytest.approx(520.0))
    # AN EMPTY-STRING LABEL IS TREATED BY MATPLOTLIB AS "NO LABEL", SO IT COMES
    # BACK AS AN AUTO-GENERATED "_childN" NAME RATHER THAN "" -- PIN THAT
    assert middleIsolatedLine.get_label().startswith("_child")


def test_plot_merged_spectrum_qc_skylines_drops_non_numeric_wavelengths(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    """`WAVELENGTH` values that fail `pd.to_numeric` are coerced to `NaN` and
    dropped, rather than raising or plotting at a bogus position."""
    figures = spy_figures(monkeypatch)
    monkeypatch.setattr(
        toolkit,
        "get_skylines_dataframe",
        lambda log, settings, arm: pd.DataFrame({"WAVELENGTH": [520.0, "not-a-number"], "ISOLATED": [True, True]}),
    )
    merged = synthetic_merged_orders()

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged, orderJoins=False)

    top = figures[-1].axes[0]
    skylineLines = [line for line in top.lines if line.get_color() == "blue"]
    assert len(skylineLines) == 1
    assert skylineLines[0].get_xdata()[0] == pytest.approx(520.0)


def test_plot_merged_spectrum_qc_debug_calls_show_before_savefig(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    order: list[str] = []
    monkeypatch.setattr(plt, "show", lambda *args, **kwargs: order.append("show"))
    realSavefig = plt.savefig

    def _savefig_spy(*args: object, **kwargs: object) -> object:
        order.append("savefig")
        return realSavefig(*args, **kwargs)

    monkeypatch.setattr(plt, "savefig", _savefig_spy)
    stub_merged_skylines(monkeypatch)
    merged = synthetic_merged_orders()

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged, debug=True)

    assert order == ["show", "savefig"]


@pytest.mark.parametrize(
    ("noddingSequence", "expectedSuffix"),
    [(False, ""), ("_AB", "_AB")],
)
def test_plot_merged_spectrum_qc_filename_suffix_reflects_nodding_sequence(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch, noddingSequence, expectedSuffix: str
) -> None:
    spy_figures(monkeypatch)
    stub_merged_skylines(monkeypatch)
    merged = synthetic_merged_orders()

    _, outputPath = call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged, noddingSequence=noddingSequence)

    assert outputPath == str(tmp_path / f"synthetic_EXTRACTED_MERGED_QC_PLOT{expectedSuffix}.pdf")


@pytest.mark.parametrize("fluxCalibrated", [False, True])
def test_plot_merged_spectrum_qc_prints_extraction_notes_under_the_figure(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch, fluxCalibrated: bool
) -> None:
    """The notes are printed under the figure, and they take no axes row: an uncalibrated plot keeps its four axes."""
    probes = probe_on_savefig(
        monkeypatch, lambda figure: ([text.get_text() for text in figure.texts], len(figure.axes))
    )
    stub_merged_skylines(monkeypatch)
    merged = synthetic_merged_orders()
    notes = ["[A1] WARNING: Order skipped: 12", "[B1] ERROR: spill"]

    call_plot_merged_spectrum_qc(
        monkeypatch, tmp_path, log, merged, fluxCalibrated=fluxCalibrated, extractionNotes=notes
    )

    assert probes == [(notes, 3 if fluxCalibrated else 4)]


@pytest.mark.parametrize("notes", [None, []])
def test_plot_merged_spectrum_qc_without_notes_draws_no_figure_text(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch, notes: object
) -> None:
    probes = probe_on_savefig(monkeypatch, lambda figure: list(figure.texts))
    stub_merged_skylines(monkeypatch)

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, synthetic_merged_orders(), extractionNotes=notes)

    assert probes == [[]]


@pytest.mark.parametrize(
    ("overrides", "expectedTitle"),
    [
        ({}, "Optimally Extracted Order-Merged Object Spectrum (VIS)\nsynthetic"),
        ({"boxcarExtraction": True}, "Robust Boxcar Extracted Order-Merged Object Spectrum (VIS)\nsynthetic"),
    ],
    ids=["default-optimal", "boxcar-fallback"],
)
def test_plot_merged_spectrum_qc_title_names_the_extraction_method(
    tmp_path: Path,
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    overrides: dict[str, object],
    expectedTitle: str,
) -> None:
    figures = spy_figures(monkeypatch)
    stub_merged_skylines(monkeypatch)

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, synthetic_merged_orders(), **overrides)

    assert figures[-1].axes[0].get_title() == expectedTitle


def _plot_top_panel_lines(top: object) -> list:
    """The flux lines of the top panel: the lines that are not skyline or order-join markers."""
    return [line for line in top.lines if line.get_color() not in ("blue", "grey", "black")]


@pytest.mark.parametrize("fluxCalibrated", [False, True])
def test_plot_merged_spectrum_qc_top_panel_overplots_the_smoothed_flux_on_the_raw_flux(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch, fluxCalibrated: bool
) -> None:
    figures = spy_figures(monkeypatch)
    stub_merged_skylines(monkeypatch)
    merged = synthetic_merged_orders()

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged, fluxCalibrated=fluxCalibrated)

    top = figures[-1].axes[0]
    rawLine, smoothedLine = _plot_top_panel_lines(top)
    assert rawLine.get_ydata() == pytest.approx(merged["FLUX_COUNTS"].to_numpy())
    assert smoothedLine.get_ydata() == pytest.approx(savgol_smooth(merged["FLUX_COUNTS"].to_numpy()), nan_ok=True)
    assert smoothedLine.get_zorder() > rawLine.get_zorder()
    assert smoothedLine.get_linewidth() > rawLine.get_linewidth()
    assert smoothedLine.get_color() != rawLine.get_color()
    assert top.get_ylim() == pytest.approx(_expected_flux_ylims(merged["FLUX_COUNTS"].to_numpy())[0], rel=1e-12)


def test_plot_merged_spectrum_qc_snr_panel_draws_one_smoothed_line_in_place_of_the_raw_snr(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    figures = spy_figures(monkeypatch)
    stub_merged_skylines(monkeypatch)
    merged = synthetic_merged_orders()

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged, orderJoins=False)

    bottom = figures[-1].axes[2]
    snrLines = [line for line in bottom.lines if line.get_color() not in ("blue", "grey")]
    assert len(snrLines) == 1
    assert snrLines[0].get_ydata() == pytest.approx(savgol_smooth(merged["SNR"].to_numpy()), nan_ok=True)
    assert snrLines[0].get_ydata() != pytest.approx(merged["SNR"].to_numpy(), nan_ok=True)


def test_plot_merged_spectrum_qc_snr_panel_draws_the_raw_snr_when_it_is_too_short_to_smooth(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    figures = spy_figures(monkeypatch)
    stub_merged_skylines(monkeypatch)
    merged = synthetic_merged_orders().iloc[:5].reset_index(drop=True)

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged, orderJoins=False)

    bottom = figures[-1].axes[2]
    snrLines = [line for line in bottom.lines if line.get_color() not in ("blue", "grey")]
    assert len(snrLines) == 1
    assert snrLines[0].get_ydata() == pytest.approx(merged["SNR"].to_numpy())
    assert all(np.isfinite(bottom.get_ylim()))


def test_plot_merged_spectrum_qc_snr_panel_keeps_a_finite_ylim_when_no_snr_is_finite(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    figures = spy_figures(monkeypatch)
    stub_merged_skylines(monkeypatch)
    merged = synthetic_merged_orders()
    merged["SNR"] = np.nan

    # ACT
    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged, orderJoins=False)

    # ASSERT
    bottom = figures[-1].axes[2]
    assert bottom.get_ylim() == pytest.approx((0.0, 1.0))


def test_plot_merged_spectrum_qc_shades_and_labels_the_telluric_bands_on_the_top_panel_only(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    figures = spy_figures(monkeypatch)
    stub_merged_skylines(monkeypatch)
    merged = synthetic_merged_orders()
    merged["WAVE"] = np.linspace(700.0, 800.0, len(merged.index))

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged, orderJoins=False)

    top, middle, bottom, sky = figures[-1].axes
    assert len(top.patches) == 2
    assert sorted(text.get_text() for text in top.texts) == ["H$_2$O", "O$_2$ A"]
    for panel in (middle, bottom, sky):
        assert len(panel.patches) == 0


def _legend_labels(axes: object) -> list[str]:
    legend = axes.get_legend()
    return [] if legend is None else [text.get_text() for text in legend.get_texts()]


def test_plot_merged_spectrum_qc_legend_sits_below_the_sky_panel_in_one_row(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    figures = spy_figures(monkeypatch)
    monkeypatch.setattr(
        toolkit,
        "get_skylines_dataframe",
        lambda log, settings, arm: pd.DataFrame({"WAVELENGTH": [740.0], "ISOLATED": [False]}),
    )
    merged = synthetic_merged_orders()
    merged["WAVE"] = np.linspace(700.0, 800.0, len(merged.index))

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged, orderJoins={"11-12": 750.0})

    top, middle, bottom, sky = figures[-1].axes
    assert _legend_labels(sky) == [
        "spectrum",
        "Savitzky-Golay smoothed",
        "telluric band",
        "order join",
        "skyline",
    ]
    assert all(panel.get_legend() is None for panel in (top, middle, bottom))
    legend = sky.get_legend()
    # A CLOSED FIGURE HAS A PLAIN FigureCanvasBase IN MATPLOTLIB 3.11, SO ATTACH AN AGG CANVAS FOR THE RENDERER
    canvas = FigureCanvasAgg(figures[-1])
    canvas.draw()
    renderer = canvas.get_renderer()
    assert legend.get_window_extent(renderer).y1 <= sky.get_window_extent(renderer).y0
    assert legend.get_window_extent(renderer).y1 <= sky.xaxis.label.get_window_extent(renderer).y0
    rowPositions = {round(text.get_window_extent(renderer).y0) for text in legend.get_texts()}
    assert len(rowPositions) == 1


def test_plot_merged_spectrum_qc_legend_lists_every_marker_the_plot_draws(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    figures = spy_figures(monkeypatch)
    stub_merged_skylines(monkeypatch)
    merged = synthetic_merged_orders()
    merged["WAVE"] = np.linspace(700.0, 800.0, len(merged.index))
    monkeypatch.setattr(
        toolkit,
        "get_skylines_dataframe",
        lambda log, settings, arm: pd.DataFrame({"WAVELENGTH": [720.0, 740.0], "ISOLATED": [True, False]}),
    )

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged, orderJoins={"11-12": 750.0})

    assert _legend_labels(figures[-1].axes[-1]) == [
        "spectrum",
        "Savitzky-Golay smoothed",
        "telluric band",
        "order join",
        "calibration skyline",
        "skyline",
    ]


def test_plot_merged_spectrum_qc_legend_leaves_out_what_the_plot_does_not_draw(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    figures = spy_figures(monkeypatch)
    monkeypatch.setattr(
        toolkit,
        "get_skylines_dataframe",
        lambda log, settings, arm: pd.DataFrame({"WAVELENGTH": [], "ISOLATED": []}),
    )

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, synthetic_merged_orders(), orderJoins=False)

    assert _legend_labels(figures[-1].axes[-1]) == ["spectrum", "Savitzky-Golay smoothed"]


def test_plot_merged_spectrum_qc_legend_leaves_out_the_smoothed_entry_when_nothing_could_be_smoothed(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    figures = spy_figures(monkeypatch)
    stub_merged_skylines(monkeypatch)
    merged = synthetic_merged_orders().iloc[:5].reset_index(drop=True)

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged, orderJoins=False)

    labels = _legend_labels(figures[-1].axes[-1])
    assert "Savitzky-Golay smoothed" not in labels
    assert labels[0] == "spectrum"


@pytest.mark.parametrize(
    ("fluxCalibrated", "expectedColour"),
    [(False, SPECTRUM_COLOUR_UNCALIBRATED), (True, SPECTRUM_COLOUR_CALIBRATED)],
)
def test_plot_merged_spectrum_qc_spectrum_legend_handle_and_line_share_the_named_colour(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch, fluxCalibrated: bool, expectedColour: str
) -> None:
    figures = spy_figures(monkeypatch)
    stub_merged_skylines(monkeypatch)

    call_plot_merged_spectrum_qc(
        monkeypatch, tmp_path, log, synthetic_merged_orders(), fluxCalibrated=fluxCalibrated, orderJoins=False
    )

    figure = figures[-1]
    assert figure.axes[0].lines[0].get_color() == expectedColour
    assert figure.axes[-1].get_legend().legend_handles[0].get_color() == expectedColour


def test_plot_merged_spectrum_qc_short_snr_fallback_keeps_the_mask_and_drops_the_unit(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    figures = spy_figures(monkeypatch)
    stub_merged_skylines(monkeypatch)
    plain = synthetic_merged_orders().iloc[:5]
    merged = Table(
        {
            "WAVE": Column(plain["WAVE"].to_numpy(), unit=u.nm),
            "FLUX_COUNTS": Column(plain["FLUX_COUNTS"].to_numpy(), unit=u.electron),
            "SNR": MaskedColumn(plain["SNR"].to_numpy(), unit=u.electron**0.5, mask=[False, False, True, False, False]),
            "SKY_COUNTS": Column(plain["SKY_COUNTS"].to_numpy(), unit=u.electron),
        }
    )

    call_plot_merged_spectrum_qc(monkeypatch, tmp_path, log, merged, orderJoins=False)

    bottom = figures[-1].axes[2]
    snrLine = next(line for line in bottom.lines if line.get_color() == "black")
    ydata = np.asarray(snrLine.get_ydata(), dtype=float)
    assert np.isnan(ydata[2])
    assert ydata[[0, 1, 3, 4]] == pytest.approx(plain["SNR"].to_numpy()[[0, 1, 3, 4]])
    assert all(np.isfinite(bottom.get_ylim()))
