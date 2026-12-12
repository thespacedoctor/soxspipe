"""The order joins and the 30 brightest sky lines of the Phase 3 preview (DY-2744).

The joins come from the ``ESO QC ORDER JOIN`` cards of the arm spectra and are marked on the spectrum row only. The
preview marks 30 sky lines in all, shared between the arms by the wavelength span each arm has in the picture, the
brightest lines of each arm first, all in one style.
"""

from __future__ import annotations

import logging
from pathlib import Path

import pandas as pd
import pytest
from matplotlib.axes import Axes
from matplotlib.colors import to_rgba
from matplotlib.figure import Figure

from soxspipe.commonutils import phase3_preview, toolkit
from soxspipe.commonutils import phase3_preview_panels as panels
from soxspipe.commonutils.merged_spectrum_qc_overlays import merged_qc_legend_handles
from soxspipe.commonutils.phase3_preview import preview_figure, write_preview_png
from tests.unit.test_phase3_preview import (
    JOINED_NAME,
    PRODUCT_END_NM,
    WAVE_START_NM,
    _header,
    _image_axes,
    _joined_sources,
    _projection,
    _single_source,
    _spectrum_axes,
)

pytestmark = pytest.mark.unit

SETTINGS = {"instrument": "soxs"}
JOIN_LABEL = "order join"
SKYLINE_LABEL = "skyline"
CALIBRATION_SKYLINE_LABEL = "calibration skyline"


def _dashed_join_lines(axes: Axes) -> list[float]:
    """The wavelengths of the dashed black lines of the axes, which are the order joins."""
    return sorted(
        float(line.get_xdata()[0])
        for line in axes.lines
        if line.get_linestyle() == "--" and line.get_color() == "black"
    )


def _join_labels(axes: Axes) -> list[str]:
    """The "ORDER JOIN" texts of the axes, apart from the labels of the telluric bands."""
    return [text.get_text() for text in axes.texts if text.get_text() == "ORDER JOIN"]


def _skyline_wavelengths(axes: Axes) -> list[float]:
    """The wavelengths of the solid vertical lines of the axes, which are the sky lines."""
    return sorted(
        float(line.get_xdata()[0])
        for line in axes.lines[2:]
        if line.get_linestyle() == "-" and len(set(line.get_xdata())) == 1
    )


def _legend_labels(figure: Figure) -> list[str]:
    return [text.get_text() for text in figure.axes[-1].get_legend().get_texts()]


def _join_figure(orderJoins: tuple[float, ...], isJoined: bool, tmp_path: Path) -> Figure:
    projection = _projection(hasExposure=isJoined)
    sources = _joined_sources(tmp_path) if isJoined else _single_source(tmp_path)
    return preview_figure(projection, _header(None if isJoined else "NIR"), sources, orderJoins=orderJoins)


def test_the_order_joins_are_marked_on_the_spectrum_row_only(tmp_path: Path) -> None:
    # ARRANGE, ACT
    figure = _join_figure((745.0, 755.0), isJoined=False, tmp_path=tmp_path)

    # ASSERT
    assert _dashed_join_lines(_spectrum_axes(figure)) == [745.0, 755.0]
    assert _join_labels(_spectrum_axes(figure)) == ["ORDER JOIN", "ORDER JOIN"]
    for other in figure.axes[1:]:
        assert _dashed_join_lines(other) == []
        assert _join_labels(other) == []


def test_the_legend_names_the_order_joins_when_the_preview_marks_any(tmp_path: Path) -> None:
    # ARRANGE, ACT
    figure = _join_figure((745.0,), isJoined=False, tmp_path=tmp_path)

    # ASSERT
    assert JOIN_LABEL in _legend_labels(figure)


@pytest.mark.parametrize("orderJoins", [(), None], ids=["empty", "omitted"])
def test_a_preview_with_no_order_joins_has_no_join_marks_and_no_legend_entry(
    tmp_path: Path, orderJoins: tuple[float, ...] | None
) -> None:
    # ARRANGE
    projection = _projection()
    kwargs = {} if orderJoins is None else {"orderJoins": orderJoins}

    # ACT
    figure = preview_figure(projection, _header("NIR"), _single_source(tmp_path), **kwargs)

    # ASSERT
    assert all(_dashed_join_lines(axes) == [] for axes in figure.axes)
    assert JOIN_LABEL not in _legend_labels(figure)


def test_a_join_outside_the_wavelength_range_of_the_product_is_not_marked(tmp_path: Path) -> None:
    # ARRANGE
    outside = (WAVE_START_NM - 1.0, PRODUCT_END_NM + 1.0, float("nan"))

    # ACT
    figure = _join_figure((*outside, 750.0), isJoined=False, tmp_path=tmp_path)

    # ASSERT
    assert _dashed_join_lines(_spectrum_axes(figure)) == [750.0]


def test_a_joined_product_marks_the_joins_of_both_arms_inside_its_range(tmp_path: Path) -> None:
    # ARRANGE
    visJoin, nirJoin, belowProduct = 745.0, 755.0, 600.0

    # ACT
    figure = _join_figure((belowProduct, visJoin, nirJoin), isJoined=True, tmp_path=tmp_path)

    # ASSERT
    assert len(_image_axes(figure)) == 2
    assert _dashed_join_lines(_spectrum_axes(figure)) == [visJoin, nirJoin]
    assert JOIN_LABEL in _legend_labels(figure)


def test_a_failure_to_mark_the_joins_is_not_hidden(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    # ARRANGE
    def explode(*args: object, **kwargs: object) -> None:
        raise RuntimeError("a bug in the join marks")

    monkeypatch.setattr(toolkit, "mark_order_joins", explode)

    # ACT AND ASSERT
    with pytest.raises(RuntimeError, match="join marks"):
        _join_figure((745.0,), isJoined=False, tmp_path=tmp_path)


def test_write_preview_png_passes_the_order_joins_to_the_figure(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    # ARRANGE
    seen: list[object] = []
    realFigure = phase3_preview.preview_figure

    def spy(*args: object, **kwargs: object) -> Figure:
        seen.append(kwargs["orderJoins"])
        return realFigure(*args, **kwargs)

    monkeypatch.setattr(phase3_preview, "preview_figure", spy)

    # ACT
    write_preview_png(_projection(hasExposure=True), tmp_path / JOINED_NAME, _header(), orderJoins=(745.0,))

    # ASSERT
    assert seen == [(745.0,)]


@pytest.mark.parametrize(
    ("spans", "expected"),
    [
        ([10.0, 10.0, 10.0], [10, 10, 10]),
        ([2.0, 1.0], [20, 10]),
        ([1.0, 2.0, 4.0], [4, 9, 17]),
        ([1.0], [30]),
        ([0.0, 0.0], [15, 15]),
    ],
    ids=["even", "two to one", "largest remainder", "one arm", "no span"],
)
def test_the_skyline_shares_follow_the_spans_and_add_up_to_the_count(spans: list[float], expected: list[int]) -> None:
    # ARRANGE, ACT
    shares = panels.skyline_shares(spans)

    # ASSERT
    assert shares == expected
    assert sum(shares) == panels.PREVIEW_SKYLINE_COUNT == 30


def _skyline_table(wavelengths: list[float], fluxes: list[float]) -> pd.DataFrame:
    return pd.DataFrame({"WAVELENGTH": wavelengths, "FLUX": fluxes, "ISOLATED": [True] * len(wavelengths)})


def _stub_tables(monkeypatch: pytest.MonkeyPatch, tables: dict[str, pd.DataFrame]) -> None:
    monkeypatch.setattr(toolkit, "get_skylines_dataframe", lambda log, settings, arm: tables[arm].copy())


def test_the_skylines_are_split_between_the_arms_by_span_and_the_brightest_lines_of_each_are_kept(
    monkeypatch: pytest.MonkeyPatch, log: object
) -> None:
    # ARRANGE: THE FLUX RISES WITH THE WAVELENGTH, SO THE BRIGHTEST LINES OF AN ARM ARE ITS LAST 20 AND 10
    vis = _skyline_table([400.0 + 10 * i for i in range(40)], [float(i) for i in range(40)])
    nir = _skyline_table([800.0 + 5 * i for i in range(40)], [float(i) for i in range(40)])
    _stub_tables(monkeypatch, {"VIS": vis, "NIR": nir})

    # ACT
    skylines = panels.load_skylines(log, SETTINGS, {"VIS": (400.0, 800.0), "NIR": (800.0, 1000.0)})

    # ASSERT
    assert len(skylines) == 30
    wavelength = skylines["WAVELENGTH"]
    assert wavelength[wavelength < 800.0].tolist() == [600.0 + 10 * i for i in range(20)]
    assert wavelength[wavelength >= 800.0].tolist() == [800.0 + 5 * i for i in range(30, 40)]


def test_every_kept_skyline_is_an_ordinary_one(monkeypatch: pytest.MonkeyPatch, log: object) -> None:
    # ARRANGE: THE TABLE FLAGS EVERY LINE AS A CALIBRATION LINE
    _stub_tables(monkeypatch, {"NIR": _skyline_table([750.0, 751.0, 752.0], [3.0, 2.0, 1.0])})

    # ACT
    skylines = panels.load_skylines(log, SETTINGS, {"NIR": (700.0, 800.0)})

    # ASSERT
    assert not skylines["ISOLATED"].any()
    assert list(skylines.columns) == ["WAVELENGTH", "ISOLATED"]


def test_a_bright_line_outside_the_span_of_its_arm_does_not_take_a_place(
    monkeypatch: pytest.MonkeyPatch, log: object
) -> None:
    # ARRANGE
    table = _skyline_table([100.0, 750.0, 751.0], [99.0, 2.0, 1.0])
    _stub_tables(monkeypatch, {"NIR": table})

    # ACT
    skylines = panels.load_skylines(log, SETTINGS, {"NIR": (700.0, 800.0)})

    # ASSERT
    assert skylines["WAVELENGTH"].tolist() == [750.0, 751.0]


def test_an_arm_whose_table_cannot_be_read_gives_its_share_to_the_other_arm(
    monkeypatch: pytest.MonkeyPatch, log: object
) -> None:
    # ARRANGE
    nir = _skyline_table([800.0 + i for i in range(40)], [float(i) for i in range(40)])

    def tables(log: object, settings: object, arm: str) -> pd.DataFrame:
        if arm == "VIS":
            raise FileNotFoundError("no table")
        return nir

    monkeypatch.setattr(toolkit, "get_skylines_dataframe", tables)

    # ACT
    skylines = panels.load_skylines(log, SETTINGS, {"VIS": (400.0, 800.0), "NIR": (800.0, 1000.0)})

    # ASSERT
    assert len(skylines) == 30
    assert any(level == "warning" and "VIS" in message for level, message in log.messages)


def test_no_settings_give_no_skylines(log: object) -> None:
    # ARRANGE, ACT, ASSERT
    assert panels.load_skylines(log, None, {"NIR": (700.0, 800.0)}) is None


def test_the_preview_of_a_single_arm_product_marks_only_30_skylines_in_one_style(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object
) -> None:
    # ARRANGE: 50 LINES IN THE RANGE OF THE PRODUCT, SOME FLAGGED AS CALIBRATION LINES
    wave = [WAVE_START_NM + 0.3 * i for i in range(50)]
    table = pd.DataFrame({"WAVELENGTH": wave, "FLUX": range(50), "ISOLATED": [i % 2 == 0 for i in range(50)]})
    _stub_tables(monkeypatch, {"NIR": table})

    # ACT
    figure = preview_figure(_projection(), _header("NIR"), _single_source(tmp_path), logging.getLogger("t"), SETTINGS)

    # ASSERT
    assert _skyline_wavelengths(_spectrum_axes(figure)) == sorted(wave[20:])
    assert SKYLINE_LABEL in _legend_labels(figure)
    assert CALIBRATION_SKYLINE_LABEL not in _legend_labels(figure)


def test_the_preview_of_a_joined_product_shares_the_30_skylines_by_the_span_of_each_arm_panel(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    # ARRANGE: THE PANELS MEET AT 750 nm, WITH THE SPANS 10 AND 9.5 nm, SO THE ARMS TAKE 15 LINES EACH
    visWave = [740.0 + 0.2 * i for i in range(50)]
    nirWave = [750.2 + 0.2 * i for i in range(47)]
    _stub_tables(
        monkeypatch,
        {
            "VIS": _skyline_table(visWave, [float(i) for i in range(50)]),
            "NIR": _skyline_table(nirWave, [float(i) for i in range(47)]),
        },
    )

    # ACT
    figure = preview_figure(
        _projection(hasExposure=True), _header(), _joined_sources(tmp_path), logging.getLogger("t"), SETTINGS
    )

    # ASSERT
    marked = _skyline_wavelengths(_spectrum_axes(figure))
    assert len(marked) == 30
    assert [wavelength for wavelength in marked if wavelength <= 750.0] == pytest.approx(visWave[-15:])
    assert [wavelength for wavelength in marked if wavelength > 750.0] == pytest.approx(nirWave[-15:])
    assert CALIBRATION_SKYLINE_LABEL not in _legend_labels(figure)


@pytest.mark.parametrize("isJoined", [True, False])
def test_the_skyline_span_of_each_arm_is_its_panel_in_a_joined_product_and_the_whole_range_in_a_single_arm_one(
    tmp_path: Path, isJoined: bool
) -> None:
    # ARRANGE
    arms = ("VIS", "NIR") if isJoined else ("NIR",)
    sources = _joined_sources(tmp_path) if isJoined else _single_source(tmp_path)
    frame = pd.DataFrame({"WAVE": [WAVE_START_NM, PRODUCT_END_NM], "SNR": [1.0, 1.0]})
    images = panels.load_arm_images(sources, arms, frame, True, logging.getLogger("t"))
    waveRange = (WAVE_START_NM, PRODUCT_END_NM)

    # ACT
    ranges = panels.skyline_arm_ranges(images, waveRange)

    # ASSERT
    if isJoined:
        assert ranges == panels.arm_wave_ranges(images, waveRange)
    else:
        assert ranges == {"NIR": waveRange}


def test_the_skyline_span_of_a_joined_product_with_no_usable_image_is_the_whole_range_for_each_arm() -> None:
    # ARRANGE
    waveRange = (WAVE_START_NM, PRODUCT_END_NM)

    # ACT
    ranges = panels.skyline_arm_ranges({"VIS": None, "NIR": None}, waveRange)

    # ASSERT
    assert ranges == {"VIS": waveRange, "NIR": waveRange}


@pytest.mark.parametrize(
    ("spans", "expected"),
    [([float("nan"), 10.0], [0, 30]), ([float("inf"), 10.0], [0, 30]), ([float("nan"), float("inf")], [15, 15])],
    ids=["nan", "inf", "none finite"],
)
def test_a_span_that_is_not_finite_counts_as_no_span_when_the_skylines_are_shared(
    spans: list[float], expected: list[int]
) -> None:
    # ARRANGE, ACT
    shares = panels.skyline_shares(spans)

    # ASSERT
    assert shares == expected


def test_slots_an_arm_cannot_fill_go_to_the_arm_that_has_more_lines_in_its_span(
    monkeypatch: pytest.MonkeyPatch, log: object
) -> None:
    # ARRANGE: EQUAL SPANS GIVE 15 EACH, BUT THE VIS ARM HAS 5 LINES IN ITS SPAN
    vis = _skyline_table([400.0 + 10 * i for i in range(5)], [float(i) for i in range(5)])
    nir = _skyline_table([800.0 + 2 * i for i in range(100)], [float(i) for i in range(100)])
    _stub_tables(monkeypatch, {"VIS": vis, "NIR": nir})

    # ACT
    skylines = panels.load_skylines(log, SETTINGS, {"VIS": (400.0, 800.0), "NIR": (800.0, 1200.0)})

    # ASSERT
    wavelength = skylines["WAVELENGTH"]
    assert len(skylines) == 30
    assert (wavelength < 800.0).sum() == 5
    assert wavelength[wavelength >= 800.0].tolist() == [800.0 + 2 * i for i in range(75, 100)]


def test_every_line_is_marked_when_the_arms_have_fewer_than_30(monkeypatch: pytest.MonkeyPatch, log: object) -> None:
    # ARRANGE
    _stub_tables(
        monkeypatch,
        {"VIS": _skyline_table([450.0, 460.0], [1.0, 2.0]), "NIR": _skyline_table([900.0], [3.0])},
    )

    # ACT
    skylines = panels.load_skylines(log, SETTINGS, {"VIS": (400.0, 800.0), "NIR": (800.0, 1200.0)})

    # ASSERT
    assert skylines["WAVELENGTH"].tolist() == [450.0, 460.0, 900.0]


def test_a_line_on_the_boundary_of_two_arms_is_marked_once(monkeypatch: pytest.MonkeyPatch, log: object) -> None:
    # ARRANGE: BOTH TABLES HOLD THE LINE AT 800 nm, WHERE THE TWO PANELS MEET, AND IT IS THE BRIGHTEST OF EACH
    vis = _skyline_table([800.0, *(500.0 + i for i in range(40))], [99.0, *(float(i) for i in range(40))])
    nir = _skyline_table([800.0, *(900.0 + i for i in range(40))], [99.0, *(float(i) for i in range(40))])
    _stub_tables(monkeypatch, {"VIS": vis, "NIR": nir})

    # ACT
    skylines = panels.load_skylines(log, SETTINGS, {"VIS": (400.0, 800.0), "NIR": (800.0, 1200.0)})

    # ASSERT
    assert len(skylines) == 30
    assert skylines["WAVELENGTH"].is_unique
    assert (skylines["WAVELENGTH"] == 800.0).sum() == 1


def test_the_skylines_of_the_figure_without_2d_images_are_chosen_again_for_the_whole_range_of_each_arm(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object
) -> None:
    # ARRANGE: THE PANELS MEET AT 745 nm, SO WITH THE IMAGES THE ARMS SHARE THE LINES 8 TO 22; WITHOUT THEM, 15 EACH
    visWave = [WAVE_START_NM + 0.3 * i for i in range(65)]
    nirWave = [WAVE_START_NM + 0.1 + 0.3 * i for i in range(65)]
    _stub_tables(
        monkeypatch,
        {
            "VIS": _skyline_table(visWave, [float(i) for i in range(65)]),
            "NIR": _skyline_table(nirWave, [float(i) for i in range(65)]),
        },
    )

    def explode(*args: object, **kwargs: object) -> None:
        raise RuntimeError("odd")

    monkeypatch.setattr("soxspipe.commonutils.phase3_preview_panels.draw_rectified_2d_panel", explode)
    sources = _joined_sources(tmp_path, visEndNm=745.0, nirStartNm=745.0)

    # ACT
    figure = preview_figure(_projection(hasExposure=True), _header(), sources, log, SETTINGS)

    # ASSERT
    assert _image_axes(figure) == []
    marked = _skyline_wavelengths(_spectrum_axes(figure))
    assert len(marked) == 30
    assert sum(wavelength in visWave for wavelength in marked) == 15
    assert sum(wavelength in nirWave for wavelength in marked) == 15


def test_the_skylines_of_the_preview_are_drawn_medium_grey_behind_the_data_on_every_marked_row(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object
) -> None:
    # ARRANGE
    _stub_tables(monkeypatch, {"NIR": _skyline_table([745.0, 750.0], [1.0, 2.0])})

    # ACT
    figure = preview_figure(_projection(), _header("NIR"), _single_source(tmp_path), log, SETTINGS)

    # ASSERT
    marked = [axes for axes in figure.axes if _skyline_wavelengths(axes)]
    assert len(marked) == 3
    for axes in marked:
        lines = [line for line in axes.lines if line.get_xdata()[0] in (745.0, 750.0)]
        assert len(lines) == 2
        for line in lines:
            assert to_rgba(line.get_color()) == to_rgba("#808080")
            assert line.get_alpha() == pytest.approx(0.6)
            assert line.get_linewidth() == pytest.approx(0.6)
            assert line.get_zorder() == 0


def test_the_legend_handle_of_the_skylines_has_the_style_of_the_preview(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object
) -> None:
    # ARRANGE
    _stub_tables(monkeypatch, {"NIR": _skyline_table([745.0], [1.0])})

    # ACT
    figure = preview_figure(_projection(), _header("NIR"), _single_source(tmp_path), log, SETTINGS)

    # ASSERT
    (handle,) = [h for h in figure.axes[-1].get_legend().legend_handles if h.get_label() == SKYLINE_LABEL]
    assert to_rgba(handle.get_color()) == to_rgba("#808080")
    assert handle.get_alpha() == pytest.approx(0.6)


def test_the_qc_plot_marks_and_legend_keep_the_pale_skyline_style() -> None:
    # ARRANGE
    figure = Figure()
    panel = figure.add_subplot()
    skylines = pd.DataFrame({"WAVELENGTH": [745.0], "ISOLATED": [False]})

    # ACT
    toolkit.mark_skylines(skylines, [panel])
    handles = merged_qc_legend_handles(
        hasSmoothed=False,
        hasTellurics=False,
        hasJoins=False,
        hasCalibrationSkylines=False,
        hasOtherSkylines=True,
        hasMasked=False,
        spectrumColour="black",
    )

    # ASSERT
    (line,) = panel.lines
    assert to_rgba(line.get_color()) == to_rgba("grey")
    assert line.get_alpha() == pytest.approx(0.25)
    assert line.get_linewidth() == pytest.approx(0.2)
    assert to_rgba(handles[-1].get_color()) == to_rgba("grey")
    assert handles[-1].get_alpha() == pytest.approx(0.8)


def test_a_line_with_no_flux_does_not_take_a_place(monkeypatch: pytest.MonkeyPatch, log: object) -> None:
    # ARRANGE
    table = _skyline_table([750.0, 751.0, 752.0], [float("nan"), 2.0, 1.0])
    _stub_tables(monkeypatch, {"NIR": table})

    # ACT
    skylines = panels.load_skylines(log, SETTINGS, {"NIR": (700.0, 800.0)})

    # ASSERT
    assert skylines["WAVELENGTH"].tolist() == [751.0, 752.0]


@pytest.mark.parametrize("order", [("VIS", "NIR"), ("NIR", "VIS")], ids=["blue first", "red first"])
def test_the_lines_chosen_do_not_depend_on_the_order_the_arms_are_given_in(
    monkeypatch: pytest.MonkeyPatch, log: object, order: tuple[str, str]
) -> None:
    # ARRANGE: THE BLUE SHARE IS 20 AND THE RED SHARE 10, WHILE THE RED ARM HAS 3 LINES AND THE BLUE ARM 100, SO THE
    # BLUE ARM TAKES THE 7 FREE SLOTS
    tables = {
        "VIS": _skyline_table([400.0 + i for i in range(100)], [float(i) for i in range(100)]),
        "NIR": _skyline_table([900.0, 901.0, 902.0], [1.0, 2.0, 3.0]),
    }
    _stub_tables(monkeypatch, tables)
    ranges = {"VIS": (400.0, 800.0), "NIR": (800.0, 1000.0)}

    # ACT
    skylines = panels.load_skylines(log, SETTINGS, {arm: ranges[arm] for arm in order})

    # ASSERT
    assert skylines["WAVELENGTH"].tolist() == [*(400.0 + i for i in range(73, 100)), 900.0, 901.0, 902.0]


def test_a_table_with_no_flux_column_warns_and_leaves_that_arm_out(
    monkeypatch: pytest.MonkeyPatch, log: object
) -> None:
    # ARRANGE
    tables = {
        "VIS": pd.DataFrame({"WAVELENGTH": [450.0, 460.0]}),
        "NIR": _skyline_table([900.0, 901.0], [1.0, 2.0]),
    }
    _stub_tables(monkeypatch, tables)

    # ACT
    skylines = panels.load_skylines(log, SETTINGS, {"VIS": (400.0, 800.0), "NIR": (800.0, 1200.0)})

    # ASSERT
    assert skylines["WAVELENGTH"].tolist() == [900.0, 901.0]
    assert any(level == "warning" and "VIS" in message and "FLUX" in message for level, message in log.messages)


def test_a_negative_span_counts_as_no_span_when_the_skylines_are_shared() -> None:
    # ARRANGE, ACT, ASSERT
    assert panels.skyline_shares([-5.0, 10.0]) == [0, 30]
