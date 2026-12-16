"""The PNG preview of a Phase 3 product (DY-2363, DY-2742).

The products are synthetic: a projection built by ``phase3_spectrum_projection`` from a merged spectrum, calibrated or
in counts, with the ``EXPOSURE`` column of a joined spectrum or without it. The 2D files are written by the real
``write_rectified_spectrum``, so the preview reads them as it reads the files of a recipe.
"""

from __future__ import annotations

import hashlib
import logging
import warnings
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from astropy.io import fits
from matplotlib.artist import Artist
from matplotlib.axes import Axes
from matplotlib.collections import QuadMesh
from matplotlib.figure import Figure
from PIL import Image

from soxspipe.commonutils import phase3_preview_panels as panels
from soxspipe.commonutils import toolkit
from soxspipe.commonutils.log_wavelength_grid import grid_index, grid_wavelength
from soxspipe.commonutils.merged_spectrum_qc_overlays import (
    SMOOTHED_COLOUR,
    SPECTRUM_COLOUR_CALIBRATED,
    SPECTRUM_COLOUR_UNCALIBRATED,
)
from soxspipe.commonutils.phase3_check import FAILURE, check_phase3
from soxspipe.commonutils.phase3_preview import (
    PREVIEW_CATEGORY,
    curve_arrays,
    preview_curves,
    preview_figure,
    preview_frame,
    write_preview_png,
)
from soxspipe.commonutils.phase3_preview_panels import _clipped_flux_limits, arm_wave_ranges
from soxspipe.commonutils.phase3_rectified_files import rectified_source
from soxspipe.commonutils.phase3_spectrum import phase3_spectrum, phase3_spectrum_projection
from soxspipe.commonutils.qual_bits import QUAL_MASKED_PIXEL, QUAL_NO_DATA, QUAL_SLIT_EDGE
from soxspipe.commonutils.rectified_2d_qc_panel import read_rectified_2d_image, rectified_2d_image
from soxspipe.commonutils.rectified_spectrum import RectifiedSpectrum
from soxspipe.commonutils.rectified_spectrum_file import write_rectified_spectrum
from tests.factories.phase3_products import add_cards, finding_messages, phase3_file_from_projection

pytestmark = pytest.mark.unit

BIN_COUNT = 40
WAVE_START_NM = 740.0
WAVE_STEP_NM = 0.5
PRODUCT_END_NM = WAVE_START_NM + WAVE_STEP_NM * (BIN_COUNT - 1)
PNG_SIGNATURE = b"\x89PNG\r\n\x1a\n"
FIGURE_PIXELS = (1400, 1000)
STEP_KMS = 17.83
SLIT_STEP_ARCSEC = 0.272
SLIT_ROWS = 9
SLIT_LABEL = "slit (arcsec)"
SKY_LABEL_PREFIX = "sky flux"
NO_2D_NOTE = "no 2D spectrum"
CALIBRATED_Y_LABEL = "flux (erg s$^{-1}$ cm$^{-2}$ $\\AA^{-1}$)"
COUNTS_Y_LABEL = "flux ($e^{-}$)"
JOINED_NAME = "SOXS_20260102T030405_STARE_ph3.fits"
SINGLE_ARM_NAME = "SOXS_NIR_20260102T030405_OFFSET_ph3.fits"
OBJECT_NAME = "HD 12345"


def _spectrum(hasExposure: bool = False, qual: dict[int, int] | None = None, hasSky: bool = True) -> pd.DataFrame:
    """A merged spectrum of a smooth continuum, with the ``QUAL`` bits in ``qual`` (bin index to bits) set."""
    wave = WAVE_START_NM + WAVE_STEP_NM * np.arange(BIN_COUNT)
    flux = 4.0e-16 * (1.0 + 0.2 * np.sin(wave / 3.0))
    qualColumn = np.zeros(BIN_COUNT, dtype=np.int32)
    for index, bits in (qual or {}).items():
        qualColumn[index] = bits
    columns = {
        "WAVE": wave,
        "FLUX": flux,
        "ERR": np.full(BIN_COUNT, 2.0e-17),
        "FLUX_COUNTS": flux / 4.0e-18,
        "ERR_COUNTS": np.full(BIN_COUNT, 5.0),
        "QUAL": qualColumn,
    }
    if hasExposure:
        columns["EXPOSURE"] = np.full(BIN_COUNT, 1800.0)
    if hasSky:
        columns["BGFLUX"] = 3.0e-17 * (1.0 + 20.0 * (np.arange(BIN_COUNT) % 7 == 0))
    return pd.DataFrame(columns)


def _projection(
    isCalibrated: bool = True, hasExposure: bool = False, qual: dict[int, int] | None = None, hasSky: bool = True
) -> phase3_spectrum:
    return phase3_spectrum_projection(_spectrum(hasExposure, qual, hasSky), isCalibrated=isCalibrated, fluxErr=11.0)


def _header(arm: str | None = None) -> fits.Header:
    """The primary header cards the preview reads: ``OBJECT``, and the arm of a single-arm product."""
    header = fits.Header({"OBJECT": OBJECT_NAME})
    if arm is not None:
        header["HIERARCH ESO SEQ ARM"] = arm
    return header


def _preview_name(phase3Name: str) -> str:
    return phase3Name.replace(".fits", "_preview.png")


def test_curves_leave_a_gap_at_a_bin_with_no_data() -> None:
    # ARRANGE
    projection = _projection(qual={10: QUAL_NO_DATA})

    # ACT
    curves = preview_curves(projection)

    # ASSERT
    assert np.isnan(curves.flux[10]) and np.isnan(curves.err[10])
    assert np.isfinite(np.delete(curves.flux, 10)).all()


def test_curves_keep_a_bin_with_a_masked_pixel_and_report_it_as_flagged() -> None:
    # ARRANGE
    projection = _projection(qual={5: QUAL_MASKED_PIXEL, 6: QUAL_SLIT_EDGE})

    # ACT
    curves = preview_curves(projection)

    # ASSERT
    assert np.isfinite(curves.flux[[5, 6]]).all()
    assert list(np.flatnonzero(curves.isFlagged)) == [5, 6]


def test_curves_leave_a_gap_where_the_flux_is_not_finite() -> None:
    # ARRANGE
    projection = _projection()
    projection.table["FLUX"][0][3] = np.nan

    # ACT
    curves = preview_curves(projection)

    # ASSERT
    assert np.isnan(curves.flux[3])


def test_curves_hold_the_wavelength_and_the_error_band_of_the_table() -> None:
    # ARRANGE
    projection = _projection()

    # ACT
    curves = preview_curves(projection)

    # ASSERT
    assert np.allclose(curves.wave, WAVE_START_NM + WAVE_STEP_NM * np.arange(BIN_COUNT))
    assert np.allclose(curves.err, 2.0e-17, rtol=1e-6)


def _write_2d(
    directory: Path, startNm: float, endNm: float, isCalibrated: bool = True, name: str = "SOXS_STARE_ph3_2D.fits"
) -> Path:
    """Write a 2D file with the real writer: a trace on a noisy background over ``startNm`` to ``endNm``."""
    first, last = (int(grid_index(nm, STEP_KMS)) for nm in (startNm, endNm))
    bins = last - first + 1
    slit = np.arange(SLIT_ROWS) - (SLIT_ROWS - 1) / 2
    noise = np.random.default_rng(7).normal(0.0, 1.0e-17, (SLIT_ROWS, bins))
    flux = 5.0e-16 * np.exp(-0.5 * (slit / 1.2) ** 2)[:, None] * np.ones((1, bins)) + noise
    flux = flux if isCalibrated else flux / 4.0e-18
    spectrum = RectifiedSpectrum(
        firstIndex=first,
        wavelength=grid_wavelength(first + np.arange(bins), STEP_KMS),
        flux=flux,
        err=0.1 * np.abs(flux),
        qual=np.zeros(flux.shape, dtype=np.int32),
        isCalibrated=isCalibrated,
        joinWavelengths=(),
    )
    directory.mkdir(parents=True, exist_ok=True)
    write_rectified_spectrum(spectrum, fits.Header(), directory / name, STEP_KMS, SLIT_STEP_ARCSEC)
    return directory / name


def _unreadable_2d(directory: Path, name: str) -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    (directory / name).write_text("this is not a FITS file")
    return directory / name


def _joined_sources(directory: Path, visEndNm: float = 752.0, nirStartNm: float = 748.0) -> list[rectified_source]:
    """The sky-subtracted 2D files of both arms: UV-VIS starts below the product and NIR ends above it."""
    vis = _write_2d(directory, WAVE_START_NM - 5.0, visEndNm, name="SOXS_STARE_ph3_UVVIS_2D.fits")
    nir = _write_2d(directory, nirStartNm, PRODUCT_END_NM + 5.0, name="SOXS_STARE_ph3_NIR_2D.fits")
    return [rectified_source(vis, "VIS", True), rectified_source(nir, "NIR", True)]


def _single_source(directory: Path, arm: str = "NIR", isCalibrated: bool = True) -> list[rectified_source]:
    path = _write_2d(directory, WAVE_START_NM - 5.0, PRODUCT_END_NM + 5.0, isCalibrated=isCalibrated)
    return [rectified_source(path, arm, True)]


def _axes_with_ylabel(figure: Figure, label: str) -> list[Axes]:
    return [axes for axes in figure.axes if axes.get_ylabel().startswith(label)]


def _image_axes(figure: Figure) -> list[Axes]:
    """The axes that show a 2D image."""
    return [axes for axes in figure.axes if any(isinstance(artist, QuadMesh) for artist in axes.collections)]


def _empty_slots(figure: Figure) -> list[Axes]:
    return [axes for axes in figure.axes if any(NO_2D_NOTE in text.get_text() for text in axes.texts)]


def _spectrum_axes(figure: Figure) -> Axes:
    return figure.axes[0]


def _figure(
    isJoined: bool,
    rectified: list[rectified_source],
    isCalibrated: bool = True,
    hasSky: bool = True,
    **kwargs: object,
) -> Figure:
    projection = _projection(isCalibrated=isCalibrated, hasExposure=isJoined, hasSky=hasSky)
    return preview_figure(projection, _header(None if isJoined else "NIR"), rectified, **kwargs)


def _frame_extent(axes: Axes) -> tuple[float, float]:
    """The left and right edge of the axes frame in figure fractions, once the layout is done."""
    axes.figure.draw_without_rendering()
    box = axes.get_position()
    return box.x0, box.x1


def test_the_figure_is_14_by_10_inches_at_100_dpi_with_no_pyplot_figure() -> None:
    # ARRANGE
    openBefore = plt.get_fignums()

    # ACT
    figure = _figure(isJoined=False, rectified=[])

    # ASSERT
    assert tuple(figure.get_size_inches()) == (14.0, 10.0)
    assert figure.dpi == 100
    assert plt.get_fignums() == openBefore


def test_a_joined_figure_has_the_spectrum_two_2d_panels_the_snr_and_the_sky_in_four_rows(tmp_path: Path) -> None:
    # ARRANGE
    sources = _joined_sources(tmp_path)

    # ACT
    figure = _figure(isJoined=True, rectified=sources)

    # ASSERT
    assert len(figure.axes) == 5
    assert len(_image_axes(figure)) == 2
    assert len(_axes_with_ylabel(figure, "SNR")) == 1
    assert len(_axes_with_ylabel(figure, SKY_LABEL_PREFIX)) == 1
    tops = [axes.get_position().y1 for axes in (figure.axes[0], _image_axes(figure)[0], *figure.axes[3:])]
    assert tops == sorted(tops, reverse=True)


def test_the_rows_have_the_height_ratios_3_0_7_1_1_and_the_2d_panels_share_the_second_row(tmp_path: Path) -> None:
    # ARRANGE
    figure = _figure(isJoined=True, rectified=_joined_sources(tmp_path))

    # ACT
    grid = _spectrum_axes(figure).get_subplotspec().get_gridspec()
    imageGrids = [axes.get_subplotspec().get_topmost_subplotspec().get_gridspec() for axes in _image_axes(figure)]

    # ASSERT
    assert list(grid.get_height_ratios()) == [3, 0.7, 1, 1]
    assert imageGrids == [grid, grid]


def test_the_rows_that_are_absent_have_no_height_ratio(tmp_path: Path) -> None:
    # ARRANGE
    figure = _figure(isJoined=False, rectified=[], hasSky=False)

    # ACT
    gridspec = figure.axes[0].get_subplotspec().get_gridspec()

    # ASSERT
    assert list(gridspec.get_height_ratios()) == [3, 1]


@pytest.mark.parametrize(
    ("visEndNm", "nirStartNm"),
    [(752.0, 748.0), (745.0, 752.0)],
    ids=["arms overlap", "arms leave a gap"],
)
def test_the_two_2d_panels_of_a_joined_figure_span_their_arms_on_the_wavelength_axis_of_the_spectrum(
    tmp_path: Path, visEndNm: float, nirStartNm: float
) -> None:
    # ARRANGE
    sources = _joined_sources(tmp_path, visEndNm, nirStartNm)
    visEdge = read_rectified_2d_image(sources[0].path).waveEdges[-1]
    nirEdge = read_rectified_2d_image(sources[1].path).waveEdges[0]
    cut = 0.5 * (visEdge + nirEdge)

    # ACT
    figure = _figure(isJoined=True, rectified=sources)
    visPanel, nirPanel = _image_axes(figure)
    (specLeft, specRight), (visLeft, visRight), (nirLeft, nirRight) = (
        _frame_extent(axes) for axes in (_spectrum_axes(figure), visPanel, nirPanel)
    )

    # ASSERT
    assert _spectrum_axes(figure).get_xlim() == pytest.approx((WAVE_START_NM, PRODUCT_END_NM))
    assert visPanel.get_xlim() == pytest.approx((WAVE_START_NM, cut))
    assert nirPanel.get_xlim() == pytest.approx((cut, PRODUCT_END_NM))
    assert (visRight - visLeft) / (nirRight - nirLeft) == pytest.approx(
        (cut - WAVE_START_NM) / (PRODUCT_END_NM - cut), rel=0.02
    )
    assert visLeft == pytest.approx(specLeft, abs=0.002)
    assert nirRight == pytest.approx(specRight, abs=0.002)
    assert nirLeft == pytest.approx(visRight, abs=0.005)


def test_each_2d_panel_of_a_joined_figure_names_its_arm(tmp_path: Path) -> None:
    # ARRANGE
    figure = _figure(isJoined=True, rectified=_joined_sources(tmp_path))

    # ACT
    captions = [axes.get_title(loc="left") for axes in _image_axes(figure)]

    # ASSERT
    assert [caption.split()[0] for caption in captions] == ["UV-VIS", "NIR"]
    assert all("sky-subtracted" in caption for caption in captions)


def test_a_single_arm_figure_has_one_full_width_2d_panel_on_the_wavelength_range_of_the_product(tmp_path: Path) -> None:
    # ARRANGE
    sources = _single_source(tmp_path)

    # ACT
    figure = _figure(isJoined=False, rectified=sources)

    # ASSERT
    (panel,) = _image_axes(figure)
    assert panel.get_xlim() == pytest.approx((WAVE_START_NM, PRODUCT_END_NM))
    assert _frame_extent(panel) == pytest.approx(_frame_extent(_spectrum_axes(figure)), abs=0.002)
    assert panel.get_ylabel() == SLIT_LABEL
    assert len(figure.axes) == 4


def test_an_uncalibrated_single_arm_figure_still_draws_its_2d_frame_and_labels_the_flux_in_counts(
    tmp_path: Path,
) -> None:
    # ARRANGE
    sources = _single_source(tmp_path, isCalibrated=False)

    # ACT
    figure = _figure(isJoined=False, rectified=sources, isCalibrated=False)

    # ASSERT
    assert len(_image_axes(figure)) == 1
    assert not read_rectified_2d_image(sources[0].path).isCalibrated
    assert _spectrum_axes(figure).get_ylabel() == COUNTS_Y_LABEL


def test_a_calibrated_figure_labels_the_flux_in_the_calibrated_unit() -> None:
    # ARRANGE, ACT
    figure = _figure(isJoined=False, rectified=[])

    # ASSERT
    assert _spectrum_axes(figure).get_ylabel() == CALIBRATED_Y_LABEL


@pytest.mark.parametrize(
    ("isCalibrated", "colour"), [(True, SPECTRUM_COLOUR_CALIBRATED), (False, SPECTRUM_COLOUR_UNCALIBRATED)]
)
def test_the_spectrum_row_draws_the_flux_and_its_smoothed_flux_in_the_colours_of_the_qc_plot(
    isCalibrated: bool, colour: str
) -> None:
    # ARRANGE, ACT
    figure = _figure(isJoined=False, rectified=[], isCalibrated=isCalibrated)

    # ASSERT
    lines = _spectrum_axes(figure).lines
    assert [line.get_color() for line in lines] == [colour, SMOOTHED_COLOUR]
    assert np.allclose(lines[0].get_ydata(), _projection(isCalibrated).table["FLUX"][0])
    assert np.isfinite(lines[1].get_ydata()).any()


def test_the_spectrum_row_has_no_error_band_and_no_flag_dots() -> None:
    # ARRANGE
    projection = _projection(qual={5: QUAL_MASKED_PIXEL})

    # ACT
    figure = preview_figure(projection, _header("NIR"))

    # ASSERT
    axes = _spectrum_axes(figure)
    assert [band for band in axes.collections if band.get_label() == "ERR"] == []
    assert [line for line in axes.lines if line.get_marker() == "."] == []


def test_the_y_limits_of_the_spectrum_row_hold_the_flux() -> None:
    # ARRANGE
    flux = _projection().table["FLUX"][0]

    # ACT
    low, high = _spectrum_axes(_figure(isJoined=False, rectified=[])).get_ylim()

    # ASSERT
    assert low < flux.min() and high > flux.max()


def test_the_spectrum_row_shades_the_telluric_bands_in_its_range() -> None:
    # ARRANGE, ACT
    axes = _spectrum_axes(_figure(isJoined=False, rectified=[]))

    # ASSERT
    assert "O$_2$ A" in [text.get_text() for text in axes.texts]


def test_the_snr_row_draws_the_smoothed_flux_over_error_with_the_gap_left_as_nan() -> None:
    # ARRANGE
    projection = _projection(qual={20: QUAL_NO_DATA})

    # ACT
    figure = preview_figure(projection, _header("NIR"))

    # ASSERT
    (snrPanel,) = _axes_with_ylabel(figure, "SNR")
    (line,) = snrPanel.lines
    ydata = line.get_ydata()
    assert np.isnan(ydata[20])
    assert np.isfinite(ydata[[10, 30]]).all()
    assert np.nanmax(ydata) == pytest.approx(24.0, rel=0.05)
    assert snrPanel.get_ylim()[0] == 0


def test_the_snr_row_keeps_the_raw_ratio_when_the_spectrum_is_too_short_to_smooth() -> None:
    # ARRANGE
    projection = _projection(qual=dict.fromkeys(range(3, 40, 4), QUAL_NO_DATA))

    # ACT
    figure = preview_figure(projection, _header("NIR"))

    # ASSERT
    (line,) = _axes_with_ylabel(figure, "SNR")[0].lines
    ydata = line.get_ydata()
    assert np.isfinite(ydata[[0, 1, 2]]).all()
    assert np.isnan(ydata[3])


def test_the_sky_row_draws_bgflux_in_the_flux_unit_of_the_product() -> None:
    # ARRANGE
    projection = _projection(isCalibrated=True)

    # ACT
    figure = preview_figure(projection, _header("NIR"))

    # ASSERT
    (skyPanel,) = _axes_with_ylabel(figure, SKY_LABEL_PREFIX)
    assert "erg" in skyPanel.get_ylabel()
    assert np.allclose(skyPanel.lines[0].get_ydata(), projection.table["BGFLUX"][0])


def test_the_sky_row_of_a_product_in_counts_is_labelled_in_counts() -> None:
    # ARRANGE, ACT
    figure = _figure(isJoined=False, rectified=[], isCalibrated=False)

    # ASSERT
    (skyPanel,) = _axes_with_ylabel(figure, SKY_LABEL_PREFIX)
    assert "$e^{-}$" in skyPanel.get_ylabel()


def test_a_product_with_no_bgflux_has_no_sky_row_and_the_legend_goes_below_the_snr_row() -> None:
    # ARRANGE
    projection = _projection(hasSky=False)

    # ACT
    figure = preview_figure(projection, _header("NIR"))

    # ASSERT
    assert _axes_with_ylabel(figure, SKY_LABEL_PREFIX) == []
    assert len(figure.axes) == 2
    assert _axes_with_ylabel(figure, "SNR")[0].get_legend() is not None


def test_the_legend_below_the_last_row_names_the_spectrum_the_smoothed_flux_and_the_telluric_bands() -> None:
    # ARRANGE, ACT
    figure = _figure(isJoined=False, rectified=[])

    # ASSERT
    legend = figure.axes[-1].get_legend()
    assert [text.get_text() for text in legend.get_texts()] == [
        "spectrum",
        "Savitzky-Golay smoothed",
        "telluric band",
    ]


def test_an_unreadable_2d_file_leaves_an_empty_slot_with_a_note_and_a_debug_line(tmp_path: Path, log: object) -> None:
    # ARRANGE
    sources = _joined_sources(tmp_path)
    _unreadable_2d(tmp_path, sources[0].path.name)

    # ACT
    figure = _figure(isJoined=True, rectified=sources, log=log)

    # ASSERT
    (slot,) = _empty_slots(figure)
    (nirPanel,) = _image_axes(figure)
    assert slot.get_xlim()[0] == pytest.approx(WAVE_START_NM)
    assert slot.get_xlim()[1] == pytest.approx(nirPanel.get_xlim()[0])
    assert any("2D" in message for level, message in log.messages if level == "debug")


def test_a_joined_product_with_no_file_for_an_arm_leaves_that_slot_empty(tmp_path: Path) -> None:
    # ARRANGE
    sources = _joined_sources(tmp_path)[:1]

    # ACT
    figure = _figure(isJoined=True, rectified=sources)

    # ASSERT
    assert len(_image_axes(figure)) == 1
    assert len(_empty_slots(figure)) == 1


def test_the_png_is_still_written_when_a_2d_file_is_unreadable(tmp_path: Path) -> None:
    # ARRANGE
    sources = _joined_sources(tmp_path / "arms")
    _unreadable_2d(tmp_path / "arms", sources[0].path.name)
    projection = _projection(hasExposure=True)

    # ACT
    preview = write_preview_png(projection, tmp_path / JOINED_NAME, _header(), sources)

    # ASSERT
    assert preview.path.read_bytes().startswith(PNG_SIGNATURE)


@pytest.mark.parametrize("case", ["no sources", "unreadable", "not calibrated"])
def test_a_figure_with_no_usable_2d_image_has_no_2d_row(tmp_path: Path, case: str) -> None:
    # ARRANGE
    sources = {
        "no sources": [],
        "unreadable": [rectified_source(_unreadable_2d(tmp_path, "SOXS_STARE_ph3_2D.fits"), "NIR", True)],
        "not calibrated": _single_source(tmp_path, isCalibrated=False),
    }[case]

    # ACT
    figure = _figure(isJoined=False, rectified=sources)

    # ASSERT
    assert len(figure.axes) == 3
    assert _image_axes(figure) == [] and _empty_slots(figure) == []
    assert [axes.get_ylabel().split()[0] for axes in figure.axes[1:]] == ["SNR", "sky"]


def test_a_2d_file_that_raises_an_unexpected_error_does_not_fail_the_figure(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object
) -> None:
    # ARRANGE
    def explode(*args: object, **kwargs: object) -> None:
        raise RuntimeError("odd")

    monkeypatch.setattr("soxspipe.commonutils.phase3_preview_panels.usable_rectified_2d_image", explode)

    # ACT
    figure = _figure(isJoined=False, rectified=_single_source(tmp_path), log=log)

    # ASSERT
    assert _image_axes(figure) == []
    assert any(level == "warning" and "RuntimeError" in message for level, message in log.messages)


def test_a_2d_file_that_raises_an_unexpected_error_is_logged_with_its_traceback(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    # ARRANGE
    def explode(*args: object, **kwargs: object) -> None:
        raise RuntimeError("odd")

    monkeypatch.setattr("soxspipe.commonutils.phase3_preview_panels.usable_rectified_2d_image", explode)
    logger = logging.getLogger("preview-test-read")

    # ACT
    _figure(isJoined=False, rectified=_single_source(tmp_path), log=logger)

    # ASSERT
    (record,) = [record for record in caplog.records if record.levelno == logging.WARNING]
    assert record.exc_info is not None and record.exc_info[0] is RuntimeError


@pytest.mark.parametrize("failure", ["draw", "legend"])
@pytest.mark.parametrize("isJoined", [True, False])
def test_a_2d_row_that_fails_to_draw_leaves_a_figure_with_no_2d_row_and_logs_the_traceback(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, caplog: pytest.LogCaptureFixture, failure: str, isJoined: bool
) -> None:
    # ARRANGE
    def explode(*args: object, **kwargs: object) -> None:
        raise RuntimeError("odd")

    target = {
        "draw": "soxspipe.commonutils.phase3_preview_panels.draw_rectified_2d_panel",
        "legend": "soxspipe.commonutils.rectified_2d_qc_panel.has_masked_cells",
    }[failure]
    monkeypatch.setattr(target, explode)
    sources = _joined_sources(tmp_path) if isJoined else _single_source(tmp_path)
    logger = logging.getLogger("preview-test-draw")

    # ACT
    figure = _figure(isJoined=isJoined, rectified=sources, log=logger)

    # ASSERT
    assert _image_axes(figure) == [] and _empty_slots(figure) == []
    assert [axes.get_ylabel().split()[0] for axes in figure.axes[1:]] == ["SNR", "sky"]
    (record,) = [record for record in caplog.records if record.levelno == logging.WARNING]
    assert isinstance(record.exc_info[1].__cause__, RuntimeError)
    assert "RuntimeError: odd" in record.getMessage()


@pytest.mark.parametrize(
    "target",
    [
        "soxspipe.commonutils.phase3_preview_panels.draw_spectrum_row",
        "soxspipe.commonutils.phase3_preview_panels.draw_snr_row",
        "soxspipe.commonutils.phase3_preview_panels.draw_sky_row",
        "soxspipe.commonutils.phase3_preview_panels.shade_telluric_bands",
        "soxspipe.commonutils.toolkit.mark_skylines",
        "soxspipe.commonutils.merged_spectrum_qc_overlays.merged_qc_legend_handles",
        "soxspipe.commonutils.toolkit.legend_below_axis",
    ],
    ids=["spectrum", "snr", "sky", "telluric", "skylines", "legend handles", "legend"],
)
def test_a_failure_of_a_row_that_is_not_the_2d_row_is_not_hidden_even_with_a_2d_image(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, caplog: pytest.LogCaptureFixture, target: str
) -> None:
    # ARRANGE
    def explode(*args: object, **kwargs: object) -> None:
        raise RuntimeError("a bug that is not in the 2D row")

    monkeypatch.setattr(target, explode)
    _stub_skylines(monkeypatch, [])
    sources = _single_source(tmp_path)

    # ACT AND ASSERT
    with pytest.raises(RuntimeError, match="not in the 2D row"):
        preview_figure(
            _projection(), _header("NIR"), sources, logging.getLogger("preview-test-bug"), {"instrument": "soxs"}
        )
    assert [record for record in caplog.records if record.levelno == logging.WARNING] == []


def test_a_failure_of_a_figure_with_no_2d_row_is_not_hidden(monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE
    def explode(*args: object, **kwargs: object) -> None:
        raise RuntimeError("a bug in the spectrum row")

    monkeypatch.setattr("soxspipe.commonutils.phase3_preview_panels.draw_spectrum_row", explode)

    # ACT AND ASSERT
    with pytest.raises(RuntimeError, match="spectrum row"):
        _figure(isJoined=False, rectified=[])


class _FailsWhenDrawn(Artist):
    """An artist that draws nothing and raises when the figure is rendered, as a bad mesh would."""

    def draw(self, renderer: object) -> None:
        raise RuntimeError("the renderer cannot draw this")


def _add_bomb_to_the_2d_panels(monkeypatch: pytest.MonkeyPatch) -> None:
    """Make every 2D panel carry an artist that fails at draw time, after the panel is built without error."""
    original = panels.draw_rectified_2d_panel

    def with_bomb(*args: object, **kwargs: object) -> Axes:
        panel = original(*args, **kwargs)
        panel.add_artist(_FailsWhenDrawn())
        return panel

    monkeypatch.setattr(panels, "draw_rectified_2d_panel", with_bomb)


@pytest.mark.parametrize("isJoined", [True, False])
def test_a_2d_artist_that_fails_at_draw_time_leaves_a_figure_with_no_2d_row(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, caplog: pytest.LogCaptureFixture, isJoined: bool
) -> None:
    # ARRANGE
    _add_bomb_to_the_2d_panels(monkeypatch)
    sources = _joined_sources(tmp_path) if isJoined else _single_source(tmp_path)

    # ACT
    figure = _figure(isJoined=isJoined, rectified=sources, log=logging.getLogger("preview-test-render"))

    # ASSERT
    assert _image_axes(figure) == [] and _empty_slots(figure) == []
    (record,) = [record for record in caplog.records if record.levelno == logging.WARNING]
    assert "RuntimeError: the renderer cannot draw this" in record.getMessage()
    assert record.exc_info is not None


def test_the_png_is_written_when_a_2d_artist_fails_at_draw_time(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    # ARRANGE
    _add_bomb_to_the_2d_panels(monkeypatch)

    # ACT
    preview = write_preview_png(
        _projection(), tmp_path / SINGLE_ARM_NAME, _header("NIR"), _single_source(tmp_path / "arms")
    )

    # ASSERT
    assert preview.path.read_bytes().startswith(PNG_SIGNATURE)


def test_a_render_failure_that_the_figure_without_2d_images_shares_is_raised_from_the_rebuild(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    # ARRANGE
    _add_bomb_to_the_2d_panels(monkeypatch)
    original = panels.draw_spectrum_row

    def with_bomb(*args: object, **kwargs: object) -> object:
        panel, hasSmoothed = original(*args, **kwargs)
        panel.add_artist(_FailsWhenDrawn())
        return panel, hasSmoothed

    monkeypatch.setattr(panels, "draw_spectrum_row", with_bomb)

    # ACT AND ASSERT
    with pytest.raises(RuntimeError, match="renderer cannot draw"):
        _figure(isJoined=False, rectified=_single_source(tmp_path))


def test_a_disk_error_when_the_png_is_saved_still_fails_the_preview(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    # ARRANGE
    def full_disk(self: Figure, *args: object, **kwargs: object) -> None:
        raise OSError("disk full")

    monkeypatch.setattr(Figure, "savefig", full_disk)

    # ACT AND ASSERT
    with pytest.raises(OSError, match="disk full"):
        write_preview_png(_projection(), tmp_path / SINGLE_ARM_NAME, _header("NIR"), _single_source(tmp_path / "arms"))


def test_a_skyline_table_is_not_asked_for_an_arm_the_preview_has_no_name_for(
    monkeypatch: pytest.MonkeyPatch, log: object
) -> None:
    # ARRANGE
    calls: list[str] = []
    _stub_skylines(monkeypatch, calls)

    # ACT
    figure = preview_figure(_projection(), _header("XYZ"), [], log, {"instrument": "soxs"})

    # ASSERT
    assert calls == []
    assert len(figure.axes) == 3
    assert any(level == "debug" and "XYZ" in message for level, message in log.messages)


def test_the_snr_of_a_ratio_that_overflows_is_a_gap_and_raises_no_warning() -> None:
    # ARRANGE
    curves = curve_arrays(
        wave=np.array([700.0, 700.5, 701.0]),
        flux=np.array([1.0e300, 2.0, 3.0]),
        err=np.array([1.0e-300, 1.0, 1.0]),
        isFlagged=np.zeros(3, dtype=bool),
    )

    # ACT
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        frame = preview_frame(curves)

    # ASSERT
    assert np.isnan(frame["SNR"].iloc[0])
    assert list(frame["SNR"].iloc[1:]) == [2.0, 3.0]


def test_the_single_arm_header_with_no_arm_raises_before_any_arm_is_looked_up(tmp_path: Path, log: object) -> None:
    # ARRANGE, ACT AND ASSERT
    with pytest.raises(ValueError, match="ESO SEQ ARM"):
        preview_figure(_projection(), _header(), _single_source(tmp_path), log)


def test_the_png_is_written_when_the_2d_row_fails_to_draw(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    # ARRANGE
    def explode(*args: object, **kwargs: object) -> None:
        raise RuntimeError("odd")

    monkeypatch.setattr("soxspipe.commonutils.phase3_preview_panels.draw_rectified_2d_panel", explode)

    # ACT
    preview = write_preview_png(
        _projection(), tmp_path / SINGLE_ARM_NAME, _header("NIR"), _single_source(tmp_path / "arms")
    )

    # ASSERT
    assert preview.path.read_bytes().startswith(PNG_SIGNATURE)


@pytest.mark.parametrize("headerArm", ["UVVIS", "vis"])
def test_a_single_arm_product_takes_its_arm_from_its_2d_file_not_from_the_header_text(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object, headerArm: str
) -> None:
    # ARRANGE
    calls: list[str] = []
    _stub_skylines(monkeypatch, calls)
    sources = _single_source(tmp_path, arm="VIS")
    projection = _projection()

    # ACT
    figure = preview_figure(projection, _header(headerArm), sources, log, {"instrument": "soxs"})

    # ASSERT
    assert len(_image_axes(figure)) == 1
    assert calls == ["VIS"]


def test_a_single_arm_product_with_no_2d_file_takes_its_arm_from_the_header(
    monkeypatch: pytest.MonkeyPatch, log: object
) -> None:
    # ARRANGE
    calls: list[str] = []
    _stub_skylines(monkeypatch, calls)

    # ACT
    preview_figure(_projection(), _header("NIR"), [], log, {"instrument": "soxs"})

    # ASSERT
    assert calls == ["NIR"]


def test_an_infinite_bgflux_bin_is_a_gap_in_the_sky_row_and_does_not_fail_the_figure() -> None:
    # ARRANGE
    projection = _projection()
    projection.table["BGFLUX"][0][8] = np.inf

    # ACT
    figure = preview_figure(projection, _header("NIR"))

    # ASSERT
    ydata = _axes_with_ylabel(figure, SKY_LABEL_PREFIX)[0].lines[0].get_ydata()
    assert np.isnan(ydata[8])
    assert np.isfinite(preview_curves(projection).sky[[7, 9]]).all()
    assert np.isnan(preview_curves(projection).sky[8])


def test_a_bgflux_that_is_infinite_everywhere_has_no_sky_row() -> None:
    # ARRANGE
    projection = _projection()
    projection.table["BGFLUX"][0][:] = np.inf

    # ACT
    figure = preview_figure(projection, _header("NIR"))

    # ASSERT
    assert _axes_with_ylabel(figure, SKY_LABEL_PREFIX) == []


def test_the_flux_limits_of_a_single_finite_bin_have_a_range() -> None:
    # ARRANGE
    flux = np.array([4.0e-16])

    # ACT
    low, high = _clipped_flux_limits(flux)

    # ASSERT
    assert low < 4.0e-16 < high


def test_the_flux_limits_of_a_spectrum_at_zero_have_a_range() -> None:
    # ARRANGE, ACT
    low, high = _clipped_flux_limits(np.zeros(20))

    # ASSERT
    assert (low, high) == (-1.0, 1.0)


def test_the_flux_row_has_a_range_and_no_warning_when_the_flux_is_flat() -> None:
    # ARRANGE
    projection = _projection()
    projection.table["FLUX"][0][:] = 4.0e-16

    # ACT
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        figure = preview_figure(projection, _header("NIR"))

    # ASSERT
    low, high = _spectrum_axes(figure).get_ylim()
    assert low < high


def test_the_snr_row_falls_back_to_the_empty_limits_when_the_upper_limit_is_not_above_zero() -> None:
    # ARRANGE
    projection = _projection()
    projection.table["FLUX"][0][:] = -4.0e-16

    # ACT
    figure = preview_figure(projection, _header("NIR"))

    # ASSERT
    assert _axes_with_ylabel(figure, "SNR")[0].get_ylim() == (0.0, 1.0)


def _stub_skylines(monkeypatch: pytest.MonkeyPatch, calls: list[str]) -> None:
    def skylines(log: object, settings: object, arm: str) -> pd.DataFrame:
        calls.append(arm)
        wave = {"VIS": [742.0, 744.0], "NIR": [750.0]}[arm]
        return pd.DataFrame(
            {"WAVELENGTH": wave + [900.0], "FLUX": [10.0] * (len(wave) + 1), "ISOLATED": [True] + [False] * len(wave)}
        )

    monkeypatch.setattr(toolkit, "get_skylines_dataframe", skylines)


def test_the_skylines_of_both_arms_mark_the_spectrum_snr_and_sky_rows_in_one_style_but_not_the_2d_panels(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object
) -> None:
    # ARRANGE
    calls: list[str] = []
    _stub_skylines(monkeypatch, calls)

    # ACT
    figure = _figure(isJoined=True, rectified=_joined_sources(tmp_path), log=log, settings={"instrument": "soxs"})

    # ASSERT
    assert calls == ["VIS", "NIR"]
    marked = [
        axes for axes in figure.axes if len(axes.lines) > 1 and any(line.get_xdata()[0] == 742.0 for line in axes.lines)
    ]
    assert len(marked) == 3
    assert not any(line.get_xdata()[0] == 742.0 for axes in _image_axes(figure) for line in axes.lines)
    legend = [text.get_text() for text in figure.axes[-1].get_legend().get_texts()]
    assert legend[-1] == "skyline"
    assert "calibration skyline" not in legend


def test_a_single_arm_figure_loads_the_skylines_of_its_own_arm_only(
    monkeypatch: pytest.MonkeyPatch, log: object
) -> None:
    # ARRANGE
    calls: list[str] = []
    _stub_skylines(monkeypatch, calls)

    # ACT
    _figure(isJoined=False, rectified=[], log=log, settings={"instrument": "soxs"})

    # ASSERT
    assert calls == ["NIR"]


def test_skylines_outside_the_wavelength_range_of_the_product_are_not_marked(
    monkeypatch: pytest.MonkeyPatch, log: object
) -> None:
    # ARRANGE
    _stub_skylines(monkeypatch, [])

    # ACT
    figure = _figure(isJoined=False, rectified=[], log=log, settings={"instrument": "soxs"})

    # ASSERT
    assert all(line.get_xdata()[0] != 900.0 for axes in figure.axes for line in axes.lines)


def test_a_settings_dictionary_with_no_skyline_table_gives_a_figure_with_no_skylines(
    monkeypatch: pytest.MonkeyPatch, log: object
) -> None:
    # ARRANGE
    def missing(*args: object, **kwargs: object) -> None:
        raise FileNotFoundError("no sky-line table")

    monkeypatch.setattr(toolkit, "get_skylines_dataframe", missing)

    # ACT
    figure = _figure(isJoined=False, rectified=[], log=log, settings={})

    # ASSERT
    assert len(figure.axes) == 3
    assert any(level == "warning" and "skyline" in message.lower() for level, message in log.messages)


def test_a_skyline_table_that_raises_an_unexpected_error_is_not_hidden(
    monkeypatch: pytest.MonkeyPatch, log: object
) -> None:
    # ARRANGE
    def broken(*args: object, **kwargs: object) -> None:
        raise TypeError("a bug")

    monkeypatch.setattr(toolkit, "get_skylines_dataframe", broken)

    # ACT AND ASSERT
    with pytest.raises(TypeError, match="a bug"):
        _figure(isJoined=False, rectified=[], log=log, settings={"instrument": "soxs"})


def test_a_skyline_table_with_no_isolated_column_marks_every_line_as_an_ordinary_skyline(
    monkeypatch: pytest.MonkeyPatch, log: object
) -> None:
    # ARRANGE
    monkeypatch.setattr(
        toolkit,
        "get_skylines_dataframe",
        lambda log, settings, arm: pd.DataFrame({"WAVELENGTH": [745.0, 750.0], "FLUX": [1.0, 2.0]}),
    )

    # ACT
    figure = _figure(isJoined=False, rectified=[], log=log, settings={"instrument": "soxs"})

    # ASSERT
    assert [text.get_text() for text in figure.axes[-1].get_legend().get_texts()][-1] == "skyline"


def test_the_snr_row_has_the_empty_limits_when_no_bin_has_an_error_above_zero() -> None:
    # ARRANGE
    projection = _projection()
    projection.table["ERR"][0][:] = 0.0

    # ACT
    figure = preview_figure(projection, _header("NIR"))

    # ASSERT
    (snrPanel,) = _axes_with_ylabel(figure, "SNR")
    assert snrPanel.get_ylim() == (0.0, 1.0)
    assert np.isnan(snrPanel.lines[0].get_ydata()).all()


def test_a_product_whose_bgflux_is_all_zero_has_no_sky_row() -> None:
    # ARRANGE
    projection = _projection()
    projection.table["BGFLUX"][0][:] = 0.0

    # ACT
    figure = preview_figure(projection, _header("NIR"))

    # ASSERT
    assert _axes_with_ylabel(figure, SKY_LABEL_PREFIX) == []


def test_a_sky_gap_is_nan_and_a_bin_with_no_sky_is_not_drawn_on_the_log_axis() -> None:
    # ARRANGE
    projection = _projection(qual={12: QUAL_NO_DATA})
    projection.table["BGFLUX"][0][5] = 0.0

    # ACT
    figure = preview_figure(projection, _header("NIR"))

    # ASSERT
    ydata = _axes_with_ylabel(figure, SKY_LABEL_PREFIX)[0].lines[0].get_ydata()
    assert np.isnan(ydata[[5, 12]]).all()
    assert np.isfinite(np.delete(ydata, [5, 12])).all()


def _image_over(startNm: float, endNm: float) -> rectified_2d_image:
    edges = np.linspace(startNm, endNm, 11)
    return rectified_2d_image(
        waveEdges=edges,
        slitEdges=np.arange(4.0),
        flux=np.ones((3, 10)),
        qual=np.zeros((3, 10), dtype=np.int64),
        isCalibrated=True,
    )


@pytest.mark.parametrize(
    ("blue", "red", "cut"),
    [
        (_image_over(700.0, 750.0), _image_over(748.0, 800.0), 749.0),
        (_image_over(700.0, 745.0), None, 745.0),
        (None, _image_over(752.0, 800.0), 752.0),
        (_image_over(600.0, 650.0), _image_over(660.0, 700.0), WAVE_START_NM + 0.02 * (PRODUCT_END_NM - WAVE_START_NM)),
        (
            _image_over(800.0, 850.0),
            _image_over(860.0, 900.0),
            PRODUCT_END_NM - 0.02 * (PRODUCT_END_NM - WAVE_START_NM),
        ),
    ],
    ids=["both arms", "blue arm only", "red arm only", "cut below the product", "cut above the product"],
)
def test_the_two_arm_panels_meet_half_way_between_the_images_and_never_have_no_width(
    blue: rectified_2d_image | None, red: rectified_2d_image | None, cut: float
) -> None:
    # ARRANGE
    waveRange = (WAVE_START_NM, PRODUCT_END_NM)

    # ACT
    ranges = arm_wave_ranges({"VIS": blue, "NIR": red}, waveRange)

    # ASSERT
    assert ranges == {"VIS": (WAVE_START_NM, pytest.approx(cut)), "NIR": (pytest.approx(cut), PRODUCT_END_NM)}


def test_the_title_of_a_single_arm_product_names_the_object_the_arm_and_the_flux_calibration() -> None:
    # ARRANGE, ACT
    title = _spectrum_axes(_figure(isJoined=False, rectified=[])).get_title()

    # ASSERT
    assert title == "HD 12345 | NIR | FLUXCAL ABSOLUTE"


def test_the_title_of_a_joined_product_names_both_arms() -> None:
    # ARRANGE
    projection = _projection(isCalibrated=True, hasExposure=True)

    # ACT
    title = _spectrum_axes(preview_figure(projection, _header())).get_title()

    # ASSERT
    assert title == "HD 12345 | UV-VIS + NIR | FLUXCAL ABSOLUTE"


def test_the_title_of_a_spectrum_in_counts_says_it_is_uncalibrated() -> None:
    # ARRANGE
    projection = _projection(isCalibrated=False)

    # ACT
    title = _spectrum_axes(preview_figure(projection, _header("VIS"))).get_title()

    # ASSERT
    assert title == "HD 12345 | VIS | FLUXCAL UNCALIBRATED"


def test_a_header_with_no_object_raises() -> None:
    # ARRANGE
    projection = _projection(hasExposure=True)

    # ACT AND ASSERT
    with pytest.raises(ValueError, match="OBJECT"):
        preview_figure(projection, fits.Header())


def test_a_single_arm_header_with_no_arm_raises() -> None:
    # ARRANGE
    projection = _projection()

    # ACT AND ASSERT
    with pytest.raises(ValueError, match="ESO SEQ ARM"):
        preview_figure(projection, _header())


@pytest.mark.parametrize("isCalibrated", [True, False])
@pytest.mark.parametrize(
    ("phase3Name", "hasExposure", "arm"),
    [(JOINED_NAME, True, None), (SINGLE_ARM_NAME, False, "NIR")],
    ids=["joined", "single-arm"],
)
def test_the_png_is_written_beside_the_phase_3_product(
    tmp_path: Path, isCalibrated: bool, phase3Name: str, hasExposure: bool, arm: str | None
) -> None:
    # ARRANGE
    projection = _projection(isCalibrated=isCalibrated, hasExposure=hasExposure)

    # ACT
    preview = write_preview_png(projection, tmp_path / phase3Name, _header(arm))

    # ASSERT
    assert preview.path == tmp_path / _preview_name(phase3Name)
    assert preview.path.read_bytes().startswith(PNG_SIGNATURE)
    with Image.open(preview.path) as image:
        assert image.size[0] > image.size[1] > 0


def test_the_association_values_are_the_name_the_category_and_the_md5_of_the_file(tmp_path: Path) -> None:
    # ARRANGE
    projection = _projection()

    # ACT
    preview = write_preview_png(projection, tmp_path / SINGLE_ARM_NAME, _header("NIR"))

    # ASSERT
    assert preview.name == "SOXS_NIR_20260102T030405_OFFSET_ph3_preview.png"
    assert preview.category == PREVIEW_CATEGORY == "ANCILLARY.PREVIEW"
    assert preview.md5 == hashlib.md5(preview.path.read_bytes(), usedforsecurity=False).hexdigest()


def test_writing_the_preview_again_overwrites_the_file_with_the_same_md5(tmp_path: Path) -> None:
    # ARRANGE
    projection = _projection()
    first = write_preview_png(projection, tmp_path / SINGLE_ARM_NAME, _header("NIR"))

    # ACT
    second = write_preview_png(projection, tmp_path / SINGLE_ARM_NAME, _header("NIR"))

    # ASSERT
    assert second.md5 == first.md5
    assert [path.name for path in tmp_path.glob("*.png")] == [first.name]


def test_writing_the_preview_registers_no_pyplot_figure_and_keeps_the_backend(tmp_path: Path) -> None:
    # ARRANGE
    openBefore = plt.get_fignums()
    backendBefore = matplotlib.get_backend()

    # ACT
    write_preview_png(_projection(), tmp_path / SINGLE_ARM_NAME, _header("NIR"))

    # ASSERT
    assert plt.get_fignums() == openBefore
    assert matplotlib.get_backend() == backendBefore


def test_a_path_that_is_not_a_phase_3_product_raises(tmp_path: Path) -> None:
    # ARRANGE
    projection = _projection()

    # ACT AND ASSERT
    with pytest.raises(ValueError, match="_ph3"):
        write_preview_png(projection, tmp_path / "SOXS_20260102T030405_STARE.fits", _header("NIR"))


def test_a_failed_product_gets_no_preview(tmp_path: Path) -> None:
    # ARRANGE
    projection = _projection()

    # ACT AND ASSERT
    with pytest.raises(ValueError, match="failed"):
        write_preview_png(projection, tmp_path / "SOXS_NIR_20260102T030405_OFFSET_ph3_FAILED.fits", _header("NIR"))
    assert list(tmp_path.glob("*.png")) == []


def test_a_spectrum_with_no_bin_to_draw_raises(tmp_path: Path) -> None:
    # ARRANGE
    projection = _projection()
    projection.table["FLUX"][0][:] = np.nan

    # ACT AND ASSERT
    with pytest.raises(ValueError, match="no bin"):
        write_preview_png(projection, tmp_path / SINGLE_ARM_NAME, _header("NIR"))


def test_the_returned_links_pass_the_checker_of_the_ancillary_files(tmp_path: Path, log: object) -> None:
    # ARRANGE
    projection = _projection()
    ph3Path = phase3_file_from_projection(tmp_path / SINGLE_ARM_NAME, log, projection)
    preview = write_preview_png(projection, ph3Path, _header("NIR"))
    add_cards(ph3Path, primary={"ASSON1": preview.name, "ASSOC1": preview.category, "ASSOM1": preview.md5})

    # ACT
    failures = finding_messages(check_phase3(ph3Path), FAILURE)

    # ASSERT
    assert not [message for message in failures if "ASSO" in message]
    with fits.open(ph3Path) as hdus:
        assert hdus[0].header["ASSOM1"] == preview.md5


def test_the_png_is_14_by_10_inches_at_100_dpi(tmp_path: Path) -> None:
    # ARRANGE
    projection = _projection()

    # ACT
    preview = write_preview_png(projection, tmp_path / SINGLE_ARM_NAME, _header("NIR"))

    # ASSERT
    with Image.open(preview.path) as image:
        assert image.size == FIGURE_PIXELS


def test_the_png_has_no_software_chunk(tmp_path: Path) -> None:
    # ARRANGE
    projection = _projection()

    # ACT
    preview = write_preview_png(projection, tmp_path / SINGLE_ARM_NAME, _header("NIR"))

    # ASSERT
    assert b"Software" not in preview.path.read_bytes()
    with Image.open(preview.path) as image:
        assert "Software" not in image.info
