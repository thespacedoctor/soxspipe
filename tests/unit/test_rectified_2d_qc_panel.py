"""The flux-calibrated merged-spectrum QC plot shows the sky-subtracted 2D spectrum in place of its log-flux panel.

The module under test reads the ``_2D.fits`` file, decodes its wavelength and slit axes into pixel edges, picks one
asinh stretch from the good cells and draws the image on the grid cell of the log panel. The plot keeps the x axis of
the linear flux panel, and a run with no usable 2D image removes the row instead of falling back to the log panel.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pytest
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from matplotlib.collections import QuadMesh

from soxspipe.commonutils import toolkit
from soxspipe.commonutils.barycentric_correction import barycentric_correction
from soxspipe.commonutils.log_wavelength_grid import grid_wavelength
from soxspipe.commonutils.qual_bits import QUAL_MASKED_PIXEL, QUAL_NO_DATA
from soxspipe.commonutils.rectified_2d_qc_panel import (
    LOWER_LIMIT_SIGMA,
    UPPER_LIMIT_PERCENTILE,
    asinh_display_limits,
    draw_rectified_2d_panel,
    read_rectified_2d_image,
    usable_rectified_2d_image,
)
from soxspipe.commonutils.rectified_spectrum import RectifiedSpectrum
from soxspipe.commonutils.rectified_spectrum_file import write_rectified_spectrum
from tests.unit._plot_spies import spy_figures
from tests.unit._qc_plot_builders import call_plot_merged_spectrum_qc, stub_merged_skylines, synthetic_merged_orders

pytestmark = pytest.mark.unit

FIRST_INDEX = -10054
STEP_KMS = 17.83
SLIT_STEP_ARCSEC = 0.272
SLIT_ROWS = 9
BINS = 40
SLIT_LABEL = "slit (arcsec)"
SKY_LABEL = "sky flux ($e^{-}$)"


def _flux_image() -> np.ndarray:
    """Return a trace along the slit centre on a noisy, deterministic background."""
    rng = np.random.default_rng(7)
    slit = np.arange(SLIT_ROWS) - (SLIT_ROWS - 1) / 2
    trace = 5.0e-16 * np.exp(-0.5 * (slit / 1.2) ** 2)[:, None] * np.ones((1, BINS))
    return trace + rng.normal(0.0, 1.0e-17, (SLIT_ROWS, BINS))


def _write_2d(
    directory: Path,
    isCalibrated: bool = True,
    flux: np.ndarray | None = None,
    qual: np.ndarray | None = None,
    correction: barycentric_correction | None = None,
) -> str:
    """Write a 2D file of ``SLIT_ROWS`` by ``BINS`` into ``directory`` and return its path."""
    directory.mkdir(parents=True, exist_ok=True)
    flux = _flux_image() if flux is None else flux
    qual = np.zeros(flux.shape, dtype=np.int32) if qual is None else qual
    spectrum = RectifiedSpectrum(
        firstIndex=FIRST_INDEX,
        wavelength=grid_wavelength(FIRST_INDEX + np.arange(flux.shape[1]), STEP_KMS),
        flux=flux,
        err=0.1 * np.abs(flux),
        qual=qual,
        isCalibrated=isCalibrated,
        joinWavelengths=(),
    )
    filePath = directory / "SOXS_20260112T012345_STARE_ph3_2D.fits"
    write_rectified_spectrum(spectrum, fits.Header(), filePath, STEP_KMS, SLIT_STEP_ARCSEC, correction)
    return str(filePath)


def _correction() -> barycentric_correction:
    return barycentric_correction(barycentricKms=21.5, heliocentricKms=21.49, midpointMjd=61000.5)


def _plot(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object, **overrides: object
) -> matplotlib.figure.Figure:
    """Make the flux-calibrated QC plot of the synthetic merged spectrum and return its figure."""
    (tmp_path / "qc").mkdir(exist_ok=True)
    figures = spy_figures(monkeypatch)
    stub_merged_skylines(monkeypatch)
    call_plot_merged_spectrum_qc(
        monkeypatch, tmp_path / "qc", log, synthetic_merged_orders(), **{"fluxCalibrated": True, **overrides}
    )
    return figures[-1]


@pytest.fixture(autouse=True)
def close_figures() -> None:
    yield
    plt.close("all")


def test_wavelength_edges_bracket_the_grid_centres(tmp_path: Path) -> None:
    # ARRANGE
    path = _write_2d(tmp_path / "files")

    # ACT
    image = read_rectified_2d_image(path)

    # ASSERT
    centres = grid_wavelength(FIRST_INDEX + np.arange(BINS), STEP_KMS)
    assert image.waveEdges.shape == (BINS + 1,)
    assert np.all(image.waveEdges[:-1] < centres)
    assert np.all(centres < image.waveEdges[1:])
    assert centres == pytest.approx(np.sqrt(image.waveEdges[:-1] * image.waveEdges[1:]), rel=1e-12)


def test_wavelength_edges_follow_the_barycentric_correction(tmp_path: Path) -> None:
    # ARRANGE
    correction = _correction()
    path = _write_2d(tmp_path / "files", correction=correction)

    # ACT
    image = read_rectified_2d_image(path)

    # ASSERT
    centres = grid_wavelength(FIRST_INDEX + np.arange(BINS), STEP_KMS) * correction.wavelengthFactor
    assert np.all(image.waveEdges[:-1] < centres)
    assert np.all(centres < image.waveEdges[1:])
    assert centres == pytest.approx(np.sqrt(image.waveEdges[:-1] * image.waveEdges[1:]), rel=1e-12)


def test_a_file_whose_first_axis_is_not_awav_log_is_refused(tmp_path: Path) -> None:
    # ARRANGE
    path = _write_2d(tmp_path / "files")
    with fits.open(path, mode="update") as hdus:
        hdus["FLUX"].header["CTYPE1"] = "WAVE-LOG"

    # ACT, ASSERT
    with pytest.raises(ValueError, match="AWAV-LOG"):
        read_rectified_2d_image(path)


def test_slit_edges_are_centred_on_zero_with_one_step_per_row(tmp_path: Path) -> None:
    # ARRANGE
    path = _write_2d(tmp_path / "files")

    # ACT
    image = read_rectified_2d_image(path)

    # ASSERT
    expected = (np.arange(SLIT_ROWS + 1) - SLIT_ROWS / 2) * SLIT_STEP_ARCSEC
    assert image.slitEdges == pytest.approx(expected, abs=1e-12)


def test_flux_and_quality_images_are_read_as_written(tmp_path: Path) -> None:
    # ARRANGE
    flux = _flux_image()
    qual = np.zeros(flux.shape, dtype=np.int32)
    qual[3, 4] = QUAL_MASKED_PIXEL
    path = _write_2d(tmp_path / "files", flux=flux, qual=qual)

    # ACT
    image = read_rectified_2d_image(path)

    # ASSERT
    assert image.flux == pytest.approx(flux)
    assert np.array_equal(image.qual, qual)


@pytest.mark.parametrize("isCalibrated", [True, False])
def test_is_calibrated_follows_the_bunit_of_the_flux_image(tmp_path: Path, isCalibrated: bool) -> None:
    # ARRANGE
    path = _write_2d(tmp_path / "files", isCalibrated=isCalibrated)

    # ACT
    image = read_rectified_2d_image(path)

    # ASSERT
    assert image.isCalibrated is isCalibrated


def test_limits_are_the_clipped_median_less_one_sigma_and_the_99_5th_percentile() -> None:
    # ARRANGE
    flux = _flux_image()
    qual = np.zeros(flux.shape, dtype=np.int32)

    # ACT
    vmin, vmax = asinh_display_limits(flux, qual)

    # ASSERT
    _, median, std = sigma_clipped_stats(flux.ravel())
    assert LOWER_LIMIT_SIGMA == 1.0
    assert UPPER_LIMIT_PERCENTILE == 99.5
    assert vmin == pytest.approx(median - std, rel=1e-12)
    assert vmax == pytest.approx(np.percentile(flux, 99.5), rel=1e-12)


def test_limits_ignore_the_no_data_bit_and_cells_that_are_not_finite() -> None:
    # ARRANGE
    flux = _flux_image()
    qual = np.zeros(flux.shape, dtype=np.int32)
    expected = asinh_display_limits(flux, qual)
    dirtyFlux = flux.copy()
    dirtyQual = qual.copy()
    dirtyFlux[0, 0], dirtyQual[0, 0] = 9.0, QUAL_NO_DATA
    dirtyFlux[1, 1], dirtyQual[1, 1] = 9.0, QUAL_NO_DATA | QUAL_MASKED_PIXEL
    dirtyFlux[2, 2] = np.nan
    dirtyFlux[3, 3] = np.inf
    # THE CELLS THAT CARRY THE OTHER BITS ARE GOOD, SO THE COMPARISON KEEPS THE ORIGINAL VALUES THERE
    dirtyFlux[4, 4], dirtyQual[4, 4] = flux[4, 4], QUAL_MASKED_PIXEL
    keep = np.ones(flux.shape, dtype=bool)
    keep[[0, 1, 2, 3], [0, 1, 2, 3]] = False
    expected = asinh_display_limits(np.where(keep, flux, np.nan), qual)

    # ACT
    limits = asinh_display_limits(dirtyFlux, dirtyQual)

    # ASSERT
    assert limits == pytest.approx(expected, rel=1e-12)


def test_limits_are_none_when_no_cell_is_good() -> None:
    # ARRANGE
    flux = _flux_image()
    qual = np.full(flux.shape, QUAL_NO_DATA, dtype=np.int32)

    # ACT
    limits = asinh_display_limits(flux, qual)

    # ASSERT
    assert limits is None


def test_limits_are_none_when_the_good_cells_are_flat() -> None:
    # ARRANGE
    flux = np.zeros((SLIT_ROWS, BINS))
    qual = np.zeros(flux.shape, dtype=np.int32)

    # ACT
    limits = asinh_display_limits(flux, qual)

    # ASSERT
    assert limits is None


def test_usable_image_is_returned_for_a_calibrated_file_with_good_cells(tmp_path: Path, log: object) -> None:
    # ARRANGE
    path = _write_2d(tmp_path / "files")

    # ACT
    image = usable_rectified_2d_image(path, log)

    # ASSERT
    assert image is not None
    assert image.isCalibrated


@pytest.mark.parametrize("case", ["no path", "missing file", "unreadable file", "uncalibrated", "no good cell"])
def test_usable_image_is_none_and_the_reason_is_logged_at_debug_level(tmp_path: Path, log: object, case: str) -> None:
    # ARRANGE
    directory = tmp_path / "files"
    if case == "no path":
        path = None
    elif case == "missing file":
        path = str(directory / "absent_2D.fits")
    elif case == "unreadable file":
        directory.mkdir()
        (directory / "bad_2D.fits").write_text("this is not a FITS file")
        path = str(directory / "bad_2D.fits")
    elif case == "uncalibrated":
        path = _write_2d(directory, isCalibrated=False)
    else:
        path = _write_2d(directory, qual=np.full((SLIT_ROWS, BINS), QUAL_NO_DATA, dtype=np.int32))

    # ACT
    image = usable_rectified_2d_image(path, log)

    # ASSERT
    assert image is None
    assert [level for level, _ in log.messages] == ["debug"]
    assert "2D" in log.messages[0][1]


def test_panel_x_limits_equal_those_of_the_linear_flux_panel(tmp_path: Path) -> None:
    # ARRANGE
    path = _write_2d(tmp_path / "files")
    image = read_rectified_2d_image(path)
    merged = synthetic_merged_orders()
    fig = plt.figure()
    gs = fig.add_gridspec(2, 1)
    topPanel = fig.add_subplot(gs[0, :])
    toolkit._set_wavelength_xlim(topPanel, merged)

    # ACT
    panel = draw_rectified_2d_panel(fig, gs[1, :], image, merged)

    # ASSERT
    assert panel.get_xlim() == pytest.approx(topPanel.get_xlim(), rel=1e-12)


def test_panel_draws_one_masked_asinh_image_with_a_slit_label(tmp_path: Path) -> None:
    # ARRANGE
    flux = _flux_image()
    qual = np.zeros(flux.shape, dtype=np.int32)
    qual[0, 0] = QUAL_NO_DATA
    image = read_rectified_2d_image(_write_2d(tmp_path / "files", flux=flux, qual=qual))
    fig = plt.figure()
    gs = fig.add_gridspec(1, 1)

    # ACT
    panel = draw_rectified_2d_panel(fig, gs[0, :], image, synthetic_merged_orders())

    # ASSERT
    meshes = [artist for artist in panel.collections if isinstance(artist, QuadMesh)]
    assert len(meshes) == 1
    assert panel.get_ylabel() == SLIT_LABEL
    assert (meshes[0].norm.vmin, meshes[0].norm.vmax) == pytest.approx(asinh_display_limits(flux, qual), rel=1e-12)
    assert np.ma.getmaskarray(meshes[0].get_array())[0, 0]
    assert meshes[0].get_rasterized()
    assert panel.texts[0].get_text() == "sky-subtracted, flux calibrated (asinh)"
    assert len(fig.axes) == 1


def test_calibrated_plot_with_a_2d_file_has_an_image_and_no_log_flux_panel(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object
) -> None:
    # ARRANGE
    path = _write_2d(tmp_path / "files")

    # ACT
    figure = _plot(monkeypatch, tmp_path, log, rectified2dPath=path)

    # ASSERT
    labels = [axes.get_ylabel() for axes in figure.axes]
    assert labels[1] == SLIT_LABEL
    assert len(figure.axes) == 4
    assert any(isinstance(artist, QuadMesh) for artist in figure.axes[1].collections)
    assert [axes.get_ylabel() for axes in figure.axes if axes.get_yscale() == "log"] == [SKY_LABEL]
    assert figure.axes[1].get_xlim() == pytest.approx(figure.axes[0].get_xlim(), rel=1e-12)
    assert figure.axes[0].get_subplotspec().get_gridspec().get_height_ratios() == [3, 1, 1, 1, 0]


@pytest.mark.parametrize("case", ["no path", "uncalibrated file", "no good cells"])
def test_calibrated_plot_without_a_usable_2d_image_removes_the_row(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object, case: str
) -> None:
    # ARRANGE
    if case == "no path":
        path = None
    elif case == "uncalibrated file":
        path = _write_2d(tmp_path / "files", isCalibrated=False)
    else:
        path = _write_2d(tmp_path / "files", qual=np.full((SLIT_ROWS, BINS), QUAL_NO_DATA, dtype=np.int32))

    # ACT
    figure = _plot(monkeypatch, tmp_path, log, rectified2dPath=path)

    # ASSERT
    assert len(figure.axes) == 3
    assert not any(isinstance(artist, QuadMesh) for axes in figure.axes for artist in axes.collections)
    assert [axes.get_ylabel() for axes in figure.axes if axes.get_yscale() == "log"] == [SKY_LABEL]
    assert figure.axes[0].get_subplotspec().get_gridspec().get_height_ratios() == [3, 0, 1, 1, 0]
    assert any(level == "debug" and "2D" in message for level, message in log.messages)


def test_uncalibrated_plot_keeps_its_log_panel_and_ignores_the_2d_path(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object
) -> None:
    # ARRANGE
    path = _write_2d(tmp_path / "files")

    # ACT
    figure = _plot(monkeypatch, tmp_path, log, fluxCalibrated=False, rectified2dPath=path)

    # ASSERT
    assert len(figure.axes) == 4
    assert figure.axes[1].get_yscale() == "log"
    assert not any(isinstance(artist, QuadMesh) for axes in figure.axes for artist in axes.collections)


def test_order_joins_mark_the_image_panel_and_skylines_do_not(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object
) -> None:
    # ARRANGE
    path = _write_2d(tmp_path / "files")

    # ACT
    figure = _plot(monkeypatch, tmp_path, log, rectified2dPath=path, orderJoins={"11-12": 550.0})

    # ASSERT
    imagePanel = figure.axes[1]
    joinLines = [line for line in imagePanel.lines if line.get_linestyle() == "--"]
    assert len(joinLines) == 1
    assert [text.get_text() for text in imagePanel.texts].count("ORDER JOIN") == 1
    assert len(imagePanel.lines) == 1
