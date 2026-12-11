"""The flux-calibrated merged-spectrum QC plot shows the sky-subtracted 2D spectrum in place of its log-flux panel.

The module under test reads the ``_2D.fits`` file, decodes its wavelength and slit axes into pixel edges, picks one
asinh stretch from the good cells and draws the image on the grid cell of the log panel. The plot keeps the x axis of
the linear flux panel, and a run with no usable 2D image removes the row instead of falling back to the log panel.
"""

from __future__ import annotations

import warnings
from collections.abc import Callable
from dataclasses import replace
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
from soxspipe.commonutils.qual_bits import QUAL_CLIP_REJECTED, QUAL_MASKED_PIXEL, QUAL_NO_DATA, QUAL_STACK_REJECTED
from soxspipe.commonutils.rectified_2d_qc_panel import (
    DISPLAY_COLUMNS,
    LOWER_LIMIT_SIGMA,
    SLIT_DISPLAY_LIMIT,
    UPPER_LIMIT_PERCENTILE,
    _excluded_cells,
    asinh_display_limits,
    bin_columns,
    draw_rectified_2d_panel,
    has_excluded_cells,
    has_masked_cells,
    read_rectified_2d_image,
    rectified_2d_image,
    usable_rectified_2d_image,
)
from soxspipe.commonutils.rectified_spectrum import RectifiedSpectrum
from soxspipe.commonutils.rectified_spectrum_file import write_rectified_spectrum
from tests.unit._plot_spies import draw_instead_of_saving, probe_on_savefig, spy_figures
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


def _rewrite(path: str, edit: Callable[[fits.HDUList], fits.HDUList]) -> str:
    """Rewrite the 2D file at ``path`` with the HDU list that ``edit`` returns for a copy of its HDUs."""
    with fits.open(path, memmap=False) as hdus:
        edited = edit(fits.HDUList([hdu.copy() for hdu in hdus]))
    edited.writeto(path, overwrite=True)
    return path


def _without(name: str) -> Callable[[fits.HDUList], fits.HDUList]:
    def edit(hdus: fits.HDUList) -> fits.HDUList:
        del hdus[name]
        return hdus

    return edit


def _card(name: str, value: object) -> Callable[[fits.HDUList], fits.HDUList]:
    """Return an edit that sets a FLUX card, or removes it when ``value`` is *None*."""

    def edit(hdus: fits.HDUList) -> fits.HDUList:
        if value is None:
            del hdus["FLUX"].header[name]
        else:
            hdus["FLUX"].header[name] = value
        return hdus

    return edit


def _data(name: str, data: object) -> Callable[[fits.HDUList], fits.HDUList]:
    """Return an edit that replaces the data of an extension, keeping its header cards."""

    def edit(hdus: fits.HDUList) -> fits.HDUList:
        old = hdus[name]
        header = old.header.copy()
        for card in ("NAXIS", "NAXIS1", "NAXIS2", "BITPIX"):
            header.remove(card, ignore_missing=True)
        hdus[name] = fits.ImageHDU(data=data, header=header, name=name)
        return hdus

    return edit


MALFORMED_FILES = {
    "no FLUX extension": _without("FLUX"),
    "no QUAL extension": _without("QUAL"),
    "no CRVAL1 card": _card("CRVAL1", None),
    "no CDELT2 card": _card("CDELT2", None),
    "FLUX with no data": _data("FLUX", None),
    "QUAL with no data": _data("QUAL", None),
    "FLUX is 1D": _data("FLUX", np.ones(BINS)),
    "FLUX is 3D": _data("FLUX", np.ones((2, SLIT_ROWS, BINS))),
    "QUAL has one row": _data("QUAL", np.zeros((1, BINS), dtype=np.int32)),
    "QUAL has other columns": _data("QUAL", np.zeros((SLIT_ROWS, BINS - 1), dtype=np.int32)),
    "CTYPE2 is wrong": _card("CTYPE2", "POS"),
    "CTYPE2 is missing": _card("CTYPE2", None),
    "CRVAL1 is zero": _card("CRVAL1", 0.0),
    "CRVAL1 is negative": _card("CRVAL1", -500.0),
    "CDELT1 is zero": _card("CDELT1", 0.0),
    "CDELT2 is zero": _card("CDELT2", 0.0),
    "CRPIX1 is text": _card("CRPIX1", "one"),
    "the wavelength edges overflow": _card("CDELT1", 1.0e6),
}


def _malformed_file(tmp_path: Path, case: str) -> str:
    return _rewrite(_write_2d(tmp_path / "files"), MALFORMED_FILES[case])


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


@pytest.fixture(autouse=True)
def _no_pdf_write(monkeypatch: pytest.MonkeyPatch) -> None:
    """No test here reads the QC PDF, so lay the figure out without writing it. The real PDF write is pinned in
    `tests/unit/test_toolkit_characterization.py`."""
    draw_instead_of_saving(monkeypatch)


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


def test_two_images_compare_by_identity_not_by_their_arrays(tmp_path: Path) -> None:
    # ARRANGE
    path = _write_2d(tmp_path / "files")

    # ACT
    first, second = read_rectified_2d_image(path), read_rectified_2d_image(path)

    # ASSERT
    assert first == first
    assert first != second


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
    assert image.flux == pytest.approx(flux, rel=1e-12, abs=0)
    assert np.array_equal(image.qual, qual)


@pytest.mark.parametrize("isCalibrated", [True, False])
def test_is_calibrated_follows_the_bunit_of_the_flux_image(tmp_path: Path, isCalibrated: bool) -> None:
    # ARRANGE
    path = _write_2d(tmp_path / "files", isCalibrated=isCalibrated)

    # ACT
    image = read_rectified_2d_image(path)

    # ASSERT
    assert image.isCalibrated is isCalibrated


def _expected_limits(values: np.ndarray) -> tuple[float, float]:
    """Return the limits of the ruling for ``values``: the clipped median less 1 sigma, and the 99.5th percentile."""
    _, median, std = sigma_clipped_stats(values)
    return median - 1.0 * std, np.percentile(values, 99.5)


def test_limits_are_the_clipped_median_less_one_sigma_and_the_99_5th_percentile() -> None:
    # ARRANGE
    flux = _flux_image()
    qual = np.zeros(flux.shape, dtype=np.int32)

    # ACT
    limits = asinh_display_limits(flux, qual)

    # ASSERT
    assert LOWER_LIMIT_SIGMA == 1.0
    assert UPPER_LIMIT_PERCENTILE == 99.5
    assert limits == pytest.approx(_expected_limits(flux.ravel()), rel=1e-12, abs=0)


def test_limits_ignore_the_no_data_bit_and_cells_that_are_not_finite() -> None:
    # ARRANGE: FOUR OUTLIERS THAT QUAL OR THE VALUE ITSELF MARKS AS NOT GOOD, AND ONE BAD-PIXEL CELL THAT IS GOOD BUT
    # EXCLUDED, SO THE LIMITS LEAVE IT OUT TOO
    flux = _flux_image()
    qual = np.zeros(flux.shape, dtype=np.int32)
    flux[0, 0], qual[0, 0] = 9.0, QUAL_NO_DATA
    flux[1, 1], qual[1, 1] = -9.0, QUAL_NO_DATA | QUAL_MASKED_PIXEL
    flux[2, 2] = np.nan
    flux[3, 3] = np.inf
    qual[4, 4] = QUAL_MASKED_PIXEL
    isGood = np.isfinite(flux) & ((qual & QUAL_NO_DATA) == 0)
    assert isGood.sum() == flux.size - 4
    isKept = isGood & ((qual & QUAL_MASKED_PIXEL) == 0)

    # ACT
    limits = asinh_display_limits(flux, qual)

    # ASSERT: THE LIMITS ARE THOSE OF THE GOOD VALUES ALONE, AND THE OUTLIERS WOULD HAVE MOVED THEM
    assert limits == pytest.approx(_expected_limits(flux[isKept]), rel=1e-12, abs=0)
    assert _expected_limits(np.nan_to_num(flux, posinf=9.0).ravel()) != pytest.approx(limits, rel=1e-3, abs=0)


def test_limits_ignore_masked_pixel_cells_with_zero_flux() -> None:
    # ARRANGE: A MASKED PIXEL AT ZERO FLUX HAS NO DATA, A MASKED PIXEL WITH FLUX IS EXCLUDED, AND A ZERO WITHOUT THE
    # BIT STAYS GOOD
    flux = _flux_image()
    qual = np.zeros(flux.shape, dtype=np.int32)
    flux[0, :], qual[0, :] = 0.0, QUAL_MASKED_PIXEL
    qual[4, 4] = QUAL_MASKED_PIXEL
    flux[5, 5] = 0.0
    isKept = np.ones(flux.shape, dtype=bool)
    isKept[0, :] = False
    isKept[4, 4] = False

    # ACT
    limits = asinh_display_limits(flux, qual)

    # ASSERT
    assert limits == pytest.approx(_expected_limits(flux[isKept]), rel=1e-12, abs=0)
    assert _expected_limits(flux.ravel()) != pytest.approx(limits, rel=1e-3, abs=0)


def test_a_block_of_zero_flux_masked_pixel_cells_bins_to_no_data() -> None:
    # ARRANGE
    image = _small_image()
    flux, qual = image.flux.copy(), image.qual.copy()
    flux[2, 0:3], qual[2, 0:3] = 0.0, QUAL_MASKED_PIXEL
    zeroMasked = replace(image, flux=flux, qual=qual)

    # ACT
    binned = bin_columns(zeroMasked, 3)

    # ASSERT
    assert binned.qual[2, 0] & QUAL_NO_DATA
    assert not binned.qual[2, 1] & QUAL_NO_DATA


def test_a_zero_flux_masked_pixel_cell_is_left_out_of_the_mean_of_its_block() -> None:
    # ARRANGE: ROW 2, BLOCK 0 HOLDS ONE ZERO-FLUX MASKED PIXEL AND TWO GOOD CELLS
    image = _small_image()
    flux = image.flux.copy()
    flux[2, 0] = 0.0
    zeroMasked = replace(image, flux=flux)

    # ACT
    binned = bin_columns(zeroMasked, 3)

    # ASSERT
    assert binned.flux[2, 0] == pytest.approx(np.mean(flux[2, 1:3]), rel=1e-12)
    assert not binned.qual[2, 0] & QUAL_NO_DATA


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


NOT_EXCLUDED_FALLBACK_PREFIX = "The 2D spectrum panel takes its limits from all the good cells that are not excluded: "
ALL_GOOD_CELLS_FALLBACK = (
    "The 2D spectrum panel takes its limits from all the good cells, excluded cells included: "
    "the good cells that are not excluded hold no cell or no range of flux."
)
QUIET = slice(BINS // 2, None)
NOISY = slice(None, BINS // 2)


def _trace_image() -> np.ndarray:
    """Return an image whose first half of the columns is very noisy and whose second half is a quiet trace."""
    rng = np.random.default_rng(11)
    flux = _flux_image()
    flux[:, NOISY] += rng.normal(0.0, 4.0e-15, (SLIT_ROWS, BINS // 2))
    return flux


def _table_wavelengths() -> np.ndarray:
    """Return the bin centres of the 2D file for a 1D table, with the ends widened by a part in a billion.

    Rounding cannot then put the end columns outside the wavelength range of the table.
    """
    centres = grid_wavelength(FIRST_INDEX + np.arange(BINS), STEP_KMS)
    centres[0] *= 1 - 1e-9
    centres[-1] *= 1 + 1e-9
    return centres


def _merged_with_snr(snr: object, asQuantity: bool = False) -> object:
    """Return a 1D table with one row per bin of the 2D file, with the given SNR column (or none when *None*)."""
    import pandas as pd
    from astropy import units as u
    from astropy.table import Table

    centres = _table_wavelengths()
    columns = {"WAVE": centres * u.nm if asQuantity else centres}
    if snr is not None:
        columns["SNR"] = snr
    return Table(columns) if asQuantity else pd.DataFrame(columns)


def _snr_high_on_the_quiet_columns() -> np.ndarray:
    return np.where(np.arange(BINS) >= BINS // 2, 100.0, 1.0)


@pytest.mark.parametrize("asQuantity", [False, True])
def test_limits_come_from_the_columns_where_the_1d_snr_is_above_its_median(
    tmp_path: Path, log: object, asQuantity: bool
) -> None:
    # ARRANGE
    flux = _trace_image()
    path = _write_2d(tmp_path / "files", flux=flux)
    merged = _merged_with_snr(_snr_high_on_the_quiet_columns(), asQuantity)

    # ACT
    image = usable_rectified_2d_image(path, log, merged)

    # ASSERT
    assert (image.vmin, image.vmax) == pytest.approx(_expected_limits(flux[:, QUIET].ravel()), rel=1e-12, abs=0)
    allCells = _expected_limits(flux.ravel())
    assert image.vmax != pytest.approx(allCells[1], rel=0.1, abs=0)
    assert image.vmin != pytest.approx(allCells[0], rel=0.1, abs=0)
    assert log.messages == []


def test_the_snr_is_interpolated_onto_the_bin_centres_of_the_image(tmp_path: Path, log: object) -> None:
    # ARRANGE: A 1D TABLE WITH TWO ROWS ONLY, A LOW SNR AT THE BLUE END AND A HIGH ONE AT THE RED END
    flux = _trace_image()
    path = _write_2d(tmp_path / "files", flux=flux)
    import pandas as pd

    centres = _table_wavelengths()
    merged = pd.DataFrame({"WAVE": [centres[-1], centres[0]], "SNR": [100.0, 1.0]})

    # ACT
    image = usable_rectified_2d_image(path, log, merged)

    # ASSERT: THE UNSORTED ROWS ARE SORTED, AND THE SNR RISES ALONG THE IMAGE, SO THE RED HALF IS ABOVE THE MEDIAN
    assert (image.vmin, image.vmax) == pytest.approx(_expected_limits(flux[:, QUIET].ravel()), rel=1e-12, abs=0)


@pytest.mark.parametrize("case", ["no SNR column", "SNR not finite", "no table"])
def test_limits_fall_back_to_all_good_cells_when_the_1d_table_has_no_usable_snr(
    tmp_path: Path, log: object, case: str
) -> None:
    # ARRANGE
    flux = _trace_image()
    path = _write_2d(tmp_path / "files", flux=flux)
    merged = {
        "no SNR column": _merged_with_snr(None),
        "SNR not finite": _merged_with_snr(np.full(BINS, np.nan)),
        "no table": None,
    }[case]

    # ACT
    image = usable_rectified_2d_image(path, log, merged)

    # ASSERT
    assert (image.vmin, image.vmax) == pytest.approx(_expected_limits(flux.ravel()), rel=1e-12, abs=0)
    assert [level for level, _ in log.messages] == ([] if merged is None else ["debug"])


def test_limits_fall_back_to_all_good_cells_when_the_selected_columns_hold_none(tmp_path: Path, log: object) -> None:
    # ARRANGE: THE HIGH-SNR COLUMNS ARE ALL NO DATA
    flux = _trace_image()
    qual = np.zeros(flux.shape, dtype=np.int32)
    qual[:, QUIET] = QUAL_NO_DATA
    path = _write_2d(tmp_path / "files", flux=flux, qual=qual)

    # ACT
    image = usable_rectified_2d_image(path, log, _merged_with_snr(_snr_high_on_the_quiet_columns()))

    # ASSERT
    assert (image.vmin, image.vmax) == pytest.approx(_expected_limits(flux[:, NOISY].ravel()), rel=1e-12, abs=0)
    assert log.messages == [
        (
            "debug",
            NOT_EXCLUDED_FALLBACK_PREFIX
            + "the selected columns hold no good cell that is not excluded, or no range of flux.",
        )
    ]


def test_limits_fall_back_to_the_cells_that_are_not_excluded_when_the_selected_columns_are_all_excluded(
    tmp_path: Path, log: object
) -> None:
    # ARRANGE: THE HIGH-SNR COLUMNS HOLD GOOD CELLS, BUT THE EXTRACTION LEFT EVERY ONE OF THEM OUT
    flux = _trace_image()
    qual = np.zeros(flux.shape, dtype=np.int32)
    qual[:, QUIET] = QUAL_MASKED_PIXEL
    path = _write_2d(tmp_path / "files", flux=flux, qual=qual)

    # ACT
    image = usable_rectified_2d_image(path, log, _merged_with_snr(_snr_high_on_the_quiet_columns()))

    # ASSERT: THE LIMITS ARE THOSE OF THE UNEXCLUDED CELLS OF THE WHOLE IMAGE, NOT OF THE EXCLUDED TRACE CELLS
    assert (image.vmin, image.vmax) == pytest.approx(_expected_limits(flux[:, NOISY].ravel()), rel=1e-12, abs=0)
    assert log.messages == [
        (
            "debug",
            NOT_EXCLUDED_FALLBACK_PREFIX
            + "the selected columns hold no good cell that is not excluded, or no range of flux.",
        )
    ]


def test_columns_that_hold_only_excluded_cells_give_no_limits() -> None:
    # ARRANGE
    flux = _flux_image()
    qual = np.zeros(flux.shape, dtype=np.int32)
    qual[:, QUIET] = QUAL_MASKED_PIXEL
    columns = np.arange(BINS) >= BINS // 2

    # ACT
    limits = asinh_display_limits(flux, qual, columns)

    # ASSERT
    assert limits is None


def _quiet_half_limits(flux: np.ndarray, columns: slice = QUIET) -> tuple[float, float]:
    return _expected_limits(flux[:, columns].ravel())


def test_a_masked_snr_value_does_not_select_columns(tmp_path: Path, log: object) -> None:
    # ARRANGE: A MASKED SNR OF 1E6 AMONG THE NOISY COLUMNS, WHOSE DATA UNDER THE MASK WOULD RAISE THE NEIGHBOURS
    from astropy.table import MaskedColumn, Table

    flux = _trace_image()
    path = _write_2d(tmp_path / "files", flux=flux)
    snr = _snr_high_on_the_quiet_columns()
    snr[5] = 1.0e6
    mask = np.zeros(BINS, dtype=bool)
    mask[5] = True
    centres = _table_wavelengths()
    merged = Table({"WAVE": centres, "SNR": MaskedColumn(snr, mask=mask)})

    # ACT
    image = usable_rectified_2d_image(path, log, merged)

    # ASSERT
    assert (image.vmin, image.vmax) == pytest.approx(_quiet_half_limits(flux), rel=1e-12, abs=0)


def test_a_masked_wavelength_is_not_used(tmp_path: Path, log: object) -> None:
    # ARRANGE: THE LAST ROW (SNR 100) HAS A MASKED WAVELENGTH WHOSE DATA SITS AMONG THE NOISY COLUMNS
    from astropy.table import MaskedColumn, Table

    flux = _trace_image()
    path = _write_2d(tmp_path / "files", flux=flux)
    centres = _table_wavelengths()
    wave = centres.copy()
    wave[-1] = centres[10]
    mask = np.zeros(BINS, dtype=bool)
    mask[-1] = True
    merged = Table({"WAVE": MaskedColumn(wave, mask=mask), "SNR": _snr_high_on_the_quiet_columns()})

    # ACT
    image = usable_rectified_2d_image(path, log, merged)

    # ASSERT: THE ROW IS LEFT OUT, SO THE LAST COLUMN IS OUTSIDE THE 1D RANGE AND THE OTHER QUIET COLUMNS ARE SELECTED
    assert (image.vmin, image.vmax) == pytest.approx(
        _quiet_half_limits(flux, slice(BINS // 2, BINS - 1)), rel=1e-12, abs=0
    )


def test_a_wavelength_column_in_angstrom_selects_the_columns_it_selects_in_nm(tmp_path: Path, log: object) -> None:
    # ARRANGE
    from astropy import units as u
    from astropy.table import Table

    flux = _trace_image()
    path = _write_2d(tmp_path / "files", flux=flux)
    centres = _table_wavelengths()
    snr = _snr_high_on_the_quiet_columns()
    inNm = Table({"WAVE": centres * u.nm, "SNR": snr})
    inAngstrom = Table({"WAVE": (centres * u.nm).to(u.AA), "SNR": snr})

    # ACT
    fromNm = usable_rectified_2d_image(path, log, inNm)
    fromAngstrom = usable_rectified_2d_image(path, log, inAngstrom)

    # ASSERT
    assert (fromAngstrom.vmin, fromAngstrom.vmax) == (fromNm.vmin, fromNm.vmax)
    assert (fromAngstrom.vmin, fromAngstrom.vmax) == pytest.approx(_quiet_half_limits(flux), rel=1e-12, abs=0)


def test_a_1d_table_with_columns_of_different_lengths_falls_back_to_all_good_cells(tmp_path: Path, log: object) -> None:
    # ARRANGE
    flux = _trace_image()
    path = _write_2d(tmp_path / "files", flux=flux)
    merged = {"WAVE": np.linspace(500.0, 600.0, 5), "SNR": np.ones(7)}

    # ACT
    image = usable_rectified_2d_image(path, log, merged)

    # ASSERT: THE PANEL IS STILL DRAWN, FROM ALL GOOD CELLS
    assert image is not None
    assert (image.vmin, image.vmax) == pytest.approx(_expected_limits(flux.ravel()), rel=1e-12, abs=0)
    assert "no usable SNR" in log.messages[0][1]


def test_only_the_columns_inside_the_1d_wavelength_range_can_be_selected(tmp_path: Path, log: object) -> None:
    # ARRANGE: THE 1D TABLE COVERS THE QUIET HALF ONLY, HIGH SNR AT ITS BLUE END AND LOW AT ITS RED END. CLAMPING THE
    # SNR OUTSIDE THE RANGE WOULD GIVE THE NOISY HALF THE HIGH VALUE AND MOVE THE MEDIAN ABOVE EVERY COLUMN
    import pandas as pd

    flux = _trace_image()
    path = _write_2d(tmp_path / "files", flux=flux)
    centres = grid_wavelength(FIRST_INDEX + np.arange(BINS), STEP_KMS)[QUIET]
    # THE ENDS ARE WIDENED BY A PART IN A BILLION, SO ROUNDING CANNOT PUT THE END COLUMNS OUTSIDE THE RANGE
    centres[0] *= 1 - 1e-9
    centres[-1] *= 1 + 1e-9
    snr = np.where(np.arange(centres.size) < centres.size // 2, 100.0, 1.0)
    merged = pd.DataFrame({"WAVE": centres, "SNR": snr})

    # ACT
    image = usable_rectified_2d_image(path, log, merged)

    # ASSERT: THE SELECTED COLUMNS ARE THE FIRST HALF OF THE COVERED ONES, THE FIRST 10 OF THE QUIET 20
    assert (image.vmin, image.vmax) == pytest.approx(
        _quiet_half_limits(flux, slice(BINS // 2, BINS // 2 + 10)), rel=1e-12, abs=0
    )
    assert log.messages == []


def test_a_1d_table_that_does_not_overlap_the_image_falls_back_to_all_good_cells(tmp_path: Path, log: object) -> None:
    # ARRANGE
    import pandas as pd

    flux = _trace_image()
    path = _write_2d(tmp_path / "files", flux=flux)
    merged = pd.DataFrame({"WAVE": [1000.0, 1100.0, 1200.0], "SNR": [1.0, 50.0, 100.0]})

    # ACT
    image = usable_rectified_2d_image(path, log, merged)

    # ASSERT
    assert (image.vmin, image.vmax) == pytest.approx(_expected_limits(flux.ravel()), rel=1e-12, abs=0)
    assert [level for level, _ in log.messages] == ["debug"]
    assert "no usable SNR" in log.messages[0][1]


def test_the_fallback_line_names_a_snr_with_no_column_above_its_median(tmp_path: Path, log: object) -> None:
    # ARRANGE
    path = _write_2d(tmp_path / "files")

    # ACT
    usable_rectified_2d_image(path, log, _merged_with_snr(np.full(BINS, 5.0)))

    # ASSERT
    assert "no column" in log.messages[0][1]
    assert "no good cell" not in log.messages[0][1]


def test_the_fallback_line_names_selected_columns_with_no_good_cell(tmp_path: Path, log: object) -> None:
    # ARRANGE
    qual = np.zeros((SLIT_ROWS, BINS), dtype=np.int32)
    qual[:, QUIET] = QUAL_NO_DATA
    path = _write_2d(tmp_path / "files", qual=qual)

    # ACT
    usable_rectified_2d_image(path, log, _merged_with_snr(_snr_high_on_the_quiet_columns()))

    # ASSERT
    assert "no good cell" in log.messages[0][1]
    assert "no column" not in log.messages[0][1]


def test_a_flat_image_stays_unusable_with_a_1d_table(tmp_path: Path, log: object) -> None:
    # ARRANGE
    path = _write_2d(tmp_path / "files", flux=np.full((SLIT_ROWS, BINS), 3.0e-16))

    # ACT
    image = usable_rectified_2d_image(path, log, _merged_with_snr(_snr_high_on_the_quiet_columns()))

    # ASSERT
    assert image is None


def _small_image(rows: int = 3, columns: int = 7) -> rectified_2d_image:
    """Return a hand-made image with bad cells: NO_DATA with a huge value, NaN, and a block with no good cell."""
    flux = np.arange(1.0, rows * columns + 1).reshape(rows, columns)
    qual = np.zeros((rows, columns), dtype=np.int64)
    flux[0, 1], qual[0, 1] = 1.0e9, QUAL_NO_DATA
    flux[0, 2] = np.nan
    flux[1, 3:6], qual[1, 3:6] = 5.0e8, QUAL_NO_DATA
    qual[2, 0] = QUAL_MASKED_PIXEL
    return rectified_2d_image(
        waveEdges=np.linspace(500.0, 507.0, columns + 1),
        slitEdges=np.linspace(-1.5, 1.5, rows + 1),
        flux=flux,
        qual=qual,
        isCalibrated=True,
    )


def test_binned_cells_are_the_mean_of_the_good_cells_of_their_block() -> None:
    # ARRANGE
    image = _small_image()

    # ACT
    binned = bin_columns(image, 3)

    # ASSERT: BLOCKS OF 3, 3 AND 1 COLUMNS, WORKED OUT CELL BY CELL
    expected = np.zeros((3, 3))
    for row in range(3):
        for block, (first, last) in enumerate([(0, 3), (3, 6), (6, 7)]):
            good = [
                image.flux[row, column]
                for column in range(first, last)
                if np.isfinite(image.flux[row, column]) and not image.qual[row, column] & QUAL_NO_DATA
            ]
            expected[row, block] = np.mean(good) if good else 0.0
    assert binned.flux == pytest.approx(expected, rel=1e-12)
    assert binned.flux[0, 0] == pytest.approx(1.0)


def test_a_block_with_no_good_cell_becomes_a_no_data_cell_of_flux_zero() -> None:
    # ARRANGE
    image = _small_image()

    # ACT
    binned = bin_columns(image, 3)

    # ASSERT: ONLY ROW 1, BLOCK 1 HAS NO GOOD CELL, AND THE OTHER BITS OF QUAL ARE NOT KEPT
    expected = np.zeros((3, 3), dtype=np.int64)
    expected[1, 1] = QUAL_NO_DATA
    assert np.array_equal(binned.qual, expected)
    assert binned.flux[1, 1] == 0.0


def test_binned_edges_keep_the_first_and_final_edge_and_the_partial_last_block() -> None:
    # ARRANGE
    image = _small_image()

    # ACT
    binned = bin_columns(image, 3)

    # ASSERT: 7 COLUMNS IN BLOCKS OF 3 GIVE 3 BLOCKS AND 4 EDGES. THE LAST BLOCK IS ONE COLUMN WIDE
    assert binned.waveEdges == pytest.approx([image.waveEdges[0], image.waveEdges[3], image.waveEdges[6], 507.0])
    assert binned.slitEdges == pytest.approx(image.slitEdges)
    assert binned.flux.shape == binned.qual.shape == (3, 3)


def test_binning_whole_blocks_ends_on_the_final_edge() -> None:
    # ARRANGE
    image = _small_image(columns=6)

    # ACT
    binned = bin_columns(image, 3)

    # ASSERT
    assert binned.waveEdges == pytest.approx([image.waveEdges[0], image.waveEdges[3], image.waveEdges[6]])
    assert binned.flux.shape == (3, 2)


def test_binning_by_a_factor_of_one_returns_the_image_unchanged() -> None:
    # ARRANGE
    image = _small_image()

    # ACT
    binned = bin_columns(image, 1)

    # ASSERT: THE BAD CELLS KEEP THEIR VALUES, SO NOTHING WAS AVERAGED
    assert binned is image
    assert np.isnan(binned.flux[0, 2])
    assert binned.flux[0, 1] == 1.0e9


def test_binning_returns_a_new_read_only_image_and_leaves_the_input_alone() -> None:
    # ARRANGE
    image = _small_image()
    fluxBefore = image.flux.copy()

    # ACT
    binned = bin_columns(image, 2)

    # ASSERT
    assert binned is not image
    assert np.array_equal(image.flux, fluxBefore, equal_nan=True)
    for array in (binned.flux, binned.qual, binned.waveEdges, binned.slitEdges):
        assert not array.flags.writeable
    assert binned.isCalibrated is image.isCalibrated


def test_binning_a_faint_trace_raises_its_signal_to_noise_by_the_square_root_of_the_factor() -> None:
    # ARRANGE: A FAINT TRACE IN THE MIDDLE ROW OF A NOISY IMAGE
    rng = np.random.default_rng(5)
    rows, columns, factor, amplitude, sigma = 9, 2400, 4, 0.3, 1.0
    flux = rng.normal(0.0, sigma, (rows, columns))
    flux[4] += amplitude
    image = rectified_2d_image(
        waveEdges=np.linspace(500.0, 600.0, columns + 1),
        slitEdges=np.linspace(-1.0, 1.0, rows + 1),
        flux=flux,
        qual=np.zeros((rows, columns), dtype=np.int64),
        isCalibrated=True,
    )

    # ACT
    binned = bin_columns(image, factor)

    # ASSERT
    def signal_to_noise(frame: np.ndarray) -> float:
        return frame[4].mean() / np.delete(frame, 4, axis=0).std()

    assert signal_to_noise(binned.flux) / signal_to_noise(image.flux) == pytest.approx(np.sqrt(factor), rel=0.1)


def test_a_wide_file_is_binned_to_at_most_the_display_columns_before_the_limits(tmp_path: Path, log: object) -> None:
    # ARRANGE: AN EVEN NUMBER OF COLUMNS, 2 PER BIN, SO THE EXPECTED BINS FOLLOW FROM A RESHAPE
    columns = 2 * DISPLAY_COLUMNS
    rng = np.random.default_rng(3)
    flux = 1.0e-17 * rng.normal(0.0, 1.0, (SLIT_ROWS, columns))
    flux[SLIT_ROWS // 2] += 2.0e-17
    path = _write_2d(tmp_path / "files", flux=flux)
    unbinned = read_rectified_2d_image(path)

    # ACT
    image = usable_rectified_2d_image(path, log)

    # ASSERT
    expected = flux.reshape(SLIT_ROWS, DISPLAY_COLUMNS, 2).mean(axis=2)
    assert image.flux.shape == (SLIT_ROWS, DISPLAY_COLUMNS)
    assert image.flux == pytest.approx(expected, rel=1e-9, abs=0)
    assert (image.vmin, image.vmax) == pytest.approx(_expected_limits(expected.ravel()), rel=1e-9, abs=0)
    assert image.waveEdges[0] == unbinned.waveEdges[0]
    assert image.waveEdges[-1] == unbinned.waveEdges[-1]


def test_the_trace_columns_are_chosen_on_the_bin_centres_of_the_binned_image(tmp_path: Path, log: object) -> None:
    # ARRANGE: TWO ROWS OF THE 1D TABLE, LOW SNR AT THE BLUE END AND HIGH AT THE RED END, ON A WIDE FILE
    columns = 2 * DISPLAY_COLUMNS
    rng = np.random.default_rng(4)
    flux = 1.0e-17 * rng.normal(0.0, 1.0, (SLIT_ROWS, columns))
    flux[:, : columns // 2] *= 50.0
    path = _write_2d(tmp_path / "files", flux=flux)
    edges = read_rectified_2d_image(path).waveEdges
    import pandas as pd

    merged = pd.DataFrame({"WAVE": [edges[0], edges[-1]], "SNR": [1.0, 100.0]})

    # ACT
    image = usable_rectified_2d_image(path, log, merged)

    # ASSERT: THE RED HALF IS ABOVE THE MEDIAN SNR, AND THAT HALF OF THE BINNED IMAGE SETS THE LIMITS
    binned = flux.reshape(SLIT_ROWS, DISPLAY_COLUMNS, 2).mean(axis=2)
    assert (image.vmin, image.vmax) == pytest.approx(
        _expected_limits(binned[:, DISPLAY_COLUMNS // 2 :].ravel()), rel=1e-9, abs=0
    )


def test_the_x_limits_of_a_binned_image_panel_equal_those_of_the_linear_flux_panel(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object
) -> None:
    # ARRANGE
    path = _write_2d(tmp_path / "files", flux=1.0e-17 * np.random.default_rng(2).normal(size=(SLIT_ROWS, 3300)))

    # ACT
    figure = _plot(monkeypatch, tmp_path, log, rectified2dPath=path)

    # ASSERT
    mesh = next(artist for artist in figure.axes[1].collections if isinstance(artist, QuadMesh))
    # 3300 COLUMNS ARE OVER DISPLAY_COLUMNS, SO TWO ARE AVERAGED INTO ONE
    assert mesh.get_array().shape == (SLIT_ROWS, 1650)
    assert figure.axes[1].get_xlim() == pytest.approx(figure.axes[0].get_xlim(), rel=1e-12)


def test_usable_image_carries_the_limits_it_was_judged_with_and_is_read_only(tmp_path: Path, log: object) -> None:
    # ARRANGE
    flux = _flux_image()
    path = _write_2d(tmp_path / "files", flux=flux)

    # ACT
    image = usable_rectified_2d_image(path, log)

    # ASSERT
    assert (image.vmin, image.vmax) == pytest.approx(_expected_limits(flux.ravel()), rel=1e-12, abs=0)
    for array in (image.flux, image.qual, image.waveEdges, image.slitEdges):
        assert not array.flags.writeable


@pytest.mark.parametrize("case", ["no path", "missing file", "unreadable file", "uncalibrated", "no good cell", "flat"])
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
    elif case == "flat":
        path = _write_2d(directory, flux=np.full((SLIT_ROWS, BINS), 3.0e-16))
    else:
        path = _write_2d(directory, qual=np.full((SLIT_ROWS, BINS), QUAL_NO_DATA, dtype=np.int32))

    # ACT
    image = usable_rectified_2d_image(path, log)

    # ASSERT
    assert image is None
    assert [level for level, _ in log.messages] == ["debug"]
    assert "2D" in log.messages[0][1]


@pytest.mark.parametrize("case", list(MALFORMED_FILES))
def test_a_malformed_2d_file_is_not_usable_and_the_reason_is_logged_at_debug_level(
    tmp_path: Path, log: object, case: str
) -> None:
    # ARRANGE
    path = _malformed_file(tmp_path, case)

    # ACT
    image = usable_rectified_2d_image(path, log)

    # ASSERT
    assert image is None
    assert [level for level, _ in log.messages] == ["debug"]
    assert "2D" in log.messages[0][1]


@pytest.mark.parametrize("case", ["QUAL has one row", "CRVAL1 is zero"])
def test_a_calibrated_plot_with_a_malformed_2d_file_drops_row_1_and_draws_no_log_panel(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object, case: str
) -> None:
    # ARRANGE
    path = _malformed_file(tmp_path, case)

    # ACT
    figure = _plot(monkeypatch, tmp_path, log, rectified2dPath=path)

    # ASSERT
    assert len(figure.axes) == 3
    assert [axes.get_yscale() for axes in figure.axes[:2]] == ["linear", "linear"]
    assert not any(isinstance(artist, QuadMesh) for axes in figure.axes for artist in axes.collections)


def test_drawing_an_image_that_was_not_judged_usable_is_refused(tmp_path: Path) -> None:
    # ARRANGE
    image = read_rectified_2d_image(_write_2d(tmp_path / "files"))
    fig = plt.figure()

    # ACT, ASSERT
    with pytest.raises(ValueError, match="usable_rectified_2d_image"):
        draw_rectified_2d_panel(fig, fig.add_gridspec(1, 1)[0, :], image, synthetic_merged_orders())


def test_panel_x_limits_equal_those_of_the_linear_flux_panel(tmp_path: Path, log: object) -> None:
    # ARRANGE
    path = _write_2d(tmp_path / "files")
    image = usable_rectified_2d_image(path, log)
    merged = synthetic_merged_orders()
    fig = plt.figure()
    gs = fig.add_gridspec(2, 1)
    topPanel = fig.add_subplot(gs[0, :])
    toolkit._set_wavelength_xlim(topPanel, merged)

    # ACT
    panel = draw_rectified_2d_panel(fig, gs[1, :], image, merged)

    # ASSERT
    assert panel.get_xlim() == pytest.approx(topPanel.get_xlim(), rel=1e-12)


def test_panel_draws_one_masked_asinh_image_with_a_slit_label(tmp_path: Path, log: object) -> None:
    # ARRANGE
    flux = _flux_image()
    qual = np.zeros(flux.shape, dtype=np.int32)
    qual[0, 0] = QUAL_NO_DATA
    image = usable_rectified_2d_image(_write_2d(tmp_path / "files", flux=flux, qual=qual), log)
    fig = plt.figure()
    gs = fig.add_gridspec(1, 1)

    # ACT
    panel = draw_rectified_2d_panel(fig, gs[0, :], image, synthetic_merged_orders())

    # ASSERT
    meshes = [artist for artist in panel.collections if isinstance(artist, QuadMesh)]
    assert len(meshes) == 1
    assert panel.get_ylabel() == SLIT_LABEL
    assert (meshes[0].norm.vmin, meshes[0].norm.vmax) == pytest.approx(
        _expected_limits(flux.ravel()[1:]), rel=1e-12, abs=0
    )
    assert np.ma.getmaskarray(meshes[0].get_array())[0, 0]
    assert meshes[0].get_rasterized()
    assert panel.get_title(loc="left") == "sky-subtracted, order merged image"
    assert len(panel.texts) == 0
    assert len(fig.axes) == 1


def _drawn_panel(image: rectified_2d_image) -> object:
    """Draw ``image`` alone on a new figure and return its axes."""
    fig = plt.figure()
    return draw_rectified_2d_panel(fig, fig.add_gridspec(1, 1)[0, :], image, synthetic_merged_orders())


def test_panel_y_limits_are_the_display_slit_range(tmp_path: Path, log: object) -> None:
    # ARRANGE
    image = usable_rectified_2d_image(_write_2d(tmp_path / "files"), log)
    longSlit = replace(image, slitEdges=np.linspace(-6.0, 6.0, SLIT_ROWS + 1))

    # ACT
    panel = _drawn_panel(longSlit)

    # ASSERT
    assert panel.get_ylim() == pytest.approx((-SLIT_DISPLAY_LIMIT, SLIT_DISPLAY_LIMIT), rel=1e-12)


def test_panel_y_limits_rise_for_a_descending_slit_axis(tmp_path: Path, log: object) -> None:
    # ARRANGE
    image = usable_rectified_2d_image(_write_2d(tmp_path / "files"), log)
    descendingSlit = replace(image, slitEdges=np.linspace(6.0, -6.0, SLIT_ROWS + 1))

    # ACT
    panel = _drawn_panel(descendingSlit)

    # ASSERT
    assert panel.get_ylim() == pytest.approx((-SLIT_DISPLAY_LIMIT, SLIT_DISPLAY_LIMIT), rel=1e-12)


def test_panel_y_limits_clip_to_a_shorter_slit(tmp_path: Path, log: object) -> None:
    # ARRANGE
    image = usable_rectified_2d_image(_write_2d(tmp_path / "files"), log)

    # ACT
    panel = _drawn_panel(image)

    # ASSERT
    assert image.slitEdges[-1] < SLIT_DISPLAY_LIMIT
    assert panel.get_ylim() == pytest.approx((image.slitEdges[0], image.slitEdges[-1]), rel=1e-12)


def test_panel_draws_masked_cells_red_without_changing_the_shared_colour_map(tmp_path: Path, log: object) -> None:
    # ARRANGE
    qual = np.zeros((SLIT_ROWS, BINS), dtype=np.int32)
    qual[4, 7] = QUAL_NO_DATA
    image = usable_rectified_2d_image(_write_2d(tmp_path / "files", qual=qual), log)
    sharedBad = matplotlib.colormaps["gray"].get_bad()

    # ACT
    panel = _drawn_panel(image)

    # ASSERT
    mesh = next(artist for artist in panel.collections if isinstance(artist, QuadMesh))
    colours = mesh.to_rgba(mesh.get_array()).reshape(SLIT_ROWS, BINS, 4)
    assert tuple(colours[4, 7]) == pytest.approx(matplotlib.colors.to_rgba("red"))
    assert tuple(colours[4, 6]) != pytest.approx(matplotlib.colors.to_rgba("red"))
    assert tuple(matplotlib.colormaps["gray"].get_bad()) == tuple(sharedBad)


def test_panel_draws_masked_pixel_cells_with_zero_flux_red(tmp_path: Path, log: object) -> None:
    # ARRANGE
    flux = _flux_image()
    qual = np.zeros(flux.shape, dtype=np.int32)
    flux[4, 7], qual[4, 7] = 0.0, QUAL_MASKED_PIXEL
    qual[4, 8] = QUAL_MASKED_PIXEL
    image = usable_rectified_2d_image(_write_2d(tmp_path / "files", flux=flux, qual=qual), log)

    # ACT
    panel = _drawn_panel(image)

    # ASSERT
    mesh = next(artist for artist in panel.collections if isinstance(artist, QuadMesh))
    colours = mesh.to_rgba(mesh.get_array()).reshape(SLIT_ROWS, BINS, 4)
    assert tuple(colours[4, 7]) == pytest.approx(matplotlib.colors.to_rgba("red"))
    assert tuple(colours[4, 8]) != pytest.approx(matplotlib.colors.to_rgba("red"))


def test_panel_has_no_legend_of_its_own(tmp_path: Path, log: object) -> None:
    # ARRANGE
    image = usable_rectified_2d_image(_write_2d(tmp_path / "files"), log)

    # ACT
    panel = _drawn_panel(image)

    # ASSERT
    assert panel.get_legend() is None


def test_calibrated_plot_with_a_2d_file_lists_masked_cells_in_the_figure_legend_in_red(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object
) -> None:
    # ARRANGE
    qual = np.zeros((SLIT_ROWS, BINS), dtype=np.int32)
    qual[4, 7] = QUAL_NO_DATA
    path = _write_2d(tmp_path / "files", qual=qual)

    # ACT
    figure = _plot(monkeypatch, tmp_path, log, rectified2dPath=path)

    # ASSERT
    legend = figure.axes[-1].get_legend()
    labels = [text.get_text() for text in legend.get_texts()]
    assert labels[-1] == "masked (no data)"
    assert tuple(legend.legend_handles[-1].get_facecolor()) == matplotlib.colors.to_rgba("red")
    assert figure.axes[1].get_legend() is None


def test_calibrated_plot_with_a_fully_valid_2d_image_has_no_masked_entry_in_its_legend(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object
) -> None:
    # ARRANGE
    path = _write_2d(tmp_path / "files")

    # ACT
    figure = _plot(monkeypatch, tmp_path, log, rectified2dPath=path)

    # ASSERT
    assert any(isinstance(artist, QuadMesh) for artist in figure.axes[1].collections)
    labels = [text.get_text() for text in figure.axes[-1].get_legend().get_texts()]
    assert "masked (no data)" not in labels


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
    assert [axes.get_subplotspec().rowspan.start for axes in figure.axes] == [0, 1, 2, 3]


@pytest.mark.parametrize("case", ["no path", "uncalibrated file", "no good cells"])
def test_calibrated_plot_without_a_usable_2d_image_removes_the_row(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object, case: str
) -> None:
    """With no usable 2D image the plot loses the image row, and its legend has no masked entry."""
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
    assert figure.axes[0].get_subplotspec().get_gridspec().get_height_ratios() == [3, 1, 1]
    assert [axes.get_subplotspec().rowspan.start for axes in figure.axes] == [0, 1, 2]
    assert any(level == "debug" and "2D" in message for level, message in log.messages)
    labels = [text.get_text() for text in figure.axes[-1].get_legend().get_texts()]
    assert "masked (no data)" not in labels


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


def test_order_joins_and_skylines_do_not_mark_the_image_panel(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object
) -> None:
    # ARRANGE
    path = _write_2d(tmp_path / "files")

    # ACT
    figure = _plot(monkeypatch, tmp_path, log, rectified2dPath=path, orderJoins={"11-12": 550.0})

    # ASSERT
    imagePanel = figure.axes[1]
    assert len(imagePanel.lines) == 0
    assert len(imagePanel.texts) == 0
    topPanel = figure.axes[0]
    assert len([line for line in topPanel.lines if line.get_linestyle() == "--"]) == 1


def _layout_probe(figure: matplotlib.figure.Figure) -> dict[str, object]:
    """Lay out the figure as it is saved and report the layout warnings and the overlaps of the 2D panel title."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        figure.draw_without_rendering()
    renderer = figure.canvas.get_renderer()
    tickBoxes = [label.get_window_extent(renderer) for label in figure.axes[0].get_xticklabels() if label.get_text()]
    image = next((axes for axes in figure.axes if axes.get_ylabel() == SLIT_LABEL), None)
    titleBox = None if image is None else image._left_title.get_window_extent(renderer)
    return {
        "layoutWarnings": [str(w.message) for w in caught if "constrained_layout not applied" in str(w.message)],
        "titleOverlaps": [] if titleBox is None else [box for box in tickBoxes if box.overlaps(titleBox)],
        "tickCount": len(tickBoxes),
    }


@pytest.mark.parametrize("case", ["2d image", "no 2d image", "uncalibrated"])
def test_the_qc_figure_lays_out_without_a_collapsed_axes_warning(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object, case: str
) -> None:
    # ARRANGE
    (tmp_path / "qc").mkdir()
    probes = probe_on_savefig(monkeypatch, _layout_probe)
    stub_merged_skylines(monkeypatch)
    overrides = {
        "2d image": {"fluxCalibrated": True, "rectified2dPath": _write_2d(tmp_path / "files")},
        "no 2d image": {"fluxCalibrated": True},
        "uncalibrated": {"fluxCalibrated": False},
    }[case]

    # ACT
    call_plot_merged_spectrum_qc(monkeypatch, tmp_path / "qc", log, synthetic_merged_orders(), **overrides)

    # ASSERT
    assert probes[0]["layoutWarnings"] == []


def test_the_2d_panel_title_does_not_overlap_the_tick_labels_of_the_top_panel(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object
) -> None:
    # ARRANGE
    (tmp_path / "qc").mkdir()
    probes = probe_on_savefig(monkeypatch, _layout_probe)
    stub_merged_skylines(monkeypatch)

    # ACT
    call_plot_merged_spectrum_qc(
        monkeypatch,
        tmp_path / "qc",
        log,
        synthetic_merged_orders(),
        fluxCalibrated=True,
        rectified2dPath=_write_2d(tmp_path / "files"),
    )

    # ASSERT
    assert probes[0]["tickCount"] > 0
    assert probes[0]["titleOverlaps"] == []


def test_an_image_has_masked_cells_when_a_cell_has_no_data(tmp_path: Path, log: object) -> None:
    # ARRANGE
    qual = np.zeros((SLIT_ROWS, BINS), dtype=np.int32)
    qual[4, 7] = QUAL_NO_DATA
    image = usable_rectified_2d_image(_write_2d(tmp_path / "files", qual=qual), log)

    # ACT / ASSERT
    assert has_masked_cells(image)


def test_an_image_has_no_masked_cells_when_every_cell_is_good(tmp_path: Path, log: object) -> None:
    # ARRANGE
    image = usable_rectified_2d_image(_write_2d(tmp_path / "files"), log)

    # ACT / ASSERT
    assert not has_masked_cells(image)


def _excluded_test_image(excludedPerBlock: int, factor: int = 4) -> rectified_2d_image:
    """Return one block of ``factor`` columns in a single row, ``excludedPerBlock`` of its cells masked with flux."""
    flux = np.arange(1.0, factor + 1).reshape(1, factor)
    qual = np.zeros((1, factor), dtype=np.int64)
    qual[0, :excludedPerBlock] = QUAL_MASKED_PIXEL
    return rectified_2d_image(
        waveEdges=np.linspace(500.0, 504.0, factor + 1),
        slitEdges=np.array([-0.5, 0.5]),
        flux=flux,
        qual=qual,
        isCalibrated=True,
    )


def test_binning_keeps_the_masked_pixel_bit_when_more_than_half_of_the_good_cells_carry_it() -> None:
    # ARRANGE: 3 OF THE 4 GOOD CELLS OF THE BLOCK ARE MASKED PIXELS WITH FLUX
    image = _excluded_test_image(excludedPerBlock=3)

    # ACT
    binned = bin_columns(image, 4)

    # ASSERT
    assert binned.qual[0, 0] == QUAL_MASKED_PIXEL


def test_binning_drops_the_masked_pixel_bit_at_exactly_half_of_the_good_cells() -> None:
    # ARRANGE
    image = _excluded_test_image(excludedPerBlock=2)

    # ACT
    binned = bin_columns(image, 4)

    # ASSERT
    assert binned.qual[0, 0] == 0


def test_binning_keeps_no_data_and_not_the_masked_pixel_bit_for_a_block_of_zero_flux_masked_cells() -> None:
    # ARRANGE: A BLOCK OF MASKED PIXELS AT ZERO FLUX HAS NO GOOD CELL, SO IT IS NO DATA AND NOT EXCLUDED
    image = _excluded_test_image(excludedPerBlock=4)
    image = replace(image, flux=np.zeros((1, 4)))

    # ACT
    binned = bin_columns(image, 4)

    # ASSERT
    assert binned.qual[0, 0] == QUAL_NO_DATA


def test_a_masked_pixel_cell_at_zero_flux_is_no_data_and_not_excluded() -> None:
    # ARRANGE
    image = _excluded_test_image(excludedPerBlock=2)
    flux = image.flux.copy()
    flux[0, 0] = 0.0

    # ACT
    isExcluded = _excluded_cells(flux, image.qual)

    # ASSERT
    assert isExcluded.tolist() == [[False, True, False, False]]


def test_a_clip_rejected_cell_with_flux_is_excluded_like_a_masked_pixel_cell() -> None:
    # ARRANGE: CELLS 0 AND 1 CARRY THE CLIP REJECT BIT (DY-2626), CELL 2 BOTH BITS, CELL 3 NEITHER
    image = _excluded_test_image(excludedPerBlock=0)
    qual = np.array([[QUAL_CLIP_REJECTED, QUAL_CLIP_REJECTED, QUAL_CLIP_REJECTED | QUAL_MASKED_PIXEL, 0]])
    flagged = replace(image, qual=qual)

    # ACT
    isExcluded = _excluded_cells(flagged.flux, qual)

    # ASSERT
    assert isExcluded.tolist() == [[True, True, True, False]]
    assert has_excluded_cells(flagged)


def test_binning_keeps_the_masked_pixel_bit_when_masked_and_clip_rejected_cells_are_more_than_half_together() -> None:
    # ARRANGE: 1 MASKED PIXEL AND 2 CLIP REJECTS AMONG THE 4 GOOD CELLS OF THE BLOCK: 3 OF 4 ARE LEFT OUT
    image = _excluded_test_image(excludedPerBlock=0)
    qual = np.array([[QUAL_MASKED_PIXEL, QUAL_CLIP_REJECTED, QUAL_CLIP_REJECTED, 0]])

    # ACT
    binned = bin_columns(replace(image, qual=qual), 4)

    # ASSERT
    assert binned.qual[0, 0] == QUAL_MASKED_PIXEL


def test_binning_drops_the_clip_rejects_at_exactly_half_of_the_good_cells() -> None:
    # ARRANGE
    image = _excluded_test_image(excludedPerBlock=0)
    qual = np.array([[QUAL_CLIP_REJECTED, QUAL_CLIP_REJECTED, 0, 0]])

    # ACT
    binned = bin_columns(replace(image, qual=qual), 4)

    # ASSERT
    assert binned.qual[0, 0] == 0


def test_the_stack_rejected_bit_never_makes_a_cell_excluded_or_masked() -> None:
    # ARRANGE
    image = _excluded_test_image(excludedPerBlock=0)
    qual = np.full(image.qual.shape, QUAL_STACK_REJECTED, dtype=np.int64)
    rejected = replace(image, qual=qual)

    # ACT
    binned = bin_columns(rejected, 4)

    # ASSERT
    assert not _excluded_cells(rejected.flux, qual).any()
    assert not has_excluded_cells(rejected)
    assert not has_masked_cells(rejected)
    assert binned.qual[0, 0] == 0


def test_limits_ignore_a_large_excluded_value() -> None:
    # ARRANGE
    flux = _flux_image()
    qual = np.zeros(flux.shape, dtype=np.int32)
    flux[4, 4], qual[4, 4] = 9.0, QUAL_MASKED_PIXEL
    isOther = np.ones(flux.shape, dtype=bool)
    isOther[4, 4] = False

    # ACT
    limits = asinh_display_limits(flux, qual)

    # ASSERT
    assert limits == pytest.approx(_expected_limits(flux[isOther]), rel=1e-12, abs=0)


def test_limits_use_the_excluded_cells_only_when_asked_to() -> None:
    # ARRANGE
    flux = _flux_image()
    qual = np.full(flux.shape, QUAL_MASKED_PIXEL, dtype=np.int32)

    # ACT
    strict = asinh_display_limits(flux, qual)
    withExcluded = asinh_display_limits(flux, qual, includeExcluded=True)

    # ASSERT
    assert strict is None
    assert withExcluded == pytest.approx(_expected_limits(flux.ravel()), rel=1e-12, abs=0)


def test_limits_come_from_all_good_cells_when_the_cells_that_are_not_excluded_are_flat(
    tmp_path: Path, log: object
) -> None:
    # ARRANGE: THE CELLS THAT ARE NOT EXCLUDED ARE FLAT, SO THEY GIVE NO RANGE. THE EXCLUDED CELLS VARY
    flux = np.full((SLIT_ROWS, BINS), 3.0e-16)
    qual = np.zeros(flux.shape, dtype=np.int32)
    flux[:, 5] = _flux_image()[:, 5]
    qual[:, 5] = QUAL_MASKED_PIXEL
    path = _write_2d(tmp_path / "files", flux=flux, qual=qual)

    # ACT
    image = usable_rectified_2d_image(path, log)

    # ASSERT
    assert image is not None
    assert (image.vmin, image.vmax) == pytest.approx(_expected_limits(flux.ravel()), rel=1e-12, abs=0)
    assert log.messages == [("debug", ALL_GOOD_CELLS_FALLBACK)]


def test_limits_come_from_all_good_cells_when_a_trace_is_present_and_every_good_cell_is_excluded(
    tmp_path: Path, log: object
) -> None:
    # ARRANGE
    flux = _trace_image()
    qual = np.full(flux.shape, QUAL_MASKED_PIXEL, dtype=np.int32)
    path = _write_2d(tmp_path / "files", flux=flux, qual=qual)

    # ACT
    image = usable_rectified_2d_image(path, log, _merged_with_snr(_snr_high_on_the_quiet_columns()))

    # ASSERT
    assert (image.vmin, image.vmax) == pytest.approx(_expected_limits(flux.ravel()), rel=1e-12, abs=0)
    assert log.messages == [("debug", ALL_GOOD_CELLS_FALLBACK)]


def test_limits_come_from_the_trace_columns_without_their_excluded_cells(tmp_path: Path, log: object) -> None:
    # ARRANGE: THE TRACE COLUMNS HOLD EXCLUDED CELLS, ONE OF THEM VERY BRIGHT, AND CELLS THAT ARE NOT EXCLUDED
    flux = _trace_image()
    qual = np.zeros(flux.shape, dtype=np.int32)
    flux[2, 25], qual[2, 25] = 1.0e-13, QUAL_MASKED_PIXEL
    flux[6, 30], qual[6, 30] = 2.0e-13, QUAL_MASKED_PIXEL
    isKept = np.zeros(flux.shape, dtype=bool)
    isKept[:, QUIET] = True
    isKept[2, 25] = isKept[6, 30] = False
    path = _write_2d(tmp_path / "files", flux=flux, qual=qual)

    # ACT
    image = usable_rectified_2d_image(path, log, _merged_with_snr(_snr_high_on_the_quiet_columns()))

    # ASSERT
    assert (image.vmin, image.vmax) == pytest.approx(_expected_limits(flux[isKept]), rel=1e-12, abs=0)
    assert log.messages == []


def _image_with_excluded_cells(tmp_path: Path, log: object) -> rectified_2d_image:
    """Return a usable image with a bad column of masked pixels with flux and one cell with no data."""
    flux = _flux_image()
    qual = np.zeros(flux.shape, dtype=np.int32)
    qual[:, 5] = QUAL_MASKED_PIXEL
    qual[2, 9] = QUAL_NO_DATA
    image = usable_rectified_2d_image(_write_2d(tmp_path / "files", flux=flux, qual=qual), log)
    assert image is not None
    return image


def test_panel_draws_a_second_mesh_that_shows_only_the_excluded_cells_in_orange(tmp_path: Path, log: object) -> None:
    # ARRANGE
    image = _image_with_excluded_cells(tmp_path, log)

    # ACT
    panel = _drawn_panel(image)

    # ASSERT
    meshes = [artist for artist in panel.collections if isinstance(artist, QuadMesh)]
    assert len(meshes) == 2
    overlay = meshes[1]
    expectedShown = np.zeros((SLIT_ROWS, BINS), dtype=bool)
    expectedShown[:, 5] = True
    assert np.array_equal(~np.ma.getmaskarray(overlay.get_array()), expectedShown)
    assert overlay.get_rasterized()
    colours = overlay.to_rgba(overlay.get_array()).reshape(SLIT_ROWS, BINS, 4)
    assert tuple(colours[0, 5]) == pytest.approx(matplotlib.colors.to_rgba("orange"))


def test_panel_draws_clip_rejected_cells_in_the_excluded_colour(tmp_path: Path, log: object) -> None:
    # ARRANGE: COLUMN 5 IS REJECTED BY THE RESIDUAL CLIP AND CELL (1, 3) BY BOTH THE CLIP AND A BAD PIXEL
    flux = _flux_image()
    qual = np.zeros(flux.shape, dtype=np.int32)
    qual[:, 5] = QUAL_CLIP_REJECTED
    qual[1, 3] = QUAL_CLIP_REJECTED | QUAL_MASKED_PIXEL
    image = usable_rectified_2d_image(_write_2d(tmp_path / "files", flux=flux, qual=qual), log)

    # ACT
    panel = _drawn_panel(image)

    # ASSERT
    meshes = [artist for artist in panel.collections if isinstance(artist, QuadMesh)]
    assert len(meshes) == 2
    expectedShown = np.zeros((SLIT_ROWS, BINS), dtype=bool)
    expectedShown[:, 5] = True
    expectedShown[1, 3] = True
    assert np.array_equal(~np.ma.getmaskarray(meshes[1].get_array()), expectedShown)
    colours = meshes[1].to_rgba(meshes[1].get_array()).reshape(SLIT_ROWS, BINS, 4)
    assert tuple(colours[0, 5]) == pytest.approx(matplotlib.colors.to_rgba("orange"))


def test_panel_keeps_no_data_cells_red_and_out_of_the_excluded_overlay(tmp_path: Path, log: object) -> None:
    # ARRANGE
    image = _image_with_excluded_cells(tmp_path, log)

    # ACT
    panel = _drawn_panel(image)

    # ASSERT
    base, overlay = [artist for artist in panel.collections if isinstance(artist, QuadMesh)]
    colours = base.to_rgba(base.get_array()).reshape(SLIT_ROWS, BINS, 4)
    assert tuple(colours[2, 9]) == pytest.approx(matplotlib.colors.to_rgba("red"))
    assert np.ma.getmaskarray(overlay.get_array())[2, 9]


def test_panel_has_no_second_mesh_when_no_cell_is_excluded(tmp_path: Path, log: object) -> None:
    # ARRANGE
    image = usable_rectified_2d_image(_write_2d(tmp_path / "files"), log)

    # ACT
    panel = _drawn_panel(image)

    # ASSERT
    assert len([artist for artist in panel.collections if isinstance(artist, QuadMesh)]) == 1


def test_an_image_has_excluded_cells_when_a_good_cell_carries_the_masked_pixel_bit(tmp_path: Path, log: object) -> None:
    # ARRANGE
    image = _image_with_excluded_cells(tmp_path, log)

    # ACT, ASSERT
    assert has_excluded_cells(image)


def test_an_image_has_no_excluded_cells_when_only_a_zero_flux_cell_carries_the_masked_pixel_bit(
    tmp_path: Path, log: object
) -> None:
    # ARRANGE
    flux = _flux_image()
    qual = np.zeros(flux.shape, dtype=np.int32)
    flux[4, 7], qual[4, 7] = 0.0, QUAL_MASKED_PIXEL
    image = usable_rectified_2d_image(_write_2d(tmp_path / "files", flux=flux, qual=qual), log)

    # ACT, ASSERT
    assert not has_excluded_cells(image)


def test_calibrated_plot_lists_excluded_cells_in_the_figure_legend_in_orange(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object
) -> None:
    # ARRANGE
    qual = np.zeros((SLIT_ROWS, BINS), dtype=np.int32)
    qual[:, 5] = QUAL_MASKED_PIXEL
    path = _write_2d(tmp_path / "files", qual=qual)

    # ACT
    figure = _plot(monkeypatch, tmp_path, log, rectified2dPath=path)

    # ASSERT
    legend = figure.axes[-1].get_legend()
    labels = [text.get_text() for text in legend.get_texts()]
    assert labels[-1] == "masked pixel (not extracted)"
    assert tuple(legend.legend_handles[-1].get_facecolor()) == matplotlib.colors.to_rgba("orange")


def test_calibrated_plot_without_excluded_cells_has_no_excluded_entry_in_its_legend(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object
) -> None:
    # ARRANGE
    path = _write_2d(tmp_path / "files")

    # ACT
    figure = _plot(monkeypatch, tmp_path, log, rectified2dPath=path)

    # ASSERT
    labels = [text.get_text() for text in figure.axes[-1].get_legend().get_texts()]
    assert "masked pixel (not extracted)" not in labels


def test_calibrated_plot_with_an_image_gives_the_2d_panel_a_shorter_row(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object
) -> None:
    # ARRANGE
    path = _write_2d(tmp_path / "files")

    # ACT
    figure = _plot(monkeypatch, tmp_path, log, rectified2dPath=path)

    # ASSERT
    assert figure.axes[0].get_subplotspec().get_gridspec().get_height_ratios() == [3, 0.7, 1, 1]


def test_uncalibrated_plot_keeps_its_equal_log_panel_row(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: object
) -> None:
    # ACT
    figure = _plot(monkeypatch, tmp_path, log, fluxCalibrated=False)

    # ASSERT
    assert figure.axes[0].get_subplotspec().get_gridspec().get_height_ratios() == [3, 1, 1, 1]


def _odd_width_image(log: object, tmp_path: Path, excludedCells: list[tuple[int, int]]) -> rectified_2d_image:
    """Return the usable image of a file with ``DISPLAY_COLUMNS + 1`` columns and the given masked-pixel cells.

    The factor is 2, so the last of the 1251 blocks holds one column.
    """
    rng = np.random.default_rng(13)
    flux = 1.0e-17 * rng.normal(0.0, 1.0, (SLIT_ROWS, DISPLAY_COLUMNS + 1)) + 1.0e-16
    qual = np.zeros(flux.shape, dtype=np.int32)
    for row, column in excludedCells:
        qual[row, column] = QUAL_MASKED_PIXEL
    image = usable_rectified_2d_image(_write_2d(tmp_path / "files", flux=flux, qual=qual), log)
    assert image is not None
    return image


def test_excluded_cells_survive_binning_of_an_odd_width_image_into_the_overlay(tmp_path: Path, log: object) -> None:
    # ARRANGE: ROW 1 HAS THE ONE-COLUMN LAST BLOCK, ROW 2 A BLOCK WITH BOTH CELLS MASKED, ROW 3 A BLOCK WITH ONE OF TWO
    cells = [(1, DISPLAY_COLUMNS), (2, 20), (2, 21), (3, 22)]

    # ACT
    image = _odd_width_image(log, tmp_path, cells)
    panel = _drawn_panel(image)

    # ASSERT
    expected = np.zeros((SLIT_ROWS, DISPLAY_COLUMNS // 2 + 1), dtype=bool)
    expected[1, DISPLAY_COLUMNS // 2] = True
    expected[2, 10] = True
    assert image.qual.shape == expected.shape
    assert np.array_equal(image.qual == QUAL_MASKED_PIXEL, expected)
    assert not (image.qual & ~QUAL_MASKED_PIXEL).any()
    overlay = [artist for artist in panel.collections if isinstance(artist, QuadMesh)][1]
    assert np.array_equal(~np.ma.getmaskarray(overlay.get_array()), expected)
    assert has_excluded_cells(image)


def test_the_excluded_flag_is_false_and_no_overlay_is_drawn_when_only_a_minority_block_is_masked(
    tmp_path: Path, log: object
) -> None:
    # ARRANGE: ONE OF TWO CELLS OF A BLOCK IS MASKED, WHICH IS EXACTLY HALF, SO THE BLOCK IS NOT EXCLUDED
    image = _odd_width_image(log, tmp_path, [(3, 22)])

    # ACT
    panel = _drawn_panel(image)

    # ASSERT
    assert not image.qual.any()
    assert not has_excluded_cells(image)
    assert len([artist for artist in panel.collections if isinstance(artist, QuadMesh)]) == 1


def test_a_counts_file_is_usable_when_a_calibrated_image_is_not_required(tmp_path: Path, log: object) -> None:
    # ARRANGE
    path = _write_2d(tmp_path / "files", isCalibrated=False)

    # ACT
    image = usable_rectified_2d_image(path, log, requireCalibrated=False)

    # ASSERT
    assert image is not None
    assert not image.isCalibrated
    assert image.vmin is not None and image.vmax is not None


def test_a_counts_file_is_refused_by_default_and_the_reason_is_logged(tmp_path: Path, log: object) -> None:
    # ARRANGE
    path = _write_2d(tmp_path / "files", isCalibrated=False)

    # ACT
    image = usable_rectified_2d_image(path, log)

    # ASSERT
    assert image is None
    assert "not flux calibrated" in log.messages[0][1]
    assert "QC plot" not in log.messages[0][1]
    assert log.messages[0][1].startswith("No 2D spectrum panel")


def test_a_panel_caption_replaces_the_default_title(tmp_path: Path, log: object) -> None:
    # ARRANGE
    image = usable_rectified_2d_image(_write_2d(tmp_path / "files"), log)
    fig = plt.figure()

    # ACT
    panel = draw_rectified_2d_panel(fig, fig.add_gridspec(1, 1)[0, :], image, synthetic_merged_orders(), caption="NIR")

    # ASSERT
    assert panel.get_title(loc="left") == "NIR"


def test_a_wave_range_replaces_the_x_limits_taken_from_the_spectrum(tmp_path: Path, log: object) -> None:
    # ARRANGE
    image = usable_rectified_2d_image(_write_2d(tmp_path / "files"), log)
    fig = plt.figure()

    # ACT
    panel = draw_rectified_2d_panel(
        fig, fig.add_gridspec(1, 1)[0, :], image, synthetic_merged_orders(), waveRange=(510.0, 530.0)
    )

    # ASSERT
    assert panel.get_xlim() == (510.0, 530.0)
