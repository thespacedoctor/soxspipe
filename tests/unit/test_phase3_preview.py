"""The PNG preview of a Phase 3 product (DY-2363).

The products are synthetic: a projection built by ``phase3_spectrum_projection`` from a merged spectrum, calibrated or
in counts, with the ``EXPOSURE`` column of a joined spectrum or without it.
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits
from PIL import Image

from soxspipe.commonutils.phase3_check import FAILURE, check_phase3
from soxspipe.commonutils.phase3_preview import (
    PREVIEW_CATEGORY,
    preview_curves,
    preview_figure,
    write_preview_png,
)
from soxspipe.commonutils.phase3_spectrum import (
    CALIBRATED_FLUX_UNIT,
    COUNTS_UNIT,
    phase3_spectrum,
    phase3_spectrum_projection,
)
from soxspipe.commonutils.qual_bits import QUAL_MASKED_PIXEL, QUAL_NO_DATA, QUAL_SLIT_EDGE
from tests.factories.phase3_products import PRODUCT_NAME, add_cards, finding_messages, phase3_file_from_projection

pytestmark = pytest.mark.unit

BIN_COUNT = 40
WAVE_START_NM = 600.0
WAVE_STEP_NM = 0.5
PNG_SIGNATURE = b"\x89PNG\r\n\x1a\n"
PH3_NAME = "SOXS_20260102T030405_STARE_ph3.fits"
PREVIEW_NAME = "SOXS_20260102T030405_STARE_ph3_preview.png"


def _spectrum(hasExposure: bool = False, qual: dict[int, int] | None = None) -> pd.DataFrame:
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
    return pd.DataFrame(columns)


def _projection(isCalibrated: bool = True, hasExposure: bool = False, qual: dict[int, int] | None = None):
    return phase3_spectrum_projection(_spectrum(hasExposure, qual), isCalibrated=isCalibrated)


def _ph3_path(tmp_path: Path) -> Path:
    return tmp_path / PH3_NAME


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


def test_the_figure_labels_a_calibrated_spectrum_with_the_calibrated_flux_unit() -> None:
    # ARRANGE
    projection = _projection(isCalibrated=True)

    # ACT
    figure = preview_figure(projection, "a title")

    # ASSERT
    axes = figure.axes[0]
    assert "WAVE" in axes.get_xlabel() and "nm" in axes.get_xlabel()
    assert "FLUX" in axes.get_ylabel() and CALIBRATED_FLUX_UNIT in axes.get_ylabel()
    assert axes.get_title() == "a title"


def test_the_figure_labels_a_spectrum_in_counts_with_the_counts_unit() -> None:
    # ARRANGE
    projection = _projection(isCalibrated=False)

    # ACT
    figure = preview_figure(projection, "a title")

    # ASSERT
    ylabel = figure.axes[0].get_ylabel()
    assert COUNTS_UNIT in ylabel and CALIBRATED_FLUX_UNIT not in ylabel


def test_the_figure_has_one_panel_with_the_flux_line_and_the_error_band() -> None:
    # ARRANGE
    projection = _projection()

    # ACT
    figure = preview_figure(projection, "a title")

    # ASSERT
    assert len(figure.axes) == 1
    axes = figure.axes[0]
    assert len(axes.lines) >= 1
    assert len(axes.collections) >= 1


def test_the_figure_marks_the_bins_that_have_a_quality_flag() -> None:
    # ARRANGE
    projection = _projection(qual={5: QUAL_MASKED_PIXEL, 6: QUAL_SLIT_EDGE})

    # ACT
    figure = preview_figure(projection, "a title")

    # ASSERT
    markers = [line for line in figure.axes[0].lines if line.get_marker() == "."]
    assert len(markers) == 1
    assert len(markers[0].get_xdata()) == 2


def test_the_figure_has_no_marker_line_when_no_bin_is_flagged() -> None:
    # ARRANGE
    projection = _projection()

    # ACT
    figure = preview_figure(projection, "a title")

    # ASSERT
    assert [line for line in figure.axes[0].lines if line.get_marker() == "."] == []


def test_the_y_range_ignores_a_single_spike() -> None:
    # ARRANGE
    projection = _projection()
    projection.table["FLUX"][0][20] = 1.0e-12

    # ACT
    figure = preview_figure(projection, "a title")

    # ASSERT
    assert figure.axes[0].get_ylim()[1] < 1.0e-14


@pytest.mark.parametrize("isCalibrated", [True, False])
@pytest.mark.parametrize("hasExposure", [True, False])
def test_the_png_is_written_beside_the_phase_3_product(tmp_path: Path, isCalibrated: bool, hasExposure: bool) -> None:
    # ARRANGE
    projection = _projection(isCalibrated=isCalibrated, hasExposure=hasExposure)

    # ACT
    preview = write_preview_png(projection, _ph3_path(tmp_path))

    # ASSERT
    assert preview.path == tmp_path / PREVIEW_NAME
    data = preview.path.read_bytes()
    assert data.startswith(PNG_SIGNATURE)
    with Image.open(preview.path) as image:
        assert image.size[0] > image.size[1] > 0


def test_the_association_values_are_the_name_the_category_and_the_md5_of_the_file(tmp_path: Path) -> None:
    # ARRANGE
    projection = _projection()

    # ACT
    preview = write_preview_png(projection, _ph3_path(tmp_path))

    # ASSERT
    assert preview.name == PREVIEW_NAME
    assert preview.category == PREVIEW_CATEGORY == "ANCILLARY.PREVIEW"
    assert preview.md5 == hashlib.md5((tmp_path / PREVIEW_NAME).read_bytes(), usedforsecurity=False).hexdigest()


def test_writing_the_preview_again_overwrites_the_file_with_the_same_md5(tmp_path: Path) -> None:
    # ARRANGE
    projection = _projection()
    first = write_preview_png(projection, _ph3_path(tmp_path))

    # ACT
    second = write_preview_png(projection, _ph3_path(tmp_path))

    # ASSERT
    assert second.md5 == first.md5
    assert [path.name for path in tmp_path.glob("*.png")] == [PREVIEW_NAME]


def test_writing_the_preview_leaves_no_figure_open(tmp_path: Path) -> None:
    # ARRANGE
    import matplotlib.pyplot as plt

    openBefore = plt.get_fignums()

    # ACT
    write_preview_png(_projection(), _ph3_path(tmp_path))

    # ASSERT
    assert plt.get_fignums() == openBefore


def test_a_path_that_is_not_a_phase_3_product_raises(tmp_path: Path) -> None:
    # ARRANGE
    projection = _projection()

    # ACT AND ASSERT
    with pytest.raises(ValueError, match="_ph3"):
        write_preview_png(projection, tmp_path / "SOXS_20260102T030405_STARE.fits")


def test_a_spectrum_with_no_bin_to_draw_raises(tmp_path: Path) -> None:
    # ARRANGE
    projection = _projection()
    projection.table["FLUX"][0][:] = np.nan

    # ACT AND ASSERT
    with pytest.raises(ValueError, match="no bin"):
        write_preview_png(projection, _ph3_path(tmp_path))


def test_the_returned_links_pass_the_checker_of_the_ancillary_files(tmp_path: Path, log: object) -> None:
    # ARRANGE
    projection: phase3_spectrum = _projection()
    path = phase3_file_from_projection(tmp_path / PRODUCT_NAME, log, projection)
    ph3Path = tmp_path / PH3_NAME
    path.rename(ph3Path)
    preview = write_preview_png(projection, ph3Path)
    add_cards(ph3Path, primary={"ASSON1": preview.name, "ASSOC1": preview.category, "ASSOM1": preview.md5})

    # ACT
    failures = finding_messages(check_phase3(ph3Path), FAILURE)

    # ASSERT
    assert not [message for message in failures if "ASSO" in message]
    with fits.open(ph3Path) as hdus:
        assert hdus[0].header["ASSOM1"] == preview.md5
