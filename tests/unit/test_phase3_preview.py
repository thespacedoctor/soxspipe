"""The PNG preview of a Phase 3 product (DY-2363).

The products are synthetic: a projection built by ``phase3_spectrum_projection`` from a merged spectrum, calibrated or
in counts, with the ``EXPOSURE`` column of a joined spectrum or without it.
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from astropy.io import fits
from matplotlib.axes import Axes
from matplotlib.figure import Figure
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
    WAVE_MEDIUM,
    WAVE_UNIT,
    phase3_spectrum,
    phase3_spectrum_projection,
)
from soxspipe.commonutils.qual_bits import QUAL_MASKED_PIXEL, QUAL_NO_DATA, QUAL_SLIT_EDGE
from tests.factories.phase3_products import add_cards, finding_messages, phase3_file_from_projection

pytestmark = pytest.mark.unit

BIN_COUNT = 40
WAVE_START_NM = 600.0
WAVE_STEP_NM = 0.5
PNG_SIGNATURE = b"\x89PNG\r\n\x1a\n"
JOINED_NAME = "SOXS_20260102T030405_STARE_ph3.fits"
SINGLE_ARM_NAME = "SOXS_NIR_20260102T030405_OFFSET_ph3.fits"
OBJECT_NAME = "HD 12345"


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


def _projection(
    isCalibrated: bool = True, hasExposure: bool = False, qual: dict[int, int] | None = None
) -> phase3_spectrum:
    return phase3_spectrum_projection(_spectrum(hasExposure, qual), isCalibrated=isCalibrated)


def _header(arm: str | None = None) -> fits.Header:
    """The primary header cards the preview reads: ``OBJECT``, and the arm of a single-arm product."""
    header = fits.Header({"OBJECT": OBJECT_NAME})
    if arm is not None:
        header["HIERARCH ESO SEQ ARM"] = arm
    return header


def _preview_name(phase3Name: str) -> str:
    return phase3Name.replace(".fits", "_preview.png")


def _panel(figure: Figure) -> Axes:
    """The one axes of a preview figure."""
    assert len(figure.axes) == 1
    return figure.axes[0]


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
    figure = preview_figure(projection, _header("NIR"))

    # ASSERT
    axes = _panel(figure)
    assert axes.get_xlabel() == f"WAVE ({WAVE_UNIT}, {WAVE_MEDIUM})"
    assert axes.get_ylabel() == f"FLUX ({CALIBRATED_FLUX_UNIT})"


def test_the_figure_labels_a_spectrum_in_counts_with_the_counts_unit() -> None:
    # ARRANGE
    projection = _projection(isCalibrated=False)

    # ACT
    figure = preview_figure(projection, _header("NIR"))

    # ASSERT
    assert _panel(figure).get_ylabel() == f"FLUX ({COUNTS_UNIT})"


def test_the_figure_has_one_panel_with_the_flux_line_and_a_separate_error_band() -> None:
    # ARRANGE
    projection = _projection()

    # ACT
    figure = preview_figure(projection, _header("NIR"))

    # ASSERT
    axes = _panel(figure)
    fluxLines = [line for line in axes.lines if line.get_label() == "FLUX"]
    errBands = [band for band in axes.collections if band.get_label() == "ERR"]
    assert len(fluxLines) == 1 and len(errBands) == 1
    assert np.allclose(fluxLines[0].get_ydata(), preview_curves(projection).flux)
    bandVertices = errBands[0].get_paths()[0].vertices
    assert bandVertices[:, 1].min() < np.min(fluxLines[0].get_ydata()) < bandVertices[:, 1].max()


def test_the_title_of_a_single_arm_product_names_the_object_the_arm_and_the_flux_calibration() -> None:
    # ARRANGE
    projection = _projection(isCalibrated=True)

    # ACT
    title = _panel(preview_figure(projection, _header("NIR"))).get_title()

    # ASSERT
    assert title == "HD 12345 | NIR | FLUXCAL ABSOLUTE"


def test_the_title_of_a_joined_product_names_both_arms() -> None:
    # ARRANGE
    projection = _projection(isCalibrated=True, hasExposure=True)

    # ACT
    title = _panel(preview_figure(projection, _header())).get_title()

    # ASSERT
    assert title == "HD 12345 | UV-VIS + NIR | FLUXCAL ABSOLUTE"


def test_the_title_of_a_spectrum_in_counts_says_it_is_uncalibrated() -> None:
    # ARRANGE
    projection = _projection(isCalibrated=False)

    # ACT
    title = _panel(preview_figure(projection, _header("VIS"))).get_title()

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


def test_the_figure_marks_the_bins_that_have_a_quality_flag() -> None:
    # ARRANGE
    projection = _projection(qual={5: QUAL_MASKED_PIXEL, 6: QUAL_SLIT_EDGE})

    # ACT
    figure = preview_figure(projection, _header("NIR"))

    # ASSERT
    markers = [line for line in _panel(figure).lines if line.get_marker() == "."]
    assert len(markers) == 1
    assert len(markers[0].get_xdata()) == 2


def test_the_figure_has_no_marker_line_when_no_bin_is_flagged() -> None:
    # ARRANGE
    projection = _projection()

    # ACT
    figure = preview_figure(projection, _header("NIR"))

    # ASSERT
    assert [line for line in _panel(figure).lines if line.get_marker() == "."] == []


def test_the_y_range_ignores_a_single_spike() -> None:
    # ARRANGE
    projection = _projection()
    projection.table["FLUX"][0][20] = 1.0e-12

    # ACT
    figure = preview_figure(projection, _header("NIR"))

    # ASSERT
    assert _panel(figure).get_ylim()[1] < 1.0e-14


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
