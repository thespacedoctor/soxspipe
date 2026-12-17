"""The one-row ``SPECTRUM v2.0`` projection of a merged spectrum for ESO Phase 3 (DY-2362).

The spectra are synthetic and built like the output of the flux calibration (plain columns, ``QUAL`` as an integer) or
like the joined spectrum of ``join_spectra`` (``EXPOSURE`` added, no ``SNR``).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits

from soxspipe.commonutils.phase3 import FLUXCAL_ABSOLUTE, FLUXCAL_UNCALIBRATED
from soxspipe.commonutils.phase3_check import FAILURE, check_phase3
from soxspipe.commonutils.phase3_spectrum import (
    CALIBRATED_FLUX_UNIT,
    COUNTS_UNIT,
    Phase3SpectrumError,
    median_snr,
    phase3_spectrum,
    phase3_spectrum_projection,
)
from soxspipe.commonutils.qual_bits import QUAL_MASKED_PIXEL, QUAL_NO_DATA, QUAL_SLIT_EDGE
from tests.factories.phase3_products import PRODUCT_NAME, phase3_file_from_projection

pytestmark = pytest.mark.unit

BIN_COUNT = 10
WAVE_START_NM = 700.0
WAVE_STEP_NM = 0.5
FLUX_UNIT = "erg.cm**(-2).s**(-1).angstrom**(-1)"
SKY_WIDTH_PX = 9.0


def _wave() -> np.ndarray:
    return WAVE_START_NM + WAVE_STEP_NM * np.arange(BIN_COUNT)


BOXCAR_FLUX = 3.5e-16
BOXCAR_COUNTS = 90.0
BACKGROUND_COUNTS = 36.0


def _calibrated_spectrum(
    hasBackground: bool = True,
    hasExposure: bool = False,
    hasBoxcar: bool = False,
    hasBackgroundCounts: bool = False,
) -> pd.DataFrame:
    """A flux-calibrated merged spectrum: FLUX 4e-16 with ERR 2e-17 (a SNR of 20) and counts 100 with error 5.

    With ``hasBoxcar`` it also holds ``FLUX_BOXCAR`` (3.5e-16) and ``FLUX_BOXCAR_COUNTS`` (90), as the flux calibration
    writes them (DY-1339). With ``hasBackgroundCounts`` it also holds ``BGFLUX_COUNTS`` (36), last, as the flux
    calibration writes it (DY-2787).
    """
    columns = {
        "WAVE": _wave(),
        "FLUX": np.full(BIN_COUNT, 4.0e-16),
        "ERR": np.full(BIN_COUNT, 2.0e-17),
    }
    if hasBackground:
        columns["BGFLUX"] = np.full(BIN_COUNT, 7.0e-17)
    if hasBoxcar:
        columns["FLUX_BOXCAR"] = np.full(BIN_COUNT, BOXCAR_FLUX)
    columns["FLUX_COUNTS"] = np.full(BIN_COUNT, 100.0)
    columns["ERR_COUNTS"] = np.full(BIN_COUNT, 5.0)
    if hasBoxcar:
        columns["FLUX_BOXCAR_COUNTS"] = np.full(BIN_COUNT, BOXCAR_COUNTS)
    columns["SNR"] = np.full(BIN_COUNT, 20.0)
    columns["QUAL"] = np.zeros(BIN_COUNT, dtype=np.int32)
    if hasExposure:
        columns["EXPOSURE"] = np.full(BIN_COUNT, 1800.0)
    if hasBackgroundCounts:
        columns["BGFLUX_COUNTS"] = np.full(BIN_COUNT, BACKGROUND_COUNTS)
    return pd.DataFrame(columns)


def _row(projection: phase3_spectrum, name: str) -> np.ndarray:
    """The array in the single row of a column."""
    return np.asarray(projection.table[name][0])


def test_calibrated_stare_spectrum_gives_one_row_with_the_columns_in_order() -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum()

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert projection.table.colnames == ["WAVE", "FLUX", "ERR", "QUAL", "BGFLUX", "FLUX_COUNTS", "ERR_COUNTS"]
    assert len(projection.table) == 1
    assert _row(projection, "FLUX").shape == (BIN_COUNT,)


def test_a_spectrum_with_no_background_has_no_bgflux_column() -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum(hasBackground=False)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert projection.table.colnames == ["WAVE", "FLUX", "ERR", "QUAL", "FLUX_COUNTS", "ERR_COUNTS"]


def test_a_spectrum_with_boxcar_flux_has_flux_boxcar_last_and_no_boxcar_counts() -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum(hasBoxcar=True)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT: THE EXISTING COLUMNS KEEP THEIR ORDER, AND THE BOXCAR ERROR AND COUNTS ARE NOT IN THE PRODUCT (DY-1339)
    assert projection.table.colnames == [
        "WAVE",
        "FLUX",
        "ERR",
        "QUAL",
        "BGFLUX",
        "FLUX_COUNTS",
        "ERR_COUNTS",
        "FLUX_BOXCAR",
    ]
    np.testing.assert_allclose(_row(projection, "FLUX_BOXCAR"), BOXCAR_FLUX, rtol=1e-6)


def test_flux_boxcar_has_the_flux_unit_and_a_ucd_without_the_main_tag() -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum(hasBoxcar=True)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT: TUCD IS phot.flux.density;em.wl, NOT meta.main, WHICH STAYS ON FLUX. THE UTYPE IS EMPTY, AS FOR EXPOSURE
    assert _column_cards(projection)["FLUX_BOXCAR"] == ("E", FLUX_UNIT, "phot.flux.density;em.wl", "")
    assert projection.table.meta["TCOMM8"] == "robust boxcar extraction"


def test_a_nan_boxcar_flux_alone_is_zeroed_without_flagging_the_flux() -> None:
    # ARRANGE
    spectrum = _with_bins(_calibrated_spectrum(hasBoxcar=True), [5], FLUX_BOXCAR=np.nan)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert _row(projection, "FLUX_BOXCAR")[5] == 0.0
    assert _row(projection, "FLUX")[5] == pytest.approx(4.0e-16, rel=1e-6)
    assert _row(projection, "QUAL")[5] == 0


def test_a_no_data_bin_has_zero_boxcar_flux() -> None:
    # ARRANGE
    spectrum = _with_bins(_calibrated_spectrum(hasBoxcar=True), [4], FLUX=7.0e-16, QUAL=QUAL_NO_DATA)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert _row(projection, "FLUX_BOXCAR")[4] == 0.0


def test_a_spectrum_with_background_counts_has_bgflux_counts_last_in_counts() -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum(hasBoxcar=True, hasExposure=True, hasBackgroundCounts=True)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT: THE OLDER COLUMNS KEEP THEIR PLACES (DY-2787)
    assert projection.table.colnames == [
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
    assert np.all(_row(projection, "BGFLUX_COUNTS") == BACKGROUND_COUNTS)


def test_a_spectrum_from_before_bgflux_counts_still_projects_without_the_column() -> None:
    # ARRANGE: A SPECTRUM WRITTEN BEFORE DY-2787 HAS BGFLUX BUT NOT ITS COUNTS
    spectrum = _calibrated_spectrum()

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert "BGFLUX_COUNTS" not in projection.table.colnames


def test_background_counts_without_a_background_are_left_out() -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum(hasBackground=False, hasBackgroundCounts=True)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert projection.table.colnames == ["WAVE", "FLUX", "ERR", "QUAL", "FLUX_COUNTS", "ERR_COUNTS"]


def test_an_uncalibrated_spectrum_leaves_out_bgflux_counts_because_bgflux_already_holds_counts() -> None:
    # ARRANGE
    spectrum = _uncalibrated_spectrum().assign(BGFLUX_COUNTS=BACKGROUND_COUNTS)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=False, qc=_aperture_qc())

    # ASSERT
    assert projection.table.colnames == ["WAVE", "FLUX", "ERR", "QUAL", "BGFLUX"]


def test_a_nan_background_counts_value_alone_is_zeroed_without_flagging_the_flux() -> None:
    # ARRANGE
    spectrum = _with_bins(_calibrated_spectrum(hasBackgroundCounts=True), [5], BGFLUX_COUNTS=np.nan)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert _row(projection, "BGFLUX_COUNTS")[5] == 0.0
    assert _row(projection, "FLUX")[5] == pytest.approx(4.0e-16, rel=1e-6)
    assert _row(projection, "QUAL")[5] == 0


def test_a_no_data_bin_has_zero_background_counts() -> None:
    # ARRANGE
    spectrum = _with_bins(_calibrated_spectrum(hasBackgroundCounts=True), [4], FLUX=7.0e-16, QUAL=QUAL_NO_DATA)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert _row(projection, "BGFLUX_COUNTS")[4] == 0.0


def test_background_counts_are_trimmed_with_the_other_columns() -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum(hasBackgroundCounts=True)
    spectrum.loc[[0, 1, 9], "FLUX"] = np.nan

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert _row(projection, "BGFLUX_COUNTS").size == _row(projection, "WAVE").size == 7


def test_a_joined_spectrum_keeps_its_exposure_column_last() -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum(hasExposure=True).drop(columns="SNR")

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert projection.table.colnames[-1] == "EXPOSURE"
    assert np.all(_row(projection, "EXPOSURE") == 1800.0)


def _header(projection: phase3_spectrum) -> fits.Header:
    """The binary table header astropy writes for the projection, where the column cards are."""
    return fits.table_to_hdu(projection.table).header


def _column_cards(projection: phase3_spectrum) -> dict[str, tuple[str, str, str, str]]:
    """The ``(TFORM letter, TUNIT, TUCD, TUTYP)`` of each column, as the table header holds them."""
    header = _header(projection)
    cards = {}
    for index in range(1, header["TFIELDS"] + 1):
        cards[header[f"TTYPE{index}"]] = (
            header[f"TFORM{index}"][-1],
            header[f"TUNIT{index}"],
            header[f"TUCD{index}"],
            header[f"TUTYP{index}"],
        )
    return cards


CALIBRATED_DESCRIPTORS = {
    "WAVE": ("D", "nm", "em.wl;obs.atmos", "spec:Data.SpectralAxis.Value"),
    "FLUX": ("E", FLUX_UNIT, "phot.flux.density;em.wl;src.net;meta.main", "spec:Data.FluxAxis.Value"),
    "ERR": (
        "E",
        FLUX_UNIT,
        "stat.error;phot.flux.density;em.wl;src.net;meta.main",
        "spec:Data.FluxAxis.Accuracy.StatError",
    ),
    "QUAL": ("J", "", "meta.code.qual", "spec:Data.FluxAxis.Accuracy.QualityStatus"),
    "BGFLUX": ("E", FLUX_UNIT, "phot.flux.density;em.wl;src.net", "spec:Data.BackgroundModel.Value"),
    "FLUX_COUNTS": ("E", "count", "phot.count;src.net", "eso:Data.FluxAxis.Value"),
    "ERR_COUNTS": ("E", "count", "stat.error;phot.count;src.net", "eso:Data.FluxAxis.Accuracy.StatError"),
    "BGFLUX_COUNTS": ("E", "count", "phot.count;src.net", "eso:Data.BackgroundModel.Value"),
}


@pytest.mark.parametrize("name", list(CALIBRATED_DESCRIPTORS))
def test_calibrated_columns_carry_their_format_unit_ucd_and_utype(name: str) -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum(hasBackgroundCounts=True)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert _column_cards(projection)[name] == CALIBRATED_DESCRIPTORS[name]


def test_background_counts_have_the_aperture_comment() -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum(hasBackgroundCounts=True)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    index = projection.table.colnames.index("BGFLUX_COUNTS") + 1
    assert projection.table.meta[f"TCOMM{index}"] == "Sky counts summed over the extraction aperture"


def test_exposure_column_has_the_standard_ucd_the_unit_seconds_and_an_empty_utype() -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum(hasExposure=True)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert _column_cards(projection)["EXPOSURE"] == ("E", "s", "time.duration;obs.exposure", "")


def test_the_table_header_names_the_data_model_and_the_array_length() -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum()

    # ACT
    header = _header(phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0))

    # ASSERT
    assert header["VOCLASS"] == "SPECTRUM v2.0"
    assert header["NELEM"] == BIN_COUNT


def test_wave_keeps_the_exact_double_precision_grid_values() -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum()
    spectrum["WAVE"] = 700.0 * np.exp(np.arange(BIN_COUNT) * 17.83 / 299792.458)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert _row(projection, "WAVE").dtype == np.float64
    assert np.array_equal(_row(projection, "WAVE"), spectrum["WAVE"].to_numpy())


def test_the_calibrated_flux_is_not_rounded() -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum()
    spectrum["FLUX"] = 1.2345678e-17

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert np.allclose(_row(projection, "FLUX"), 1.2345678e-17, rtol=1e-6, atol=0)


def test_qual_is_a_32_bit_integer_column() -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum()
    spectrum["QUAL"] = np.array([QUAL_MASKED_PIXEL | QUAL_SLIT_EDGE] * 5 + [0] * 5, dtype=np.int64)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert _row(projection, "QUAL").dtype == np.int32
    assert _row(projection, "QUAL").tolist() == [QUAL_MASKED_PIXEL | QUAL_SLIT_EDGE] * 5 + [0] * 5


def _with_bins(spectrum: pd.DataFrame, indexes: list[int], **values: float) -> pd.DataFrame:
    """A copy of the spectrum with the given columns set to a value at the given bins."""
    changed = spectrum.copy()
    for name, value in values.items():
        changed.loc[indexes, name] = value
    return changed


def test_bins_outside_the_response_range_are_trimmed_from_both_ends() -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum()
    for name in ("FLUX", "ERR", "BGFLUX"):
        spectrum.loc[[0, 1, 9], name] = np.nan

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert np.array_equal(_row(projection, "WAVE"), _wave()[2:9])
    assert _row(projection, "FLUX").size == 7
    assert _header(projection)["NELEM"] == 7


def test_a_nan_inside_the_range_becomes_zero_with_the_no_data_bit() -> None:
    # ARRANGE
    spectrum = _with_bins(_calibrated_spectrum(), [4], FLUX=np.nan, ERR=np.nan, BGFLUX=np.nan)
    spectrum.loc[4, "QUAL"] = QUAL_SLIT_EDGE

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert _row(projection, "FLUX")[4] == 0.0
    assert _row(projection, "ERR")[4] == 0.0
    assert _row(projection, "BGFLUX")[4] == 0.0
    assert _row(projection, "QUAL")[4] == QUAL_NO_DATA | QUAL_SLIT_EDGE


def test_an_infinite_value_is_treated_like_a_nan() -> None:
    # ARRANGE
    spectrum = _with_bins(_calibrated_spectrum(), [3], ERR=np.inf)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert _row(projection, "FLUX")[3] == 0.0
    assert _row(projection, "QUAL")[3] == QUAL_NO_DATA


def test_a_nan_count_zeroes_the_whole_bin_so_the_columns_agree() -> None:
    # ARRANGE
    spectrum = _with_bins(_calibrated_spectrum(), [5], FLUX_COUNTS=np.nan)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    for name in ("FLUX", "ERR", "BGFLUX", "FLUX_COUNTS", "ERR_COUNTS"):
        assert _row(projection, name)[5] == 0.0
    assert _row(projection, "QUAL")[5] == QUAL_NO_DATA


def test_a_nan_background_alone_is_zeroed_without_flagging_the_flux() -> None:
    # ARRANGE
    spectrum = _with_bins(_calibrated_spectrum(), [5], BGFLUX=np.nan)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert _row(projection, "BGFLUX")[5] == 0.0
    assert _row(projection, "FLUX")[5] == pytest.approx(4.0e-16, rel=1e-6)
    assert _row(projection, "QUAL")[5] == 0


def test_a_no_data_bin_keeps_zero_flux_error_and_background_and_its_other_bits() -> None:
    # ARRANGE
    spectrum = _with_bins(_calibrated_spectrum(), [4], FLUX=7.0e-16, QUAL=QUAL_NO_DATA | QUAL_MASKED_PIXEL)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert _row(projection, "FLUX")[4] == 0.0
    assert _row(projection, "ERR")[4] == 0.0
    assert _row(projection, "BGFLUX")[4] == 0.0
    assert _row(projection, "QUAL")[4] == QUAL_NO_DATA | QUAL_MASKED_PIXEL


def test_no_value_of_the_table_is_not_finite() -> None:
    # ARRANGE
    spectrum = _with_bins(_calibrated_spectrum(), [0, 4, 9], FLUX=np.nan, ERR=np.inf, BGFLUX=-np.inf)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    for name in projection.table.colnames:
        assert np.isfinite(_row(projection, name)).all(), name


def test_the_input_spectrum_is_not_changed() -> None:
    # ARRANGE
    spectrum = _with_bins(_calibrated_spectrum(), [0, 4], FLUX=np.nan, ERR=np.nan)
    before = spectrum.copy()

    # ACT
    phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    pd.testing.assert_frame_equal(spectrum, before)


def _uncalibrated_spectrum(hasSky: bool = True) -> pd.DataFrame:
    """An extracted merged spectrum with no response applied: the counts, their error, the SNR and the sky."""
    columns = {
        "WAVE": _wave(),
        "FLUX_COUNTS": np.full(BIN_COUNT, 100.0),
        "ERR_COUNTS": np.full(BIN_COUNT, 5.0),
        "SNR": np.full(BIN_COUNT, 20.0),
        "QUAL": np.zeros(BIN_COUNT, dtype=np.int32),
    }
    if hasSky:
        columns["SKY_COUNTS"] = np.full(BIN_COUNT, 2.0)
    return pd.DataFrame(columns)


def _aperture_qc(width: float = SKY_WIDTH_PX) -> pd.DataFrame:
    return pd.DataFrame({"qc_name": ["EXTRACT APERTURE WIDTH"], "qc_value": [width]})


def test_uncalibrated_counts_are_copied_into_flux_and_err_and_the_count_columns_are_left_out() -> None:
    # ARRANGE
    spectrum = _uncalibrated_spectrum(hasSky=False)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=False)

    # ASSERT
    assert projection.table.colnames == ["WAVE", "FLUX", "ERR", "QUAL"]
    assert np.all(_row(projection, "FLUX") == 100.0)
    assert np.all(_row(projection, "ERR") == 5.0)


def test_uncalibrated_boxcar_counts_are_copied_into_flux_boxcar_in_counts() -> None:
    # ARRANGE
    spectrum = _uncalibrated_spectrum(hasSky=False).assign(FLUX_BOXCAR_COUNTS=BOXCAR_COUNTS)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=False)

    # ASSERT: THE UCD KEEPS NO meta.main, AND THE COUNTS COLUMN IS NOT CARRIED
    assert projection.table.colnames == ["WAVE", "FLUX", "ERR", "QUAL", "FLUX_BOXCAR"]
    assert np.all(_row(projection, "FLUX_BOXCAR") == BOXCAR_COUNTS)
    assert _column_cards(projection)["FLUX_BOXCAR"] == ("E", "count", "phot.count", "")


def test_an_uncalibrated_nan_boxcar_flux_alone_is_zeroed_without_flagging_the_flux() -> None:
    # ARRANGE
    spectrum = _with_bins(
        _uncalibrated_spectrum(hasSky=False).assign(FLUX_BOXCAR_COUNTS=BOXCAR_COUNTS), [5], FLUX_BOXCAR_COUNTS=np.nan
    )

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=False)

    # ASSERT
    assert _row(projection, "FLUX_BOXCAR")[5] == 0.0
    assert _row(projection, "FLUX")[5] == 100.0
    assert _row(projection, "QUAL")[5] == 0


def test_an_uncalibrated_no_data_bin_has_zero_flux_and_zero_boxcar_flux() -> None:
    # ARRANGE
    spectrum = _with_bins(
        _uncalibrated_spectrum(hasSky=False).assign(FLUX_BOXCAR_COUNTS=BOXCAR_COUNTS), [4], QUAL=QUAL_NO_DATA
    )

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=False)

    # ASSERT
    assert _row(projection, "FLUX")[4] == 0.0
    assert _row(projection, "FLUX_BOXCAR")[4] == 0.0


def test_uncalibrated_flux_and_err_are_in_counts() -> None:
    # ARRANGE
    spectrum = _uncalibrated_spectrum(hasSky=False)

    # ACT
    cards = _column_cards(phase3_spectrum_projection(spectrum, isCalibrated=False))

    # ASSERT
    assert cards["FLUX"] == ("E", "count", "phot.count;src.net;meta.main", "spec:Data.FluxAxis.Value")
    assert cards["ERR"] == (
        "E",
        "count",
        "stat.error;phot.count;src.net;meta.main",
        "spec:Data.FluxAxis.Accuracy.StatError",
    )


def test_uncalibrated_stare_background_is_the_sky_times_the_aperture_width_in_counts() -> None:
    # ARRANGE
    spectrum = _uncalibrated_spectrum()

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=False, qc=_aperture_qc())

    # ASSERT
    assert projection.table.colnames == ["WAVE", "FLUX", "ERR", "QUAL", "BGFLUX"]
    assert np.all(_row(projection, "BGFLUX") == 2.0 * SKY_WIDTH_PX)
    cards = _column_cards(projection)
    assert cards["BGFLUX"][1:3] == ("count", "phot.count;src.net")


def test_uncalibrated_spectrum_with_no_aperture_width_has_no_background() -> None:
    # ARRANGE
    spectrum = _uncalibrated_spectrum()

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=False, qc=None)

    # ASSERT
    assert "BGFLUX" not in projection.table.colnames


def test_uncalibrated_spectrum_with_no_sky_column_has_no_background() -> None:
    # ARRANGE
    spectrum = _uncalibrated_spectrum(hasSky=False)

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=False, qc=_aperture_qc())

    # ASSERT
    assert "BGFLUX" not in projection.table.colnames


def _cards(projection: phase3_spectrum) -> dict[str, object]:
    return {keyword: value for keyword, value, _ in projection.cards}


def test_calibrated_projection_gives_the_absolute_flux_calibration_cards() -> None:
    # ARRANGE, ACT
    cards = _cards(phase3_spectrum_projection(_calibrated_spectrum(), isCalibrated=True, fluxErr=8.0))

    # ASSERT
    assert (cards["FLUXCAL"], cards["TOT_FLUX"], cards["FLUXERR"]) == (FLUXCAL_ABSOLUTE, False, 8.0)


def test_a_calibrated_projection_with_no_flux_error_is_refused() -> None:
    # ACT / ASSERT
    with pytest.raises(ValueError, match="fluxErr") as raised:
        phase3_spectrum_projection(_calibrated_spectrum(), isCalibrated=True)

    # ASSERT: A CALLER'S MISTAKE, NOT A FAULT OF THE SPECTRUM THAT THE JOIN WOULD TURN INTO A FAILED ARM
    assert not isinstance(raised.value, Phase3SpectrumError)


def test_uncalibrated_projection_gives_the_uncalibrated_flux_calibration_cards() -> None:
    # ARRANGE, ACT
    cards = _cards(phase3_spectrum_projection(_uncalibrated_spectrum(hasSky=False), isCalibrated=False))

    # ASSERT
    assert (cards["FLUXCAL"], cards["TOT_FLUX"], cards["FLUXERR"]) == (FLUXCAL_UNCALIBRATED, False, -1.0)


def test_spec_bin_is_the_median_of_the_wavelength_steps() -> None:
    # ARRANGE: TWO STEP SIZES, AS IN A JOINED SPECTRUM. THE STEPS ARE 0.5 (FIVE TIMES), 2.0 (FOUR TIMES)
    spectrum = _calibrated_spectrum()
    spectrum["WAVE"] = np.cumsum([700.0, 0.5, 0.5, 0.5, 0.5, 0.5, 2.0, 2.0, 2.0, 2.0])

    # ACT
    cards = _cards(phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0))

    # ASSERT
    assert cards["SPEC_BIN"] == 0.5


def test_the_wavelength_range_cards_and_tdmin_tdmax_are_the_ends_of_the_trimmed_wave() -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum()
    spectrum.loc[[0, 9], "FLUX"] = np.nan

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    cards = _cards(projection)
    assert (cards["WAVELMIN"], cards["WAVELMAX"]) == (700.5, 704.0)
    header = _header(projection)
    assert (header["TDMIN1"], header["TDMAX1"]) == (700.5, 704.0)


def test_snr_is_the_median_flux_over_error_of_the_bins_with_no_flag() -> None:
    # ARRANGE: THE FLAGGED BINS CARRY A WILD RATIO THAT A MEDIAN OVER ALL BINS WOULD FOLLOW
    spectrum = _calibrated_spectrum()
    spectrum.loc[[0, 1, 2, 3], "FLUX"] = 4.0e-14
    spectrum.loc[[0, 1, 2, 3], "QUAL"] = QUAL_MASKED_PIXEL
    spectrum.loc[[4, 5], "FLUX"] = [2.0e-16, 6.0e-16]

    # ACT
    cards = _cards(phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0))

    # ASSERT: THE UNFLAGGED RATIOS ARE 10, 30 AND 20 FOUR TIMES, SO THE MEDIAN IS 20
    assert cards["SNR"] == pytest.approx(20.0, rel=1e-6)


def test_a_negative_median_snr_is_written_as_zero() -> None:
    # ARRANGE: A FAINT TARGET WHOSE SKY-SUBTRACTED FLUX IS BELOW ZERO IN MOST BINS (DAVE, 2026-12-01: CLAMP AT 0)
    spectrum = _calibrated_spectrum()
    spectrum["FLUX"] = -4.0e-16

    # ACT
    cards = _cards(phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0))

    # ASSERT
    assert cards["SNR"] == 0.0


def test_median_snr_is_the_median_of_the_good_bins_and_never_below_zero() -> None:
    # ARRANGE
    flux = np.array([10.0, 30.0, 20.0, -50.0, 5.0])
    err = np.array([1.0, 1.0, 1.0, 1.0, 0.0])
    qual = np.array([0, 0, 0, QUAL_MASKED_PIXEL, 0])

    # ACT, ASSERT: BIN 3 IS FLAGGED AND BIN 4 HAS NO ERROR, SO THE MEDIAN IS OF 10, 30 AND 20
    assert median_snr(flux, err, qual) == pytest.approx(20.0)
    assert median_snr(-flux, err, qual) == 0.0


def test_median_snr_refuses_a_spectrum_with_no_good_bin() -> None:
    # ARRANGE
    flux = np.array([10.0, 20.0])
    err = np.array([1.0, 1.0])
    qual = np.array([QUAL_NO_DATA, QUAL_MASKED_PIXEL])

    # ACT, ASSERT
    with pytest.raises(ValueError, match="SNR cannot be measured"):
        median_snr(flux, err, qual)


def test_snr_is_computed_from_flux_and_err_not_from_a_snr_column() -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum()
    spectrum["SNR"] = 999.0

    # ACT
    cards = _cards(phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0))

    # ASSERT
    assert cards["SNR"] == pytest.approx(20.0, rel=1e-6)


def test_the_cards_have_a_comment_each() -> None:
    # ARRANGE, ACT
    projection = phase3_spectrum_projection(_calibrated_spectrum(), isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert [keyword for keyword, _, _ in projection.cards] == [
        "FLUXCAL",
        "TOT_FLUX",
        "FLUXERR",
        "WAVELMIN",
        "WAVELMAX",
        "SPEC_BIN",
        "SNR",
    ]
    assert all(comment for _, _, comment in projection.cards)


def test_a_spectrum_missing_a_column_is_refused_with_its_name() -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum().drop(columns="ERR")

    # ACT, ASSERT
    with pytest.raises(ValueError, match="ERR"):
        phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)


def test_a_spectrum_with_the_old_variance_column_is_refused() -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum().rename(columns={"ERR_COUNTS": "VARIANCE"})

    # ACT, ASSERT
    with pytest.raises(Phase3SpectrumError, match="VARIANCE"):
        phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)


def test_a_spectrum_with_no_bin_with_data_is_refused() -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum()
    spectrum["FLUX"] = np.nan

    # ACT, ASSERT
    with pytest.raises(ValueError, match="no bin with data"):
        phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)


@pytest.mark.parametrize("wave", [np.array([700.0, 701.0, 701.0] + [702.0 + i for i in range(7)]), _wave()[::-1]])
def test_a_wavelength_that_does_not_rise_is_refused(wave: np.ndarray) -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum()
    spectrum["WAVE"] = wave

    # ACT, ASSERT
    with pytest.raises(ValueError, match="strictly rising"):
        phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)


def test_a_spectrum_with_a_flag_on_every_bin_is_refused_because_its_snr_cannot_be_measured() -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum()
    spectrum["QUAL"] = QUAL_MASKED_PIXEL

    # ACT, ASSERT
    with pytest.raises(ValueError, match="SNR"):
        phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)


def test_a_spectrum_of_one_bin_is_refused() -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum().iloc[:1]

    # ACT, ASSERT
    with pytest.raises(ValueError, match="at least 2 bins"):
        phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)


@pytest.mark.parametrize("exposure", [0.0, -5.0, np.nan])
def test_an_exposure_that_is_not_finite_and_positive_is_refused(exposure: float) -> None:
    # ARRANGE
    spectrum = _calibrated_spectrum(hasExposure=True)
    spectrum.loc[3, "EXPOSURE"] = exposure

    # ACT, ASSERT
    with pytest.raises(ValueError, match="exposure"):
        phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)


def test_an_astropy_table_is_accepted_like_a_data_frame() -> None:
    # ARRANGE
    from astropy.table import Table

    spectrum = Table.from_pandas(_calibrated_spectrum())

    # ACT
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert projection.table.colnames == ["WAVE", "FLUX", "ERR", "QUAL", "BGFLUX", "FLUX_COUNTS", "ERR_COUNTS"]


def test_a_joined_spectrum_from_join_spectra_projects_with_its_exposure_and_no_snr_column() -> None:
    # ARRANGE: BOTH ARMS ARE STARE SPECTRA ON THEIR OWN LOG GRIDS, SO THE JOINED WAVE HAS TWO STEP REGIMES
    from soxspipe.commonutils.join_spectra import arm_spectrum, join_spectra
    from tests.factories.join_spectra import (
        NIR_STEP_KMS,
        VIS_STEP_KMS,
        calibrated_arm_spectrum,
        shipped_join_settings,
    )

    vis = calibrated_arm_spectrum(700.0, 900.0, VIS_STEP_KMS, hasBackground=True, hasBackgroundCounts=True)
    nir = calibrated_arm_spectrum(800.0, 1800.0, NIR_STEP_KMS, hasBackground=True, hasBackgroundCounts=True)
    joined = join_spectra(
        arm_spectrum(vis, "VIS", VIS_STEP_KMS, 1800.0),
        arm_spectrum(nir, "NIR", NIR_STEP_KMS, 900.0),
        shipped_join_settings(),
    )

    # ACT
    projection = phase3_spectrum_projection(joined.table, isCalibrated=True, fluxErr=11.0)

    # ASSERT
    assert projection.table.colnames == [
        "WAVE",
        "FLUX",
        "ERR",
        "QUAL",
        "BGFLUX",
        "FLUX_COUNTS",
        "ERR_COUNTS",
        "EXPOSURE",
        "BGFLUX_COUNTS",
    ]
    assert _row(projection, "WAVE").size == len(joined.table)
    assert set(_row(projection, "EXPOSURE")) == {1800.0, 900.0}
    assert np.isfinite(_cards(projection)["SNR"])
    assert _cards(projection)["SPEC_BIN"] == pytest.approx(float(np.median(np.diff(joined.table["WAVE"]))))


def test_the_projection_round_trips_through_the_real_writer_and_passes_the_checker(tmp_path: Path, log: object) -> None:
    # ARRANGE
    spectrum = _with_bins(_calibrated_spectrum(), [4], FLUX=np.nan, ERR=np.nan)
    spectrum.loc[[0, 9], "FLUX"] = np.nan
    projection = phase3_spectrum_projection(spectrum, isCalibrated=True, fluxErr=11.0)

    # ACT
    path = phase3_file_from_projection(tmp_path / PRODUCT_NAME, log, projection)
    findings = check_phase3(path)

    # ASSERT
    assert [finding.message for finding in findings if finding.severity == FAILURE] == []
    with fits.open(path) as hdus:
        header, data = hdus[1].header, hdus[1].data
        assert header["EXTNAME"] == "SPECTRUM"
        assert header["TUNIT2"] == FLUX_UNIT
        assert header["TFORM2"] == f"{header['NELEM']}E"
        assert hdus[1].header["NAXIS2"] == 1
        assert np.array_equal(data["WAVE"][0], _wave()[1:9])
        assert data["QUAL"][0].tolist() == [0, 0, 0, QUAL_NO_DATA, 0, 0, 0, 0]
        assert data["FLUX"][0][3] == 0.0
        assert "BUNIT" not in hdus[0].header
        assert hdus[0].header["SNR"] == pytest.approx(20.0, rel=1e-6)
        assert hdus[0].header["WAVELMIN"] == 700.5


@pytest.mark.parametrize("isCalibrated", [True, False])
def test_a_projection_with_a_boxcar_flux_passes_the_checker_and_keeps_the_boxcar_cards(
    tmp_path: Path, log: object, isCalibrated: bool
) -> None:
    # ARRANGE
    spectrum = (
        _calibrated_spectrum(hasBoxcar=True)
        if isCalibrated
        else _uncalibrated_spectrum(hasSky=False).assign(FLUX_BOXCAR_COUNTS=BOXCAR_COUNTS)
    )
    projection = phase3_spectrum_projection(spectrum, isCalibrated=isCalibrated, fluxErr=11.0)

    # ACT
    path = phase3_file_from_projection(tmp_path / PRODUCT_NAME, log, projection)
    findings = check_phase3(path)

    # ASSERT
    assert [finding.message for finding in findings if finding.severity == FAILURE] == []
    with fits.open(path) as hdus:
        names = [column.name for column in hdus[1].columns]
        index = names.index("FLUX_BOXCAR") + 1
        header = hdus[1].header
        assert header[f"TUCD{index}"] == ("phot.flux.density;em.wl" if isCalibrated else "phot.count")
        assert header[f"TCOMM{index}"] == "robust boxcar extraction"
        assert header[f"TFORM{index}"] == f"{header['NELEM']}E"


def test_a_projection_with_background_counts_passes_the_checker_and_keeps_its_cards(
    tmp_path: Path, log: object
) -> None:
    # ARRANGE
    projection = phase3_spectrum_projection(
        _calibrated_spectrum(hasBackgroundCounts=True), isCalibrated=True, fluxErr=11.0
    )

    # ACT
    path = phase3_file_from_projection(tmp_path / PRODUCT_NAME, log, projection)
    findings = check_phase3(path)

    # ASSERT
    assert [finding.message for finding in findings if finding.severity == FAILURE] == []
    with fits.open(path) as hdus:
        names = [column.name for column in hdus[1].columns]
        index = names.index("BGFLUX_COUNTS") + 1
        header = hdus[1].header
        assert names[-1] == "BGFLUX_COUNTS"
        assert header[f"TUCD{index}"] == "phot.count;src.net"
        assert header[f"TUTYP{index}"] == "eso:Data.BackgroundModel.Value"
        assert header[f"TUNIT{index}"] == "count"
        assert header[f"TFORM{index}"] == f"{header['NELEM']}E"


def test_the_unit_strings_are_public_constants_with_the_values_of_dy_2293() -> None:
    # ARRANGE, ACT, ASSERT
    assert CALIBRATED_FLUX_UNIT == FLUX_UNIT
    assert COUNTS_UNIT == "count"


def test_a_card_value_is_read_by_keyword_from_the_cards_of_the_projection() -> None:
    # ARRANGE
    projection = phase3_spectrum_projection(_calibrated_spectrum(), isCalibrated=True, fluxErr=11.0)

    # ACT
    fluxcal = projection.card_value("FLUXCAL")

    # ASSERT
    assert fluxcal == FLUXCAL_ABSOLUTE


def test_a_card_value_that_the_projection_lacks_raises() -> None:
    # ARRANGE
    projection = phase3_spectrum_projection(_calibrated_spectrum(), isCalibrated=True, fluxErr=11.0)

    # ACT AND ASSERT
    with pytest.raises(KeyError, match="OBJECT"):
        projection.card_value("OBJECT")
