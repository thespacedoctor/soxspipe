"""The merged 2D spectrum is flux calibrated column by column with the 1D response, or stays in counts (DY-2365).

The factors are those of the 1D flux calibration, applied through the same formula. The response depends on wavelength
only, so every slit row of a column takes the same factor. ``FLUX`` and ``ERR`` hold no NaN: a cell with no data, or
with no response factor, has flux 0, error 0 and ``QUAL_NO_DATA``.
"""

from __future__ import annotations

import numpy as np
import pytest

from soxspipe.commonutils.flux_calibration import _calculate_flux_calibration
from soxspipe.commonutils.qual_bits import QUAL_MASKED_PIXEL, QUAL_NO_DATA, QUAL_STACK_REJECTED
from soxspipe.commonutils.rectified_spectrum import (
    RectifiedMerged,
    counts_spectrum,
    flux_calibrate_rectified,
)
from tests.factories.stacks import unclipped_counts

pytestmark = pytest.mark.unit

SLIT_ROWS = 3
BINS = 4
EXPOSURE_TIME = 50.0
JOINS = (1004.0,)


def _merged(
    flux: np.ndarray | None = None, variance: np.ndarray | None = None, qual: np.ndarray | None = None
) -> RectifiedMerged:
    """Return a merged array of 3 slit rows by 4 bins. Row ``r`` of the default flux holds ``10 * (r + 1)``."""
    shape = (SLIT_ROWS, BINS)
    return RectifiedMerged(
        firstIndex=7,
        wavelength=np.array([500.0, 501.0, 502.0, 503.0]),
        flux=10.0 * (np.arange(SLIT_ROWS)[:, None] + 1) * np.ones(shape) if flux is None else flux,
        variance=np.full(shape, 16.0) if variance is None else variance,
        qual=np.zeros(shape, dtype=np.int32) if qual is None else qual,
        joinWavelengths=JOINS,
        **unclipped_counts(shape),
    )


def test_an_uncalibrated_spectrum_keeps_the_counts_and_the_error_is_the_square_root_of_the_variance() -> None:
    # ARRANGE
    merged = _merged()

    # ACT
    spectrum = counts_spectrum(merged)

    # ASSERT
    np.testing.assert_array_equal(spectrum.flux, merged.flux)
    np.testing.assert_array_equal(spectrum.err, np.full((SLIT_ROWS, BINS), 4.0))
    np.testing.assert_array_equal(spectrum.qual, merged.qual)
    np.testing.assert_array_equal(spectrum.wavelength, merged.wavelength)
    assert spectrum.firstIndex == 7
    assert spectrum.joinWavelengths == JOINS
    assert spectrum.isCalibrated is False


def test_the_flux_and_the_error_go_through_the_1d_formula_with_the_factors_of_their_column() -> None:
    # ARRANGE: THE RESPONSE AND THE EXTINCTION DIFFER FROM COLUMN TO COLUMN
    merged = _merged()
    response = np.array([1.0e3, 2.0e3, 4.0e3, 8.0e3])
    extinction = np.array([1.1, 1.2, 1.3, 1.4])

    # ACT
    spectrum = flux_calibrate_rectified(merged, response, extinction, EXPOSURE_TIME)

    # ASSERT: EVERY ROW OF A COLUMN TAKES THE FACTORS OF THAT COLUMN, THROUGH EXACTLY THE 1D FORMULA
    for row in range(SLIT_ROWS):
        np.testing.assert_array_equal(
            spectrum.flux[row], _calculate_flux_calibration(merged.flux[row], EXPOSURE_TIME, response, extinction)
        )
        np.testing.assert_array_equal(
            spectrum.err[row], _calculate_flux_calibration(np.full(BINS, 4.0), EXPOSURE_TIME, response, extinction)
        )
    assert spectrum.isCalibrated is True
    assert len(set(spectrum.flux[0])) == BINS


def test_a_scalar_extinction_factor_applies_to_every_column() -> None:
    # ARRANGE: THE NIR HAS NO EXTINCTION CORRECTION, WHICH THE 1D CALIBRATION SETS TO THE SCALAR 1.0
    merged = _merged()
    response = np.array([1.0e3, 2.0e3, 4.0e3, 8.0e3])

    # ACT
    spectrum = flux_calibrate_rectified(merged, response, 1.0, EXPOSURE_TIME)

    # ASSERT
    np.testing.assert_array_equal(
        spectrum.flux[1], _calculate_flux_calibration(merged.flux[1], EXPOSURE_TIME, response, 1.0)
    )


def test_a_binned_spectrum_is_scaled_to_counts_per_unbinned_pixel_before_the_factors() -> None:
    # ARRANGE
    merged = _merged()
    response = np.full(BINS, 2.0e3)

    # ACT
    unbinned = flux_calibrate_rectified(merged, response, 1.0, EXPOSURE_TIME, binning=1)
    binned = flux_calibrate_rectified(merged, response, 1.0, EXPOSURE_TIME, binning=2)

    # ASSERT
    np.testing.assert_allclose(binned.flux, unbinned.flux / 2.0, rtol=1e-12)
    np.testing.assert_allclose(binned.err, unbinned.err / 2.0, rtol=1e-12)


def test_a_cell_with_no_data_stays_0_with_no_data_bit_even_where_the_factor_is_nan() -> None:
    # ARRANGE: THE RESPONSE IS NAN IN THE LAST COLUMN, WHICH IS ALSO NO DATA IN SLIT ROW 0
    qual = np.zeros((SLIT_ROWS, BINS), dtype=np.int32)
    qual[0, 3] = QUAL_NO_DATA
    flux = _merged().flux.copy()
    flux[0, 3] = 0.0
    merged = _merged(flux=flux, variance=np.where(qual == QUAL_NO_DATA, 0.0, 16.0), qual=qual)
    response = np.array([1.0e3, 1.0e3, 1.0e3, np.nan])

    # ACT
    spectrum = flux_calibrate_rectified(merged, response, 1.0, EXPOSURE_TIME)

    # ASSERT
    assert spectrum.flux[0, 3] == 0.0
    assert spectrum.err[0, 3] == 0.0
    assert spectrum.qual[0, 3] == QUAL_NO_DATA


def test_a_column_past_the_response_range_has_flux_0_error_0_and_no_data_bit_in_every_row() -> None:
    # ARRANGE
    qual = np.full((SLIT_ROWS, BINS), QUAL_MASKED_PIXEL, dtype=np.int32)
    response = np.array([np.nan, 1.0e3, 1.0e3, 1.0e3])

    # ACT
    spectrum = flux_calibrate_rectified(_merged(qual=qual), response, 1.0, EXPOSURE_TIME)

    # ASSERT: THE OTHER BITS OF THE CELL ARE KEPT
    assert np.all(spectrum.flux[:, 0] == 0.0)
    assert np.all(spectrum.err[:, 0] == 0.0)
    assert np.all(spectrum.qual[:, 0] == (QUAL_NO_DATA | QUAL_MASKED_PIXEL))
    assert np.all(spectrum.qual[:, 1:] == QUAL_MASKED_PIXEL)
    assert np.all(spectrum.flux[:, 1:] > 0.0)


def test_a_nan_extinction_factor_gives_no_data_not_a_nan() -> None:
    # ARRANGE
    extinction = np.array([1.0, np.nan, 1.0, 1.0])

    # ACT
    spectrum = flux_calibrate_rectified(_merged(), np.full(BINS, 1.0e3), extinction, EXPOSURE_TIME)

    # ASSERT
    assert np.all(spectrum.flux[:, 1] == 0.0)
    assert np.all(spectrum.qual[:, 1] == QUAL_NO_DATA)


def test_the_bits_of_the_cells_with_data_pass_through_calibration_unchanged() -> None:
    # ARRANGE
    qual = np.array([[0, QUAL_MASKED_PIXEL, QUAL_STACK_REJECTED, QUAL_MASKED_PIXEL | QUAL_STACK_REJECTED]] * SLIT_ROWS)

    # ACT
    spectrum = flux_calibrate_rectified(_merged(qual=qual.astype(np.int32)), np.full(BINS, 1.0e3), 1.0, EXPOSURE_TIME)

    # ASSERT
    np.testing.assert_array_equal(spectrum.qual, qual)
    assert spectrum.qual.dtype == np.int32


def test_no_array_of_a_calibrated_or_uncalibrated_spectrum_holds_a_nan() -> None:
    # ARRANGE: NO DATA IN ONE CELL, A NAN RESPONSE IN ONE COLUMN
    qual = np.zeros((SLIT_ROWS, BINS), dtype=np.int32)
    qual[2, 0] = QUAL_NO_DATA
    merged = _merged(
        flux=np.where(qual == QUAL_NO_DATA, 0.0, 10.0), variance=np.where(qual == QUAL_NO_DATA, 0.0, 16.0), qual=qual
    )
    response = np.array([1.0e3, np.nan, 1.0e3, 1.0e3])

    # ACT
    calibrated = flux_calibrate_rectified(merged, response, 1.0, EXPOSURE_TIME)
    uncalibrated = counts_spectrum(merged)

    # ASSERT
    for spectrum in (calibrated, uncalibrated):
        for array in (spectrum.flux, spectrum.err, spectrum.wavelength):
            assert np.isfinite(array).all()


@pytest.mark.parametrize("exposureTime", [0.0, -1.0, np.nan, np.inf])
def test_an_exposure_time_that_is_not_positive_and_finite_is_refused(exposureTime: float) -> None:
    # ARRANGE, ACT, ASSERT
    with pytest.raises(ValueError, match="exposure time"):
        flux_calibrate_rectified(_merged(), np.full(BINS, 1.0e3), 1.0, exposureTime)


@pytest.mark.parametrize("binning", [0, -1, 1.5])
def test_a_binning_that_is_not_a_whole_number_of_1_or_more_is_refused(binning: float) -> None:
    # ARRANGE, ACT, ASSERT
    with pytest.raises(ValueError, match="binning"):
        flux_calibrate_rectified(_merged(), np.full(BINS, 1.0e3), 1.0, EXPOSURE_TIME, binning=binning)


def test_factors_with_the_wrong_number_of_columns_are_refused() -> None:
    # ARRANGE, ACT, ASSERT
    with pytest.raises(ValueError, match="response"):
        flux_calibrate_rectified(_merged(), np.full(BINS - 1, 1.0e3), 1.0, EXPOSURE_TIME)
    with pytest.raises(ValueError, match="extinction"):
        flux_calibrate_rectified(_merged(), np.full(BINS, 1.0e3), np.ones(BINS + 1), EXPOSURE_TIME)


def test_an_uncalibrated_cell_whose_error_is_not_finite_has_flux_0_error_0_and_no_data_bit() -> None:
    # ARRANGE: A NEGATIVE VARIANCE IN CELL (0, 1) AND A NAN FLUX IN CELL (1, 2), BOTH WITH QUAL_MASKED_PIXEL SET
    variance = np.full((SLIT_ROWS, BINS), 16.0)
    variance[0, 1] = -4.0
    flux = _merged().flux.copy()
    flux[1, 2] = np.nan
    qual = np.zeros((SLIT_ROWS, BINS), dtype=np.int32)
    qual[0, 1] = qual[1, 2] = QUAL_MASKED_PIXEL

    # ACT
    spectrum = counts_spectrum(_merged(flux=flux, variance=variance, qual=qual))

    # ASSERT
    for cell in ((0, 1), (1, 2)):
        assert spectrum.flux[cell] == 0.0
        assert spectrum.err[cell] == 0.0
        assert spectrum.qual[cell] == (QUAL_NO_DATA | QUAL_MASKED_PIXEL)
    assert np.isfinite(spectrum.flux).all()
    assert np.isfinite(spectrum.err).all()
    assert spectrum.qual.dtype == np.int32
