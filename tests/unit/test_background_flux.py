"""The subtracted sky summed over the extraction aperture, in counts, that becomes BGFLUX (DY-2351)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.background_flux import (
    APERTURE_WIDTH_QC_NAME,
    aperture_width_px,
    background_counts,
)
from tests.factories import merged_spectrum, qc_row, qc_table

pytestmark = pytest.mark.unit

WAVES = [500.0, 600.0, 700.0]
FLUX = [20.0, 40.0, 60.0]
VARIANCE = [16.0, 64.0, 144.0]


def _aperture_qc(width: object) -> pd.DataFrame:
    return qc_row(recipeName="soxs-stare", name=APERTURE_WIDTH_QC_NAME, value=width, unit="px", comment="aperture")


def test_background_counts_is_a_flat_sky_times_the_aperture_width() -> None:
    # ARRANGE: A FLAT SKY OF 2.5 ELECTRONS PER PIXEL UNDER AN APERTURE OF 12 PIXELS
    spectrum = merged_spectrum(WAVES, FLUX, VARIANCE, sky=[2.5, 2.5, 2.5])

    # ACT
    counts = background_counts(spectrum, _aperture_qc(12))

    # ASSERT
    np.testing.assert_array_equal(counts, [30.0, 30.0, 30.0])


def test_background_counts_follows_a_sloping_sky_pixel_by_pixel() -> None:
    # ARRANGE
    spectrum = merged_spectrum(WAVES, FLUX, VARIANCE, sky=[1.0, 2.0, 4.0])

    # ACT
    counts = background_counts(spectrum, _aperture_qc(10))

    # ASSERT
    np.testing.assert_array_equal(counts, [10.0, 20.0, 40.0])


def test_background_counts_is_none_when_the_spectrum_has_no_sky_column() -> None:
    # ARRANGE: A NOD OR OFFSET SPECTRUM HAS NO SKY MODEL
    spectrum = merged_spectrum(WAVES, FLUX, VARIANCE)

    # ACT
    counts = background_counts(spectrum, _aperture_qc(12))

    # ASSERT
    assert counts is None


def test_background_counts_is_none_when_the_extraction_recorded_no_aperture() -> None:
    # ARRANGE: NO SKY MODEL WAS SUBTRACTED, SO THE EXTRACTION RECORDED NO APERTURE
    spectrum = merged_spectrum(WAVES, FLUX, VARIANCE, sky=[0.0, 0.0, 0.0])

    # ACT
    counts = background_counts(spectrum, qc_table())

    # ASSERT
    assert counts is None


def test_background_counts_is_none_without_a_qc_table() -> None:
    # ARRANGE
    spectrum = merged_spectrum(WAVES, FLUX, VARIANCE, sky=[1.0, 1.0, 1.0])

    # ACT
    counts = background_counts(spectrum, None)

    # ASSERT
    assert counts is None


def test_aperture_width_is_the_value_when_the_extraction_recorded_it_twice_and_the_rows_agree() -> None:
    # ARRANGE: THE TWO NOD POSITIONS OF A STARE-MODE NODDING SOF EACH RECORD THE WIDTH
    qc = pd.concat([_aperture_qc(12), _aperture_qc(12)], ignore_index=True)

    # ACT
    width = aperture_width_px(qc)

    # ASSERT
    assert width == 12.0


def test_aperture_width_raises_and_names_the_widths_when_the_recorded_rows_disagree() -> None:
    # ARRANGE
    qc = pd.concat([_aperture_qc(12), _aperture_qc(14)], ignore_index=True)

    # ACT, ASSERT
    with pytest.raises(ValueError, match=r"12.*14"):
        aperture_width_px(qc)


@pytest.mark.parametrize("badWidth", [0, -3, np.nan, "wide"], ids=["zero", "negative", "nan", "text"])
def test_aperture_width_is_none_when_the_recorded_width_is_not_a_positive_number(badWidth: object) -> None:
    # ARRANGE
    qc = _aperture_qc(badWidth)

    # ACT
    width = aperture_width_px(qc)

    # ASSERT
    assert width is None
