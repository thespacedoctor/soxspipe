"""The real-data stare gate's order-join trace check, run against synthetic rectified 2D spectra (DY-2654)."""

from __future__ import annotations

import math

import numpy as np
import pytest
from astropy.io import fits

from tests.real_data.join_trace import (
    CHECKED,
    CONTRAST_FLOOR,
    LOW_CONTRAST,
    TELLURIC,
    JoinTrace,
    join_problems,
    measure_join_traces,
    order_ranges,
)

pytestmark = pytest.mark.unit

SLIT_ROWS = 37
SLIT_STEP_ARCSEC = 0.329
SLIT_REFERENCE_PIXEL = 19.0
WAVE_STEP_NM = 0.05
OBJECT_SIGMA_ARCSEC = 0.6
# TWO ORDERS THAT OVERLAP FROM 548 TO 552 NM, SO THEIR JOIN SITS AT 550 NM
TWO_ORDERS = [(500.0, 552.0, 3), (548.0, 600.0, 2)]


def _header(waveStart: float, columns: int, isLog: bool = False) -> fits.Header:
    header = fits.Header()
    header["NAXIS1"] = columns
    header["NAXIS2"] = SLIT_ROWS
    header["CTYPE1"] = "AWAV-LOG" if isLog else "AWAV"
    header["CRVAL1"] = waveStart
    header["CDELT1"] = WAVE_STEP_NM
    header["CRPIX1"] = 1.0
    header["CTYPE2"] = "SLIT"
    header["CRVAL2"] = 0.0
    header["CDELT2"] = SLIT_STEP_ARCSEC
    header["CRPIX2"] = SLIT_REFERENCE_PIXEL
    return header


def _wave(header: fits.Header) -> np.ndarray:
    pixels = np.arange(header["NAXIS1"]) + 1
    return header["CRVAL1"] + header["CDELT1"] * (pixels - header["CRPIX1"])


def _slit() -> np.ndarray:
    return (np.arange(SLIT_ROWS) + 1 - SLIT_REFERENCE_PIXEL) * SLIT_STEP_ARCSEC


def _image(wave: np.ndarray, centreAt, peakFlux: float = 100.0, noise: float = 0.0) -> np.ndarray:
    """A Gaussian object along the slit whose centre (arcsec) is `centreAt(wavelength)`."""
    slit = _slit()[:, None]
    centres = np.array([centreAt(w) for w in wave])[None, :]
    image = peakFlux * np.exp(-0.5 * ((slit - centres) / OBJECT_SIGMA_ARCSEC) ** 2)
    if noise:
        image = image + np.random.default_rng(1).normal(0.0, noise, image.shape)
    return image


def _flat_quality(image: np.ndarray) -> np.ndarray:
    return np.zeros(image.shape, dtype=np.int32)


def test_order_ranges_sorts_the_orders_by_wavelength_and_ignores_non_finite_wavelengths() -> None:
    # ARRANGE
    orders = np.array([4, 4, 1, 1, 1, 3])
    wave = np.array([700.0, 850.0, 540.0, np.nan, 680.0, 420.0])

    # ACT
    ranges = order_ranges(orders, wave)

    # ASSERT
    assert ranges == [(420.0, 420.0, 3), (540.0, 680.0, 1), (700.0, 850.0, 4)]


def test_measures_the_slit_offset_of_the_object_across_a_join() -> None:
    # ARRANGE: THE OBJECT SITS AT +0.4 ARCSEC IN THE BLUE ORDER AND -0.3 ARCSEC IN THE RED ORDER
    header = _header(500.0, 2000)
    wave = _wave(header)
    image = _image(wave, lambda w: 0.4 if w < 550.0 else -0.3)
    ranges = TWO_ORDERS

    # ACT
    joins = measure_join_traces(image, _flat_quality(image), header, ranges)

    # ASSERT
    assert len(joins) == 1
    join = joins[0]
    assert (join.blueOrder, join.redOrder) == (3, 2)
    assert join.middle == pytest.approx(550.0)
    assert join.bluePeak == pytest.approx(0.4, abs=0.05)
    assert join.redPeak == pytest.approx(-0.3, abs=0.05)
    assert join.offset == pytest.approx(-0.7, abs=0.05)
    assert join.status == CHECKED


def test_the_parabola_refines_the_peak_between_slit_rows() -> None:
    # ARRANGE: A CENTRE HALF-WAY BETWEEN TWO SLIT ROWS
    header = _header(500.0, 2000)
    wave = _wave(header)
    halfway = 0.5 * SLIT_STEP_ARCSEC
    image = _image(wave, lambda w: halfway)

    # ACT
    join = measure_join_traces(image, _flat_quality(image), header, TWO_ORDERS)[0]

    # ASSERT
    assert join.bluePeak == pytest.approx(halfway, abs=0.03)
    assert join.offset == pytest.approx(0.0, abs=0.01)


def test_reads_a_log_lambda_wavelength_axis() -> None:
    # ARRANGE: ON A LOG AXIS CDELT IS THE STEP AT CRVAL, SO THE GRID REACHES FURTHER THAN THE LINEAR ONE
    header = _header(500.0, 2000, isLog=True)
    pixels = np.arange(2000) + 1
    wave = 500.0 * np.exp(WAVE_STEP_NM / 500.0 * (pixels - 1))
    image = _image(wave, lambda w: 1.0 if w < 560.0 else 0.0)

    # ACT
    join = measure_join_traces(image, _flat_quality(image), header, [(500.0, 562.0, 3), (558.0, 600.0, 2)])[0]

    # ASSERT
    assert join.bluePeak == pytest.approx(1.0, abs=0.05)
    assert join.redPeak == pytest.approx(0.0, abs=0.05)


def test_bad_quality_cells_are_left_out_of_the_profile() -> None:
    # ARRANGE: A BRIGHT FLAGGED COSMIC AT THE SLIT END WOULD OTHERWISE WIN THE PEAK
    header = _header(500.0, 2000)
    wave = _wave(header)
    image = _image(wave, lambda w: 0.0)
    image[0, :] = 1e6
    quality = _flat_quality(image)
    quality[0, :] = 1

    # ACT
    join = measure_join_traces(image, quality, header, TWO_ORDERS)[0]

    # ASSERT
    assert join.bluePeak == pytest.approx(0.0, abs=0.05)
    assert join.redPeak == pytest.approx(0.0, abs=0.05)


def test_a_join_with_a_window_in_a_telluric_band_is_not_checked() -> None:
    # ARRANGE: THE RED WINDOW OF A JOIN AT 1342 NM REACHES INTO THE 1340-1450 NM BAND
    header = _header(1300.0, 2000)
    wave = _wave(header)
    image = _image(wave, lambda w: 0.0)

    # ACT
    join = measure_join_traces(image, _flat_quality(image), header, [(1300.0, 1344.0, 15), (1341.0, 1390.0, 14)])[0]

    # ASSERT
    assert join.status == TELLURIC
    # THE OFFSET IS STILL MEASURED, SO THE GATE CAN REPORT IT
    assert math.isfinite(join.offset)


def test_a_join_whose_profile_is_noise_is_low_contrast() -> None:
    # ARRANGE: NO OBJECT, ONLY NOISE
    header = _header(500.0, 2000)
    wave = _wave(header)
    image = _image(wave, lambda w: 0.0, peakFlux=0.0, noise=1.0)

    # ACT
    join = measure_join_traces(image, _flat_quality(image), header, TWO_ORDERS)[0]

    # ASSERT
    assert join.contrast < CONTRAST_FLOOR
    assert join.status == LOW_CONTRAST


def test_a_window_with_no_good_cells_gives_no_peak_and_is_low_contrast() -> None:
    # ARRANGE: EVERY CELL OF THE RED ORDER IS FLAGGED
    header = _header(500.0, 2000)
    wave = _wave(header)
    image = _image(wave, lambda w: 0.0)
    quality = _flat_quality(image)
    quality[:, wave > 550.0] = 1

    # ACT
    join = measure_join_traces(image, quality, header, TWO_ORDERS)[0]

    # ASSERT
    assert math.isnan(join.redPeak)
    assert math.isnan(join.offset)
    assert math.isnan(join.contrast)
    assert join.status == LOW_CONTRAST


def test_one_join_per_pair_of_neighbouring_orders() -> None:
    # ARRANGE
    header = _header(500.0, 4000)
    wave = _wave(header)
    image = _image(wave, lambda w: 0.0)
    ranges = [(500.0, 552.0, 3), (548.0, 602.0, 2), (598.0, 690.0, 1)]

    # ACT
    joins = measure_join_traces(image, _flat_quality(image), header, ranges)

    # ASSERT
    assert [(join.blueOrder, join.redOrder) for join in joins] == [(3, 2), (2, 1)]
    assert [join.label for join in joins] == ["3-2@550.0", "2-1@600.0"]


def _join(offset: float, contrast: float = 100.0, isTelluric: bool = False) -> JoinTrace:
    return JoinTrace(
        blueOrder=3,
        redOrder=2,
        middle=550.0,
        bluePeak=0.0,
        redPeak=offset,
        contrast=contrast,
        isTelluric=isTelluric,
    )


def test_join_problems_is_empty_when_every_checked_join_lines_up() -> None:
    # ARRANGE: ONE GOOD JOIN, AND A TELLURIC JOIN WHOSE LARGE OFFSET DOES NOT COUNT
    joins = [_join(0.2), _join(-5.8, isTelluric=True)]

    # ACT
    problems = join_problems(joins, expectedChecked=1, offsetLimit=0.5, isAsserted=True)

    # ASSERT
    assert problems == []


def test_join_problems_names_a_misaligned_join_and_a_wrong_checked_count() -> None:
    # ARRANGE
    joins = [_join(0.9), _join(0.1, contrast=1.5)]

    # ACT
    problems = join_problems(joins, expectedChecked=2, offsetLimit=0.5, isAsserted=True)

    # ASSERT
    assert len(problems) == 2
    assert "1 joins checked, expected 2" in problems[0]
    assert "3-2@550.0: +0.900 arcsec" in problems[1]


def test_join_problems_counts_a_nan_offset_as_misaligned() -> None:
    # ARRANGE
    joins = [_join(float("nan"))]

    # ACT
    problems = join_problems(joins, expectedChecked=1, offsetLimit=0.5, isAsserted=True)

    # ASSERT
    assert len(problems) == 1
    assert "3-2@550.0" in problems[0]


def test_join_problems_is_empty_for_a_report_only_arm_whatever_the_joins_read() -> None:
    # ARRANGE: THE CI VIS JOINS OF DY-2711, MISALIGNED BY UP TO 1.8 ARCSEC
    joins = [_join(-1.363), _join(-1.795), _join(0.498)]

    # ACT
    problems = join_problems(joins, expectedChecked=0, offsetLimit=0.5, isAsserted=False)

    # ASSERT
    assert problems == []
