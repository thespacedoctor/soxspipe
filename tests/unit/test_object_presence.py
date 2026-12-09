"""Unit tests for the object test of a stare frame before it is stacked (DY-2446)."""

from __future__ import annotations

import numpy as np
import pytest

from soxspipe.commonutils.object_presence import frame_presence, slit_profile_contrast, stacked_frame_mask
from soxspipe.recipes.stare_object_check import DEFAULT_MIN_CONTRAST

pytestmark = pytest.mark.unit

SLIT_LENGTH = 11.0
BIN_WIDTH = 0.25
SLIT_END_MARGIN = 2.0
ORDERS = (11, 12, 13, 14)
PIXELS_PER_ORDER = 40000
SKY_LEVEL = 200.0
SKY_NOISE = 15.0
# GAUSSIAN FWHM TO SIGMA
FWHM_TO_SIGMA = 2.355
# A CONTRAST CLEARLY ABOVE, AND ONE CLEARLY BELOW, ANY SENSIBLE THRESHOLD
CLEAR_OBJECT_CONTRAST = 50
SKY_ONLY_CONTRAST = 5


def _frame_pixels(
    objectPeak: float, seed: int = 1, objectCentre: float = 0.0, seeingArcsec: float = 0.6
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Pixels of a frame of flat sky with noise, and a Gaussian object of the given peak (e-) on the slit."""
    rng = np.random.default_rng(seed)
    slitPosition = np.tile(rng.uniform(-SLIT_LENGTH / 2, SLIT_LENGTH / 2, PIXELS_PER_ORDER), len(ORDERS))
    order = np.repeat(ORDERS, PIXELS_PER_ORDER)
    sigma = seeingArcsec / FWHM_TO_SIGMA
    objectFlux = objectPeak * np.exp(-0.5 * ((slitPosition - objectCentre) / sigma) ** 2)
    flux = SKY_LEVEL + objectFlux + rng.normal(0.0, SKY_NOISE, slitPosition.size)
    return flux, slitPosition, order


def _contrast(flux: np.ndarray, slitPosition: np.ndarray, order: np.ndarray) -> float:
    return slit_profile_contrast(flux, slitPosition, order, SLIT_LENGTH, BIN_WIDTH, SLIT_END_MARGIN)


def test_a_frame_with_a_bright_object_has_a_high_contrast() -> None:
    # ARRANGE
    pixels = _frame_pixels(objectPeak=100.0)

    # ACT
    contrast = _contrast(*pixels)

    # ASSERT
    assert contrast > CLEAR_OBJECT_CONTRAST


@pytest.mark.parametrize("seed", [1, 2, 3, 4, 5])
def test_a_frame_of_sky_only_has_a_low_contrast(seed: int) -> None:
    # ARRANGE
    pixels = _frame_pixels(objectPeak=0.0, seed=seed)

    # ACT
    contrast = _contrast(*pixels)

    # ASSERT
    assert contrast < SKY_ONLY_CONTRAST


def test_a_faint_object_below_the_pixel_noise_passes_the_default_threshold() -> None:
    """The peak is a third of the pixel noise, but the profile is the median of hundreds of pixels per bin."""
    # ARRANGE
    pixels = _frame_pixels(objectPeak=SKY_NOISE / 3)

    # ACT
    contrast = _contrast(*pixels)

    # ASSERT
    assert contrast > DEFAULT_MIN_CONTRAST


def test_an_object_off_the_slit_centre_is_found() -> None:
    # ARRANGE
    pixels = _frame_pixels(objectPeak=50.0, objectCentre=-2.5)

    # ACT
    contrast = _contrast(*pixels)

    # ASSERT
    assert contrast > CLEAR_OBJECT_CONTRAST


def test_nan_pixels_and_pixels_beyond_the_slit_are_ignored() -> None:
    # ARRANGE
    flux, slitPosition, order = _frame_pixels(objectPeak=0.0)
    expected = _contrast(flux, slitPosition, order)
    rng = np.random.default_rng(9)
    extraFlux = np.concatenate([flux, np.full(500, np.nan), rng.normal(1e5, 10.0, 500)])
    extraSlit = np.concatenate([slitPosition, np.zeros(500), np.full(500, SLIT_LENGTH)])
    extraOrder = np.concatenate([order, np.full(1000, ORDERS[0])])

    # ACT
    contrast = _contrast(extraFlux, extraSlit, extraOrder)

    # ASSERT
    assert contrast == pytest.approx(expected)


def test_light_at_the_slit_ends_is_left_out() -> None:
    """The slit illumination falls off at the slit ends, which gives a step in the profile of an empty frame."""
    # ARRANGE
    flux, slitPosition, order = _frame_pixels(objectPeak=0.0)
    expected = _contrast(flux, slitPosition, order)
    slitEnd = np.abs(slitPosition) > SLIT_LENGTH / 2 - SLIT_END_MARGIN
    flux = np.where(slitEnd, flux + 500.0, flux)

    # ACT
    contrast = _contrast(flux, slitPosition, order)

    # ASSERT
    assert contrast == pytest.approx(expected)


def test_the_contrast_is_nan_when_no_order_has_enough_pixels() -> None:
    # ARRANGE
    flux, slitPosition, order = (np.ones(10), np.linspace(-5, 5, 10), np.full(10, 11))

    # ACT
    contrast = _contrast(flux, slitPosition, order)

    # ASSERT
    assert np.isnan(contrast)


def test_only_the_frames_with_an_object_are_stacked() -> None:
    # ARRANGE
    presences = [
        frame_presence("a.fits", 40.0, True),
        frame_presence("b.fits", 1.0, False),
        frame_presence("c.fits", 30.0, True),
    ]

    # ACT
    mask = stacked_frame_mask(presences)

    # ASSERT
    assert mask == (True, False, True)


def test_every_frame_is_stacked_when_none_has_an_object() -> None:
    # ARRANGE
    presences = [frame_presence("a.fits", 1.0, False), frame_presence("b.fits", 2.0, False)]

    # ACT
    mask = stacked_frame_mask(presences)

    # ASSERT
    assert mask == (True, True)
