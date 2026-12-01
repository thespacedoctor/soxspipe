"""The noise-gated knot split of the sky b-spline fit (DY-2505)."""

from __future__ import annotations

import numpy as np
import pytest

from soxspipe.commonutils.subtract_sky import (
    STRUCTURE_SUB_BINS,
    _structure_chi2_limit,
    _structure_split_knots,
)

pytestmark = pytest.mark.unit

POINTS_PER_INTERVAL = 600
INTERVAL_COUNT = 50


def _grid(seed: int = 1) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    wavelength = np.sort(rng.uniform(500.0, 550.0, POINTS_PER_INTERVAL * INTERVAL_COUNT))
    knots = np.linspace(500.0, 550.0, INTERVAL_COUNT + 1)[1:-1]
    z = rng.standard_normal(wavelength.size)
    return wavelength, z, knots


def test_pure_noise_residuals_split_almost_no_interval() -> None:
    wavelength, z, knots = _grid()

    newKnots = _structure_split_knots(wavelength, z, knots, minPointsPerInterval=100, noiseScale=1.0)

    assert newKnots.size <= 1


def test_an_interval_with_structure_is_split_at_its_median_wavelength() -> None:
    wavelength, z, knots = _grid()
    # A 0.5-SIGMA DIP IN THE FIRST QUARTER OF THE INTERVAL BETWEEN THE 10TH AND 11TH KNOT
    inInterval = (wavelength >= knots[9]) & (wavelength < knots[10])
    firstQuarter = inInterval & (wavelength < knots[9] + 0.25 * (knots[10] - knots[9]))
    z[firstQuarter] -= 0.5

    newKnots = _structure_split_knots(wavelength, z, knots, minPointsPerInterval=100, noiseScale=1.0)

    assert newKnots.size >= 1
    assert np.any(np.isclose(newKnots, np.median(wavelength[inInterval])))


def test_an_interval_with_too_few_points_is_not_split() -> None:
    wavelength, z, knots = _grid()
    z[(wavelength >= knots[9]) & (wavelength < knots[10])] += 3.0

    newKnots = _structure_split_knots(
        wavelength, z, knots, minPointsPerInterval=POINTS_PER_INTERVAL * 2, noiseScale=1.0
    )

    assert newKnots.size == 0


def test_a_larger_measured_noise_scale_raises_the_gate() -> None:
    wavelength, z, knots = _grid()
    inInterval = (wavelength >= knots[9]) & (wavelength < knots[10])
    firstQuarter = inInterval & (wavelength < knots[9] + 0.25 * (knots[10] - knots[9]))
    z[firstQuarter] -= 0.5

    newKnots = _structure_split_knots(wavelength, z, knots, minPointsPerInterval=100, noiseScale=3.0)

    assert newKnots.size == 0


def test_the_end_intervals_outside_the_knots_are_tested_too() -> None:
    wavelength, z, knots = _grid()
    beforeFirst = wavelength < knots[0]
    z[beforeFirst & (wavelength < 500.0 + 0.25 * (knots[0] - 500.0))] += 0.6

    newKnots = _structure_split_knots(wavelength, z, knots, minPointsPerInterval=100, noiseScale=1.0)

    assert np.any(np.isclose(newKnots, np.median(wavelength[beforeFirst])))


def test_no_knots_treats_the_whole_order_as_one_interval() -> None:
    wavelength, z, _ = _grid()
    z[wavelength < 510.0] += 0.2

    newKnots = _structure_split_knots(wavelength, z, np.array([]), minPointsPerInterval=100, noiseScale=1.0)

    np.testing.assert_allclose(newKnots, [np.median(wavelength)])


def test_unsorted_input_gives_the_same_split() -> None:
    wavelength, z, knots = _grid()
    z[(wavelength >= knots[9]) & (wavelength < knots[9] + 0.2)] -= 0.5
    order = np.random.default_rng(3).permutation(wavelength.size)

    sortedKnots = _structure_split_knots(wavelength, z, knots, minPointsPerInterval=100, noiseScale=1.0)
    shuffledKnots = _structure_split_knots(wavelength[order], z[order], knots, minPointsPerInterval=100, noiseScale=1.0)

    np.testing.assert_array_equal(sortedKnots, shuffledKnots)


def test_non_finite_residuals_are_ignored() -> None:
    wavelength, z, knots = _grid()
    z[::7] = np.nan

    newKnots = _structure_split_knots(wavelength, z, knots, minPointsPerInterval=100, noiseScale=1.0)

    assert newKnots.size <= 1


def test_a_weak_misfit_over_the_whole_order_splits_intervals_through_the_pooled_test() -> None:
    wavelength, z, knots = _grid()
    # 0.12 SIGMA PER PIXEL ON ONE HALF OF EVERY INTERVAL: TOO WEAK FOR ONE INTERVAL, CLEAR OVER FIFTY
    edges = np.concatenate(([500.0], knots, [550.0]))
    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        z[(wavelength >= lo) & (wavelength < lo + 0.5 * (hi - lo))] += 0.12

    newKnots = _structure_split_knots(wavelength, z, knots, minPointsPerInterval=100, noiseScale=1.0)

    assert newKnots.size >= INTERVAL_COUNT // 4


def test_strong_misfits_in_a_few_intervals_do_not_split_the_pure_noise_intervals() -> None:
    wavelength, z, knots = _grid()
    structured = [3, 17, 31]
    for index in structured:
        inInterval = (wavelength >= knots[index]) & (wavelength < knots[index] + 0.25 * (knots[1] - knots[0]))
        z[inInterval] += 2.0

    newKnots = _structure_split_knots(wavelength, z, knots, minPointsPerInterval=100, noiseScale=1.0)

    assert newKnots.size <= len(structured) + 1


def test_isolated_outliers_such_as_cosmic_rays_do_not_split_an_interval() -> None:
    wavelength, z, knots = _grid()
    inInterval = np.flatnonzero((wavelength >= knots[9]) & (wavelength < knots[10]))
    z[inInterval[:3]] = 400.0

    newKnots = _structure_split_knots(wavelength, z, knots, minPointsPerInterval=100, noiseScale=1.0)

    assert not np.any(np.isclose(newKnots, np.median(wavelength[inInterval])))


def test_the_chi2_limit_is_the_false_split_quantile_for_the_sub_bin_count() -> None:
    from scipy.stats import chi2

    assert _structure_chi2_limit() == pytest.approx(chi2.isf(1e-3, STRUCTURE_SUB_BINS))
