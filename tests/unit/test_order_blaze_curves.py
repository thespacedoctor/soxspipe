"""The flux standard measures a smooth correction curve for each listed order over its overlap (DY-2717).

In NIR order 24 the star's blaze falls toward the red faster than the flat lamp's, so after flat-fielding the order is
20-30% low over its overlap with order 23. The standard measures the curve catalogue / (order rate x response) in 5 nm
bins, pooled over the standard's extractions, the response product stores it, and science spectra multiply the order by
it before the merge. One bin outside the measured bins the curve is 1.0 again.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits

from soxspipe.commonutils.order_blaze_curves import (
    CURVES_EXTNAME,
    apply_order_curves,
    collect_curve_samples,
    curve_regions,
    measure_order_curves,
    order_curve,
    order_curves_hdu,
    read_curve_orders,
    read_order_curves,
    response_order_curves,
)
from tests.factories.order_curves import UNIT_COUNTS, nir_like_orders, order_24_tilt, synthetic_order

pytestmark = pytest.mark.unit

CURVE_SETTINGS = {"order-join-levels": {"nir": {"curve-orders": [24]}}}


def _flat_calibration(wavelength: np.ndarray) -> np.ndarray:
    """A RESPONSE x EXTINCTION / CATALOGUE THAT IS THE SAME AT EVERY WAVELENGTH"""
    return np.full(np.shape(wavelength), 1.0 / UNIT_COUNTS)


def test_the_listed_orders_are_read_from_the_arm_block() -> None:
    # ACT / ASSERT
    assert read_curve_orders(CURVE_SETTINGS, "NIR") == (24,)
    assert read_curve_orders(CURVE_SETTINGS, "VIS") == ()
    assert read_curve_orders({}, "NIR") == ()


def test_an_order_that_is_not_a_whole_number_is_refused() -> None:
    # ACT / ASSERT
    with pytest.raises(ValueError, match="curve-orders"):
        read_curve_orders({"order-join-levels": {"nir": {"curve-orders": ["24"]}}}, "NIR")


def test_the_red_overlap_region_returns_to_one_in_the_bin_just_outside_the_overlap() -> None:
    # ARRANGE
    orders = nir_like_orders()

    # ACT
    (region,) = curve_regions(orders, [23, 24], (24,))

    # ASSERT: THE OVERLAP STARTS AT 810.3 NM, SO THE BINS RUN FROM 810 NM TO 845 NM AND THE 1.0 NODE IS AT 807.5 NM
    assert region.order == 24
    assert (region.low, region.high, region.unitNode) == (810.0, 845.0, 807.5)


def test_an_order_that_is_not_listed_or_has_no_overlap_gets_no_region() -> None:
    # ARRANGE
    apart = pd.concat([synthetic_order(23, 845.0, 890.0), synthetic_order(24, 770.0, 840.6)], ignore_index=True)

    # ACT / ASSERT
    assert curve_regions(nir_like_orders(), [23, 24], (22,)) == ()
    assert curve_regions(apart, [23, 24], (24,)) == ()


def test_the_blue_overlap_region_of_the_red_order_returns_to_one_above_the_overlap() -> None:
    # ACT
    (region,) = curve_regions(nir_like_orders(), [23, 24], (23,))

    # ASSERT: THE OVERLAP ENDS AT 840.6 NM, SO THE BINS RUN FROM 810 NM TO 845 NM AND THE 1.0 NODE IS AT 847.5 NM
    assert (region.order, region.low, region.high, region.unitNode) == (23, 810.0, 845.0, 847.5)


def test_the_samples_are_the_listed_order_counts_per_pixel_in_its_region() -> None:
    # ARRANGE
    orders = nir_like_orders()

    # ACT
    (samples,) = collect_curve_samples(orders, [23, 24], (24,))

    # ASSERT
    assert samples.region.order == 24
    assert samples.wavelength.min() >= 810.0
    assert samples.wavelength.max() < 841.0
    assert np.allclose(samples.counts, UNIT_COUNTS * order_24_tilt(samples.wavelength))


def test_the_measured_curve_undoes_the_tilt_and_is_one_just_outside_the_overlap() -> None:
    # ARRANGE
    samples = collect_curve_samples(nir_like_orders(), [23, 24], (24,))

    # ACT
    curves = measure_order_curves(samples, _flat_calibration)

    # ASSERT
    curve = curves[24]
    assert curve.wavelength[0] == pytest.approx(807.5)
    assert curve.factor[0] == 1.0
    probe = np.array([812.5, 822.5, 837.5])
    assert curve.factor_at(probe) == pytest.approx(1.0 / order_24_tilt(probe), rel=0.01)
    assert curve.factor_at(np.array([790.0])) == pytest.approx([1.0])


def test_a_bin_whose_signal_to_noise_is_too_low_is_left_out() -> None:
    # ARRANGE: THE 825-830 NM BIN OF ORDER 24 IS PURE NOISE
    orders = nir_like_orders()
    noisy = (orders["order"] == 24) & orders["wavelengthMean"].between(825.0, 830.0)
    orders.loc[noisy, "varianceSpectrum"] = 1e12
    samples = collect_curve_samples(orders, [23, 24], (24,))

    # ACT
    curve = measure_order_curves(samples, _flat_calibration)[24]

    # ASSERT
    assert 827.5 not in curve.wavelength
    assert 822.5 in curve.wavelength


def test_the_curve_is_the_median_of_the_pooled_extractions() -> None:
    # ARRANGE: TWO UNTILTED EXTRACTIONS AND A THIRD 20% BRIGHTER EVERYWHERE
    same = collect_curve_samples(nir_like_orders(lambda w: np.ones(np.shape(w))), [23, 24], (24,))
    brighter = collect_curve_samples(nir_like_orders(lambda w: np.full(np.shape(w), 1.2)), [23, 24], (24,))

    # ACT
    curve = measure_order_curves((*same, *same, *brighter), _flat_calibration)[24]

    # ASSERT: THE MEDIAN OF EACH BIN IS THAT OF THE TWO MATCHING EXTRACTIONS
    assert curve.factor_at(np.array([812.5, 822.5, 837.5])) == pytest.approx(1.0, rel=1e-6)


def test_the_curve_is_absolute_so_a_low_response_raises_every_bin() -> None:
    # ARRANGE: THE RESPONSE IS 20% LOW AT EVERY WAVELENGTH, SO EVEN AN UNTILTED ORDER CALIBRATES 20% LOW
    samples = collect_curve_samples(nir_like_orders(lambda w: np.ones(np.shape(w))), [23, 24], (24,))

    def low_calibration(wavelength: np.ndarray) -> np.ndarray:
        return 0.8 * _flat_calibration(wavelength)

    # ACT
    curve = measure_order_curves(samples, low_calibration)[24]

    # ASSERT: EVERY MEASURED BIN IS 1 / 0.8, AND THE 1.0 NODE STAYS JUST OUTSIDE THE OVERLAP
    assert curve.factor_at(np.array([812.5, 822.5, 837.5])) == pytest.approx(1.25, rel=1e-6)
    assert curve.factor_at(np.array([807.5])) == pytest.approx([1.0])


def test_a_dropped_bin_next_to_the_unit_node_makes_the_curve_ramp_across_the_gap() -> None:
    # ARRANGE: THE 810-815 NM BIN OF ORDER 24, NEXT TO THE 1.0 NODE AT 807.5 NM, IS PURE NOISE
    orders = nir_like_orders()
    noisy = (orders["order"] == 24) & orders["wavelengthMean"].between(810.0, 815.0)
    orders.loc[noisy, "varianceSpectrum"] = 1e12
    samples = collect_curve_samples(orders, [23, 24], (24,))

    # ACT
    curve = measure_order_curves(samples, _flat_calibration)[24]

    # ASSERT: THE CURVE RUNS STRAIGHT FROM 1.0 AT 807.5 NM TO THE 817.5 NM BIN
    assert 812.5 not in curve.wavelength
    nextFactor = curve.factor[curve.wavelength.index(817.5)]
    assert curve.factor_at(np.array([812.5])) == pytest.approx([(1.0 + nextFactor) / 2.0])


def test_the_blue_overlap_of_a_redder_order_returns_to_one_above_its_measured_bins() -> None:
    # ARRANGE: ORDER 23 IS 20% LOW EVERYWHERE, AND ONLY ITS BLUE OVERLAP WITH ORDER 24 IS MEASURED
    orders = pd.concat([synthetic_order(23, 810.3, 890.0, 0.8), synthetic_order(24, 770.0, 840.6)], ignore_index=True)
    samples = collect_curve_samples(orders, [23, 24], (23,))

    # ACT
    curve = measure_order_curves(samples, _flat_calibration)[23]

    # ASSERT: 1.25 OVER THE OVERLAP, 1.0 FROM THE NODE AT 847.5 NM TO THE RED END OF THE ORDER
    assert curve.wavelength[-1] == pytest.approx(847.5)
    assert curve.factor[-1] == 1.0
    assert curve.factor_at(np.array([817.5, 837.5])) == pytest.approx(1.25, rel=1e-6)
    assert curve.factor_at(np.array([860.0, 889.0])) == pytest.approx(1.0)


def _three_orders(blueHigh: float) -> pd.DataFrame:
    """ORDERS 23 AND 25 AROUND AN ORDER 24 THAT IS 20% LOW AND RUNS FROM 800 NM TO 840.6 NM"""
    return pd.concat(
        [
            synthetic_order(23, 810.3, 890.0),
            synthetic_order(24, 800.0, 840.6, 0.8),
            synthetic_order(25, 760.0, blueHigh),
        ],
        ignore_index=True,
    )


def test_an_order_with_two_overlaps_gets_a_unit_node_beside_each() -> None:
    # ARRANGE: ORDER 25 ENDS AT 801 NM, SO ORDER 24 HAS A BLUE OVERLAP (800-805 NM) AND A RED ONE (810-845 NM)
    samples = collect_curve_samples(_three_orders(801.0), [23, 24, 25], (24,))

    # ACT
    curve = measure_order_curves(samples, _flat_calibration)[24]

    # ASSERT
    nodes = dict(zip(curve.wavelength, curve.factor, strict=True))
    assert nodes[802.5] == pytest.approx(1.25)
    assert nodes[807.5] == 1.0
    assert nodes[812.5] == pytest.approx(1.25)


def test_a_unit_node_wins_over_a_measured_bin_of_the_other_overlap() -> None:
    # ARRANGE: ORDER 25 ENDS AT 811 NM, SO THE BLUE BINS (800-815 NM) AND THE RED BINS (810-845 NM) OF ORDER 24 OVERLAP,
    # AND EACH REGION'S 1.0 NODE (817.5 AND 807.5 NM) FALLS ON A MEASURED BIN OF THE OTHER
    samples = collect_curve_samples(_three_orders(811.0), [23, 24, 25], (24,))
    regions = {(one.region.low, one.region.high, one.region.unitNode) for one in samples}
    assert regions == {(800.0, 815.0, 817.5), (810.0, 845.0, 807.5)}

    # ACT
    curve = measure_order_curves(samples, _flat_calibration)[24]

    # ASSERT
    nodes = dict(zip(curve.wavelength, curve.factor, strict=True))
    assert nodes[807.5] == 1.0
    assert nodes[817.5] == 1.0
    assert nodes[802.5] == pytest.approx(1.25)
    assert nodes[822.5] == pytest.approx(1.25)


def test_the_curve_is_stored_in_the_response_product_and_read_back(tmp_path: Path) -> None:
    # ARRANGE
    curves = {24: order_curve((807.5, 812.5, 817.5), (1.0, 1.1, 1.3), (0.0, 0.01, 0.02))}
    filePath = tmp_path / "RESP.fits"
    fits.HDUList([fits.PrimaryHDU(), order_curves_hdu(curves)]).writeto(filePath)

    # ACT
    readBack = read_order_curves(str(filePath))

    # ASSERT
    assert list(readBack) == [24]
    assert readBack[24].wavelength == pytest.approx((807.5, 812.5, 817.5))
    assert readBack[24].factor == pytest.approx((1.0, 1.1, 1.3))
    with fits.open(filePath) as hdul:
        assert hdul[CURVES_EXTNAME].columns.names == ["ORDER", "WAVE", "FACTOR", "FACTOR_ERR"]


def test_a_response_without_curves_applies_none_and_warns(tmp_path: Path, log: object) -> None:
    # ARRANGE: A RESPONSE MADE BEFORE DY-2717
    filePath = tmp_path / "RESP.fits"
    fits.HDUList([fits.PrimaryHDU()]).writeto(filePath)

    # ACT
    curves = response_order_curves(str(filePath), CURVE_SETTINGS, "NIR", log)

    # ASSERT
    assert curves is None
    warnings = [message for level, message in log.messages if level == "warning"]
    assert any("no order curve" in message for message in warnings)


def test_only_the_listed_orders_of_the_response_are_applied(tmp_path: Path, log: object) -> None:
    # ARRANGE: THE RESPONSE HOLDS CURVES FOR ORDERS 23 AND 24, THE SETTINGS LIST 24 AND 22
    curves = {
        23: order_curve((850.0, 855.0), (1.0, 2.0), (0.0, 0.0)),
        24: order_curve((807.5, 812.5), (1.0, 1.1), (0.0, 0.0)),
    }
    filePath = tmp_path / "RESP.fits"
    fits.HDUList([fits.PrimaryHDU(), order_curves_hdu(curves)]).writeto(filePath)
    settings = {"order-join-levels": {"nir": {"curve-orders": [24, 22]}}}

    # ACT
    applied = response_order_curves(str(filePath), settings, "NIR", log)

    # ASSERT
    assert list(applied) == [24]
    warnings = [message for level, message in log.messages if level == "warning"]
    assert any("order 22" in message for message in warnings)


def test_no_response_or_no_listed_order_reads_nothing(log: object) -> None:
    # ACT / ASSERT
    assert response_order_curves(False, CURVE_SETTINGS, "NIR", log) is None
    assert response_order_curves("/no/such/RESP.fits", {}, "NIR", log) is None
    assert log.messages == []


def test_the_curve_multiplies_only_its_order_and_scales_the_variance() -> None:
    # ARRANGE
    orders = nir_like_orders()
    curves = {24: order_curve((807.5, 837.5), (1.0, 2.0), (0.0, 0.0))}

    # ACT
    corrected = apply_order_curves(orders, curves)

    # ASSERT
    is24 = (orders["order"] == 24).to_numpy()
    expected = np.interp(orders["wavelengthMean"].to_numpy()[is24], (807.5, 837.5), (1.0, 2.0))
    ratio = corrected["extractedFluxOptimal"].to_numpy()[is24] / orders["extractedFluxOptimal"].to_numpy()[is24]
    assert ratio == pytest.approx(expected)
    assert corrected["varianceSpectrum"].to_numpy()[is24] == pytest.approx(expected**2)
    assert corrected.loc[~is24, "extractedFluxOptimal"].equals(orders.loc[~is24, "extractedFluxOptimal"])
    assert orders["varianceSpectrum"].eq(1.0).all()
