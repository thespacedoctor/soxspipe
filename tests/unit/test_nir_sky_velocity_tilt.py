"""Contracts for the own offset and slope of the red NIR orders on top of the shared sky velocity (DY-2502).

The shared velocity of ``nir_sky_velocity`` moves two overlapping orders by the same amount at one wavelength, so it
cannot follow a tilt along one order. From the order named by ``own-tilt-min-order`` up, each order gets the offset and
slope that the pixel model would give it, turned into a change of its velocity polynomial.
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.nir_sky_refit import (
    DEFAULT_SETTINGS,
    MAX_TIGHT_TOLERANCE_NM,
    MIN_OFFSET_LINES,
    SOURCE_GLOBAL,
    nir_order_sky_lines,
    order_geometry,
    read_sky_tuning_settings,
    sky_tuning_settings,
)
from soxspipe.commonutils.nir_sky_velocity import (
    fit_nir_sky_corrections,
    fit_velocity_model,
    sky_velocity,
    velocity_fit_rms_px,
)
from soxspipe.commonutils.sky_shift_error import NIR_VELOCITY_BASIS, NIR_VELOCITY_OFFSET_BASIS, nir_shift_error_for

pytestmark = pytest.mark.unit

ORDERS = list(range(12, 20))
FIRST_TILTED_ORDER = 15
RESOLVING_POWER = 12000.0
TRUTH = sky_velocity(centreNm=1400.0, halfRangeNm=500.0, coefficients=(1.2e-4, 3.0e-5))
# THE TILT ALONG EACH RED ORDER (px PER UNIT POSITION ALONG IT), OF MIXED SIGN SO THEY DO NOT AVERAGE INTO THE VELOCITY
TILTS_PX = {15: 1.0, 16: -1.0, 17: 0.8, 18: -0.9, 19: 1.1}
# THE FIT OF DEVELOP (acdf4eb2) TO ``_lines(tiltsPx=TILTS_PX)`` WITH NO TILT: COEFFICIENTS, RMS (px) AND LINES KEPT
DEVELOP_COEFFICIENTS = (0.00012437146187459602, 2.565653961200487e-05)
DEVELOP_RMS_PX = 0.011619696964565615
DEVELOP_N_LINES = 65
NO_TILT = sky_tuning_settings(ownCorrectionOrders=(), ownTiltMinOrder=None)
TILT = sky_tuning_settings(ownCorrectionOrders=())


def _geometry(dispersionSign: float = -1.0) -> dict[int, order_geometry]:
    """*orders every 100 nm from 1100 nm whose pixel scale grows with wavelength, as the NIR orders do*"""
    return {
        o: order_geometry(
            centreNm=1100.0 + 100.0 * (o - 12),
            halfRangeNm=40.0,
            dispersionNmPerPx=dispersionSign * (1100.0 + 100.0 * (o - 12)) / RESOLVING_POWER,
            medianPixelScaleNm=(1100.0 + 100.0 * (o - 12)) / RESOLVING_POWER,
        )
        for o in ORDERS
    }


def _lines(tiltsPx=None, offsetsPx=None, nLines=None, noisePx=0.01, seed=5, scaleChange=0.0) -> pd.DataFrame:
    """*matched lines moved by ``TRUTH``, and by a tilt and an offset of their own on the orders that have one*

    ``nLines`` maps an order to its number of lines, 20 for an order that is not named. ``scaleChange`` is the fraction
    by which the pixel scale of a row changes from the middle of its order to either end, as the scale does along an
    order.
    """
    tiltsPx = {} if tiltsPx is None else tiltsPx
    offsetsPx = {} if offsetsPx is None else offsetsPx
    nLines = {} if nLines is None else nLines
    rng = np.random.default_rng(seed)
    frames = []
    for o, geometry in _geometry().items():
        n = nLines.get(o, 20)
        scale = geometry.medianPixelScaleNm
        t = np.linspace(-0.9, 0.9, n)
        observed = geometry.centreNm + t * geometry.halfRangeNm
        rowScale = scale * (1.0 + scaleChange * t)
        ownNm = rowScale * (offsetsPx.get(o, 0.0) + tiltsPx.get(o, 0.0) * t)
        catalogue = observed * (1.0 + TRUTH.fraction_at(observed)) + ownNm + rng.normal(0.0, noisePx * rowScale, n)
        frames.append(
            pd.DataFrame({"order": o, "catalogueNm": catalogue, "observedNm": observed, "pixelScaleNm": rowScale})
        )
    return pd.concat(frames, ignore_index=True)


# A TILT OF 0.1 px ON ORDER 15 IS A VELOCITY OF ABOUT 1e-5 AT THE ORDER ENDS, SO ANY REAL TERM IS ABOVE THIS
MIN_OWN_CHANGE = 2.0e-6


def _own_change(result, order: int) -> float:
    """*the largest difference (unitless velocity) of an order's own velocity from the shared one over the order*"""
    geometry = _geometry()[order]
    grid = geometry.centreNm + np.linspace(-1.0, 1.0, 9) * geometry.halfRangeNm
    own = result.corrections[order].velocity.fraction_at(grid)
    return float(np.max(np.abs(own - result.velocity.fraction_at(grid))))


def _leftover_px(result, lines: pd.DataFrame, order: int) -> float:
    """*the rms (px) of the lines of ``order`` from their catalogue wavelengths once the order's correction is added*"""
    rows = lines[lines["order"] == order]
    observed = rows["observedNm"].to_numpy()
    corrected = observed + result.corrections[order].correction_nm(observed)
    offsetPx = (corrected - rows["catalogueNm"].to_numpy()) / rows["pixelScaleNm"].to_numpy()
    return float(np.sqrt(np.mean(offsetPx**2)))


# THE SETTING


def test_the_own_tilt_starts_at_order_15_by_default():
    # ACT
    fromBlock = read_sky_tuning_settings({})
    fromNothing = read_sky_tuning_settings(None)

    # ASSERT
    assert DEFAULT_SETTINGS["own-tilt-min-order"] == 15
    assert fromBlock.ownTiltMinOrder == 15
    assert fromNothing.ownTiltMinOrder == 15
    assert sky_tuning_settings().ownTiltMinOrder == 15


def test_a_null_own_tilt_setting_switches_the_tilt_off():
    # ACT
    settings = read_sky_tuning_settings({"own-tilt-min-order": None})

    # ASSERT
    assert settings.ownTiltMinOrder is None


def test_another_whole_order_number_is_accepted():
    # ACT
    settings = read_sky_tuning_settings({"own-tilt-min-order": 17})

    # ASSERT
    assert settings.ownTiltMinOrder == 17


@pytest.mark.parametrize("value", [-1, 14.5, True, "15", [15]])
def test_an_own_tilt_setting_that_is_not_a_whole_order_number_or_null_is_rejected(value):
    # ACT / ASSERT
    with pytest.raises(ValueError, match="own-tilt-min-order"):
        read_sky_tuning_settings({"own-tilt-min-order": value})


# THE FIT


@pytest.mark.parametrize("dispersionSign", [-1.0, 1.0])
def test_a_tilt_along_each_red_order_is_removed(dispersionSign):
    # ARRANGE
    lines = _lines(tiltsPx=TILTS_PX)
    geometry = _geometry(dispersionSign)

    # ACT
    tilted = fit_velocity_model(lines, geometry, TILT)
    shared = fit_velocity_model(lines, geometry, NO_TILT)

    # ASSERT
    for order in TILTS_PX:
        assert _leftover_px(shared, lines, order) > 0.4
        assert _leftover_px(tilted, lines, order) < 0.15


def test_an_offset_of_a_red_order_from_the_others_is_removed():
    # ARRANGE
    lines = _lines(offsetsPx={17: 0.7, 18: -0.5})

    # ACT
    tilted = fit_velocity_model(lines, _geometry(), TILT)
    shared = fit_velocity_model(lines, _geometry(), NO_TILT)

    # ASSERT
    for order in (17, 18):
        assert _leftover_px(shared, lines, order) > 0.3
        assert _leftover_px(tilted, lines, order) < 0.1


def test_the_shared_velocity_still_recovers_the_truth_with_tilted_orders():
    # ARRANGE
    lines = _lines(tiltsPx=TILTS_PX, offsetsPx={16: 0.4, 19: -0.4})
    grid = np.linspace(1000.0, 1900.0, 7)

    # ACT
    result = fit_velocity_model(lines, _geometry(), TILT)

    # ASSERT
    assert result.fallbackReason is None
    assert result.velocity.fraction_at(grid) == pytest.approx(TRUTH.fraction_at(grid), abs=4e-6)


def test_orders_below_the_setting_keep_the_shared_velocity_only():
    # ARRANGE
    lines = _lines(tiltsPx=TILTS_PX)

    # ACT
    result = fit_velocity_model(lines, _geometry(), TILT)

    # ASSERT
    for order in ORDERS:
        if order >= FIRST_TILTED_ORDER:
            assert _own_change(result, order) > MIN_OWN_CHANGE
        else:
            assert result.corrections[order].velocity == result.velocity


def test_a_higher_setting_leaves_the_orders_below_it_on_the_shared_velocity():
    # ARRANGE
    lines = _lines(tiltsPx=TILTS_PX)

    # ACT
    result = fit_velocity_model(lines, _geometry(), sky_tuning_settings(ownCorrectionOrders=(), ownTiltMinOrder=18))

    # ASSERT
    assert [o for o in ORDERS if _own_change(result, o) > MIN_OWN_CHANGE] == [18, 19]
    assert all(result.corrections[o].velocity == result.velocity for o in ORDERS if o < 18)


def test_the_tilt_follows_the_velocity_polynomial_degree():
    # ARRANGE
    lines = _lines(tiltsPx=TILTS_PX)
    grid = np.linspace(1000.0, 1900.0, 7)

    # ACT
    flat = fit_velocity_model(lines, _geometry(), sky_tuning_settings(ownCorrectionOrders=(), velocityDeg=0))

    # ASSERT
    assert flat.fallbackReason is None
    assert _leftover_px(flat, lines, 15) < 0.2
    assert len(flat.velocity.coefficients) == 1
    assert flat.corrections[15].velocity.fraction_at(grid).shape == grid.shape


def test_a_switched_off_tilt_gives_every_order_the_shared_velocity():
    # ARRANGE
    lines = _lines(tiltsPx=TILTS_PX)

    # ACT
    result = fit_velocity_model(lines, _geometry(), NO_TILT)

    # ASSERT
    assert all(correction.velocity == result.velocity for correction in result.corrections.values())


def test_a_switched_off_tilt_reproduces_the_fit_before_the_setting_existed():
    # ARRANGE
    lines = _lines(tiltsPx=TILTS_PX)

    # ACT
    result = fit_velocity_model(lines, _geometry(), NO_TILT)

    # ASSERT
    assert result.coefficients == pytest.approx(DEVELOP_COEFFICIENTS, rel=1e-9)
    assert result.rmsPx == pytest.approx(DEVELOP_RMS_PX, rel=1e-9)
    assert result.nLines == DEVELOP_N_LINES


def test_a_frame_with_no_order_at_or_above_the_setting_is_the_fit_with_the_tilt_off():
    # ARRANGE
    lines = _lines(tiltsPx=TILTS_PX)
    lines = lines[lines["order"] < FIRST_TILTED_ORDER]
    geometry = {o: g for o, g in _geometry().items() if o < FIRST_TILTED_ORDER}

    # ACT
    tilted = fit_velocity_model(lines, geometry, TILT)
    shared = fit_velocity_model(lines, geometry, NO_TILT)

    # ASSERT
    assert tilted.coefficients == shared.coefficients
    assert tilted.corrections == shared.corrections


def test_an_order_with_too_few_lines_for_a_slope_keeps_its_offset_only():
    # ARRANGE: 5 LINES ARE ENOUGH FOR AN OFFSET BUT BELOW slopeMinLines (8) FOR A SLOPE
    lines = _lines(offsetsPx={17: 0.8}, tiltsPx={17: 1.0}, nLines={17: MIN_OFFSET_LINES + 1})
    grid = np.array([1290.0, 1310.0])

    # ACT
    result = fit_velocity_model(lines, _geometry(), TILT)

    # ASSERT
    own = result.corrections[17].velocity.fraction_at(grid)
    shared = result.velocity.fraction_at(grid)
    assert own[0] - shared[0] == pytest.approx(own[1] - shared[1], rel=1e-9)
    assert abs(own[0] - shared[0]) > 1e-6
    assert result.corrections[17].perOrderSlopePx == 0.0
    assert result.corrections[17].perOrderOffsetPx == pytest.approx(0.8, abs=0.15)


def test_an_order_with_too_few_lines_for_an_offset_keeps_the_shared_velocity():
    # ARRANGE
    lines = _lines(offsetsPx={17: 0.8}, nLines={17: MIN_OFFSET_LINES - 1})

    # ACT
    result = fit_velocity_model(lines, _geometry(), TILT)

    # ASSERT
    assert result.corrections[17].velocity == result.velocity
    assert result.corrections[17].perOrderOffsetPx == 0.0


def test_an_order_without_lines_takes_the_shared_velocity():
    # ARRANGE
    lines = _lines(tiltsPx=TILTS_PX)
    lines = lines[lines["order"] != 17]

    # ACT
    result = fit_velocity_model(lines, _geometry(), TILT)

    # ASSERT
    assert result.corrections[17].velocity == result.velocity
    assert result.corrections[17].nLines == 0


def test_the_fit_rms_guard_still_falls_back_when_the_lines_scatter():
    # ARRANGE
    lines = _lines(tiltsPx=TILTS_PX, noisePx=2.0)

    # ACT
    result = fit_velocity_model(lines, _geometry(), TILT)

    # ASSERT
    assert result.corrections == {}
    assert "fit rms" in result.fallbackReason


def test_lines_at_one_wavelength_fall_back_as_rank_deficient_with_the_tilt_on():
    # ARRANGE: TWELVE LINES OF ORDER 16 AT ONE WAVELENGTH CANNOT FIX A VELOCITY POLYNOMIAL OF DEGREE 1
    lines = pd.DataFrame(
        {"order": 16, "catalogueNm": 1500.2, "observedNm": 1500.0, "pixelScaleNm": _geometry()[16].medianPixelScaleNm},
        index=range(12),
    )

    # ACT
    result = fit_velocity_model(lines, _geometry(), TILT)

    # ASSERT
    assert result.corrections == {}
    assert "rank-deficient" in result.fallbackReason


def test_the_orders_without_a_tilt_do_not_lose_lines_to_the_slope_fit_of_other_orders():
    # ARRANGE: A LINE OF ORDER 13 FAR FROM THE VELOCITY IS CLIPPED BY THE SHARED FIT, WHATEVER THE RED ORDERS DO
    lines = _lines(tiltsPx=TILTS_PX)
    farRow = lines.index[lines["order"] == 13][3]
    lines.loc[farRow, "catalogueNm"] += 40 * lines.loc[farRow, "pixelScaleNm"]

    # ACT
    result = fit_velocity_model(lines, _geometry(), TILT)

    # ASSERT
    assert bool(result.lines.loc[farRow, "clipped"])
    assert result.lines.loc[result.lines["order"] == 13, "clipped"].sum() == 1


def test_the_result_lines_carry_the_model_with_the_offsets_and_slopes():
    # ARRANGE
    lines = _lines(tiltsPx=TILTS_PX)

    # ACT
    result = fit_velocity_model(lines, _geometry(), TILT)

    # ASSERT: WHAT IS LEFT OF A TILT IS THE PART THAT THE SLOPE SHRINKS TOWARD ZERO, AT MOST 0.3 OF IT
    assert (result.lines["residualPx"] - result.lines["modelPx"]).abs().max() < 0.3 * max(TILTS_PX.values())
    assert not result.lines["clipped"].any()
    assert result.nLines == len(lines)


# THE CORRECTION THAT IS APPLIED IS THE MODEL THAT WAS FITTED


@pytest.mark.parametrize("dispersionSign", [-1.0, 1.0])
def test_the_applied_correction_is_the_fitted_model_at_every_line(dispersionSign):
    # ARRANGE: THE PIXEL SCALE CHANGES BY 30 % ALONG EVERY ORDER, SO THE px PER UNIT VELOCITY CHANGES ALONG IT TOO
    lines = _lines(tiltsPx=TILTS_PX, offsetsPx={16: 0.5, 18: -0.6}, scaleChange=0.3)
    geometry = _geometry(dispersionSign)

    # ACT
    result = fit_velocity_model(lines, geometry, TILT)

    # ASSERT
    fitted = result.lines
    for order, correction in result.corrections.items():
        rows = fitted[fitted["order"] == order]
        appliedNm = correction.correction_nm(rows["observedNm"].to_numpy(), rows["pixelScaleNm"].to_numpy())
        appliedPx = -np.sign(geometry[order].dispersionNmPerPx) * appliedNm / rows["pixelScaleNm"].to_numpy()
        assert appliedPx == pytest.approx(rows["modelPx"].to_numpy(), abs=1e-9)


# THE FIT RMS GUARD AND THE ERROR OF A TILTED ORDER (DY-2502, RULING OF THE REVIEW)


@pytest.mark.parametrize(
    ("offsetsPx", "developFallsBack"),
    [
        ({17: 1.5}, False),
        ({15: -2.0, 16: -1.0, 17: 0.0, 18: 1.0, 19: 2.0}, True),
        ({15: -2.5, 16: -1.5, 17: 1.5, 18: 2.5, 19: -0.5}, True),
    ],
)
def test_a_frame_that_develop_sends_to_fallback_still_falls_back_with_the_tilt_on(offsetsPx, developFallsBack):
    # ARRANGE: THE GUARD JUDGES THE SHARED VELOCITY ALONE, SO AN OFFSET THAT THE OWN TERMS COULD ABSORB DOES NOT HIDE IT
    lines = _lines(offsetsPx=offsetsPx)

    # ACT
    tilted = fit_velocity_model(lines, _geometry(), TILT)
    shared = fit_velocity_model(lines, _geometry(), NO_TILT)

    # ASSERT
    assert (shared.fallbackReason is not None) is developFallsBack
    assert (tilted.fallbackReason is not None) is developFallsBack
    if developFallsBack:
        assert tilted.fallbackReason == shared.fallbackReason
        assert tilted.corrections == {}


def test_a_real_offset_of_one_order_leaves_the_fit_in_place_and_is_absorbed_by_the_order():
    # ARRANGE
    lines = _lines(offsetsPx={17: 1.5})

    # ACT
    result = fit_velocity_model(lines, _geometry(), TILT)

    # ASSERT
    assert result.fallbackReason is None
    assert result.corrections[17].perOrderOffsetPx == pytest.approx(1.5, abs=0.1)
    assert _leftover_px(result, lines, 17) < 0.1


def test_a_tilted_order_with_an_offset_carries_the_standard_error_of_that_offset():
    # ARRANGE
    lines = _lines(offsetsPx={17: 0.8})

    # ACT
    result = fit_velocity_model(lines, _geometry(), TILT)

    # ASSERT
    assert result.corrections[17].offsetErrorPx > 0.0
    assert result.corrections[16].offsetErrorPx > 0.0
    assert result.corrections[14].offsetErrorPx is None


def test_an_order_with_too_few_lines_for_an_offset_has_no_offset_error():
    # ARRANGE
    lines = _lines(nLines={17: MIN_OFFSET_LINES - 1})

    # ACT
    result = fit_velocity_model(lines, _geometry(), TILT)

    # ASSERT
    assert result.corrections[17].offsetErrorPx is None


# THE QC AND ERROR CARDS


def test_a_tilted_order_is_still_a_global_order():
    # ARRANGE
    lines = _lines(tiltsPx=TILTS_PX)

    # ACT
    result = fit_velocity_model(lines, _geometry(), TILT)

    # ASSERT
    correction = result.corrections[16]
    assert correction.source == SOURCE_GLOBAL
    assert _own_change(result, 16) > MIN_OWN_CHANGE


def test_the_error_of_a_tilted_order_adds_the_offset_error_in_quadrature_to_the_scatter_times_its_dispersion():
    # ARRANGE
    lines = _lines(tiltsPx=TILTS_PX)
    result = fit_velocity_model(lines, _geometry(), TILT)
    correction = result.corrections[16]
    kept = result.lines[~result.lines["clipped"]]
    aboutModelPx = (kept["residualPx"] - kept["modelPx"]).to_numpy()

    # ACT
    rmsPx = velocity_fit_rms_px(result)
    error = nir_shift_error_for(
        correction.source, correction.offsetErrorPx, correction.geometry.dispersionNmPerPx, rmsPx, None, True
    )

    # ASSERT
    assert rmsPx == pytest.approx(math.sqrt(np.mean(aboutModelPx**2)))
    assert error.basis == NIR_VELOCITY_OFFSET_BASIS
    expectedPx = math.hypot(rmsPx, correction.offsetErrorPx)
    assert error.valueNm == pytest.approx(expectedPx * abs(correction.geometry.dispersionNmPerPx))


def test_the_error_of_an_order_below_the_setting_is_the_scatter_alone():
    # ARRANGE
    result = fit_velocity_model(_lines(tiltsPx=TILTS_PX), _geometry(), TILT)
    correction = result.corrections[13]
    rmsPx = velocity_fit_rms_px(result)

    # ACT
    error = nir_shift_error_for(
        correction.source, correction.offsetErrorPx, correction.geometry.dispersionNmPerPx, rmsPx, None, True
    )

    # ASSERT
    assert error.basis == NIR_VELOCITY_BASIS
    assert error.valueNm == pytest.approx(rmsPx * abs(correction.geometry.dispersionNmPerPx))


def test_the_shift_at_the_centre_of_a_tilted_order_includes_its_offset():
    # ARRANGE
    lines = _lines(offsetsPx={17: 0.8})
    tilted = fit_velocity_model(lines, _geometry(), TILT)
    shared = fit_velocity_model(lines, _geometry(), NO_TILT)

    # ACT
    shiftPx = tilted.corrections[17].shiftPx

    # ASSERT
    assert shiftPx - shared.corrections[17].shiftPx == pytest.approx(0.8, abs=0.3)
    assert math.isfinite(tilted.corrections[17].shift_nm)


# THE WHOLE CORRECTION, WITH THE MATCHING OF THE LINES ABOUT EACH FIT

ENTRY_OWN_ORDERS = (12,)
# THE RIGID SEED (px) THAT PUTS EVERY ORDER'S LINES CLOSE TO WHERE THE VELOCITY MOVES THEM
SEED_PX = 1.7


def _entry_lines(order: int) -> nir_order_sky_lines:
    """*the lines of an order: where ``TRUTH`` and its tilt put them, or for an own-correction order a motion*"""
    geometry = _geometry()[order]
    t = np.linspace(-0.9, 0.9, 12)
    catalogue = geometry.centreNm + t * geometry.halfRangeNm
    if order in ENTRY_OWN_ORDERS:
        peaks = catalogue + geometry.dispersionNmPerPx * SEED_PX
    else:
        tiltNm = geometry.medianPixelScaleNm * TILTS_PX.get(order, 0.0) * t
        peaks = (catalogue - tiltNm) / (1.0 + TRUTH.fraction_at(catalogue))
    return nir_order_sky_lines(
        order=order,
        peakNm=peaks,
        catalogueNm=catalogue,
        pixelScaleNm=np.full(12, geometry.medianPixelScaleNm),
        toleranceNm=MAX_TIGHT_TOLERANCE_NM,
    )


def test_the_tilt_of_the_red_orders_is_fitted_through_the_matching_of_the_lines():
    # ARRANGE
    orderLines = {o: _entry_lines(o) for o in ORDERS}
    settings = sky_tuning_settings(ownCorrectionOrders=ENTRY_OWN_ORDERS)

    # ACT
    result = fit_nir_sky_corrections(orderLines, _geometry(), SEED_PX, settings)

    # ASSERT
    assert result.fallbackReason is None
    for order in TILTS_PX:
        lines = result.lines[result.lines["order"] == order]
        assert _leftover_px(result, lines, order) < 0.2
    assert result.corrections[12].velocity is None
    assert [o for o in ORDERS if o not in ENTRY_OWN_ORDERS and result.corrections[o].velocity == result.velocity] == [
        13,
        14,
    ]


def test_the_tilt_off_gives_the_red_orders_the_shared_velocity_through_the_matching_of_the_lines():
    # ARRANGE
    orderLines = {o: _entry_lines(o) for o in ORDERS}
    settings = sky_tuning_settings(ownCorrectionOrders=ENTRY_OWN_ORDERS, ownTiltMinOrder=None)

    # ACT
    result = fit_nir_sky_corrections(orderLines, _geometry(), SEED_PX, settings)

    # ASSERT
    assert {result.corrections[o].velocity for o in ORDERS if o not in ENTRY_OWN_ORDERS} == {result.velocity}
