"""Contracts for the pure NIR global sky-line fit that replaces per-order median shifts (DY-1968)."""

from __future__ import annotations

import copy
import pickle

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.nir_sky_refit import (
    DOUBLET_MERGE_GAP_NM,
    MAX_GLOBAL_RMS_PX,
    MAX_TIGHT_TOLERANCE_NM,
    MIN_GLOBAL_LINES,
    MIN_OFFSET_LINES,
    MIN_OWN_SEED_LINES,
    SLOPE_SHRINK_LINES,
    apply_sky_corrections,
    fit_nir_sky_model,
    fit_with_iterated_matching,
    geometry_from_rows,
    global_seed_px,
    match_peaks_to_catalogue,
    match_tolerance_nm,
    merge_doublet_lines,
    nir_order_sky_lines,
    order_geometry,
    own_seeds_px,
    read_sky_tuning_settings,
    sky_tuning_settings,
)
from soxspipe.commonutils.ug_wavelength_transfer import detector_px_to_nm_shift

pytestmark = pytest.mark.unit

ORDERS = list(range(11, 19))
ORDER_MID = 14.5
ORDER_HALF = 3.5
HALF_RANGE_NM = 40.0
PIXEL_SCALE_NM = 0.06
# KNOWN MODEL (px): A0 + A1 * m + A2 * t, WITH m THE ORDER NORMALISED TO [-1, 1] AND t THE POSITION ALONG THE ORDER
A0, A1, A2 = -3.5, 0.6, 0.4
SETTINGS = sky_tuning_settings()


def _geometry() -> dict[int, order_geometry]:
    # THE SIGN OF THE DISPERSION ALTERNATES, SO THE SIGN CONVENTION IS EXERCISED IN BOTH DIRECTIONS
    return {
        o: order_geometry(
            centreNm=1000.0 + 100.0 * (o - 11),
            halfRangeNm=HALF_RANGE_NM,
            dispersionNmPerPx=PIXEL_SCALE_NM * (1 if o % 2 else -1),
            medianPixelScaleNm=PIXEL_SCALE_NM,
        )
        for o in ORDERS
    }


def _model_px(order: int, t: np.ndarray, extraSlope: float = 0.0) -> np.ndarray:
    return A0 + A1 * (order - ORDER_MID) / ORDER_HALF + (A2 + extraSlope) * t


def _lines(
    orders=ORDERS,
    perOrder: int = 10,
    tRange=(-0.9, 0.9),
    noisePx: float = 0.02,
    extraSlopes: dict | None = None,
    offsets: dict | None = None,
    seed: int = 7,
) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    geometry = _geometry()
    frames = []
    for o in orders:
        t = np.linspace(tRange[0], tRange[1], perOrder)
        px = _model_px(o, t, (extraSlopes or {}).get(o, 0.0)) + (offsets or {}).get(o, 0.0)
        px = px + rng.normal(0.0, noisePx, perOrder)
        observed = geometry[o].centreNm + t * HALF_RANGE_NM
        shiftNm = detector_px_to_nm_shift(px, geometry[o].dispersionNmPerPx)
        frames.append(pd.DataFrame({"order": o, "catalogueNm": observed + shiftNm, "observedNm": observed}))
    return pd.concat(frames, ignore_index=True)


# SETTINGS


def test_settings_default_to_the_shipped_values_when_the_block_is_missing():
    # ACT
    settings = read_sky_tuning_settings(None)

    # ASSERT
    assert settings == sky_tuning_settings(
        globalFit=True,
        orderDeg=1,
        alongOrderDeg=1,
        slopeMinLines=8,
        clipSigma=3.0,
        ownCorrectionOrders=(10, 11, 12),
        velocityDeg=1,
    )


def test_settings_read_every_key_of_the_block():
    # ARRANGE
    block = {
        "global-fit": False,
        "order-deg": 2,
        "along-order-deg": 0,
        "slope-min-lines": 12,
        "clip-sigma": 2.5,
        "own-correction-orders": [12, 10],
        "velocity-deg": 2,
    }

    # ACT
    settings = read_sky_tuning_settings(block)

    # ASSERT
    assert settings == sky_tuning_settings(
        globalFit=False,
        orderDeg=2,
        alongOrderDeg=0,
        slopeMinLines=12,
        clipSigma=2.5,
        ownCorrectionOrders=(10, 12),
        velocityDeg=2,
    )


def test_settings_accept_an_empty_list_of_own_correction_orders():
    # ACT
    settings = read_sky_tuning_settings({"own-correction-orders": []})

    # ASSERT
    assert settings.ownCorrectionOrders == ()


@pytest.mark.parametrize(
    "block",
    [
        {"clip-sigma": float("nan")},
        {"clip-sigma": float("inf")},
        {"clip-sigma": 0},
        {"clip-sigma": "3"},
        {"global-fit": "False"},
        {"order-deg": -1},
        {"order-deg": 1.5},
        {"order-deg": True},
        {"along-order-deg": 9},
        {"slope-min-lines": 2},
        {"unknown-key": 1},
        {"own-correction-orders": 10},
        {"own-correction-orders": "10, 11"},
        {"own-correction-orders": [10, 11.5]},
        {"own-correction-orders": [10, True]},
        {"own-correction-orders": [10, 10]},
        {"velocity-deg": -1},
        {"velocity-deg": 4},
        {"velocity-deg": 1.5},
    ],
)
def test_settings_reject_values_that_cannot_drive_a_fit(block):
    # ACT / ASSERT
    with pytest.raises(ValueError, match="sky-tuning"):
        read_sky_tuning_settings(block)


# FITTING


def test_fit_recovers_the_known_order_and_along_order_model():
    # ARRANGE
    lines = _lines()

    # ACT
    result = fit_nir_sky_model(lines, _geometry(), SETTINGS)

    # ASSERT
    assert result.fallbackReason is None
    assert set(result.corrections) == set(ORDERS)
    for o, correction in result.corrections.items():
        assert correction.shiftPx == pytest.approx(_model_px(o, np.array(0.0)), abs=0.02)
        assert correction.slope_px == pytest.approx(A2, abs=0.03)
    assert result.coefficients[0] == pytest.approx(A0, abs=0.02)
    assert result.coefficients[1] == pytest.approx(A1, abs=0.02)
    assert result.coefficients[2] == pytest.approx(A2, abs=0.02)
    assert result.rmsPx < 0.05


def test_fit_clips_outlier_lines_and_reports_the_clip_fraction():
    # ARRANGE
    lines = _lines()
    geometry = _geometry()
    badRows = [3, 17, 40, 62]
    for row in badRows:
        o = int(lines.loc[row, "order"])
        lines.loc[row, "catalogueNm"] += detector_px_to_nm_shift(2.0, geometry[o].dispersionNmPerPx)

    # ACT
    result = fit_nir_sky_model(lines, geometry, SETTINGS)

    # ASSERT
    assert result.fallbackReason is None
    assert result.coefficients[0] == pytest.approx(A0, abs=0.03)
    assert result.clipFraction == pytest.approx(len(badRows) / len(lines))
    assert sorted(result.lines.index[result.lines["clipped"]]) == badRows


def test_order_with_two_lines_takes_the_global_shift_and_slope():
    # ARRANGE
    lines = _lines(orders=[o for o in ORDERS if o != 15])
    twoLines = _lines(orders=[15], perOrder=2)
    lines = pd.concat([lines, twoLines], ignore_index=True)

    # ACT
    result = fit_nir_sky_model(lines, _geometry(), SETTINGS)

    # ASSERT
    correction = result.corrections[15]
    assert correction.nLines == 2
    assert correction.perOrderSlopePx == 0.0
    assert correction.shiftPx == pytest.approx(_model_px(15, np.array(0.0)), abs=0.03)


def test_order_without_lines_still_gets_the_model_shift():
    # ARRANGE
    lines = _lines(orders=[o for o in ORDERS if o != 18])

    # ACT
    result = fit_nir_sky_model(lines, _geometry(), SETTINGS)

    # ASSERT
    correction = result.corrections[18]
    assert correction.nLines == 0
    assert correction.shiftPx == pytest.approx(_model_px(18, np.array(0.0)), abs=0.05)


def test_well_sampled_order_gets_a_shrunk_per_order_slope():
    # ARRANGE
    extra = 0.8
    lines = _lines(extraSlopes={12: extra}, perOrder=10)
    lines = pd.concat([lines[lines["order"] != 12], _lines(orders=[12], perOrder=20, extraSlopes={12: extra})])

    # ACT
    result = fit_nir_sky_model(lines.reset_index(drop=True), _geometry(), SETTINGS)

    # ASSERT
    correction = result.corrections[12]
    shrink = correction.nLines / (correction.nLines + SLOPE_SHRINK_LINES)
    assert correction.nLines == 20
    assert 0.0 < correction.perOrderSlopePx < extra
    assert correction.perOrderSlopePx == pytest.approx(extra * shrink, rel=0.1)
    assert correction.slope_px == pytest.approx(result.coefficients[2] + correction.perOrderSlopePx, abs=1e-9)


def test_order_whose_lines_cover_less_than_half_the_order_gets_no_per_order_slope():
    # ARRANGE
    lines = _lines(orders=[o for o in ORDERS if o != 12])
    narrow = _lines(orders=[12], perOrder=14, tRange=(0.0, 0.4), extraSlopes={12: 0.8})
    lines = pd.concat([lines, narrow], ignore_index=True)

    # ACT
    result = fit_nir_sky_model(lines, _geometry(), SETTINGS)

    # ASSERT
    assert result.corrections[12].perOrderSlopePx == 0.0


def test_order_with_fewer_lines_than_the_minimum_gets_no_per_order_slope():
    # ARRANGE
    lines = _lines(orders=[o for o in ORDERS if o != 12])
    few = _lines(orders=[12], perOrder=SETTINGS.slopeMinLines - 1, extraSlopes={12: 0.8})
    lines = pd.concat([lines, few], ignore_index=True)

    # ACT
    result = fit_nir_sky_model(lines, _geometry(), SETTINGS)

    # ASSERT
    assert result.corrections[12].perOrderSlopePx == 0.0


def test_too_few_lines_falls_back_with_a_reason_and_no_corrections():
    # ARRANGE
    lines = _lines(orders=ORDERS[:2], perOrder=(MIN_GLOBAL_LINES - 1) // 2)

    # ACT
    result = fit_nir_sky_model(lines, _geometry(), SETTINGS)

    # ASSERT
    assert result.corrections == {}
    assert "sky lines" in result.fallbackReason
    assert str(MIN_GLOBAL_LINES) in result.fallbackReason


def test_scatter_above_the_limit_falls_back_with_a_reason():
    # ARRANGE
    lines = _lines(noisePx=4.0 * MAX_GLOBAL_RMS_PX, perOrder=12)

    # ACT
    result = fit_nir_sky_model(lines, _geometry(), SETTINGS)

    # ASSERT
    assert result.corrections == {}
    assert "rms" in result.fallbackReason


def test_a_single_order_cannot_fit_an_order_dependence_and_falls_back():
    # ARRANGE
    lines = _lines(orders=[14], perOrder=30)

    # ACT
    result = fit_nir_sky_model(lines, _geometry(), SETTINGS)

    # ASSERT
    assert result.corrections == {}
    assert "rank" in result.fallbackReason


def test_a_line_from_an_order_without_geometry_is_rejected():
    # ARRANGE
    lines = _lines()
    lines.loc[0, "order"] = 99

    # ACT / ASSERT
    with pytest.raises(ValueError, match="99"):
        fit_nir_sky_model(lines, _geometry(), SETTINGS)


def test_fit_leaves_the_input_lines_unchanged():
    # ARRANGE
    lines = _lines()
    before = lines.copy()

    # ACT
    fit_nir_sky_model(lines, _geometry(), SETTINGS)

    # ASSERT
    pd.testing.assert_frame_equal(lines, before)


def test_result_lines_carry_the_residual_before_and_the_model_after():
    # ARRANGE
    lines = _lines()

    # ACT
    result = fit_nir_sky_model(lines, _geometry(), SETTINGS)

    # ASSERT
    assert {"order", "catalogueNm", "observedNm", "residualPx", "modelPx", "clipped"} <= set(result.lines.columns)
    after = result.lines["residualPx"] - result.lines["modelPx"]
    assert np.abs(after).max() < 0.1
    assert np.abs(result.lines["residualPx"]).max() > 1.0


# CORRECTIONS


def test_correction_adds_the_nm_shift_row_by_row_from_the_local_dispersion():
    # ARRANGE
    result = fit_nir_sky_model(_lines(), _geometry(), SETTINGS)
    correction = result.corrections[12]
    geometry = _geometry()[12]
    wavelengths = geometry.centreNm + np.array([-0.5, 0.0, 0.5]) * HALF_RANGE_NM
    pixelScales = np.array([0.054, 0.06, 0.066])

    # ACT
    shifts = correction.correction_nm(wavelengths, pixelScales)

    # ASSERT
    t = np.array([-0.5, 0.0, 0.5])
    expectedPx = correction.shiftPx + correction.slope_px * t
    localDispersion = geometry.dispersionNmPerPx * pixelScales / geometry.medianPixelScaleNm
    assert shifts == pytest.approx(-localDispersion * expectedPx)
    assert correction.shift_nm == pytest.approx(shifts[1] * geometry.medianPixelScaleNm / pixelScales[1])


def test_correction_without_pixel_scales_uses_the_median_dispersion():
    # ARRANGE
    result = fit_nir_sky_model(_lines(), _geometry(), SETTINGS)
    correction = result.corrections[13]

    # ACT
    shift = correction.correction_nm(np.array([_geometry()[13].centreNm]))

    # ASSERT
    assert shift[0] == pytest.approx(correction.shift_nm)


def test_applying_corrections_returns_a_new_frame_and_leaves_unlisted_orders_alone():
    # ARRANGE
    result = fit_nir_sky_model(_lines(), _geometry(), SETTINGS)
    geometry = _geometry()
    frame = pd.DataFrame(
        {
            "order": [11, 11, 12, 99],
            "wavelengthMean": [geometry[11].centreNm, geometry[11].centreNm + 10, geometry[12].centreNm, 1500.0],
            "pixelScaleNm": PIXEL_SCALE_NM,
        }
    )
    before = frame.copy()

    # ACT
    shifted = apply_sky_corrections(frame, result.corrections)

    # ASSERT
    pd.testing.assert_frame_equal(frame, before)
    assert shifted is not frame
    expected = result.corrections[11].correction_nm(frame.loc[:1, "wavelengthMean"].to_numpy(), None)
    assert (shifted["wavelengthMean"] - frame["wavelengthMean"]).iloc[:2].to_numpy() == pytest.approx(expected)
    assert shifted.loc[3, "wavelengthMean"] == 1500.0


def test_corrections_survive_pickling_and_deep_copy():
    # ARRANGE
    result = fit_nir_sky_model(_lines(), _geometry(), SETTINGS)
    correction = result.corrections[14]

    # ACT
    unpickled = pickle.loads(pickle.dumps(correction))  # noqa: S301 - ROUND-TRIPS AN OBJECT THIS TEST BUILT
    copied = copy.deepcopy(correction)

    # ASSERT
    assert unpickled == correction
    assert copied == correction


# GEOMETRY


def test_geometry_is_read_from_an_orders_rows():
    # ARRANGE
    wavelengths = pd.Series([1000.0, 1010.0, np.nan, 1020.0])
    pixelScales = pd.Series([0.05, 0.06, np.nan, 0.07])

    # ACT
    geometry = geometry_from_rows(wavelengths, pixelScales, -0.06)

    # ASSERT
    assert geometry == order_geometry(
        centreNm=1010.0, halfRangeNm=10.0, dispersionNmPerPx=-0.06, medianPixelScaleNm=0.06
    )


def test_geometry_of_an_order_without_wavelengths_is_rejected():
    # ACT / ASSERT
    with pytest.raises(ValueError, match="wavelength"):
        geometry_from_rows(pd.Series([np.nan]), pd.Series([0.06]), 0.06)


# MATCHING


def test_peaks_match_the_nearest_catalogue_line_within_the_tolerance():
    # ARRANGE
    catalogue = np.array([1500.0, 1501.0, 1502.0])
    peaks = np.array([1500.03, 1501.5, 1501.98])

    # ACT
    peakIndex, catalogueIdx = match_peaks_to_catalogue(peaks, catalogue, toleranceNm=0.1)

    # ASSERT
    assert peakIndex.tolist() == [0, 2]
    assert catalogueIdx.tolist() == [0, 2]


def test_a_line_half_a_nanometre_away_is_not_matched_to_a_neighbour_after_seeding():
    # ARRANGE
    catalogue = np.array([1500.0, 1500.47])
    peaks = np.array([1500.0 + 0.02])

    # ACT
    peakIndex, catalogueIdx = match_peaks_to_catalogue(peaks, catalogue, toleranceNm=MAX_TIGHT_TOLERANCE_NM)

    # ASSERT
    assert catalogueIdx.tolist() == [0]


def test_a_peak_between_two_catalogue_lines_is_matched_once():
    # ARRANGE
    catalogue = np.array([1500.00, 1500.08])
    peaks = np.array([1500.05])

    # ACT
    peakIndex, catalogueIdx = match_peaks_to_catalogue(peaks, catalogue, toleranceNm=0.1)

    # ASSERT
    assert peakIndex.tolist() == [0]
    assert catalogueIdx.tolist() == [1]


def test_matching_with_no_peaks_or_no_catalogue_returns_nothing():
    # ACT
    noPeaks = match_peaks_to_catalogue(np.array([]), np.array([1500.0]), toleranceNm=0.1)
    noCatalogue = match_peaks_to_catalogue(np.array([1500.0]), np.array([]), toleranceNm=0.1)

    # ASSERT
    assert noPeaks[0].size == noPeaks[1].size == noCatalogue[0].size == noCatalogue[1].size == 0


def test_tolerance_scales_with_the_arc_rms_and_is_capped():
    # ACT
    tight = match_tolerance_nm(arcRmsPx=0.2, dispersionNmPerPx=-0.06)
    capped = match_tolerance_nm(arcRmsPx=5.0, dispersionNmPerPx=0.06)

    # ASSERT
    assert tight == pytest.approx(2.5 * 0.2 * 0.06)
    assert capped == MAX_TIGHT_TOLERANCE_NM


def test_tolerance_without_an_arc_rms_is_the_cap():
    # ACT / ASSERT
    assert match_tolerance_nm(arcRmsPx=None, dispersionNmPerPx=0.06) == MAX_TIGHT_TOLERANCE_NM
    assert match_tolerance_nm(arcRmsPx=float("nan"), dispersionNmPerPx=0.06) == MAX_TIGHT_TOLERANCE_NM


# DOUBLET CATALOGUE LINES (DY-1974)


def test_the_two_components_of_a_doublet_become_one_line_at_their_centroid():
    # ARRANGE: THE 1700.4 nm OH DOUBLET, WITH A LINE 7 nm AWAY
    catalogue = np.array([1700.3767, 1700.4429, 1707.3632])

    # ACT
    merged = merge_doublet_lines(catalogue)

    # ASSERT
    assert merged.centreNm.tolist() == pytest.approx([(1700.3767 + 1700.4429) / 2, 1707.3632])


def test_a_merged_line_carries_the_distance_to_its_outermost_component_and_a_single_line_has_none():
    # ARRANGE
    catalogue = np.array([1700.3767, 1700.4429, 1707.3632])

    # ACT
    merged = merge_doublet_lines(catalogue)

    # ASSERT
    assert merged.halfWidthNm.tolist() == pytest.approx([(1700.4429 - 1700.3767) / 2, 0.0])


def test_lines_a_merge_gap_or_more_apart_stay_separate_and_a_chain_merges_whole():
    # ARRANGE: 0.19 nm GAPS CHAIN INTO ONE LINE, A GAP OF MORE THAN THE MERGE GAP DOES NOT JOIN
    catalogue = np.array([1500.0, 1500.19, 1500.38, 1500.38 + DOUBLET_MERGE_GAP_NM + 0.01])

    # ACT
    merged = merge_doublet_lines(catalogue)

    # ASSERT
    assert merged.centreNm.tolist() == pytest.approx([1500.19, 1500.38 + DOUBLET_MERGE_GAP_NM + 0.01])
    assert merged.halfWidthNm.tolist() == pytest.approx([0.19, 0.0])


def test_lines_exactly_a_merge_gap_apart_stay_separate():
    # ARRANGE: A BASE OF 0 KEEPS THE GAP EXACT; 1500 + GAP - 1500 ROUNDS ABOVE IT AND WOULD HIDE A ">" BUG
    catalogue = np.array([0.0, DOUBLET_MERGE_GAP_NM])

    # ACT
    merged = merge_doublet_lines(catalogue)

    # ASSERT
    assert merged.centreNm.size == 2
    assert merged.halfWidthNm.tolist() == [0.0, 0.0]


def test_an_uneven_chain_carries_the_distance_from_its_centre_to_the_farthest_component():
    # ARRANGE: THE MEAN SITS AT 1500.07, SO THE FAR COMPONENT IS 0.13 nm AWAY, NOT HALF THE 0.2 nm SPAN
    catalogue = np.array([1500.0, 1500.01, 1500.2])

    # ACT
    merged = merge_doublet_lines(catalogue)

    # ASSERT
    assert merged.centreNm.tolist() == pytest.approx([1500.07])
    assert merged.halfWidthNm.tolist() == pytest.approx([0.13])


def test_a_peak_on_the_far_component_of_an_uneven_chain_is_still_that_line():
    # ARRANGE
    lines = merge_doublet_lines(np.array([1500.0, 1500.01, 1500.2]))

    # ACT
    peakIndex, catalogueIndex = match_peaks_to_catalogue(np.array([1500.2]), lines.centreNm, 0.001 + lines.halfWidthNm)

    # ASSERT
    assert peakIndex.tolist() == [0]
    assert catalogueIndex.tolist() == [0]


def test_merging_drops_non_finite_catalogue_wavelengths():
    # ARRANGE: A NaN MUST NOT CHAIN ONTO THE LAST LINE AND TURN ITS CENTRE INTO NaN
    catalogue = np.array([1700.3767, np.nan, 1700.4429, np.inf])

    # ACT
    merged = merge_doublet_lines(catalogue)

    # ASSERT
    assert merged.centreNm.tolist() == pytest.approx([(1700.3767 + 1700.4429) / 2])
    assert np.isfinite(merged.halfWidthNm).all()


@pytest.mark.parametrize(
    "halfWidthNm",
    [
        np.zeros(3),
        np.zeros(1),
        np.array([0.0, np.nan]),
        np.array([0.0, np.inf]),
        np.array([0.0, -np.inf]),
        np.array([0.0, -0.01]),
        np.zeros((2, 1)),
    ],
    ids=["too-long", "too-short", "nan", "inf", "minus-inf", "negative", "two-dimensional"],
)
def test_order_sky_lines_reject_half_widths_that_do_not_fit_the_catalogue(halfWidthNm):
    # ACT / ASSERT
    with pytest.raises(ValueError, match="halfWidthNm"):
        nir_order_sky_lines(
            11,
            np.array([1700.0]),
            np.array([1700.0, 1710.0]),
            np.array([PIXEL_SCALE_NM]),
            0.04,
            halfWidthNm=halfWidthNm,
        )


def test_merging_sorts_the_lines_and_leaves_its_input_alone():
    # ARRANGE
    catalogue = np.array([1707.3752, 1700.4429, 1707.3632, 1700.3767])
    before = catalogue.copy()

    # ACT
    merged = merge_doublet_lines(catalogue)

    # ASSERT
    assert merged.centreNm.tolist() == pytest.approx([1700.4098, 1707.3692])
    assert catalogue.tolist() == before.tolist()


def test_merging_no_lines_returns_no_lines():
    # ACT
    merged = merge_doublet_lines(np.array([]))

    # ASSERT
    assert merged.centreNm.size == merged.halfWidthNm.size == 0


def test_matching_takes_a_tolerance_for_each_catalogue_line():
    # ARRANGE: BOTH PEAKS ARE 0.05 nm FROM THEIR LINE, WHICH THE FIRST LINE'S TOLERANCE ALLOWS AND THE SECOND'S DOES NOT
    catalogue = np.array([1500.0, 1501.0])
    peaks = np.array([1500.05, 1501.05])

    # ACT
    peakIndex, catalogueIdx = match_peaks_to_catalogue(peaks, catalogue, toleranceNm=np.array([0.06, 0.04]))

    # ASSERT
    assert (peakIndex.tolist(), catalogueIdx.tolist()) == ([0], [0])


def _doublet_order_lines(
    order: int, halfWidthNm: float, merged: bool, toleranceNm: float = 0.04
) -> nir_order_sky_lines:
    """*the order's sky lines, each an unresolved doublet with components ``halfWidthNm`` either side*"""
    geometry = _geometry()[order]
    centres = geometry.centreNm + np.linspace(-0.9, 0.9, 12) * HALF_RANGE_NM
    components = np.sort(np.concatenate([centres - halfWidthNm, centres + halfWidthNm]))
    peaks = centres + geometry.dispersionNmPerPx * _model_px(order, np.linspace(-0.9, 0.9, 12))
    if not merged:
        return nir_order_sky_lines(order, peaks, components, np.full(12, PIXEL_SCALE_NM), toleranceNm)
    lines = merge_doublet_lines(components)
    return nir_order_sky_lines(
        order, peaks, lines.centreNm, np.full(12, PIXEL_SCALE_NM), toleranceNm, halfWidthNm=lines.halfWidthNm
    )


def test_merged_doublets_recover_the_shift_that_matching_one_component_biases():
    # ARRANGE: EVERY SKY LINE IS A BLEND CENTRED BETWEEN COMPONENTS 0.07 nm EITHER SIDE (THE 0.14 nm DOUBLET AT 1724 nm)
    perComponent = {o: _doublet_order_lines(o, 0.07, merged=False, toleranceNm=MAX_TIGHT_TOLERANCE_NM) for o in ORDERS}
    perDoublet = {o: _doublet_order_lines(o, 0.07, merged=True, toleranceNm=MAX_TIGHT_TOLERANCE_NM) for o in ORDERS}

    # ACT
    biased = fit_with_iterated_matching(perComponent, _geometry(), _seed_px(), SETTINGS)
    merged = fit_with_iterated_matching(perDoublet, _geometry(), _seed_px(), SETTINGS)

    # ASSERT
    assert merged.fallbackReason is None
    assert merged.rmsPx < 0.01
    for o in ORDERS:
        assert merged.corrections[o].shiftPx == pytest.approx(_model_px(o, np.array(0.0)), abs=0.02)
    assert biased.fallbackReason is not None or biased.rmsPx > 10 * merged.rmsPx


def test_a_peak_on_one_component_of_a_merged_doublet_is_still_that_line():
    # ARRANGE: THE PEAKS SIT ON THE RED COMPONENT, 0.07 nm FROM THE CENTROID, BEYOND THE 0.04 nm TOLERANCE
    def on_red_component(order: int, useWidth: bool) -> nir_order_sky_lines:
        lines = _doublet_order_lines(order, 0.07, merged=True)
        return nir_order_sky_lines(
            order,
            lines.peakNm + 0.07,
            lines.catalogueNm,
            lines.pixelScaleNm,
            lines.toleranceNm,
            halfWidthNm=lines.halfWidthNm if useWidth else None,
        )

    withWidth = {o: on_red_component(o, True) for o in ORDERS}
    withoutWidth = {o: on_red_component(o, False) for o in ORDERS}

    # ACT
    matchedWith = fit_with_iterated_matching(withWidth, _geometry(), _seed_px(), SETTINGS, iterations=1)
    matchedWithout = fit_with_iterated_matching(withoutWidth, _geometry(), _seed_px(), SETTINGS, iterations=1)

    # ASSERT
    # THE RIGID SEED IS A LITTLE OFF THE MODEL AT THE ENDS OF THE ORDERS, SO A FEW LINES FALL OUTSIDE EVEN THE WIDTH
    assert len(matchedWith.lines) >= 11 * len(ORDERS)
    assert len(matchedWithout.lines) < len(matchedWith.lines) / 2


# SEEDING


def test_seed_is_the_weighted_median_shift_of_the_line_rich_orders():
    # ARRANGE: ORDER 15 IS LINE-RICH BUT ALIASED; ORDERS 20 AND 21 HAVE FEW LINES AND ARE LEFT OUT
    dispersions = dict.fromkeys([11, 12, 13, 15, 20, 21], 0.06)
    shiftsNm = {11: -0.21, 12: -0.22, 13: -0.20, 15: 0.47, 20: -0.60, 21: -0.55}
    lineCounts = {11: 20, 12: 24, 13: 22, 15: 21, 20: 2, 21: 1}

    # ACT
    seedPx = global_seed_px(shiftsNm, lineCounts, dispersions)

    # ASSERT
    assert seedPx == pytest.approx(0.21 / 0.06, abs=0.2)


def test_seed_skips_orders_without_a_dispersion_or_lines():
    # ARRANGE
    shiftsNm = {11: -0.2, 12: 0.0}

    # ACT
    seedPx = global_seed_px(shiftsNm, {11: 10, 12: 0}, {11: 0.05})

    # ASSERT
    assert seedPx == pytest.approx(4.0)


def test_seed_is_none_when_no_order_has_lines():
    # ACT / ASSERT
    assert global_seed_px({11: 0.0}, {11: 0}, {11: 0.05}) is None


# ITERATED MATCHING


def _order_lines(
    order: int,
    perOrder: int = 12,
    extraSlope: float = 0.0,
    extraCatalogueOffsetsNm=(),
    toleranceNm: float = MAX_TIGHT_TOLERANCE_NM,
    offset: float = 0.0,
) -> nir_order_sky_lines:
    geometry = _geometry()[order]
    t = np.linspace(-0.9, 0.9, perOrder)
    catalogue = geometry.centreNm + t * HALF_RANGE_NM
    shiftPx = _model_px(order, t, extraSlope) + offset
    peaks = catalogue + geometry.dispersionNmPerPx * shiftPx
    extras = np.array([catalogue[3] + offset for offset in extraCatalogueOffsetsNm], dtype=float)
    return nir_order_sky_lines(
        order=order,
        peakNm=peaks,
        catalogueNm=np.concatenate([catalogue, extras]),
        pixelScaleNm=np.full(perOrder, PIXEL_SCALE_NM),
        toleranceNm=toleranceNm,
    )


def _seed_px() -> float:
    return A0


def test_iterated_matching_fits_every_order_from_a_rigid_seed_near_the_truth():
    # ARRANGE
    orderLines = {o: _order_lines(o) for o in ORDERS}

    # ACT
    result = fit_with_iterated_matching(orderLines, _geometry(), _seed_px(), SETTINGS)

    # ASSERT
    assert result.fallbackReason is None
    assert result.nLines == 12 * len(ORDERS)
    assert result.rmsPx < 0.01
    for o in ORDERS:
        assert result.corrections[o].shiftPx == pytest.approx(_model_px(o, np.array(0.0)), abs=0.02)


def test_second_iteration_recovers_lines_a_rigid_seed_misses_on_an_order_with_a_shape_error():
    # ARRANGE: ORDER 12 DEVIATES BY UP TO 2.2 px AT ITS ENDS, BEYOND THE 1.7 px RIGID-SEED TOLERANCE
    orderLines = {o: _order_lines(o, perOrder=24) for o in ORDERS if o != 12}
    orderLines[12] = _order_lines(12, perOrder=24, extraSlope=2.5)

    # ACT
    rigidOnly = fit_with_iterated_matching(orderLines, _geometry(), _seed_px(), SETTINGS, iterations=1)
    iterated = fit_with_iterated_matching(orderLines, _geometry(), _seed_px(), SETTINGS)

    # ASSERT
    assert rigidOnly.corrections[12].nLines < 24
    assert iterated.corrections[12].nLines == 24
    assert iterated.corrections[12].perOrderSlopePx > 1.0


def test_a_catalogue_line_half_a_nanometre_from_the_true_one_does_not_pull_the_order_after_seeding():
    # ARRANGE
    orderLines = {o: _order_lines(o) for o in ORDERS if o != 15}
    orderLines[15] = _order_lines(15, extraCatalogueOffsetsNm=(0.47, -0.47))

    # ACT
    result = fit_with_iterated_matching(orderLines, _geometry(), _seed_px(), SETTINGS)

    # ASSERT
    assert result.fallbackReason is None
    assert result.corrections[15].nLines == 12
    assert result.corrections[15].shiftPx == pytest.approx(_model_px(15, np.array(0.0)), abs=0.02)


def test_an_order_with_no_lines_still_gets_the_model_shift_from_iterated_matching():
    # ARRANGE
    orderLines = {o: _order_lines(o) for o in ORDERS if o != 18}

    # ACT
    result = fit_with_iterated_matching(orderLines, _geometry(), _seed_px(), SETTINGS)

    # ASSERT
    assert result.corrections[18].nLines == 0
    assert result.corrections[18].shiftPx == pytest.approx(_model_px(18, np.array(0.0)), abs=0.05)


def test_iterated_matching_without_a_seed_falls_back_with_a_reason():
    # ARRANGE
    orderLines = {o: _order_lines(o) for o in ORDERS}

    # ACT
    result = fit_with_iterated_matching(orderLines, _geometry(), None, SETTINGS)

    # ASSERT
    assert result.corrections == {}
    assert "seed" in result.fallbackReason


def test_iterated_matching_with_too_few_lines_falls_back_with_a_reason():
    # ARRANGE
    orderLines = {14: _order_lines(14, perOrder=MIN_GLOBAL_LINES - 1)}

    # ACT
    result = fit_with_iterated_matching(orderLines, _geometry(), _seed_px(), SETTINGS)

    # ASSERT
    assert result.corrections == {}
    assert str(MIN_GLOBAL_LINES) in result.fallbackReason


# PER-ORDER OFFSETS (A GENUINE OFFSET OF AN ORDER'S ARC SOLUTION AGAINST THE DETECTOR SHIFT)


def _with_order(order: int, perOrder: int, **kwargs) -> pd.DataFrame:
    others = _lines(orders=[o for o in ORDERS if o != order])
    return pd.concat([others, _lines(orders=[order], perOrder=perOrder, **kwargs)], ignore_index=True)


def _truth_px(order: int) -> float:
    return float(_model_px(order, np.array(0.0)))


def test_an_order_with_a_large_genuine_offset_is_corrected_and_the_others_are_not_biased():
    # ARRANGE
    lines = _with_order(12, 12, offsets={12: 8.0})

    # ACT
    result = fit_nir_sky_model(lines, _geometry(), SETTINGS)

    # ASSERT
    assert result.fallbackReason is None
    assert result.corrections[12].shiftPx == pytest.approx(_truth_px(12) + 8.0, abs=0.3)
    assert result.corrections[12].nLines >= 10
    for o in ORDERS:
        if o != 12:
            assert result.corrections[o].shiftPx == pytest.approx(_truth_px(o), abs=0.05)


def test_an_order_with_a_one_pixel_offset_and_many_lines_gets_most_of_it():
    # ARRANGE
    lines = _with_order(13, 18, offsets={13: 1.0}, noisePx=0.1)

    # ACT
    result = fit_nir_sky_model(lines, _geometry(), SETTINGS)

    # ASSERT
    assert result.corrections[13].shiftPx - _truth_px(13) >= 0.75
    for o in ORDERS:
        if o != 13:
            assert result.corrections[o].shiftPx == pytest.approx(_truth_px(o), abs=0.05)


def test_an_order_with_scatter_but_no_real_offset_keeps_almost_none_of_it():
    # ARRANGE
    lines = _with_order(14, 6, noisePx=0.2, seed=11)

    # ACT
    result = fit_nir_sky_model(lines, _geometry(), SETTINGS)

    # ASSERT
    assert abs(result.corrections[14].perOrderOffsetPx) < 0.1


def test_an_order_with_too_few_lines_takes_the_global_value_whatever_its_lines_say():
    # ARRANGE
    lines = _with_order(15, 3, offsets={15: 2.0})

    # ACT
    result = fit_nir_sky_model(lines, _geometry(), SETTINGS)

    # ASSERT
    assert result.corrections[15].perOrderOffsetPx == 0.0
    assert result.corrections[15].shiftPx == pytest.approx(_truth_px(15), abs=0.05)


def test_the_per_order_slope_is_fitted_after_the_order_offset():
    # ARRANGE
    lines = _with_order(12, 20, offsets={12: 5.0}, extraSlopes={12: 0.8})

    # ACT
    result = fit_nir_sky_model(lines, _geometry(), SETTINGS)

    # ASSERT
    correction = result.corrections[12]
    assert correction.shiftPx == pytest.approx(_truth_px(12) + 5.0, abs=0.3)
    assert 0.0 < correction.perOrderSlopePx < 0.8


def test_the_offset_is_part_of_the_modelled_shift_in_nm():
    # ARRANGE
    lines = _with_order(12, 12, offsets={12: 8.0})

    # ACT
    result = fit_nir_sky_model(lines, _geometry(), SETTINGS)

    # ASSERT
    correction = result.corrections[12]
    assert correction.shift_nm == pytest.approx(
        detector_px_to_nm_shift(correction.shiftPx, _geometry()[12].dispersionNmPerPx)
    )


# OWN SEEDS


def test_own_seeds_are_the_per_order_shifts_in_px_for_orders_with_lines_and_a_dispersion():
    # ARRANGE
    shiftsNm = {11: -0.2, 12: 0.1, 13: 0.0, 14: 0.3}

    # ACT
    seeds = own_seeds_px(shiftsNm, {11: 10, 12: 5, 13: 0, 14: 7}, {11: 0.05, 12: -0.05, 13: 0.05})

    # ASSERT
    assert seeds == pytest.approx({11: 4.0, 12: 2.0})


def test_an_order_with_its_own_measured_offset_gets_lines_from_its_own_seed():
    # ARRANGE: ORDER 12 IS 8 px FROM THE RIGID SEED, FAR BEYOND THE 1.7 px TIGHT TOLERANCE
    orderLines = {o: _order_lines(o) for o in ORDERS if o != 12}
    orderLines[12] = _order_lines(12, extraSlope=0.0, offset=8.0)
    ownSeeds = {12: _truth_px(12) + 8.0}

    # ACT
    withoutOwn = fit_with_iterated_matching(orderLines, _geometry(), _seed_px(), SETTINGS)
    withOwn = fit_with_iterated_matching(orderLines, _geometry(), _seed_px(), SETTINGS, ownSeedsPx=ownSeeds)

    # ASSERT
    assert withoutOwn.corrections[12].nLines == 0
    assert withOwn.corrections[12].nLines == 12
    assert withOwn.corrections[12].shiftPx == pytest.approx(_truth_px(12) + 8.0, abs=0.3)
    for o in ORDERS:
        if o != 12:
            assert withOwn.corrections[o].shiftPx == pytest.approx(_truth_px(o), abs=0.05)


def test_an_order_whose_own_seed_is_aliased_half_a_nanometre_away_takes_the_global_seed():
    # ARRANGE: THE OWN SEED SITS ON THE DECOY LINES, 0.47 nm (ABOUT 8 px) FROM THE REAL ONES
    decoyShiftPx = 0.47 / 0.06
    orderLines = {o: _order_lines(o) for o in ORDERS if o != 15}
    orderLines[15] = _order_lines(15, extraCatalogueOffsetsNm=(0.47,))
    ownSeeds = {15: _truth_px(15) + decoyShiftPx}

    # ACT
    result = fit_with_iterated_matching(orderLines, _geometry(), _seed_px(), SETTINGS, ownSeedsPx=ownSeeds)

    # ASSERT
    assert result.corrections[15].nLines == 12
    assert result.corrections[15].shiftPx == pytest.approx(_truth_px(15), abs=0.05)


def test_a_tie_between_the_seeds_goes_to_the_global_seed():
    # ARRANGE: BOTH SEEDS MATCH EVERY LINE AT THE SAME SCATTER, SO THE OWN SEED MUST NOT CHANGE THE FIT
    orderLines = {o: _order_lines(o) for o in ORDERS}

    # ACT
    plain = fit_with_iterated_matching(orderLines, _geometry(), _seed_px(), SETTINGS)
    tied = fit_with_iterated_matching(
        orderLines, _geometry(), _seed_px(), SETTINGS, ownSeedsPx=dict.fromkeys(ORDERS, _seed_px())
    )

    # ASSERT
    assert tied.coefficients == plain.coefficients


# INVALID INPUT


def test_non_finite_lines_and_zero_pixel_scales_are_dropped_before_the_fit():
    # ARRANGE
    lines = _lines().assign(pixelScaleNm=PIXEL_SCALE_NM)
    clean = len(lines)
    bad = lines.iloc[[0, 1, 2, 3]].copy()
    bad.loc[bad.index[0], "observedNm"] = np.nan
    bad.loc[bad.index[1], "catalogueNm"] = np.inf
    bad.loc[bad.index[2], "pixelScaleNm"] = 0.0
    bad.loc[bad.index[3], "pixelScaleNm"] = np.nan
    lines = pd.concat([lines, bad], ignore_index=True)

    # ACT
    result = fit_nir_sky_model(lines, _geometry(), SETTINGS)

    # ASSERT
    assert result.fallbackReason is None
    assert len(result.lines) == clean
    assert result.coefficients[0] == pytest.approx(A0, abs=0.02)


@pytest.mark.parametrize(
    "broken",
    [
        {"dispersionNmPerPx": 0.0},
        {"dispersionNmPerPx": float("nan")},
        {"medianPixelScaleNm": float("nan")},
        {"medianPixelScaleNm": 0.0},
        {"halfRangeNm": 0.0},
        {"centreNm": float("inf")},
    ],
)
def test_an_order_with_an_unusable_geometry_loses_its_lines_and_gets_no_correction(broken):
    # ARRANGE
    geometry = _geometry()
    geometry[12] = order_geometry(**{**vars(geometry[12]), **broken})

    # ACT
    result = fit_nir_sky_model(_lines(), geometry, SETTINGS)

    # ASSERT
    assert result.fallbackReason is None
    assert 12 not in result.corrections
    assert set(result.corrections) == set(ORDERS) - {12}
    assert 12 not in set(result.lines["order"])


def test_too_few_lines_left_after_dropping_the_unusable_ones_falls_back():
    # ARRANGE
    lines = _lines(orders=[12], perOrder=30)
    geometry = _geometry()
    geometry[12] = order_geometry(**{**vars(geometry[12]), "dispersionNmPerPx": 0.0})

    # ACT
    result = fit_nir_sky_model(lines, geometry, SETTINGS)

    # ASSERT
    assert result.corrections == {}
    assert str(MIN_GLOBAL_LINES) in result.fallbackReason


@pytest.mark.parametrize("block", [["global-fit"], "global-fit: False", 3])
def test_settings_reject_a_block_that_is_not_a_mapping(block):
    # ACT / ASSERT
    with pytest.raises(ValueError, match="sky-tuning"):
        read_sky_tuning_settings(block)


def test_order_lines_hold_read_only_copies_of_their_arrays():
    # ARRANGE
    peaks = np.array([1500.0, 1501.0])

    # ACT
    lines = nir_order_sky_lines(
        order=12, peakNm=peaks, catalogueNm=np.array([1500.0]), pixelScaleNm=np.array([0.06, 0.06]), toleranceNm=0.1
    )
    peaks[0] = 0.0

    # ASSERT
    assert lines.peakNm[0] == 1500.0
    with pytest.raises(ValueError, match="read-only"):
        lines.peakNm[1] = 0.0


def test_a_row_without_a_usable_pixel_scale_keeps_a_finite_correction_at_the_median_scale():
    # ARRANGE
    result = fit_nir_sky_model(_lines(), _geometry(), SETTINGS)
    correction = result.corrections[12]
    wavelengths = np.full(3, _geometry()[12].centreNm)

    # ACT
    shifts = correction.correction_nm(wavelengths, np.array([np.nan, 0.0, -1.0]))

    # ASSERT
    assert shifts == pytest.approx(correction.correction_nm(wavelengths))


# OWN SEED KEPT FOR AN ORDER WITH TOO FEW LINES FOR AN OFFSET

PROD_SCALE_NM = 0.0865
PROD_TOLERANCE_NM = 0.04


def _prod_geometry() -> dict[int, order_geometry]:
    return {
        o: order_geometry(
            centreNm=g.centreNm,
            halfRangeNm=g.halfRangeNm,
            dispersionNmPerPx=PROD_SCALE_NM * np.sign(g.dispersionNmPerPx),
            medianPixelScaleNm=PROD_SCALE_NM,
        )
        for o, g in _geometry().items()
    }


def _prod_order_lines(order: int, perOrder: int, offsetPx: float) -> nir_order_sky_lines:
    """*an order like the real O10 or O11: few lines, a production pixel scale and the production tolerance*"""
    geometry = _prod_geometry()[order]
    t = np.linspace(-0.9, 0.9, perOrder)
    catalogue = geometry.centreNm + t * HALF_RANGE_NM
    peaks = catalogue + geometry.dispersionNmPerPx * (_model_px(order, t) + offsetPx)
    return nir_order_sky_lines(
        order=order,
        peakNm=peaks,
        catalogueNm=catalogue,
        pixelScaleNm=np.full(perOrder, PROD_SCALE_NM),
        toleranceNm=PROD_TOLERANCE_NM,
    )


def _prod_scene(order: int, perOrder: int, offsetPx: float) -> dict[int, nir_order_sky_lines]:
    orderLines = {}
    for o in ORDERS:
        orderLines[o] = _prod_order_lines(o, 10, 0.0)
        # THE OTHER ORDERS KEEP THE WIDE TOLERANCE, BECAUSE THEIR MODEL SPREAD EXCEEDS THE RIGID SEED'S REACH
        orderLines[o] = nir_order_sky_lines(**{**vars(orderLines[o]), "toleranceNm": MAX_TIGHT_TOLERANCE_NM})
    orderLines[order] = _prod_order_lines(order, perOrder, offsetPx)
    return orderLines


def test_an_order_with_three_lines_far_from_the_model_keeps_its_own_seed_unshrunk():
    # ARRANGE: LIKE THE REAL O10: 3 LINES, 7.5 px FROM THE GLOBAL MODEL, WITHIN TOLERANCE OF THE ORDER'S OWN SEED
    ownSeed = _truth_px(12) + 7.5 + 0.05
    orderLines = _prod_scene(12, 3, 7.5)
    without12 = {o: lines for o, lines in orderLines.items() if o != 12}

    # ACT
    result = fit_with_iterated_matching(orderLines, _prod_geometry(), _seed_px(), SETTINGS, ownSeedsPx={12: ownSeed})
    reference = fit_with_iterated_matching(without12, _prod_geometry(), _seed_px(), SETTINGS)

    # ASSERT
    assert result.fallbackReason is None
    assert result.corrections[12].shiftPx == pytest.approx(ownSeed, abs=0.05)
    assert result.corrections[12].source == "own-seed"
    assert result.corrections[12].nLines == 3
    assert result.corrections[12].perOrderOffsetPx == 0.0
    assert 12 not in set(result.lines["order"])
    assert result.coefficients == pytest.approx(reference.coefficients, abs=1e-9)
    for o in ORDERS:
        if o != 12:
            assert result.corrections[o].shiftPx == pytest.approx(_truth_px(o), abs=0.05)
            assert result.corrections[o].source == "global"


def test_an_order_with_two_lines_off_the_model_by_more_than_the_cap_keeps_its_own_seed():
    # ARRANGE: 2 LINES, 2 px FROM THE MODEL, BEYOND THE 1.16 px (0.1 nm) CAP OF THE GLOBAL SEED. THE SEEDS ARE
    # COMPARED AT THE CAP, SO A 0.8 px OFFSET, WITHIN IT, WOULD BE A TIE THAT GOES TO THE GLOBAL SEED
    ownSeed = _truth_px(13) + 2.0 + 0.05
    orderLines = _prod_scene(13, 2, 2.0)

    # ACT
    result = fit_with_iterated_matching(orderLines, _prod_geometry(), _seed_px(), SETTINGS, ownSeedsPx={13: ownSeed})

    # ASSERT
    assert result.corrections[13].shiftPx == pytest.approx(ownSeed, abs=0.05)
    assert result.corrections[13].source == "own-seed"
    for o in ORDERS:
        if o != 13:
            assert result.corrections[o].shiftPx == pytest.approx(_truth_px(o), abs=0.05)


def test_an_own_seed_that_matches_fewer_lines_than_the_global_seed_is_not_kept():
    # ARRANGE: THE ORDER'S LINES SIT ON THE GLOBAL MODEL, AND ITS OWN SEED IS ALIASED 5 px AWAY
    orderLines = _prod_scene(15, 3, 0.0)

    # ACT
    result = fit_with_iterated_matching(
        orderLines, _prod_geometry(), _seed_px(), SETTINGS, ownSeedsPx={15: _truth_px(15) + 5.4}
    )

    # ASSERT
    assert result.corrections[15].source == "global"
    assert result.corrections[15].shiftPx == pytest.approx(_truth_px(15), abs=0.05)


def test_an_order_with_enough_lines_for_an_offset_keeps_the_offset_logic_not_the_seed():
    # ARRANGE
    ownSeed = _truth_px(12) + 7.5 + 0.05
    orderLines = _prod_scene(12, MIN_OFFSET_LINES, 7.5)

    # ACT
    result = fit_with_iterated_matching(orderLines, _prod_geometry(), _seed_px(), SETTINGS, ownSeedsPx={12: ownSeed})

    # ASSERT
    assert result.corrections[12].source == "own-offset"
    assert result.corrections[12].shiftPx == pytest.approx(_truth_px(12) + 7.5, abs=0.3)
    assert 12 in set(result.lines["order"])


# AN ORDER WHOSE LINES MATCH ABOUT NEITHER SEED (A CURVED ARC-SOLUTION ERROR, DY-1970)

# LINES SCATTERED ABOUT 7 px FROM THE MODEL BY +-1.5 AND +-3.5 px: BEYOND THE 0.46 px TOLERANCE OF ANY SEED
CURVED_OFFSETS_PX = 7.0 + np.array([-3.5, -1.5, 1.5, 3.5])


def test_own_seeds_leave_out_a_single_line_the_unshifted_placeholder_and_non_finite_shifts():
    # ARRANGE
    shiftsNm = {11: -0.2, 12: -0.2, 13: 0.0, 14: float("nan"), 15: -0.2}
    counts = {11: MIN_OWN_SEED_LINES, 12: MIN_OWN_SEED_LINES - 1, 13: 5, 14: 5, 15: 0}

    # ACT
    seeds = own_seeds_px(shiftsNm, counts, dict.fromkeys(shiftsNm, 0.05))

    # ASSERT
    assert seeds == pytest.approx({11: 4.0})


def test_an_order_that_matches_no_line_about_either_seed_keeps_a_usable_own_seed():
    # ARRANGE
    ownSeed = _truth_px(12) + 7.0
    orderLines = _prod_scene(12, 4, CURVED_OFFSETS_PX)
    without12 = {o: lines for o, lines in orderLines.items() if o != 12}

    # ACT
    result = fit_with_iterated_matching(orderLines, _prod_geometry(), _seed_px(), SETTINGS, ownSeedsPx={12: ownSeed})
    reference = fit_with_iterated_matching(without12, _prod_geometry(), _seed_px(), SETTINGS)

    # ASSERT
    correction = result.corrections[12]
    assert correction.shiftPx == pytest.approx(ownSeed, abs=0.05)
    assert correction.source == "own-seed"
    assert (correction.globalSeedLines, correction.ownSeedLines) == (0, 0)
    assert 12 not in set(result.lines["order"])
    assert result.coefficients == pytest.approx(reference.coefficients, abs=1e-9)
    for o in ORDERS:
        if o != 12:
            assert result.corrections[o].shiftPx == pytest.approx(_truth_px(o), abs=0.05)


def test_an_order_that_matches_no_line_about_either_seed_takes_the_global_value_without_a_usable_own_seed():
    # ARRANGE: THE EXTRACTION OFFERS NO OWN SEED FOR AN ORDER MEASURED FROM ONE LINE OR NOT AT ALL
    orderLines = _prod_scene(12, 4, CURVED_OFFSETS_PX)

    # ACT
    result = fit_with_iterated_matching(orderLines, _prod_geometry(), _seed_px(), SETTINGS, ownSeedsPx={})

    # ASSERT
    assert result.corrections[12].source == "global"
    assert result.corrections[12].shiftPx == pytest.approx(_truth_px(12), abs=0.05)
    assert result.corrections[12].globalSeedLines == 0
    assert result.corrections[12].ownSeedLines is None


def test_a_tie_at_two_lines_goes_to_the_global_seed():
    # ARRANGE: LINES 1 AND 2 SIT ON THE MODEL (GLOBAL SEED RMS ABOUT 0.19 px) AND LINES 3 AND 4 ABOUT 7 px FROM IT,
    # +-0.35 px FROM THE OWN SEED. EACH SEED MATCHES TWO LINES AND THE GLOBAL ONE MATCHES THEM MORE TIGHTLY
    orderLines = _prod_scene(15, 4, np.array([0.0, 0.0, 7.23, 6.29]))

    # ACT
    result = fit_with_iterated_matching(
        orderLines, _prod_geometry(), _seed_px(), SETTINGS, ownSeedsPx={15: _truth_px(15) + 7.0}
    )

    # ASSERT
    correction = result.corrections[15]
    assert (correction.globalSeedLines, correction.ownSeedLines) == (2, 2)
    assert correction.source == "global"
    assert correction.shiftPx == pytest.approx(_truth_px(15), abs=0.05)


# THE SEEDS ARE COMPARED AT THE CAP TOLERANCE, NOT AT THE TIGHT ONE (DY-1968)


def _prod_lines_at(order: int, shiftsPx: np.ndarray) -> nir_order_sky_lines:
    """*an order whose lines sit at the given total detector shifts (px), with the production tolerance*"""
    geometry = _prod_geometry()[order]
    t = np.linspace(-0.9, 0.9, len(shiftsPx))
    catalogue = geometry.centreNm + t * HALF_RANGE_NM
    return nir_order_sky_lines(
        order=order,
        peakNm=catalogue + geometry.dispersionNmPerPx * np.asarray(shiftsPx),
        catalogueNm=catalogue,
        pixelScaleNm=np.full(len(shiftsPx), PROD_SCALE_NM),
        toleranceNm=PROD_TOLERANCE_NM,
    )


def _scene_with(order: int, lines: nir_order_sky_lines) -> dict[int, nir_order_sky_lines]:
    orderLines = _prod_scene(order, 10, 0.0)
    orderLines[order] = lines
    return orderLines


def test_a_broad_line_order_with_an_aliased_own_seed_takes_the_global_seed_although_nothing_is_tight():
    # ARRANGE: LIKE O15 IN A 5 ARCSEC FRAME. THE LINES SIT 0.06 TO 0.1 nm FROM THE GLOBAL SEED, BEYOND THE 0.04 nm TIGHT
    # TOLERANCE BUT WITHIN THE 0.1 nm CAP. THE OWN SEED IS 0.12 nm FROM THE LINES, BEYOND THE CAP
    residualsFromGlobal = np.linspace(0.7, 1.0, 10)
    ownSeed = _seed_px() + residualsFromGlobal.mean() + 1.4
    orderLines = _scene_with(15, _prod_lines_at(15, _seed_px() + residualsFromGlobal))

    # ACT
    result = fit_with_iterated_matching(orderLines, _prod_geometry(), _seed_px(), SETTINGS, ownSeedsPx={15: ownSeed})

    # ASSERT
    correction = result.corrections[15]
    assert (correction.globalSeedLines, correction.ownSeedLines) == (10, 0)
    assert correction.source == "global"
    assert correction.shiftPx == pytest.approx(_truth_px(15), abs=0.05)


def test_an_order_whose_lines_are_near_its_own_seed_and_far_from_the_global_one_keeps_its_own_seed():
    # ARRANGE: LIKE O10: RESIDUALS ABOUT THE OWN SEED OF -0.06 TO +0.29 nm, SO 3 OF 6 ARE WITHIN THE 0.1 nm CAP.
    # ABOUT THE GLOBAL SEED, 7 px (0.6 nm) FURTHER, NONE ARE
    ownSeed = _seed_px() + 7.0
    orderLines = _scene_with(12, _prod_lines_at(12, ownSeed + np.linspace(-0.7, 3.35, 6)))

    # ACT
    result = fit_with_iterated_matching(orderLines, _prod_geometry(), _seed_px(), SETTINGS, ownSeedsPx={12: ownSeed})

    # ASSERT
    correction = result.corrections[12]
    assert (correction.globalSeedLines, correction.ownSeedLines) == (0, 3)
    assert correction.source == "own-seed"
    assert correction.shiftPx == pytest.approx(ownSeed, abs=0.05)


def test_a_peak_nearer_one_doublet_component_is_matched_once_to_that_component():
    # ARRANGE: TWO CATALOGUE COMPONENTS 0.03 nm APART, THE PEAK 0.01 nm FROM THE FIRST AND 0.02 nm FROM THE SECOND
    catalogue = np.array([1500.00, 1500.03])
    peaks = np.array([1500.01])

    # ACT
    peakIndex, catalogueIdx = match_peaks_to_catalogue(peaks, catalogue, toleranceNm=0.04)

    # ASSERT
    assert peakIndex.tolist() == [0]
    assert catalogueIdx.tolist() == [0]
