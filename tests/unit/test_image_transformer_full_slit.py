"""The full-slit pass of the image transformer: fixed arcsec slit grid, squared-weight variance, skyline shifts."""

from __future__ import annotations

import sys

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.detector_lookup import detector_lookup
from soxspipe.commonutils.image_transformer import _column_gradient_scale_nm, _column_pixel_scale_nm, image_transformer
from soxspipe.commonutils.nir_sky_refit import order_geometry, order_sky_correction
from tests.unit._full_slit_scene import (
    ARCSEC_PER_PIXEL,
    DETECTOR_PARAMS,
    NM_PER_PIXEL,
    ORDER_COLUMNS,
    ZOOM,
    build_transformer,
    frame_arrays,
    install_synthetic_map,
    trace_pixel_table,
)

pytestmark = pytest.mark.unit


@pytest.fixture
def synthetic_transformer(log: object, monkeypatch: pytest.MonkeyPatch):
    """Return a builder of real ``image_transformer`` instances on the linear two-order synthetic map of the scene."""
    install_synthetic_map(monkeypatch, lambda: DETECTOR_PARAMS)
    return lambda **options: build_transformer(log, **options)


@pytest.fixture
def full_slit_transformer(synthetic_transformer):
    """Return a builder of full-slit transformers on 0.5 arcsec rows, which are one detector row in order 10."""

    def build(**options: object) -> image_transformer:
        return synthetic_transformer(**{"fullSlit": True, "slitStepArcsec": 0.5, **options})

    return build


@pytest.mark.parametrize("isTraceCentred", [False, True], ids=["trace-fallback", "trace-centred"])
def test_horne_calls_rectify_a_synthetic_scene_as_before(synthetic_transformer, isTraceCentred: bool) -> None:
    # ARRANGE: THE TWO CALLS HORNE MAKES, 6 ROWS ABOUT THE CENTRE OF A LINEAR TWO-ORDER MAP. THE TRACE-FALLBACK CALL
    # CENTRES EVERY ORDER ON THE SLIT CENTRE (fixedSlitCentreArcsec=0.0). THE TRACE-CENTRED CALL (THE DEFAULT) CENTRES
    # EACH ORDER ON A POLYNOMIAL FIT OF ITS TRACE POINTS, HERE ONE DETECTOR ROW ABOVE THE SLIT CENTRE. EVERY CELL EDGE
    # CUTS THROUGH PIXEL CENTRES ALONG THE SLIT, SO EACH CELL IS HALF OF TWO NEIGHBOURING DETECTOR PIXELS
    rowShift = 1 if isTraceCentred else 0
    flux, variance, mask = frame_arrays(flaggedRow=16 + rowShift)
    options = {"orderPixelTable": trace_pixel_table(), "fixedSlitCentreArcsec": None} if isTraceCentred else {}
    transformer = synthetic_transformer(**options)

    # ACT
    transformer.cache_image("fluxRaw", flux, associatedMask=mask)
    transformer.cache_image("variance", variance, associatedMask=mask)
    rectified = transformer.get_order_rectified()

    # ASSERT: THE GRID IS 6 PIXEL-SIZED ROWS OF 0.5 ARCSEC IN ORDER 10 AND 0.6 IN ORDER 11, CENTRED ON THE TRACE
    assert rectified[0]["fluxRaw"].shape == (6, ORDER_COLUMNS)
    assert transformer.orderSlitEdges[0][0] == -1.5
    assert transformer.orderSlitEdges[1][-1] == pytest.approx(1.8)
    assert transformer.slitGridStepArcsec is None
    assert transformer.slitGridRows is None
    # EACH CELL IS HALF OF TWO PIXELS: ROW r OF ORDER 10 HOLDS DETECTOR ROWS 15 + r AND 16 + r, 1 MORE WITH THE TRACE
    low, high = 15 + rowShift, 16 + rowShift
    expectedFlux = 0.5 * (flux[low : low + 6, :ORDER_COLUMNS] + flux[high : high + 6, :ORDER_COLUMNS])
    expectedVariance = 0.5 * (variance[low : low + 6, :ORDER_COLUMNS] + variance[high : high + 6, :ORDER_COLUMNS])
    # THE FLAGGED PIXEL LEAVES THE CELLS IT FALLS IN (ROWS 0 AND 1, COLUMN 5): THE OTHER PIXEL TAKES THE CELL
    expectedFlux[0, 5] = flux[low, 5]
    expectedFlux[1, 5] = flux[high + 1, 5]
    expectedVariance[0, 5] = variance[low, 5]
    expectedVariance[1, 5] = variance[high + 1, 5]
    # THE POLYNOMIAL FIT OF A TRACE LEAVES ROUNDING THAT A FIXED CENTRE DOES NOT
    rtol = 1e-9 if isTraceCentred else 1e-12
    np.testing.assert_allclose(rectified[0]["fluxRaw"], expectedFlux, rtol=rtol)
    np.testing.assert_allclose(rectified[0]["variance"], expectedVariance, rtol=rtol)
    assert rectified[0]["bpMask"][:2, 5].all()
    assert rectified[0]["bpMask"].sum() == 2
    np.testing.assert_allclose(rectified[0]["wavelength"][0], 500.0 + NM_PER_PIXEL * np.arange(ORDER_COLUMNS))


def test_full_slit_grid_spans_the_whole_slit_in_fixed_arcsec_steps_for_every_order(full_slit_transformer) -> None:
    # ARRANGE / ACT: A 12 ARCSEC SLIT IN STEPS OF 0.5 ARCSEC, ALTHOUGH THE ORDERS SCALE AT 0.5 AND 0.6 ARCSEC PER PIXEL
    transformer = full_slit_transformer()

    # ASSERT: 24 ROWS, EACH 1/ZOOM OF A ROW WIDE IN THE ZOOMED GRID, IDENTICAL IN EVERY ORDER
    for slitEdges in transformer.orderSlitEdges:
        assert len(slitEdges) - 1 == 24 * ZOOM
        np.testing.assert_allclose(slitEdges, np.linspace(-6.0, 6.0, 24 * ZOOM + 1), rtol=0, atol=1e-12)
    np.testing.assert_array_equal(transformer.orderSlitEdges[0], transformer.orderSlitEdges[1])


def test_full_slit_step_defaults_to_the_slit_step_of_the_arm(synthetic_transformer) -> None:
    # ARRANGE / ACT: THE ARM'S DETECTOR PARAMETERS HOLD A STEP OF 0.4 ARCSEC, SO THE 12 ARCSEC SLIT NEEDS 30 ROWS
    transformer = synthetic_transformer(fullSlit=True)

    # ASSERT: THE GRID IS CENTRED AND COVERS THE SLIT, WITH THE STEP AND ROW COUNT RECORDED
    assert transformer.slitGridStepArcsec == 0.4
    assert transformer.slitGridRows == 30
    for slitEdges in transformer.orderSlitEdges:
        assert slitEdges[0] == pytest.approx(-6.0)
        assert slitEdges[-1] == pytest.approx(6.0)


def test_an_explicit_slit_step_overrides_the_slit_step_of_the_arm(synthetic_transformer) -> None:
    transformer = synthetic_transformer(fullSlit=True, slitStepArcsec=0.5)

    assert transformer.slitGridStepArcsec == 0.5
    assert transformer.slitGridRows == 24


def test_full_slit_grid_is_the_same_for_frames_with_different_measured_plate_scales(
    synthetic_transformer, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: TWO DISPERSION MAPS THAT MEASURE DIFFERENT PLATE SCALES, AND NO STEP GIVEN
    first = synthetic_transformer(fullSlit=True)
    monkeypatch.setitem(ARCSEC_PER_PIXEL, 10, 0.52)
    monkeypatch.setitem(ARCSEC_PER_PIXEL, 11, 0.63)

    # ACT
    second = synthetic_transformer(fullSlit=True)

    # ASSERT: THE STEP COMES FROM THE ARM, NOT THE MAP, SO THE GRIDS MATCH TO THE LAST BIT
    assert first.slitGridRows == second.slitGridRows == 30
    for slitEdgesFirst, slitEdgesSecond in zip(first.orderSlitEdges, second.orderSlitEdges, strict=True):
        np.testing.assert_array_equal(slitEdgesFirst, slitEdgesSecond)


def test_full_slit_grid_with_an_explicit_step_is_the_same_for_different_measured_plate_scales(
    synthetic_transformer, monkeypatch: pytest.MonkeyPatch
) -> None:
    first = synthetic_transformer(fullSlit=True, slitStepArcsec=0.3)
    monkeypatch.setitem(ARCSEC_PER_PIXEL, 10, 0.52)

    second = synthetic_transformer(fullSlit=True, slitStepArcsec=0.3)

    assert first.slitGridRows == second.slitGridRows == 40
    for slitEdgesFirst, slitEdgesSecond in zip(first.orderSlitEdges, second.orderSlitEdges, strict=True):
        np.testing.assert_array_equal(slitEdgesFirst, slitEdgesSecond)


def test_full_slit_without_a_step_for_the_arm_raises_naming_the_missing_key(
    synthetic_transformer, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.delitem(DETECTOR_PARAMS, "slit-step-arcsec")

    with pytest.raises(ValueError, match="slit-step-arcsec"):
        synthetic_transformer(fullSlit=True)


@pytest.mark.parametrize("arm", ["UVB", "VIS", "NIR"])
def test_full_slit_raises_for_every_x_shooter_arm_until_its_yaml_has_a_step(
    synthetic_transformer, monkeypatch: pytest.MonkeyPatch, log: object, arm: str
) -> None:
    monkeypatch.setattr(
        sys.modules[__name__], "DETECTOR_PARAMS", detector_lookup(log=log, settings={"instrument": "xsh"}).get(arm)
    )

    with pytest.raises(ValueError, match="slit-step-arcsec"):
        synthetic_transformer(fullSlit=True)


@pytest.mark.parametrize(("arm", "low", "high"), [("VIS", 0.25, 0.30), ("NIR", 0.30, 0.35)])
def test_soxs_arms_hold_a_slit_step_near_their_plate_scale(log: object, arm: str, low: float, high: float) -> None:
    step = detector_lookup(log=log, settings={"instrument": "soxs"}).get(arm)["slit-step-arcsec"]

    assert low < step < high


@pytest.mark.parametrize(
    ("options", "message"),
    [
        ({"fullSlit": True, "fixedSlitCentreArcsec": None}, "fullSlit needs fixedSlitCentreArcsec"),
        ({"slitHalfLength": None}, "slitHalfLength is needed"),
        ({"fullSlit": True, "slitHalfLength": 3}, "slitHalfLength is not used with fullSlit"),
        ({"slitStepArcsec": 0.5}, "only used with fullSlit"),
        ({"fullSlit": True, "slitStepArcsec": 0.0}, "positive"),
    ],
)
def test_slit_grid_options_that_cannot_give_a_grid_raise_before_any_setup(
    synthetic_transformer, options: dict[str, object], message: str
) -> None:
    with pytest.raises(ValueError, match=message):
        synthetic_transformer(**options)


def test_full_slit_grid_keeps_the_flux_of_every_covered_detector_pixel(full_slit_transformer) -> None:
    # ARRANGE: 0.5 ARCSEC ROWS ARE ONE PIXEL IN ORDER 10 AND 5/6 OF A PIXEL IN ORDER 11, 24 ROWS FROM -6 TO +6 ARCSEC
    flux, _, _ = frame_arrays()
    transformer = full_slit_transformer()

    # ACT
    transformer.cache_image("fluxRaw", flux)
    rectified = transformer.get_order_rectified()

    # ASSERT: THE ROWS OF A COLUMN SUM TO THE DETECTOR PIXELS IT COVERS. ORDER 10 COVERS ROWS 6 TO 30 (THE ENDS HALF)
    # AND ORDER 11 ROWS 8 TO 28 (THE ENDS HALF), AS 12 ARCSEC IS 20 PIXELS AT 0.6 ARCSEC PER PIXEL
    columns = slice(0, ORDER_COLUMNS)
    expectedOrder10 = 0.5 * flux[6, columns] + flux[7:30, columns].sum(axis=0) + 0.5 * flux[30, columns]
    expectedOrder11 = 0.5 * flux[8, columns] + flux[9:28, columns].sum(axis=0) + 0.5 * flux[28, columns]
    np.testing.assert_allclose(rectified[0]["fluxRaw"].sum(axis=0), expectedOrder10, rtol=1e-12)
    np.testing.assert_allclose(rectified[1]["fluxRaw"].sum(axis=0), expectedOrder11, rtol=1e-12)
    assert rectified[0]["fluxRaw"].shape == (24, ORDER_COLUMNS)
    assert rectified[1]["fluxRaw"].shape == (24, ORDER_COLUMNS)


def _one_cell_transformer(log: object, areas: tuple[float, float]) -> image_transformer:
    """Return a transformer with one rectified cell built from detector pixels (0, 0) and (0, 1)."""
    transformer = image_transformer.__new__(image_transformer)
    transformer.log = log
    transformer._cache_image_names = set()
    transformer.uniqueOrders = [10]
    transformer.orderSlitEdges = [np.array([0.0, 1.0])]
    transformer.orderWlEdges = [np.array([0.0, 1.0])]
    transformer.orderSlices = [pd.DataFrame()]
    transformer._resamplingWeights = {
        10: {
            "flatIdx": np.array([0, 0]),
            "px": np.array([0, 1]),
            "py": np.array([0, 0]),
            "area": np.array(areas),
            "shape": (1, 1),
            "coverage": np.ones((1, 1)),
        }
    }
    return transformer


def test_squared_weights_give_the_variance_of_the_weighted_sum_exactly(log: object) -> None:
    # ARRANGE: A CELL OF 0.75 OF A PIXEL WITH VARIANCE 4 AND 0.25 OF A PIXEL WITH VARIANCE 16
    transformer = _one_cell_transformer(log, (0.75, 0.25))

    # ACT
    transformer.cache_image("variance", np.array([[4.0, 16.0]]), squaredWeights=True)

    # ASSERT: 0.75^2 * 4 + 0.25^2 * 16 = 2.25 + 1.0
    assert transformer.get_order_rectified()[0]["variance"][0, 0] == 3.25


def test_linear_weights_remain_the_default_for_variance(log: object) -> None:
    # ARRANGE
    transformer = _one_cell_transformer(log, (0.75, 0.25))

    # ACT
    transformer.cache_image("variance", np.array([[4.0, 16.0]]))

    # ASSERT: 0.75 * 4 + 0.25 * 16, THE LINEAR SUM THE HORNE LAYERS USE
    assert transformer.get_order_rectified()[0]["variance"][0, 0] == 7.0


def test_squared_weights_scale_a_masked_cell_by_the_square_of_its_renormalisation(log: object) -> None:
    # ARRANGE: THE FLAGGED PIXEL HOLDS 0.5 OF THE CELL, SO THE GOOD PIXEL'S WEIGHT GROWS FROM 0.5 TO 1.0
    transformer = _one_cell_transformer(log, (0.5, 0.5))

    # ACT
    transformer.cache_image(
        "variance", np.array([[9.0, 1.0e6]]), associatedMask=np.array([[False, True]]), squaredWeights=True
    )
    rectified = transformer.get_order_rectified()[0]

    # ASSERT: THE FLUX OF THE CELL IS THE GOOD PIXEL TIMES 1.0, SO ITS VARIANCE IS 1.0^2 * 9, WITH NO TRACE OF 1.0e6
    assert rectified["variance"][0, 0] == 9.0
    assert rectified["bpMask"][0, 0]


def test_squared_weights_give_a_lower_variance_than_linear_weights_for_independent_pixels(log: object) -> None:
    # ARRANGE: UNIT VARIANCE EVERYWHERE, SO Σ w² σ² IS Σ w²
    transformer = _one_cell_transformer(log, (0.6, 0.4))

    # ACT
    transformer.cache_image("variance", np.array([[1.0, 1.0]]), squaredWeights=True)

    # ASSERT: 0.36 + 0.16, BELOW THE 1.0 OF THE LINEAR WEIGHTS: INDEPENDENT PIXELS AVERAGE DOWN THEIR NOISE
    assert transformer.get_order_rectified()[0]["variance"][0, 0] == pytest.approx(0.52)


def test_full_slit_variance_is_the_squared_weight_sum_of_the_pixels_each_cell_covers(full_slit_transformer) -> None:
    # ARRANGE: EVERY CELL OF ORDER 10 IS HALF OF TWO DETECTOR PIXELS, ROW r HOLDING DETECTOR ROWS 6 + r AND 7 + r
    _, variance, _ = frame_arrays()
    transformer = full_slit_transformer()

    # ACT
    transformer.cache_image("variance", variance, squaredWeights=True)
    transformer.cache_image("varianceLinear", variance)
    rectified = transformer.get_order_rectified()[0]

    # ASSERT: Σ w² σ² = 0.5² σa² + 0.5² σb², HALF THE Σ w σ² OF THE LINEAR WEIGHTS
    columns = slice(0, ORDER_COLUMNS)
    expected = 0.25 * (variance[6:30, columns] + variance[7:31, columns])
    np.testing.assert_allclose(rectified["variance"], expected, rtol=1e-12)
    np.testing.assert_allclose(rectified["varianceLinear"], 2 * expected, rtol=1e-12)


def _wavelength_layers(transformer: image_transformer) -> list[np.ndarray]:
    return [layers["wavelength"] for layers in transformer.get_order_rectified()]


def test_a_skyline_shift_moves_the_wavelength_layer_of_its_order_only(full_slit_transformer) -> None:
    # ARRANGE
    transformer = full_slit_transformer()
    flux, _, _ = frame_arrays()
    transformer.cache_image("fluxRaw", flux)
    before = _wavelength_layers(transformer)
    fluxBefore = transformer.get_order_rectified()[0]["fluxRaw"].copy()

    # ACT: THE SHIFT IS ADDED TO THE WAVELENGTHS, THE SAME SIGN AS THE EXTRACTION'S SKYLINE TUNING
    transformer.apply_wavelength_shifts(shiftsNm={10: 0.125})
    after = _wavelength_layers(transformer)

    # ASSERT: ORDER 10 MOVES BY 0.125 NM IN EVERY ROW, ORDER 11 AND THE FLUX STAY WHERE THEY WERE
    np.testing.assert_allclose(after[0], before[0] + 0.125, rtol=0, atol=1e-12)
    np.testing.assert_array_equal(after[1], before[1])
    np.testing.assert_array_equal(transformer.get_order_rectified()[0]["fluxRaw"], fluxBefore)
    assert after[0].shape == (24, ORDER_COLUMNS)


def test_a_shift_for_all_orders_moves_every_wavelength_layer(full_slit_transformer) -> None:
    # ARRANGE
    transformer = full_slit_transformer()
    before = _wavelength_layers(transformer)

    # ACT: THE EXTRACTION KEYS A SHIFT OF EVERY ORDER BY "all", WHICH ADDS TO AN ORDER'S OWN SHIFT
    transformer.apply_wavelength_shifts(shiftsNm={"all": -0.25, 11: 0.5})
    after = _wavelength_layers(transformer)

    # ASSERT
    np.testing.assert_allclose(after[0], before[0] - 0.25, rtol=0, atol=1e-12)
    np.testing.assert_allclose(after[1], before[1] + 0.25, rtol=0, atol=1e-12)


def test_applying_wavelength_shifts_again_replaces_the_earlier_shifts(full_slit_transformer) -> None:
    # ARRANGE
    transformer = full_slit_transformer()
    before = _wavelength_layers(transformer)

    # ACT
    transformer.apply_wavelength_shifts(shiftsNm={10: 0.5})
    transformer.apply_wavelength_shifts(shiftsNm={11: 0.5})
    after = _wavelength_layers(transformer)

    # ASSERT: ORDER 10 IS BACK ON ITS ANALYTIC WAVELENGTHS, NOT 0.5 NM AWAY
    np.testing.assert_array_equal(after[0], before[0])
    np.testing.assert_allclose(after[1], before[1] + 0.5, rtol=0, atol=1e-12)


def test_a_row_by_row_sky_correction_uses_the_wavelengths_and_pixel_scale_of_the_layer(full_slit_transformer) -> None:
    # ARRANGE: AN ORDER 10 CORRECTION OF 0.5 PX AT ITS CENTRE, PLUS 1 PX PER UNIT t ALONG IT. THE ORDER'S MEDIAN PIXEL
    # SCALE IS 0.05 NM, HALF THE 0.1 NM OF THE LAYER'S COLUMNS, SO THE LOCAL DISPERSION DOUBLES (0.1 TO 0.2 NM/PX)
    transformer = full_slit_transformer()
    before = _wavelength_layers(transformer)
    geometry = order_geometry(centreNm=501.45, halfRangeNm=1.5, dispersionNmPerPx=0.1, medianPixelScaleNm=0.05)
    correction = order_sky_correction(
        order=10, shiftPx=0.5, alongPx=(1.0,), perOrderSlopePx=0.0, nLines=20, geometry=geometry
    )

    # ACT: THE SHIFTS FOR ORDER 11 ARE LEFT OUT, AS THE EXTRACTION LEAVES THEM OUT WHEN IT HAS CORRECTIONS
    transformer.apply_wavelength_shifts(shiftsNm={11: 9.0}, corrections={10: correction})
    after = _wavelength_layers(transformer)

    # ASSERT: -dispersion * (0.5 + t). THE FIRST AND LAST COLUMN HAVE NO CENTRAL DIFFERENCE, SO THEY TAKE THE MEDIAN
    t = (before[0][0] - 501.45) / 1.5
    expected = -0.2 * (0.5 + t)
    expected[[0, -1]] = -0.1 * (0.5 + t[[0, -1]])
    np.testing.assert_allclose(after[0][0] - before[0][0], expected, rtol=0, atol=1e-12)
    np.testing.assert_allclose(after[0] - before[0], np.broadcast_to(expected, after[0].shape), rtol=0, atol=1e-12)
    np.testing.assert_array_equal(after[1], before[1])


def test_a_telluric_correction_moves_every_order_by_its_pixel_offset_on_top_of_the_sky_shifts(
    full_slit_transformer,
) -> None:
    # ARRANGE: THE LAYER'S COLUMNS ARE 0.1 NM APART, SO AN OFFSET OF 2 PX IS -0.2 NM EVERYWHERE (DY-2462)
    from soxspipe.commonutils.telluric_correction import telluric_correction

    transformer = full_slit_transformer()
    before = _wavelength_layers(transformer)

    # ACT
    transformer.apply_wavelength_shifts(shiftsNm={10: 0.5}, telluricCorrection=telluric_correction(2.0, 0.1))
    after = _wavelength_layers(transformer)

    # ASSERT
    np.testing.assert_allclose(after[0], before[0] + 0.5 - 0.2, rtol=0, atol=1e-9)
    np.testing.assert_allclose(after[1], before[1] - 0.2, rtol=0, atol=1e-9)


def test_empty_sky_corrections_fall_back_to_the_order_shifts(full_slit_transformer) -> None:
    # ARRANGE
    transformer = full_slit_transformer()
    before = _wavelength_layers(transformer)

    # ACT
    transformer.apply_wavelength_shifts(shiftsNm={10: 0.0625}, corrections={})

    # ASSERT
    np.testing.assert_allclose(_wavelength_layers(transformer)[0], before[0] + 0.0625, rtol=0, atol=1e-12)


@pytest.mark.parametrize("columns", [1, 2])
def test_column_pixel_scale_is_unknown_for_an_order_with_fewer_than_three_columns(columns: int) -> None:
    assert np.isnan(_column_pixel_scale_nm(np.linspace(500.0, 500.1, columns))).all()


def test_column_pixel_scale_is_half_the_difference_of_the_neighbouring_columns() -> None:
    scale = _column_pixel_scale_nm(np.array([500.0, 500.25, 500.75, 500.5]))

    np.testing.assert_array_equal(scale[1:-1], [0.375, 0.125])
    assert np.isnan(scale[[0, -1]]).all()


def test_full_slit_grid_is_centred_on_the_fixed_slit_centre(full_slit_transformer) -> None:
    # ARRANGE: A CENTRE 1 ARCSEC UP THE SLIT, 2 PIXELS IN ORDER 10, SO ITS 24 ROWS COVER DETECTOR ROWS 8 TO 32
    flux, _, _ = frame_arrays()
    transformer = full_slit_transformer(fixedSlitCentreArcsec=1.0)

    # ACT
    transformer.cache_image("fluxRaw", flux)
    rectified = transformer.get_order_rectified()[0]["fluxRaw"]

    # ASSERT
    columns = slice(0, ORDER_COLUMNS)
    expected = 0.5 * flux[8, columns] + flux[9:32, columns].sum(axis=0) + 0.5 * flux[32, columns]
    np.testing.assert_allclose(rectified.sum(axis=0), expected, rtol=1e-12)


@pytest.mark.parametrize(
    ("wavelengths", "expected"),
    [([500.0, 500.2, 500.6], [0.2, 0.3, 0.4]), ([500.0], [0.0])],
    ids=["one-sided-ends", "one-column-is-not-moved"],
)
def test_the_telluric_pixel_scale_is_the_absolute_column_gradient(
    wavelengths: list[float], expected: list[float]
) -> None:
    # ACT
    scale = _column_gradient_scale_nm(np.array(wavelengths[::-1]))

    # ASSERT: THE SCALE IS POSITIVE WHATEVER THE DIRECTION OF THE WAVELENGTHS
    np.testing.assert_allclose(scale, expected[::-1])
