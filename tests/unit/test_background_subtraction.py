"""Small-array contracts for scattered-background subtraction."""

from __future__ import annotations

import importlib
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from astropy import units as u
from astropy.nddata import CCDData, StdDevUncertainty

from soxspipe.commonutils import keyword_lookup
from soxspipe.commonutils.subtract_background import subtract_background
from tests.factories import instrument_header, pipeline_settings, product_table

pytestmark = pytest.mark.unit
backgroundModule = importlib.import_module("soxspipe.commonutils.subtract_background")

# FIVE ORDERS ALONG THE ROWS OF A 410 x 300 FRAME
ORDER_ROWS = (slice(50, 80), slice(120, 150), slice(190, 220), slice(260, 290), slice(330, 360))
BLUR_SIGMA = 10
# THE SMOOTHING REACHES 2 SIGMA PAST THE BORDER
CLEAR_OF_BORDER = backgroundModule.BORDER_WIDTH + 2 * BLUR_SIGMA + 5


def test_constructor_resolves_frame_metadata_and_isolated_output_paths(
    tmp_path: Path,
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Initialize a subtractor from a synthetic prepared frame."""
    import soxspipe.commonutils.toolkit as toolkit

    settings = pipeline_settings(tmp_path)
    monkeypatch.setattr(backgroundModule, "quicklook_image", lambda **kwargs: None)
    monkeypatch.setattr(
        toolkit,
        "utility_setup",
        lambda **_: (str(tmp_path / "qc"), str(tmp_path / "products")),
    )

    worker = subtract_background(
        log=log,
        frame=_frame(),
        orderTable=str(tmp_path / "orders.fits"),
        sofName="SYNTHETIC",
        recipeName="soxs-mflat",
        settings=settings,
        qcTable=pd.DataFrame(),
        productsTable=product_table().iloc[0:0],
        lamp="_QTH",
        startNightDate="2024-01-02",
    )

    assert worker.arm == "VIS"
    assert worker.inst == "soxs"
    assert (worker.axisA, worker.axisB) == ("x", "y")
    assert worker.dateObs == "2024-01-02T03:04:05.678"
    assert worker.qcDir == str(tmp_path / "qc")
    assert worker.productDir == str(tmp_path / "products")


def _frame(shape: tuple[int, int] = (32, 32), value: float = 10.0) -> CCDData:
    return CCDData(
        np.full(shape, value, dtype=np.float32),
        unit=u.electron,
        meta=instrument_header(),
        mask=np.zeros(shape, dtype=bool),
        uncertainty=StdDevUncertainty(np.ones(shape), unit=u.electron),
    )


def _subtractor(tmp_path: Path, log: object) -> subtract_background:
    worker = object.__new__(subtract_background)
    worker.log = log
    worker.frame = _frame()
    worker.axisA = "x"
    worker.axisB = "y"
    worker.turnFit = False
    worker.settings = pipeline_settings(tmp_path)
    worker.settings["background-subtraction"] = {
        "bspline-deg": 3,
        "gaussian-blur-sigma": 1,
    }
    worker.kw = keyword_lookup(log=log, settings=worker.settings).get
    worker.arm = "VIS"
    worker.orderTable = str(tmp_path / "orders.fits")
    worker.sofName = False
    worker.products = False
    worker.qcDir = str(tmp_path)
    return worker


def test_mask_order_locations_masks_expanded_orders(tmp_path: Path, log: object) -> None:
    worker = _subtractor(tmp_path, log)
    orderPixels = pd.DataFrame(
        {
            "order": [10, 11],
            "ycoord": [5, 5],
            "xcoord_edgeup": [24.0, 12.0],
            "xcoord_edgelow": [20.0, 8.0],
        }
    )

    worker.mask_order_locations(orderPixels)

    assert worker.frame.mask[5, 6:14].all()
    assert worker.frame.mask[5, 18:26].all()
    assert not worker.frame.mask[5, 5]
    assert not worker.frame.mask[5, 14:18].any()
    assert not worker.frame.mask[4].any()


def test_mask_order_locations_handles_a_single_order(tmp_path: Path, log: object) -> None:
    worker = _subtractor(tmp_path, log)
    orderPixels = pd.DataFrame(
        {
            "order": [10],
            "ycoord": [5],
            "xcoord_edgeup": [24.0],
            "xcoord_edgelow": [20.0],
        }
    )

    worker.mask_order_locations(orderPixels)

    expectedMask = np.zeros((32, 32), dtype=bool)
    expectedMask[5, 18:26] = True
    np.testing.assert_array_equal(worker.frame.mask, expectedMask)


@pytest.mark.parametrize(
    "orderNumbers",
    [(10, 11, 12), (12, 11, 10)],
    ids=["orders-toward-higher-axis-a", "orders-toward-lower-axis-a"],
)
def test_mask_order_locations_grows_orders_into_gaps_whichever_way_orders_run(
    tmp_path: Path,
    log: object,
    orderNumbers: tuple[int, int, int],
) -> None:
    """Each order grows by half the gap to its real neighbour minus 3 px (DY-1518)."""
    # ARRANGE: THREE ORDERS LISTED FROM LOW TO HIGH AXIS-A, TWO ROWS EACH; GAPS OF 20 PX AND 30 PX
    worker = _subtractor(tmp_path, log)
    worker.frame = _frame(shape=(16, 230))
    orderPixels = pd.DataFrame(
        {
            "order": [n for n in orderNumbers for _ in (5, 6)],
            "ycoord": [5, 6] * 3,
            "xcoord_edgelow": [50.0, 50.0, 90.0, 90.0, 140.0, 140.0],
            "xcoord_edgeup": [70.0, 70.0, 110.0, 110.0, 160.0, 160.0],
        }
    )

    # ACT
    worker.mask_order_locations(orderPixels)

    # ASSERT: GROWTH 7 PX ACROSS THE 20 PX GAP, 12 PX ACROSS THE 30 PX GAP;
    # OUTERMOST ORDERS COPY THEIR ONE GAP; THE FRAME IS MASKED FROM 25 PX
    # BEYOND THE LOWEST AND THE HIGHEST ORDER
    expectedRow = np.zeros(230, dtype=bool)
    for maskedSlice in (slice(0, 18), slice(43, 77), slice(83, 122), slice(128, 172), slice(197, 230)):
        expectedRow[maskedSlice] = True
    expectedMask = np.zeros((16, 230), dtype=bool)
    expectedMask[5] = expectedMask[6] = expectedRow
    np.testing.assert_array_equal(worker.frame.mask, expectedMask)


def test_mask_order_locations_grows_orders_into_gaps_along_y(tmp_path: Path, log: object) -> None:
    """Orders laid out along y, as on SOXS NIR, grow into their gaps the same way (DY-1518)."""
    # ARRANGE: ORDER NUMBERS RISE TOWARD HIGHER Y; GAPS OF 20 PX AND 30 PX
    worker = _subtractor(tmp_path, log)
    worker.axisA, worker.axisB = "y", "x"
    worker.frame = _frame(shape=(230, 16))
    orderPixels = pd.DataFrame(
        {
            "order": [10, 11, 12],
            "xcoord": [5, 5, 5],
            "ycoord_edgelow": [50.0, 90.0, 140.0],
            "ycoord_edgeup": [70.0, 110.0, 160.0],
        }
    )

    # ACT
    worker.mask_order_locations(orderPixels)

    # ASSERT
    expectedMask = np.zeros((230, 16), dtype=bool)
    for maskedSlice in (slice(0, 18), slice(43, 77), slice(83, 122), slice(128, 172), slice(197, 230)):
        expectedMask[maskedSlice, 5] = True
    np.testing.assert_array_equal(worker.frame.mask, expectedMask)


def test_mask_order_locations_ignores_an_order_with_no_finite_edges(tmp_path: Path, log: object) -> None:
    """An order with no finite edges is neither a neighbour nor the edge order (DY-1518)."""
    # ARRANGE: THE HIGHEST-NUMBERED ORDER HAS NO FINITE EDGES
    worker = _subtractor(tmp_path, log)
    worker.frame = _frame(shape=(16, 230))
    orderPixels = pd.DataFrame(
        {
            "order": [10, 11, 12],
            "ycoord": [5, 5, 5],
            "xcoord_edgelow": [50.0, 90.0, np.nan],
            "xcoord_edgeup": [70.0, 110.0, np.nan],
        }
    )

    # ACT
    worker.mask_order_locations(orderPixels)

    # ASSERT: ORDER 11 IS THE HIGH EDGE ORDER, SO THE FRAME IS MASKED FROM 25 PX BEYOND IT
    expectedMask = np.zeros((16, 230), dtype=bool)
    for maskedSlice in (slice(0, 18), slice(43, 77), slice(83, 117), slice(142, 230)):
        expectedMask[5, maskedSlice] = True
    np.testing.assert_array_equal(worker.frame.mask, expectedMask)


def test_subtract_restores_input_mask_and_subtracts_background(
    tmp_path: Path,
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    worker = _subtractor(tmp_path, log)
    worker.frame = _frame(shape=(8, 8))
    worker.frame.mask[0, 0] = True
    originalMask = worker.frame.mask.copy()
    background = _frame(shape=(8, 8), value=2.0)
    orderPixels = pd.DataFrame(
        {
            "order": [10],
            "ycoord": [4],
            "xcoord_edgeup": [6.0],
            "xcoord_edgelow": [2.0],
        }
    )
    monkeypatch.setattr(
        backgroundModule,
        "unpack_order_table",
        lambda **kwargs: (pd.DataFrame(), orderPixels, pd.DataFrame()),
    )
    monkeypatch.setattr(backgroundModule, "quicklook_image", lambda **kwargs: None)
    monkeypatch.setattr(worker, "mask_order_locations", lambda table: None)
    monkeypatch.setattr(worker, "create_background_image", lambda **kwargs: background)

    backgroundFrame, subtracted, products = worker.subtract()

    assert backgroundFrame is background
    np.testing.assert_allclose(subtracted.data, 8.0, rtol=0, atol=1e-6)
    np.testing.assert_array_equal(worker.frame.mask, originalMask)
    np.testing.assert_array_equal(subtracted.mask, originalMask)
    assert products is False


def test_create_background_image_models_nonnegative_synthetic_surface(
    tmp_path: Path,
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Fit the real row-wise background model without filesystem side effects."""
    worker = _subtractor(tmp_path, log)
    rowGradient = np.linspace(0.0, 10.0, 64)
    worker.frame = CCDData(
        np.tile(rowGradient, (64, 1)) + 5.0,
        unit=u.electron,
        meta=instrument_header(),
        mask=np.zeros((64, 64), dtype=bool),
    )
    monkeypatch.setattr(backgroundModule, "quicklook_image", lambda **kwargs: None)

    background = worker.create_background_image(rowFitOrder=3, gaussianSigma=1)

    assert background.shape == (64, 64)
    assert background.unit == u.electron
    assert np.isfinite(background.data).all()
    assert np.all(background.data >= 0)
    assert 5.0 <= background.data[32, 32] <= 15.0


def test_subtract_records_background_qc_product(
    tmp_path: Path,
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Register the generated background plot when a SOF name is available."""
    worker = _subtractor(tmp_path, log)
    worker.frame = _frame(shape=(8, 8))
    worker.sofName = "SYNTHETIC"
    worker.qcDir = str(tmp_path)
    worker.products = product_table().iloc[0:0]
    worker.recipeName = "soxs-mflat"
    worker.dateObs = "2024-01-02T03:04:05"
    worker.lamp = "_QTH"
    background = _frame(shape=(8, 8), value=2.0)
    orderPixels = pd.DataFrame(
        {
            "order": [10],
            "ycoord": [4],
            "xcoord_edgeup": [6.0],
            "xcoord_edgelow": [2.0],
        }
    )
    monkeypatch.setattr(
        backgroundModule,
        "unpack_order_table",
        lambda **kwargs: (pd.DataFrame(), orderPixels, pd.DataFrame()),
    )
    monkeypatch.setattr(backgroundModule, "quicklook_image", lambda **kwargs: None)
    monkeypatch.setattr(worker, "mask_order_locations", lambda table: None)
    monkeypatch.setattr(worker, "create_background_image", lambda **kwargs: background)

    _, _, products = worker.subtract()

    assert products.to_dict("records") == [
        {
            "soxspipe_recipe": "soxs-mflat",
            "product_label": "BKGROUND_QTH",
            "file_name": "SYNTHETIC_BKGROUND.pdf",
            "file_type": "PDF",
            "obs_date_utc": "2024-01-02T03:04:05",
            "reduction_date_utc": products.loc[0, "reduction_date_utc"],
            "product_desc": "Fitted intra-order image background QTH",
            "file_path": str(tmp_path / "SYNTHETIC_BKGROUND.pdf"),
            "label": "QC",
        }
    ]


def _scattered_light_frame(light: np.ndarray) -> CCDData:
    """Return a frame with five bright, masked orders along the rows on top of `light`."""
    data = light.copy()
    mask = np.zeros(light.shape, dtype=bool)
    for rows in ORDER_ROWS:
        data[rows, :] += 1000.0
        mask[rows, :] = True
    return CCDData(data, unit=u.electron, meta=instrument_header(), mask=mask)


def _sloping_light() -> np.ndarray:
    """Return scattered light that changes smoothly along both axes."""
    y, x = np.mgrid[0:410, 0:300]
    return 20.0 + 10.0 * np.sin(y / 130.0) + 0.02 * x


def _background(worker: subtract_background, frame: CCDData, turnFit: bool) -> np.ndarray:
    worker.frame = frame
    worker.turnFit = turnFit
    return worker.create_background_image(rowFitOrder=2, gaussianSigma=BLUR_SIGMA).data


def test_turned_fit_recovers_the_scattered_light_under_orders_along_the_rows(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Fitted across the orders, the model follows the light under each order up to the frame edge (DY-2789)."""
    monkeypatch.setattr(backgroundModule, "quicklook_image", lambda **kwargs: None)
    light = _sloping_light()
    worker = _subtractor(tmp_path, log)

    background = _background(worker, _scattered_light_frame(light), turnFit=True)

    assert background.shape == light.shape
    for rows in ORDER_ROWS:
        np.testing.assert_allclose(background[rows, :], light[rows, :], rtol=0.025)


def test_turned_fit_equals_the_row_fit_of_the_transposed_frame_away_from_the_border(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Orders along the rows and orders along the columns get the same model inside the border (DY-2789)."""
    monkeypatch.setattr(backgroundModule, "quicklook_image", lambda **kwargs: None)
    frame = _scattered_light_frame(_sloping_light())
    transposed = CCDData(frame.data.T.copy(), unit=u.electron, meta=instrument_header(), mask=frame.mask.T.copy())
    worker = _subtractor(tmp_path, log)

    turned = _background(worker, frame, turnFit=True)
    rowFit = _background(worker, transposed, turnFit=False)

    # THE ZEROED BORDER OF THE ROW FIT BENDS ITS SPLINE AS FAR AS THE OUTERMOST ORDERS
    inner = (slice(ORDER_ROWS[1].start, ORDER_ROWS[-2].stop), slice(CLEAR_OF_BORDER, -CLEAR_OF_BORDER))
    np.testing.assert_allclose(turned[inner], rowFit.T[inner], rtol=0.015)


def test_turned_fit_returns_a_uniform_background_uniform_up_to_the_frame_edge(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The border left out of the fit does not pull the smoothed model down beside it (DY-2789)."""
    monkeypatch.setattr(backgroundModule, "quicklook_image", lambda **kwargs: None)
    worker = _subtractor(tmp_path, log)

    background = _background(worker, _scattered_light_frame(np.ones((410, 300))), turnFit=True)

    np.testing.assert_allclose(background, 1.0, rtol=1e-6)


def test_turned_fit_ignores_the_values_in_the_frame_border(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Wrong values in the border do not reach the model (DY-2789)."""
    monkeypatch.setattr(backgroundModule, "quicklook_image", lambda **kwargs: None)
    worker = _subtractor(tmp_path, log)
    expected = _background(worker, _scattered_light_frame(_sloping_light()), turnFit=True)
    frame = _scattered_light_frame(_sloping_light())
    # THE 3 PX MEDIAN FILTER RUNS BEFORE THE BORDER IS REMOVED, SO ITS REACH IS KEPT CLEAR
    isOuter = np.ones(frame.data.shape, dtype=bool)
    reach = backgroundModule.BORDER_WIDTH - 5
    isOuter[reach:-reach, reach:-reach] = False
    # WRONG BY TOO LITTLE FOR THE SIGMA CLIP TO REMOVE
    frame.data[isOuter] += 20.0

    background = _background(worker, frame, turnFit=True)

    np.testing.assert_allclose(background, expected, rtol=1e-6)


def test_turned_fit_is_smoothed_along_the_orders_only(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Light that changes only across the orders is not changed by a wide smoothing (DY-2789)."""
    monkeypatch.setattr(backgroundModule, "quicklook_image", lambda **kwargs: None)
    light = np.repeat(_sloping_light()[:, :1], 300, axis=1)
    worker = _subtractor(tmp_path, log)
    worker.turnFit = True

    worker.frame = _scattered_light_frame(light)
    narrow = worker.create_background_image(rowFitOrder=2, gaussianSigma=1).data
    worker.frame = _scattered_light_frame(light)
    wide = worker.create_background_image(rowFitOrder=2, gaussianSigma=60).data

    np.testing.assert_allclose(wide, narrow, rtol=1e-6)


def test_unturned_fit_still_fits_the_rows_with_the_border_as_zeros(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    """SOXS VIS, X-Shooter and science frames keep the row fit and its zeroed border (DY-2789)."""
    monkeypatch.setattr(backgroundModule, "quicklook_image", lambda **kwargs: None)
    worker = _subtractor(tmp_path, log)

    background = _background(worker, _scattered_light_frame(np.ones((410, 300))), turnFit=False)

    np.testing.assert_allclose(background[200, 5:12], 0.0, atol=1e-6)
    assert background[100, 150] == pytest.approx(1.0, rel=0.05)


def test_turned_fit_fills_a_column_with_no_data_from_its_nearest_fitted_column(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A fully masked band of columns is filled, not left at zero (DY-2789)."""
    monkeypatch.setattr(backgroundModule, "quicklook_image", lambda **kwargs: None)
    frame = _scattered_light_frame(np.ones((410, 300)))
    frame.mask[:, 100:130] = True
    worker = _subtractor(tmp_path, log)

    background = _background(worker, frame, turnFit=True)

    np.testing.assert_allclose(background, 1.0, rtol=1e-6)


def test_turned_fit_of_a_fully_masked_frame_is_zero(
    tmp_path: Path, log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    """With no unmasked pixel there is no light to model, so nothing is subtracted (DY-2789)."""
    monkeypatch.setattr(backgroundModule, "quicklook_image", lambda **kwargs: None)
    frame = _scattered_light_frame(np.ones((410, 300)))
    frame.mask[:] = True

    background = _background(_subtractor(tmp_path, log), frame, turnFit=True)

    np.testing.assert_array_equal(background, 0.0)


@pytest.mark.parametrize(
    ("arm", "fitAcrossOrders", "expected"),
    [("NIR", True, True), ("NIR", False, False), ("VIS", True, False), ("VIS", False, False)],
)
def test_only_a_frame_with_orders_along_the_rows_turns_the_fit_on_request(
    tmp_path: Path,
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    arm: str,
    fitAcrossOrders: bool,
    expected: bool,
) -> None:
    """SOXS NIR turns the fit when asked; VIS rows already cross the orders (DY-2789)."""
    import soxspipe.commonutils.toolkit as toolkit

    monkeypatch.setattr(backgroundModule, "quicklook_image", lambda **kwargs: None)
    monkeypatch.setattr(toolkit, "utility_setup", lambda **_: (str(tmp_path), str(tmp_path)))
    settings = pipeline_settings(tmp_path)
    frame = _frame()
    frame.header[keyword_lookup(log=log, settings=settings).get("SEQ_ARM")] = arm

    worker = subtract_background(
        log=log, frame=frame, orderTable="orders.fits", settings=settings, fitAcrossOrders=fitAcrossOrders
    )

    assert worker.turnFit is expected
