"""The sky spectrum of the extraction leaves out the bad pixels of the sky frame (DY-1337).

The tests run the real ``image_transformer`` on the synthetic map of ``_full_slit_scene``. A 6-row call about the slit
centre makes row r of order 10 half of detector rows 15 + r and 16 + r, in the one detector column of the cell.
"""

from __future__ import annotations

import importlib

import numpy as np
import pandas as pd
import pytest
from astropy import units as u
from astropy.nddata import CCDData

from soxspipe.commonutils.horne_extraction import compute_boxcar_extractions, compute_extractions
from soxspipe.commonutils.slit_mean_sky import cache_sky_frame, slit_mean_sky
from tests.factories.transformer_stubs import ClipRejectMappingStub
from tests.unit._full_slit_scene import (
    DETECTOR_COLUMNS,
    DETECTOR_PARAMS,
    DETECTOR_ROWS,
    ORDER_COLUMNS,
    build_transformer,
    install_synthetic_map,
)
from tests.unit.test_horne_extraction_helpers import _configure_synthetic_orchestration

pytestmark = pytest.mark.unit

ORDER_ROWS = 6
SKY = 100.0
HOT = 9.0e4
HOT_COLUMN = 5


@pytest.fixture
def transformer(log: object, monkeypatch: pytest.MonkeyPatch):
    """Return a real transformer on the synthetic map, with 6 rows about the slit centre."""
    install_synthetic_map(monkeypatch, lambda: DETECTOR_PARAMS)
    return build_transformer(log)


def _sky_frame(badRows: tuple[int, ...] = (17,), value: float = HOT, *, isMasked: bool = True) -> CCDData:
    """A flat sky with bad pixels in one detector column, which the mask flags."""
    data = np.full((DETECTOR_ROWS, DETECTOR_COLUMNS), SKY)
    mask = np.zeros(data.shape, dtype=bool)
    data[list(badRows), HOT_COLUMN] = value
    mask[list(badRows), HOT_COLUMN] = isMasked
    return CCDData(data, unit=u.electron, mask=mask)


def _order_images(transformer, skyFrame: CCDData) -> dict[str, np.ndarray]:
    """The rectified images of order 10, with a flat object and no flag on the object frame."""
    objectFrame = np.ones((DETECTOR_ROWS, DETECTOR_COLUMNS))
    cache_sky_frame(transformer, skyFrame)
    transformer.cache_image("fluxRaw", objectFrame, associatedMask=np.zeros(objectFrame.shape, dtype=bool))
    [index] = [i for i, order in enumerate(transformer.uniqueOrders) if order == 10]
    return transformer.get_order_rectified()[index]


def test_a_hot_pixel_that_the_mask_flags_does_not_reach_the_sky_spectrum(transformer) -> None:
    images = _order_images(transformer, _sky_frame())

    np.testing.assert_allclose(slit_mean_sky(images), np.full(ORDER_COLUMNS, SKY))


def test_a_hot_pixel_that_nothing_flags_stays_in_the_sky_spectrum(transformer) -> None:
    """The mask does the work, not a clip of the sky values."""
    images = _order_images(transformer, _sky_frame(isMasked=False))

    sky = slit_mean_sky(images)

    assert sky[HOT_COLUMN] == pytest.approx(SKY + (HOT - SKY) / ORDER_ROWS)
    np.testing.assert_allclose(np.delete(sky, HOT_COLUMN), SKY)


def test_a_flagged_sky_pixel_does_not_spread_to_its_neighbour_cells(transformer) -> None:
    """Only the cells that hold the pixel are left out, and no cell carries its value."""
    images = _order_images(transformer, _sky_frame())

    np.testing.assert_allclose(images["fluxSky"], SKY)
    flaggedCells = np.argwhere(transformer.flagged_cells(images["skyFlagged"]))
    assert flaggedCells.tolist() == [[1, HOT_COLUMN], [2, HOT_COLUMN]]


def test_a_pixel_with_no_value_is_left_out_of_the_sky_even_when_nothing_flags_it(transformer) -> None:
    images = _order_images(transformer, _sky_frame(value=np.nan, isMasked=False))

    np.testing.assert_allclose(slit_mean_sky(images), SKY)


def test_a_wavelength_whose_whole_slit_is_flagged_has_no_sky_value(transformer) -> None:
    images = _order_images(transformer, _sky_frame(badRows=tuple(range(DETECTOR_ROWS))))

    sky = slit_mean_sky(images)

    assert np.isnan(sky[HOT_COLUMN])
    np.testing.assert_allclose(np.delete(sky, HOT_COLUMN), SKY)


def test_the_mask_of_the_sky_frame_does_not_become_the_mask_of_the_object(transformer) -> None:
    images = _order_images(transformer, _sky_frame())

    assert not images["bpMask"].any()


def test_a_sky_frame_with_no_mask_gives_the_plain_mean(transformer) -> None:
    skyFrame = CCDData(np.full((DETECTOR_ROWS, DETECTOR_COLUMNS), SKY), unit=u.electron)

    np.testing.assert_allclose(slit_mean_sky(_order_images(transformer, skyFrame)), SKY)


@pytest.mark.parametrize("extraction", ["optimal", "boxcar"])
def test_both_extractions_leave_the_flagged_sky_cells_out(extraction: str) -> None:
    # ARRANGE: THE MIDDLE SLICE HAS ONE HOT SKY CELL AND THE LAST ONE HAS NO USABLE SKY CELL
    sky = np.array([[2.0, 900.0, 900.0], [4.0, 4.0, 900.0]])
    images = {
        "fluxRaw": np.ones((2, 3)),
        "objectProfile": np.full((2, 3), 0.5),
        "variance": np.ones((2, 3)),
        "mask": np.zeros((2, 3), dtype=bool),
        "wavelength": np.array([[500.0, 501.0, 502.0]] * 2),
        "fluxSky": sky,
        "skyFlagged": np.where(sky > 100, 1.0, 0.0),
    }
    slices = pd.DataFrame({"pixelScaleNm": [1.0, 1.0, 1.0]})

    # ACT
    if extraction == "optimal":
        result = compute_extractions(slices, images, order=10).extractions
    else:
        result = compute_boxcar_extractions(slices, images)

    # ASSERT: THE SLICE WITH NO SKY KEEPS ITS OBJECT FLUX
    np.testing.assert_allclose(result["skyFlux"], [3.0, 4.0, np.nan])
    np.testing.assert_allclose(result["extractedFluxOptimal"], 2.0)


def test_the_extraction_caches_the_sky_with_its_own_mask_before_the_object(
    log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The last mask cached becomes ``bpMask``, so the object frame must come after the sky frame."""
    # ARRANGE
    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=False)
    calls: list[tuple[str, object]] = []

    class RecordingTransformer(ClipRejectMappingStub):
        def __init__(self, **kwargs: object) -> None:
            pass

        def cache_image(self, name: str, image: np.ndarray, associatedMask: object = None) -> None:
            calls.append((name, associatedMask))

        def get_order_slices(self) -> list[pd.DataFrame]:
            return [pd.DataFrame({"order": [10, 10]})]

        def get_order_wavelength_ranges(self) -> list[tuple[float, float]]:
            return [(499.0, 503.0)]

        def get_order_rectified(self) -> list[dict[str, np.ndarray]]:
            return [{"fluxSky": np.ones((2, 3))}]

    monkeypatch.setattr(
        importlib.import_module("soxspipe.commonutils.image_transformer"), "image_transformer", RecordingTransformer
    )
    skyMask = np.array([[True, False, False], [False, False, False]])
    extractor.subtractedFrame = CCDData(np.ones((2, 3)), unit=u.electron, mask=skyMask)

    # ACT
    extractor.extract()

    # ASSERT
    names = [name for name, _ in calls]
    assert names.index("fluxSky") < names.index("fluxRaw")
    np.testing.assert_array_equal(dict(calls)["fluxSky"], skyMask)
