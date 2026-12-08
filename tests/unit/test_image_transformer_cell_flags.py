"""The flags of the cells of a rectified order are mapped back to the detector pixels they were made from (DY-2626).

The tests run the real ``image_transformer`` on the linear two-order synthetic map of
``test_image_transformer_full_slit``.
A 6-row call about the slit centre makes each cell of order 10 half of two neighbouring detector rows: row r of the
order holds detector rows 15 + r and 16 + r, in the one detector column of the cell.
"""

from __future__ import annotations

import numpy as np
import pytest

from soxspipe.commonutils.horne_extraction import detector_clip_rejects
from soxspipe.commonutils.image_transformer import FLAGGED_AREA_LIMIT, FLAGGED_PIXEL_AREA_FRACTION
from tests.unit._full_slit_scene import (
    DETECTOR_COLUMNS,
    DETECTOR_PARAMS,
    DETECTOR_ROWS,
    ORDER_COLUMNS,
    build_transformer,
    install_synthetic_map,
)

pytestmark = pytest.mark.unit

ORDER_ROWS = 6


@pytest.fixture
def transformer(log: object, monkeypatch: pytest.MonkeyPatch):
    """Return a real transformer on the synthetic map, with 6 rows about the slit centre."""
    install_synthetic_map(monkeypatch, lambda: DETECTOR_PARAMS)
    return build_transformer(log)


def _no_cell_flagged() -> np.ndarray:
    return np.zeros((ORDER_ROWS, ORDER_COLUMNS), dtype=bool)


def test_a_flagged_cell_flags_the_detector_pixels_that_lie_half_or_more_in_it(transformer) -> None:
    # ARRANGE: CELL (2, 5) OF ORDER 10 HOLDS HALF OF DETECTOR ROWS 17 AND 18 IN COLUMN 5
    cells = _no_cell_flagged()
    cells[2, 5] = True

    # ACT
    detectorMask = transformer.detector_mask_of_cells({10: cells})

    # ASSERT
    expected = np.zeros((DETECTOR_ROWS, DETECTOR_COLUMNS), dtype=bool)
    expected[[17, 18], 5] = True
    np.testing.assert_array_equal(detectorMask, expected)


def test_a_pixel_with_less_of_its_area_in_the_flagged_cells_than_the_minimum_is_not_flagged(transformer) -> None:
    # ARRANGE: EACH PIXEL OF A FLAGGED CELL HAS HALF OF ITS AREA IN IT, SO A MINIMUM OF THREE QUARTERS FLAGS NONE
    cells = _no_cell_flagged()
    cells[2, 5] = True

    # ACT
    detectorMask = transformer.detector_mask_of_cells({10: cells}, minimumFraction=0.75)

    # ASSERT
    assert not detectorMask.any()


def test_the_default_minimum_fraction_is_the_named_constant(transformer) -> None:
    # ARRANGE: EACH PIXEL OF THE FLAGGED CELL HAS EXACTLY HALF OF ITS AREA IN IT
    cells = _no_cell_flagged()
    cells[2, 5] = True

    # ACT
    byDefault = transformer.detector_mask_of_cells({10: cells})
    byConstant = transformer.detector_mask_of_cells({10: cells}, minimumFraction=FLAGGED_PIXEL_AREA_FRACTION)

    # ASSERT
    assert FLAGGED_PIXEL_AREA_FRACTION == 0.5
    np.testing.assert_array_equal(byDefault, byConstant)


@pytest.mark.parametrize(
    ("areaFraction", "isFlagged"),
    [(FLAGGED_AREA_LIMIT + 0.01, True), (FLAGGED_AREA_LIMIT, False), (0.0, False)],
)
def test_a_cell_is_flagged_when_more_than_the_area_limit_of_it_is_flagged(
    transformer, areaFraction: float, isFlagged: bool
) -> None:
    # ARRANGE
    image = np.full((2, 3), areaFraction)

    # ACT
    flagged = transformer.flagged_cells(image)

    # ASSERT
    assert flagged.dtype == bool
    assert flagged.all() == isFlagged


def test_a_flag_in_an_order_that_is_not_given_flags_no_pixel(transformer) -> None:
    # ARRANGE: ORDER 11 SITS ON THE SAME PIXELS AS ORDER 10 IN THIS SCENE, AND ONLY ORDER 11 IS GIVEN, WITH NO FLAG
    # ACT
    detectorMask = transformer.detector_mask_of_cells({11: _no_cell_flagged()})

    # ASSERT
    assert detectorMask.shape == (DETECTOR_ROWS, DETECTOR_COLUMNS)
    assert not detectorMask.any()


def test_a_cell_mask_of_the_wrong_shape_raises_a_value_error(transformer) -> None:
    # ARRANGE
    cells = np.zeros((ORDER_ROWS + 1, ORDER_COLUMNS), dtype=bool)

    # ACT / ASSERT
    with pytest.raises(ValueError, match="order 10"):
        transformer.detector_mask_of_cells({10: cells})


def test_the_clip_rejects_of_the_extracted_orders_become_a_detector_mask(transformer) -> None:
    # ARRANGE: ORDER 10 REJECTED CELL (2, 5). ORDER 11 WAS EXTRACTED WITH NO CLIP (BOXCAR ONLY)
    cells = _no_cell_flagged()
    cells[2, 5] = True

    # ACT
    detectorMask = detector_clip_rejects(transformer, [cells, None])

    # ASSERT
    expected = np.zeros((DETECTOR_ROWS, DETECTOR_COLUMNS), dtype=bool)
    expected[[17, 18], 5] = True
    np.testing.assert_array_equal(detectorMask, expected)


def test_an_order_that_has_no_extraction_is_skipped(transformer) -> None:
    # ARRANGE: ORDER 10 GAVE NO SLICE, AND ORDER 11 SITS ON THE SAME PIXELS
    cells = _no_cell_flagged()
    cells[2, 5] = True

    # ACT
    detectorMask = detector_clip_rejects(transformer, [None, cells])

    # ASSERT
    assert detectorMask[17, 5]


def test_no_clip_rejects_in_any_order_gives_none(transformer) -> None:
    # ACT
    detectorMask = detector_clip_rejects(transformer, [None, None])

    # ASSERT
    assert detectorMask is None


def test_an_uncached_image_is_no_longer_rectified(transformer) -> None:
    # ARRANGE
    transformer.cache_image("flagged", np.ones((DETECTOR_ROWS, DETECTOR_COLUMNS), dtype=np.float32))
    assert all("flagged" in image for image in transformer.get_order_rectified())

    # ACT
    transformer.uncache_image("flagged")

    # ASSERT
    assert all("flagged" not in image for image in transformer.get_order_rectified())


def test_uncaching_an_image_that_was_never_cached_changes_nothing(transformer) -> None:
    # ACT
    transformer.uncache_image("never_cached")

    # ASSERT
    assert all("never_cached" not in image for image in transformer.get_order_rectified())
