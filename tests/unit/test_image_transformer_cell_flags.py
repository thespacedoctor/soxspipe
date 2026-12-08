"""The flags of the cells of a rectified order are mapped back to the detector pixels they were made from (DY-2626).

The tests run the real ``image_transformer`` on the linear two-order synthetic map of
``test_image_transformer_full_slit``.
A 6-row call about the slit centre makes each cell of order 10 half of two neighbouring detector rows: row r of the
order holds detector rows 15 + r and 16 + r, in the one detector column of the cell.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.horne_extraction import CLIP_REJECTS_ATTR, detector_clip_rejects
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


def _extractions_with(clipRejects: np.ndarray | None) -> pd.DataFrame | None:
    """Return the extractions of an order that carry the given clip rejects, or *None* for an order that has none."""
    extractions = pd.DataFrame({"order": [10]})
    if clipRejects is not None:
        extractions.attrs[CLIP_REJECTS_ATTR] = clipRejects
    return extractions


def test_the_clip_rejects_of_the_extracted_orders_become_a_detector_mask(transformer) -> None:
    # ARRANGE: ORDER 10 REJECTED CELL (2, 5). ORDER 11 WAS EXTRACTED WITH NO CLIP (BOXCAR ONLY), WHICH LEAVES NO
    # ATTRIBUTE
    cells = _no_cell_flagged()
    cells[2, 5] = True
    extractions = [_extractions_with(cells), _extractions_with(None)]

    # ACT
    detectorMask = detector_clip_rejects(transformer, extractions)

    # ASSERT
    expected = np.zeros((DETECTOR_ROWS, DETECTOR_COLUMNS), dtype=bool)
    expected[[17, 18], 5] = True
    np.testing.assert_array_equal(detectorMask, expected)


def test_an_order_that_has_no_extraction_is_skipped(transformer) -> None:
    # ARRANGE
    cells = _no_cell_flagged()
    cells[2, 5] = True

    # ACT
    detectorMask = detector_clip_rejects(transformer, [_extractions_with(cells), None])

    # ASSERT
    assert detectorMask[17, 5]


def test_no_clip_rejects_in_any_order_gives_none(transformer) -> None:
    # ACT
    detectorMask = detector_clip_rejects(transformer, [_extractions_with(None), None])

    # ASSERT
    assert detectorMask is None


def test_the_extractions_can_be_concatenated_once_their_clip_rejects_are_taken(transformer) -> None:
    # ARRANGE: PANDAS COMPARES THE ATTRIBUTES OF THE FRAMES IT CONCATENATES, AND ARRAYS THAT DIFFER CANNOT BE COMPARED
    cells = _no_cell_flagged()
    cells[2, 5] = True
    other = _no_cell_flagged()
    other[4, 8] = True
    first, second = _extractions_with(cells), _extractions_with(other)

    # ACT
    detector_clip_rejects(transformer, [first, second])
    combined = pd.concat([first, second], ignore_index=True)

    # ASSERT
    assert len(combined) == 2
    assert CLIP_REJECTS_ATTR not in first.attrs
