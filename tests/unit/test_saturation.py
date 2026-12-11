"""Unit tests for the saturated-pixel mask and the saturated-trace count (DY-2721)."""

from __future__ import annotations

import numpy as np
import pytest

from soxspipe.commonutils.saturation import (
    SATURATED_PIXELS_QC,
    SATURATED_TRACE_QC,
    TRACE_HALF_WIDTH_ARCSEC,
    count_saturated_trace_pixels,
    frames_mask,
    frames_pixel_count,
    nir_hole_mask,
    order_trace,
    saturated_frame,
    saturated_pixel_mask,
    saturation_level,
)

pytestmark = pytest.mark.unit

VIS_LEVEL = 65535.0
NIR_LEVEL = 45000.0
# A DETECTOR OF 2 ORDERS SIDE BY SIDE: COLUMNS 0-19 ARE ORDER 1, 20-39 ORDER 2; ROWS RUN ALONG THE DISPERSION
NROWS = 100
NCOLS = 40
ORDER_WIDTH = 20
# EACH COLUMN OF AN ORDER IS 0.5 ARCSEC OF SLIT, CENTRED ON THE MIDDLE OF THE ORDER
ARCSEC_PER_COLUMN = 0.5
# WAVELENGTH (NM) OF ROW 0 AND THE STEP PER ROW
WAVELENGTH_START = 500.0
WAVELENGTH_STEP = 0.1
# THE EXTRACTION WINDOW OF EACH ORDER (NM): ROWS 10-89
WINDOW = (501.0, 508.9)


def _detector_maps() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The order, wavelength and slit-position images of the two-order test detector."""
    cols = np.arange(NCOLS)
    rows = np.arange(NROWS)
    orderImage = np.tile(np.where(cols < ORDER_WIDTH, 1.0, 2.0), (NROWS, 1))
    slitRow = ((cols % ORDER_WIDTH) - (ORDER_WIDTH - 1) / 2) * ARCSEC_PER_COLUMN
    slitImage = np.tile(slitRow, (NROWS, 1))
    wavelengthImage = np.tile((WAVELENGTH_START + rows * WAVELENGTH_STEP)[:, None], (1, NCOLS))
    return orderImage, wavelengthImage, slitImage


def _traces(centreArcsec: float = 0.0) -> dict[int, order_trace]:
    """An object trace at a fixed slit position in both orders."""
    return {order: order_trace(np.array([centreArcsec]), *WINDOW) for order in (1, 2)}


def _count(mask: np.ndarray, traces: dict[int, order_trace] | None = None) -> int:
    orderImage, wavelengthImage, slitImage = _detector_maps()
    return count_saturated_trace_pixels(
        mask, orderImage, wavelengthImage, slitImage, traces or _traces(), dispersionAxis="y"
    )


def _centre_column(order: int) -> int:
    """A column on the object trace (slit position +0.25 arcsec) of the order."""
    return (order - 1) * ORDER_WIDTH + ORDER_WIDTH // 2


def test_qc_names_and_trace_half_width_follow_the_ticket() -> None:
    # ASSERT
    assert SATURATED_TRACE_QC == "N SATURATED TRACE"
    assert SATURATED_PIXELS_QC == "N SATURATED PIXELS"
    assert TRACE_HALF_WIDTH_ARCSEC == 3.0


def test_saturation_level_reads_the_detector_parameter() -> None:
    # ACT / ASSERT
    assert saturation_level({"saturation": 65535}) == VIS_LEVEL
    assert saturation_level({"gain": 1.0}) is None


def test_vis_mask_flags_pixels_at_or_above_the_level_only() -> None:
    # ARRANGE
    data = np.array([[65534.0, 65535.0], [70000.0, 0.0]])

    # ACT
    mask = saturated_pixel_mask(data, VIS_LEVEL)

    # ASSERT
    assert mask.tolist() == [[False, True], [True, False]]


def test_nir_holes_next_to_a_saturated_pixel_are_masked() -> None:
    # ARRANGE: A BRIGHT CORE WITH A RING AT THE NIR LEVEL AND A 2-PIXEL HOLE NEAR 0 INSIDE IT
    data = np.full((9, 9), 300.0)
    data[2:7, 2:7] = 30000.0
    data[3:6, 3:6] = 48000.0
    data[4, 4] = 15.0
    data[4, 5] = 40.0

    # ACT
    mask = saturated_pixel_mask(data, NIR_LEVEL, findHoles=True)

    # ASSERT: THE HOLES AND THE RING ARE MASKED, THE OUTER SKIRT AND THE SKY ARE NOT
    assert mask[4, 4] and mask[4, 5]
    assert mask[3:6, 3:6].all()
    assert mask.sum() == 9
    assert not mask[2, 2] and not mask[0, 0]


def test_nir_hole_at_the_edge_of_a_core_with_mixed_neighbours_is_masked() -> None:
    # ARRANGE: A HOLE AT THE CORNER OF A SATURATED CORE: 3 SATURATED NEIGHBOURS, 5 IN THE BRIGHT UNSATURATED SKIRT
    data = np.full((9, 9), 300.0)
    data[1:8, 1:8] = 30000.0
    data[3:6, 3:6] = 48000.0
    data[3, 3] = 20.0

    # ACT
    holes = nir_hole_mask(data, data >= NIR_LEVEL, NIR_LEVEL)

    # ASSERT
    assert holes[3, 3]
    assert holes.sum() == 1


def test_nir_low_pixels_away_from_saturation_are_not_holes() -> None:
    # ARRANGE: A DEAD PIXEL IN A FAINT REGION AND A SATURATED PIXEL FAR FROM IT
    data = np.full((9, 9), 300.0)
    data[1, 1] = 0.0
    data[7, 7] = 50000.0

    # ACT
    holes = nir_hole_mask(data, data >= NIR_LEVEL, NIR_LEVEL)

    # ASSERT
    assert not holes.any()


def test_vis_mask_finds_no_holes() -> None:
    # ARRANGE
    data = np.full((5, 5), 30000.0)
    data[2, 2] = 70000.0
    data[2, 3] = 0.0

    # ACT
    mask = saturated_pixel_mask(data, VIS_LEVEL)

    # ASSERT
    assert mask.sum() == 1


def test_trace_saturated_over_ten_or_more_dispersion_pixels_reaches_ten() -> None:
    # ARRANGE: A SATURATED CORE 3 COLUMNS WIDE OVER 12 ROWS OF ORDER 1
    mask = np.zeros((NROWS, NCOLS), dtype=bool)
    centre = _centre_column(1)
    mask[40:52, centre - 1 : centre + 2] = True

    # ACT
    count = _count(mask)

    # ASSERT: ONE COUNT PER DISPERSION PIXEL, NOT PER SATURATED PIXEL
    assert count == 12
    assert count >= 10


def test_cosmic_ray_blob_on_the_trace_stays_below_ten() -> None:
    # ARRANGE: A 3x3 SATURATED COSMIC-RAY BLOB ON THE TRACE OF ORDER 2
    mask = np.zeros((NROWS, NCOLS), dtype=bool)
    centre = _centre_column(2)
    mask[60:63, centre - 1 : centre + 2] = True

    # ACT / ASSERT
    assert _count(mask) == 3


def test_saturated_pixels_off_the_trace_are_not_counted() -> None:
    # ARRANGE: SATURATION AT THE ORDER EDGE, 4.75 ARCSEC FROM A TRACE AT 0 ARCSEC
    mask = np.zeros((NROWS, NCOLS), dtype=bool)
    mask[40:60, 0] = True

    # ACT / ASSERT
    assert _count(mask) == 0


def test_the_trace_follows_its_fitted_centre() -> None:
    # ARRANGE: THE SAME EDGE SATURATION, WITH THE OBJECT TRACE AT -4 ARCSEC
    mask = np.zeros((NROWS, NCOLS), dtype=bool)
    mask[40:60, 0] = True

    # ACT / ASSERT
    assert _count(mask, _traces(centreArcsec=-4.0)) == 20


def test_saturated_pixels_outside_wlmin_wlmax_are_not_counted() -> None:
    # ARRANGE: ON THE TRACE, BUT IN ROWS 0-9 AND 90-99, OUTSIDE THE WINDOW OF THE ORDER (A GHOST BELOW WLMIN)
    mask = np.zeros((NROWS, NCOLS), dtype=bool)
    centre = _centre_column(1)
    mask[0:10, centre] = True
    mask[90:100, centre] = True
    mask[50, centre] = True

    # ACT / ASSERT: ONLY THE ROW INSIDE THE WINDOW COUNTS
    assert _count(mask) == 1


def test_orders_with_no_trace_and_inter_order_pixels_are_not_counted() -> None:
    # ARRANGE: ORDER 2 HAS NO TRACE, AND ONE PIXEL HAS NO ORDER
    mask = np.zeros((NROWS, NCOLS), dtype=bool)
    mask[50, _centre_column(2)] = True
    mask[51, _centre_column(1)] = True
    orderImage, wavelengthImage, slitImage = _detector_maps()
    orderImage[51, _centre_column(1)] = np.nan

    # ACT
    count = count_saturated_trace_pixels(
        mask, orderImage, wavelengthImage, slitImage, {1: _traces()[1]}, dispersionAxis="y"
    )

    # ASSERT
    assert count == 0


def test_dispersion_along_x_counts_columns() -> None:
    # ARRANGE: THE TEST DETECTOR TRANSPOSED, SO THE DISPERSION RUNS ALONG X
    mask = np.zeros((NROWS, NCOLS), dtype=bool)
    centre = _centre_column(1)
    mask[40:52, centre - 1 : centre + 2] = True
    orderImage, wavelengthImage, slitImage = _detector_maps()

    # ACT
    count = count_saturated_trace_pixels(
        mask.T, orderImage.T, wavelengthImage.T, slitImage.T, _traces(), dispersionAxis="x"
    )

    # ASSERT
    assert count == 12


def test_frames_mask_and_count_pick_the_named_frames() -> None:
    # ARRANGE
    first = np.zeros((2, 2), dtype=bool)
    first[0, 0] = True
    second = np.zeros((2, 2), dtype=bool)
    second[1, 1] = True
    frames = (saturated_frame(1.0, 1, first), saturated_frame(2.0, 1, second), saturated_frame(3.0, 7, None))

    # ACT / ASSERT
    assert frames_mask(frames, [1.0]).tolist() == first.tolist()
    assert frames_mask(frames).tolist() == (first | second).tolist()
    assert frames_pixel_count(frames, [2.0]) == 1
    assert frames_pixel_count(frames) == 7


def test_frames_mask_falls_back_to_every_frame_when_no_key_matches() -> None:
    # ARRANGE
    first = np.ones((2, 2), dtype=bool)
    frames = (saturated_frame(1.0, 4, first),)

    # ACT / ASSERT
    assert frames_mask(frames, [9.0]).all()
    assert frames_pixel_count(frames, [9.0]) == 4


def test_no_frames_give_no_mask_and_no_count() -> None:
    # ACT / ASSERT
    assert frames_mask(()) is None
    assert frames_pixel_count(()) is None
    assert frames_mask((saturated_frame(1.0, 0, None),)) is None
