"""The full-slit 2D build puts every order on one slit coordinate with its slit-illumination offset (DY-2647).

Spatial flexure shifts the science slit image on the detector. The slit image runs in opposite directions in some
orders (on VIS, orders 2 and 3 against orders 1 and 4), so one detector shift moves those orders opposite ways along the
slit, and the object trace jumps at their join unless each order is rectified on the SLIT map value minus its offset.

The scene is the synthetic two-order map of ``_full_slit_scene`` with one change: the slit runs up the detector in
order 10 and down it in order 11, both at 0.5 arcsec per pixel about detector row 18.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from astropy import units as u
from astropy.nddata import CCDData, StdDevUncertainty

from soxspipe.commonutils.image_transformer import image_transformer
from soxspipe.commonutils.rectified_frame import build_full_slit_transformer, rectify_orders
from tests.unit._full_slit_scene import (
    DETECTOR_COLUMNS,
    DETECTOR_PARAMS,
    DETECTOR_ROWS,
    NM_PER_PIXEL,
    ORDER_START_NM,
    TRACE_ROW,
    install_synthetic_map,
)

pytestmark = pytest.mark.unit

ARCSEC_PER_PIXEL = 0.5
# +1 WHERE THE SLIT RUNS UP THE DETECTOR, -1 WHERE IT RUNS DOWN
SLIT_DIRECTION = {10: 1.0, 11: -1.0}
# THE TRUE SLIT POSITION OF THE POINT SOURCE, AND THE FLEXURE SHIFT OF THE SLIT IMAGE ON THE DETECTOR (PIXELS)
SOURCE_ARCSEC = 1.0
DETECTOR_SHIFT_PX = 2.0
# THE OFFSET OF EACH ORDER: THE DETECTOR SHIFT SEEN ALONG THAT ORDER'S SLIT. POSITIVE PUTS THE IMAGE
# TOWARD +SLIT
OFFSETS_ARCSEC = {
    order: direction * DETECTOR_SHIFT_PX * ARCSEC_PER_PIXEL for order, direction in SLIT_DIRECTION.items()
}
# EACH ORDER READS THE SOURCE IN ITS OWN HALF OF THE COLUMNS, AS BOTH ORDERS OF THE SCENE READ THE SAME PIXELS
ORDER_COLUMNS = {10: slice(0, 15), 11: slice(15, 30)}


@pytest.fixture
def opposite_slit_map(monkeypatch: pytest.MonkeyPatch) -> None:
    """Patch the synthetic map so the slit of order 11 runs down the detector."""
    install_synthetic_map(monkeypatch, lambda: DETECTOR_PARAMS)

    def corners(transformer, order, wavelengths, slitPositions, chunkRows=None):
        x = (np.asarray(wavelengths) - ORDER_START_NM[order]) / NM_PER_PIXEL
        y = SLIT_DIRECTION[order] * np.asarray(slitPositions) / ARCSEC_PER_PIXEL + TRACE_ROW
        return x.astype(np.float32), y.astype(np.float32)

    monkeypatch.setattr(image_transformer, "_corner_pixel_positions", corners)


def _source_row(order: int) -> int:
    """The detector row of the point source in an order, after the flexure shift."""
    return int(TRACE_ROW + SLIT_DIRECTION[order] * SOURCE_ARCSEC / ARCSEC_PER_PIXEL + DETECTOR_SHIFT_PX)


def _point_source_frame() -> CCDData:
    """A frame with the point source on one detector row in each order's columns, and nothing else."""
    flux = np.zeros((DETECTOR_ROWS, DETECTOR_COLUMNS))
    for order, columns in ORDER_COLUMNS.items():
        flux[_source_row(order), columns] = 100.0
    return CCDData(
        flux,
        unit=u.electron,
        mask=np.zeros(flux.shape, dtype=bool),
        uncertainty=StdDevUncertainty(np.ones(flux.shape), unit=u.electron),
    )


def _slit_peaks(log: object, slitOffsetsArcsec: dict[int, float] | None) -> dict[int, float]:
    """Rectify the point-source frame and return the flux-weighted slit position (arcsec) of the source per order."""
    transformer = build_full_slit_transformer(
        log,
        {},
        pd.DataFrame({"order": [10, 11]}),
        "map.fits",
        "coefficients.fits",
        _point_source_frame(),
        skyShiftsNm=None,
        skyCorrections=None,
        slitOffsetsArcsec=slitOffsetsArcsec,
    )
    orders = rectify_orders(transformer, _point_source_frame())
    step = transformer.slitGridStepArcsec
    rowCentres = (np.arange(transformer.slitGridRows) + 0.5) * step - transformer.slitGridRows * step / 2
    peaks = {}
    for order, columns in ORDER_COLUMNS.items():
        profile = np.nansum(orders[order].flux[:, columns], axis=1)
        peaks[order] = float(np.sum(profile * rowCentres) / np.sum(profile))
    return peaks


def test_without_offsets_one_detector_shift_moves_the_two_orders_opposite_ways_along_the_slit(
    log, opposite_slit_map
) -> None:
    # ACT
    peaks = _slit_peaks(log, None)

    # ASSERT: THE 2 PX SHIFT IS +1 ARCSEC IN ORDER 10 AND -1 ARCSEC IN ORDER 11, SO THE TRACE JUMPS 2 ARCSEC AT THE JOIN
    assert peaks[10] == pytest.approx(2.0, abs=1e-6)
    assert peaks[11] == pytest.approx(0.0, abs=1e-6)


def test_with_each_orders_offset_the_point_source_sits_at_one_slit_position_on_both_sides_of_the_join(
    log, opposite_slit_map
) -> None:
    # ACT
    peaks = _slit_peaks(log, OFFSETS_ARCSEC)

    # ASSERT: BOTH ORDERS PUT THE SOURCE AT ITS TRUE SLIT POSITION
    assert peaks[10] == pytest.approx(SOURCE_ARCSEC, abs=1e-6)
    assert peaks[11] == pytest.approx(SOURCE_ARCSEC, abs=1e-6)


def test_an_order_with_no_offset_is_rectified_unshifted(log, opposite_slit_map) -> None:
    # ACT
    peaks = _slit_peaks(log, {10: OFFSETS_ARCSEC[10]})

    # ASSERT
    assert peaks[10] == pytest.approx(SOURCE_ARCSEC, abs=1e-6)
    assert peaks[11] == pytest.approx(0.0, abs=1e-6)


def test_order_slit_shifts_need_a_fixed_slit_centre(log, opposite_slit_map) -> None:
    # ACT / ASSERT: A GRID CENTRED ON THE OBJECT TRACE ALREADY FOLLOWS THE SLIT IMAGE, SO IT TAKES NO SHIFT
    with pytest.raises(ValueError, match="orderSlitShiftsArcsec needs fixedSlitCentreArcsec"):
        image_transformer(
            log=log,
            settings={},
            orderPixelTable=pd.DataFrame({"order": [10, 11]}),
            twoDMapPath="map.fits",
            dispersionMap="coefficients.fits",
            associatedFrame=object(),
            slitHalfLength=3,
            orderSlitShiftsArcsec={10: 1.0},
        )
