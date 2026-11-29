"""Contracts for the standard error of an order's own offset in the NIR global sky-line fit (DY-2360).

The ``SKY SHIFT O<n> ERR`` QC of an order that took its own offset from the model is the standard error of that offset
(DY-2307). ``fit_nir_sky_model`` already computes it to shrink the offset, and now reports it with each correction.
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.nir_sky_refit import (
    MIN_CLIP_SCALE_PX,
    MIN_OFFSET_LINES,
    fit_nir_sky_model,
    order_geometry,
    sky_tuning_settings,
)
from soxspipe.commonutils.sky_shift_error import MEDIAN_ERROR_FACTOR
from soxspipe.commonutils.ug_wavelength_transfer import detector_px_to_nm_shift

pytestmark = pytest.mark.unit

ORDERS = list(range(11, 19))
PIXEL_SCALE_NM = 0.06
HALF_RANGE_NM = 40.0
LINES_PER_ORDER = 10
# A SMOOTH DETECTOR MOTION (px) OF EVERY ORDER, WITH NO NOISE, SO THE SCATTER OF THE LINES IS BELOW ITS FLOOR
MODEL_PX = -3.0
SETTINGS = sky_tuning_settings()


def _geometry() -> dict[int, order_geometry]:
    return {
        o: order_geometry(
            centreNm=1000.0 + 100.0 * (o - 11),
            halfRangeNm=HALF_RANGE_NM,
            dispersionNmPerPx=PIXEL_SCALE_NM * (1 if o % 2 else -1),
            medianPixelScaleNm=PIXEL_SCALE_NM,
        )
        for o in ORDERS
    }


def _noiseless_lines(lineCounts: dict[int, int] | None = None) -> pd.DataFrame:
    geometry = _geometry()
    frames = []
    for o in ORDERS:
        n = (lineCounts or {}).get(o, LINES_PER_ORDER)
        observed = geometry[o].centreNm + np.linspace(-0.9, 0.9, n) * HALF_RANGE_NM
        shiftNm = detector_px_to_nm_shift(np.full(n, MODEL_PX), geometry[o].dispersionNmPerPx)
        frames.append(pd.DataFrame({"order": o, "catalogueNm": observed + shiftNm, "observedNm": observed}))
    return pd.concat(frames, ignore_index=True)


def test_an_order_with_enough_lines_reports_the_standard_error_of_its_offset() -> None:
    # ARRANGE
    lines = _noiseless_lines()

    # ACT
    result = fit_nir_sky_model(lines, _geometry(), SETTINGS)

    # ASSERT: NO SCATTER, SO THE POOLED SIGMA IS ITS FLOOR
    expected = MEDIAN_ERROR_FACTOR * MIN_CLIP_SCALE_PX / math.sqrt(LINES_PER_ORDER)
    assert result.fallbackReason is None
    for o in ORDERS:
        assert result.corrections[o].offsetErrorPx == pytest.approx(expected, rel=1e-6)


def test_the_offset_error_shrinks_with_the_square_root_of_the_lines_of_the_order() -> None:
    # ARRANGE
    lines = _noiseless_lines({14: 4 * LINES_PER_ORDER})

    # ACT
    result = fit_nir_sky_model(lines, _geometry(), SETTINGS)

    # ASSERT
    ratio = result.corrections[12].offsetErrorPx / result.corrections[14].offsetErrorPx
    assert ratio == pytest.approx(2.0, rel=1e-6)


def test_an_order_with_too_few_lines_for_an_offset_has_no_offset_error() -> None:
    # ARRANGE
    lines = _noiseless_lines({15: MIN_OFFSET_LINES - 1})

    # ACT
    result = fit_nir_sky_model(lines, _geometry(), SETTINGS)

    # ASSERT
    assert result.corrections[15].offsetErrorPx is None
    assert result.corrections[14].offsetErrorPx is not None


def test_an_order_with_no_lines_has_no_offset_error() -> None:
    # ARRANGE
    lines = _noiseless_lines()
    lines = lines.loc[lines["order"] != 18]

    # ACT
    result = fit_nir_sky_model(lines, _geometry(), SETTINGS)

    # ASSERT
    assert result.corrections[18].offsetErrorPx is None


def test_a_frame_where_no_order_has_enough_lines_for_an_offset_reports_no_offset_error() -> None:
    # ARRANGE: 8 ORDERS OF 3 LINES GIVE ENOUGH LINES FOR THE FIT, BUT NONE HAS ENOUGH FOR AN OFFSET
    lines = _noiseless_lines(dict.fromkeys(ORDERS, MIN_OFFSET_LINES - 1))

    # ACT
    result = fit_nir_sky_model(lines, _geometry(), SETTINGS)

    # ASSERT
    assert result.fallbackReason is None
    assert {c.offsetErrorPx for c in result.corrections.values()} == {None}
