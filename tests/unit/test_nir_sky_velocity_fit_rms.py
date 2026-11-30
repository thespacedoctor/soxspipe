"""Contracts for the rms of the NIR velocity fit, which gives the velocity orders their sky-shift error (DY-2360).

``sky_refit_result.rmsPx`` of a joined result pools the lines of the velocity fit with those of the own-correction
orders. The error of a velocity order is the scatter about the velocity alone.
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.nir_sky_refit import fallback_result, order_geometry, order_sky_correction, sky_refit_result
from soxspipe.commonutils.nir_sky_velocity import sky_velocity, velocity_correction, velocity_fit_rms_px

pytestmark = pytest.mark.unit

VELOCITY = sky_velocity(centreNm=1400.0, halfRangeNm=500.0, coefficients=(1.0e-4,))
GEOMETRY = order_geometry(centreNm=1200.0, halfRangeNm=15.0, dispersionNmPerPx=-0.08, medianPixelScaleNm=0.08)
VELOCITY_ORDER = 12
OWN_ORDER = 11


def _result(
    rows: list[tuple[int, float, float, bool]], velocityOrders: tuple[int, ...] = (VELOCITY_ORDER,)
) -> sky_refit_result:
    """A result with the given lines ``(order, residualPx, modelPx, clipped)`` and a velocity on ``velocityOrders``."""
    corrections = {o: velocity_correction(o, VELOCITY, GEOMETRY, nLines=4) for o in velocityOrders}
    corrections[OWN_ORDER] = order_sky_correction(OWN_ORDER, 0.0, (0.0,), 0.0, 4, GEOMETRY)
    lines = pd.DataFrame(rows, columns=["order", "residualPx", "modelPx", "clipped"])
    return sky_refit_result(corrections, VELOCITY.coefficients, 0, 9.9, 0.0, lines, None, VELOCITY)


def test_the_rms_is_that_of_the_kept_lines_of_the_velocity_orders_about_the_velocity() -> None:
    # ARRANGE: A CLIPPED LINE AND A LINE OF THE OWN-CORRECTION ORDER ARE LEFT OUT
    result = _result(
        [
            (VELOCITY_ORDER, 0.3, 0.0, False),
            (VELOCITY_ORDER, -0.1, 0.1, False),
            (VELOCITY_ORDER, 5.0, 0.0, True),
            (OWN_ORDER, 2.0, 0.0, False),
        ]
    )

    # ACT
    rms = velocity_fit_rms_px(result)

    # ASSERT
    assert rms == pytest.approx(np.sqrt(np.mean([0.3**2, 0.2**2])))


def test_the_rms_is_none_when_no_order_took_the_velocity() -> None:
    # ARRANGE
    result = _result([(OWN_ORDER, 2.0, 0.0, False)], velocityOrders=())

    # ACT / ASSERT
    assert velocity_fit_rms_px(result) is None


def test_the_rms_is_none_when_the_velocity_orders_kept_no_line() -> None:
    # ARRANGE
    result = _result([(VELOCITY_ORDER, 1.0, 0.0, True), (OWN_ORDER, 2.0, 0.0, False)])

    # ACT / ASSERT
    assert velocity_fit_rms_px(result) is None


def test_the_rms_is_none_for_a_result_with_no_fitted_lines() -> None:
    # ARRANGE: A FALLBACK RESULT HAS NO residualPx, modelPx OR clipped COLUMNS
    result = fallback_result(pd.DataFrame({"order": [], "catalogueNm": [], "observedNm": []}), "too few lines")

    # ACT / ASSERT
    assert velocity_fit_rms_px(result) is None


def test_the_rms_is_none_when_a_kept_velocity_line_has_no_finite_scatter() -> None:
    # ARRANGE
    result = _result([(VELOCITY_ORDER, float("nan"), 0.0, False), (OWN_ORDER, 2.0, 0.0, False)])

    # ACT / ASSERT
    assert velocity_fit_rms_px(result) is None


def test_the_rms_is_none_when_the_lines_lack_the_columns_of_a_fit() -> None:
    # ARRANGE: A VELOCITY ORDER, BUT LINES THAT WERE NEVER FITTED
    result = _result([(VELOCITY_ORDER, 0.3, 0.0, False)])
    unfitted = replace(result, lines=result.lines[["order", "residualPx"]])

    # ACT / ASSERT
    assert velocity_fit_rms_px(unfitted) is None
