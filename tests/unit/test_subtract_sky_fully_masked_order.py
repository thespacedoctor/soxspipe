"""An order with every sky pixel masked stops the stare sky fit with an error that names the order (DY-2773)."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
import pytest

from tests.unit.test_subtract_sky_bspline_characterization import _skyline_order, _subtractor

pytestmark = pytest.mark.unit


def _fully_masked_order(orderNumber: int) -> pd.DataFrame:
    """The order the rolling clip hands on when the calibration frames mask all of it."""
    return _skyline_order(orderNumber=orderNumber).assign(flagged_all_clipped=True, residual_windowed_std=np.nan)


def test_an_order_with_every_sky_pixel_masked_raises_an_error_naming_the_order_and_the_cause(log: Any) -> None:
    # ARRANGE
    subtractor = _subtractor(log, arm="NIR")

    # ACT / ASSERT
    with pytest.raises(ValueError, match=r"(?s)order 10 .*no usable sky pixels.*master dark"):
        subtractor.fit_bspline_curve_to_sky(_fully_masked_order(10).astype({"order": float}))


def test_an_order_whose_last_usable_pixels_were_masked_after_the_rolling_clip_gets_the_same_error(log: Any) -> None:
    # ARRANGE: THE NOISE COLUMN WAS MEASURED BEFORE THE OBJECT MASK FLAGGED THE REST OF THE ORDER
    subtractor = _subtractor(log, arm="NIR")
    pixels = _skyline_order(orderNumber=11).assign(flagged_all_clipped=True)

    # ACT / ASSERT
    with pytest.raises(ValueError, match=r"order 11 .*no usable sky pixels"):
        subtractor.fit_bspline_curve_to_sky(pixels)


def test_an_order_with_too_few_usable_pixels_to_measure_the_noise_gets_the_same_error(log: Any) -> None:
    # ARRANGE: THE ROLLING WINDOWS NEED MORE PIXELS THAN THE 5 LEFT, SO THE NOISE COLUMN HOLDS NO VALUE
    subtractor = _subtractor(log, arm="NIR")
    pixels = _fully_masked_order(10)
    pixels.loc[pixels.index[:5], "flagged_all_clipped"] = False

    # ACT / ASSERT
    with pytest.raises(ValueError, match=r"order 10 .*no usable sky pixels.*5 of 3000"):
        subtractor.fit_bspline_curve_to_sky(pixels)


def test_an_order_whose_unmasked_pixels_have_no_flux_gets_the_same_error(log: Any) -> None:
    # ARRANGE
    subtractor = _subtractor(log, arm="NIR")
    pixels = _skyline_order(orderNumber=10).assign(flagged_all_clipped=True)
    pixels.loc[pixels.index[:5], "flagged_all_clipped"] = False
    pixels.loc[pixels.index[:5], "flux"] = np.nan

    # ACT / ASSERT
    with pytest.raises(ValueError, match=r"order 10 .*no usable sky pixels"):
        subtractor.fit_bspline_curve_to_sky(pixels)


def test_an_order_with_some_usable_pixels_is_still_fitted(log: Any) -> None:
    # ARRANGE
    subtractor = _subtractor(log, arm="NIR")
    pixels = _skyline_order()
    isMasked = np.arange(len(pixels)) % 4 != 0
    pixels.loc[isMasked, "flagged_all_clipped"] = True
    pixels.loc[isMasked, "residual_windowed_std"] = np.nan

    # ACT
    fitted = subtractor.fit_bspline_curve_to_sky(pixels)[0]

    # ASSERT
    assert np.isfinite(fitted["sky_model"]).all()
