"""The Horne extraction collects the curve samples of a flux standard and applies a response's curves (DY-2717).

A flux standard's flat-fielded extraction hands the samples of each listed order's overlap to the response, which
measures the curves. A science extraction multiplies the listed orders by the curves of its response before the merge.
The not-flattened extraction is never corrected.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.horne_extraction import horne_extraction
from soxspipe.commonutils.order_blaze_curves import order_curve
from tests.factories import soxs_merge_extractor
from tests.factories.order_curves import nir_like_orders

pytestmark = pytest.mark.unit

CURVE_SETTINGS = {"order-join-levels": {"nir": {"reference-order": None, "curve-orders": [24]}}}
DOUBLE_24 = {24: order_curve((807.5, 812.5), (2.0, 2.0), (0.0, 0.0))}


def _extractor(log: object, settings: dict = CURVE_SETTINGS) -> horne_extraction:
    extractor = soxs_merge_extractor(log, "NIR")
    extractor.settings = {"instrument": "soxs", **settings}
    extractor.orderPixelTable = pd.DataFrame()
    return extractor


def _flux(table: pd.DataFrame, order: int) -> np.ndarray:
    return table.loc[table["order"] == order, "extractedFluxOptimal"].to_numpy()


def test_a_standard_collects_the_samples_of_its_listed_orders(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    extractor.measureOrderLevels = True

    # ACT
    extractor._level_corrected_orders(nir_like_orders())

    # ASSERT
    assert [one.region.order for one in extractor.curveSamples] == [24]


def test_a_standard_of_an_arm_that_lists_no_order_collects_no_samples(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log, {})
    extractor.measureOrderLevels = True

    # ACT
    extractor._level_corrected_orders(nir_like_orders())

    # ASSERT
    assert extractor.curveSamples == ()


def test_a_science_extraction_multiplies_only_the_curve_orders(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    extractor.orderCurves = DOUBLE_24
    orders = nir_like_orders()

    # ACT
    corrected = extractor._level_corrected_orders(orders)

    # ASSERT
    assert _flux(corrected, 24) == pytest.approx(2.0 * _flux(orders, 24))
    assert _flux(corrected, 23) == pytest.approx(_flux(orders, 23))
    assert extractor.curveSamples == ()


def test_the_not_flattened_extraction_is_never_corrected(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    extractor.orderCurves = DOUBLE_24
    extractor.notFlattened = "_NOTFLAT"
    orders = nir_like_orders()

    # ACT
    corrected = extractor._level_corrected_orders(orders)

    # ASSERT
    assert corrected is orders
