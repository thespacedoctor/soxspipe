"""The Horne extraction measures the order-level ratios of a flux standard and applies the factors before the merge.

A flux standard's flat-fielded extraction measures the ratio of each join and corrects its own orders, so the response
is fitted to a spectrum with no level step. A science extraction applies the factors of the response product. The
not-flattened extraction is never corrected (DY-2485).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.horne_extraction import horne_extraction
from tests.factories import soxs_merge_extractor
from tests.unit.test_horne_extraction_helpers import _configure_synthetic_orchestration
from tests.unit.test_order_join_levels import _vis_like_orders

pytestmark = pytest.mark.unit

LEVEL_SETTINGS = {"order-join-levels": {"vis": {"reference-order": 3, "overlap-bins": 8, "max-ratio-error": 0.05}}}


def _extractor(log: object) -> horne_extraction:
    extractor = soxs_merge_extractor(log, "VIS", {"ESO DET BINX": 1, "ESO DET BINY": 1})
    extractor.settings = {"instrument": "soxs", **LEVEL_SETTINGS}
    extractor.orderPixelTable = pd.DataFrame()
    return extractor


def _level(table: pd.DataFrame, order: int) -> float:
    return float(table.loc[table["order"] == order, "extractedFluxOptimal"].median())


def test_a_standard_measures_the_join_ratios_and_corrects_its_own_orders(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    extractor.measureOrderLevels = True
    orders = _vis_like_orders(redLevel=900.0)

    # ACT
    corrected = extractor._level_corrected_orders(orders)

    # ASSERT
    assert [one.key for one in extractor.joinRatios] == ["4-1", "1-3", "3-2"]
    assert extractor.joinRatios[0].ratio == pytest.approx(0.9, abs=0.005)
    assert _level(corrected, 4) == pytest.approx(1000.0, rel=0.01)
    assert _level(corrected, 3) == pytest.approx(_level(orders, 3))
    assert _level(orders, 4) == pytest.approx(900.0, rel=0.01)


def test_the_merged_standard_has_no_level_step_at_the_join(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    extractor.measureOrderLevels = True
    orders = _vis_like_orders(redLevel=900.0)

    # ACT
    merged, joins = extractor.merge_extracted_orders(extractor._level_corrected_orders(orders))

    # ASSERT: THE FLUX 2 NM EITHER SIDE OF THE 4-1 CUT AGREES TO 1%
    wave = merged["WAVE"].values.value
    flux = merged["FLUX_COUNTS"].values.value
    cut = joins["4-1"]
    blue = np.median(flux[(wave > cut - 2) & (wave < cut)])
    red = np.median(flux[(wave > cut) & (wave < cut + 2)])
    assert red / blue == pytest.approx(1.0, abs=0.01)


def test_a_science_extraction_applies_the_factors_of_the_response(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    extractor.orderLevelFactors = {4: 1 / 0.9, 1: 1.0, 3: 1.0, 2: 1.0}
    orders = _vis_like_orders(redLevel=900.0)

    # ACT
    corrected = extractor._level_corrected_orders(orders)

    # ASSERT
    assert extractor.joinRatios == ()
    assert _level(corrected, 4) == pytest.approx(1000.0, rel=0.01)


def test_a_science_order_without_a_factor_keeps_its_counts_with_a_warning(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    extractor.orderLevelFactors = {1: 1.0, 3: 1.0, 2: 1.0}
    orders = _vis_like_orders(redLevel=900.0)

    # ACT
    corrected = extractor._level_corrected_orders(orders)

    # ASSERT
    assert _level(corrected, 4) == pytest.approx(900.0, rel=0.01)
    warnings = [message for level, message in log.messages if level == "warning"]
    assert any("order 4" in message for message in warnings)


def test_the_not_flattened_extraction_is_never_corrected(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    extractor.notFlattened = "_NOTFLAT"
    extractor.measureOrderLevels = True
    extractor.orderLevelFactors = {4: 2.0}
    orders = _vis_like_orders(redLevel=900.0)

    # ACT
    corrected = extractor._level_corrected_orders(orders)

    # ASSERT
    assert corrected is orders
    assert extractor.joinRatios == ()


def test_a_standard_of_an_arm_with_the_correction_switched_off_measures_nothing(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    extractor.settings = {"instrument": "soxs"}
    extractor.measureOrderLevels = True
    orders = _vis_like_orders(redLevel=900.0)

    # ACT
    corrected = extractor._level_corrected_orders(orders)

    # ASSERT
    assert corrected is orders
    assert extractor.joinRatios == ()


def test_extract_merges_the_corrected_orders_and_keeps_the_extraction_table_as_measured(
    log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    extractor, extraction, captured = _configure_synthetic_orchestration(log, monkeypatch, products=False)
    extractor.orderLevelFactors = {10: 2.0}
    merge = extractor.merge_extracted_orders
    extractor.merge_extracted_orders = lambda orders: captured.update(mergeInput=orders) or merge(orders)

    # ACT
    extractor.extract()

    # ASSERT: THE MERGE TOOK THE DOUBLED COUNTS, AND THE EXTRACTION TABLE IS AS MEASURED
    np.testing.assert_allclose(captured["mergeInput"]["extractedFluxOptimal"], [2.0, 6.0])
    np.testing.assert_allclose(extraction["extractedFluxOptimal"], [1.0, 2.0, 3.0])


def test_a_standard_whose_reference_order_was_not_merged_keeps_its_levels_with_a_warning(log: object) -> None:
    # ARRANGE: ORDER 3, THE VIS REFERENCE, IS MISSING FROM THE EXTRACTION
    extractor = _extractor(log)
    extractor.measureOrderLevels = True
    orders = _vis_like_orders(redLevel=900.0)
    orders = orders.loc[orders["order"].isin([4, 1])]

    # ACT
    corrected = extractor._level_corrected_orders(orders)

    # ASSERT
    assert corrected is orders
    warnings = [message for level, message in log.messages if level == "warning"]
    assert any("VIS" in message and "reference order 3" in message for message in warnings)
