"""The response product stores the order-level ratios and factors measured on the flux standard (DY-2485)."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from soxspipe.commonutils.order_join_levels import join_ratio, read_order_level_factors
from soxspipe.commonutils.response_function import response_function
from tests.unit.test_response_function_public import _response_writer

pytestmark = pytest.mark.unit

LEVEL_SETTINGS = {"order-join-levels": {"vis": {"reference-order": 3, "overlap-bins": 8, "max-ratio-error": 0.05}}}
RATIOS = (
    join_ratio(4, 1, 0.9, 0.003),
    join_ratio(4, 1, 0.9, 0.003),
    join_ratio(1, 3, 1.0, math.nan, "the orders do not overlap"),
    join_ratio(3, 2, 1.05, 0.01),
)


def _response(tmp_path: Path, log: object, settings: dict, ratios=RATIOS) -> response_function:
    response = _response_writer(tmp_path, log)
    response.settings = {"instrument": "soxs", **settings}
    response.orderJoinRatios = ratios
    return response


def _write(response: response_function) -> str:
    return response.write_response_function_to_file(wavelength=np.array([500.0, 600.0]), response=np.ones(2))


def test_the_standard_records_one_qc_per_join_and_names_the_unmeasured_join(tmp_path: Path, log: object) -> None:
    # ARRANGE
    response = _response(tmp_path, log, LEVEL_SETTINGS)

    # ACT
    response._record_order_levels()

    # ASSERT
    rows = dict(zip(response.qc["qc_name"], response.qc["qc_value"], strict=True))
    assert rows["ORDER JOIN RATIO 4-1"] == pytest.approx(0.9)
    assert rows["ORDER JOIN RATIO 4-1 ERR"] == pytest.approx(0.003 / math.sqrt(2), abs=1e-4)
    assert rows["ORDER JOIN RATIO 1-3"] == "not measured"
    assert rows["N ORDER JOINS UNMEASURED"] == 1
    assert rows["ORDER LEVEL REF"] == 3
    warnings = [message for level, message in log.messages if level == "warning"]
    assert any("order join 1-3" in message for message in warnings)


def test_the_response_product_stores_the_joins_and_the_chained_factors(tmp_path: Path, log: object) -> None:
    # ARRANGE
    response = _response(tmp_path, log, LEVEL_SETTINGS)
    response._record_order_levels()

    # ACT
    filePath = _write(response)

    # ASSERT
    with fits.open(filePath, checksum=True) as hdul:
        assert [hdu.name for hdu in hdul] == ["PRIMARY", "RESPONSE", "ORDER_JOINS", "ORDER_LEVELS"]
        assert hdul[0].header["ESO QC ORDER JOIN RATIO 1-3"] == "not measured"
        assert hdul["ORDER_LEVELS"].header["REFORDER"] == 3
    factors = read_order_level_factors(filePath)
    assert factors == pytest.approx({3: 1.0, 2: 1.05, 1: 1.0, 4: 1 / 0.9})


def test_an_arm_with_the_correction_switched_off_writes_no_order_levels(tmp_path: Path, log: object) -> None:
    # ARRANGE
    response = _response(tmp_path, log, {})

    # ACT
    response._record_order_levels()
    filePath = _write(response)

    # ASSERT
    assert "ORDER LEVEL REF" not in response.qc["qc_name"].tolist()
    with fits.open(filePath) as hdul:
        assert [hdu.name for hdu in hdul] == ["PRIMARY", "RESPONSE"]


def test_a_standard_with_no_joins_at_all_keeps_its_reference_order_at_one(tmp_path: Path, log: object) -> None:
    # ARRANGE: A ONE-ORDER MERGE HAS NO JOIN
    response = _response(tmp_path, log, LEVEL_SETTINGS, ratios=())
    response.orderJoins = None

    # ACT
    response._record_order_levels()

    # ASSERT
    assert response.orderLevels.joins == ()
    assert response.orderLevels.plain_factors() == {3: 1.0}


def test_a_standard_that_measured_no_join_still_writes_every_join_at_one_with_a_warning(
    tmp_path: Path, log: object
) -> None:
    # ARRANGE: THE STANDARD'S MERGE JOINED ORDERS 4-1, 1-3 AND 3-2, BUT NO EXTRACTION MEASURED A RATIO
    response = _response(tmp_path, log, LEVEL_SETTINGS, ratios=())
    response.orderJoins = {"4-1": 672.9, "1-3": 539.5, "3-2": 432.0}

    # ACT
    response._record_order_levels()
    filePath = _write(response)

    # ASSERT
    with fits.open(filePath) as hdul:
        assert [hdu.name for hdu in hdul] == ["PRIMARY", "RESPONSE", "ORDER_JOINS", "ORDER_LEVELS"]
        joins = hdul["ORDER_JOINS"].data
        assert [f"{r}-{b}" for r, b in zip(joins["RED_ORDER"], joins["BLUE_ORDER"], strict=True)] == [
            "4-1",
            "1-3",
            "3-2",
        ]
        assert not joins["MEASURED"].any()
        np.testing.assert_array_equal(joins["RATIO"], 1.0)
    assert read_order_level_factors(filePath) == {1: 1.0, 2: 1.0, 3: 1.0, 4: 1.0}
    rows = dict(zip(response.qc["qc_name"], response.qc["qc_value"], strict=True))
    assert rows["N ORDER JOINS UNMEASURED"] == 3
    assert rows["ORDER JOIN RATIO 4-1"] == "not measured"
    warnings = [message for level, message in log.messages if level == "warning"]
    assert any("no order join level ratio was measured" in message.lower() for message in warnings)


def test_a_science_frame_with_an_all_unmeasured_response_does_not_call_it_old(tmp_path: Path, log: object) -> None:
    # ARRANGE
    from soxspipe.commonutils.order_join_levels import response_order_level_factors

    response = _response(tmp_path, log, LEVEL_SETTINGS, ratios=())
    response.orderJoins = {"4-1": 672.9}
    response._record_order_levels()
    filePath = _write(response)
    log.messages.clear()

    # ACT
    factors = response_order_level_factors(filePath, LEVEL_SETTINGS, "VIS", log)

    # ASSERT
    assert factors == {4: 1.0, 1: 1.0}
    assert not [message for level, message in log.messages if level == "warning"]


def test_the_response_of_a_standard_does_not_apply_a_skipped_join_but_stores_its_ratio(
    tmp_path: Path, log: object
) -> None:
    # ARRANGE: THE g/u JOIN (3-2) IS IN skip-joins (DY-2585)
    settings = {"order-join-levels": {"vis": {**LEVEL_SETTINGS["order-join-levels"]["vis"], "skip-joins": ["3-2"]}}}
    response = _response(tmp_path, log, settings)

    # ACT
    response._record_order_levels()
    filePath = _write(response)

    # ASSERT
    assert read_order_level_factors(filePath) == pytest.approx({3: 1.0, 2: 1.0, 1: 1.0, 4: 1 / 0.9})
    with fits.open(filePath) as hdul:
        joins = hdul["ORDER_JOINS"].data
        assert list(joins["APPLIED"]) == [True, True, False]
        assert joins["RATIO"][2] == pytest.approx(1.05)
    infos = [message for level, message in log.messages if level == "info"]
    assert any("order join 3-2" in message and "1.0500" in message for message in infos)
