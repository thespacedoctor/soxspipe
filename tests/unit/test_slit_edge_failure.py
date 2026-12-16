"""The failure a flux standard gives `clean_up` names every check that failed it (DY-2642)."""

from __future__ import annotations

from importlib import import_module
from typing import Any

import pandas as pd
import pytest

from soxspipe.recipes.extraction_stacking import (
    NEAR_SLIT_EDGE_STANDARD_MESSAGE,
    SLIT_EDGE_STANDARD_MESSAGE,
    combine_failures,
    slit_edge_failure,
)

pytestmark = pytest.mark.unit


@pytest.mark.parametrize(
    ("current", "new", "expected"),
    [
        (False, False, False),
        (False, True, True),
        (True, False, True),
        (True, "frame two failed", "frame two failed"),
        ("frame one failed", True, "frame one failed"),
        ("frame one failed", "frame two failed", "frame one failed"),
    ],
)
def test_combine_failures_lets_the_first_message_win_over_a_bare_failure(
    current: bool | str, new: bool | str, expected: bool | str
) -> None:
    assert combine_failures(current, new) == expected


def test_a_response_failure_and_a_slit_edge_failure_are_both_named(log: Any) -> None:
    # ACT
    failure = slit_edge_failure(log, "the response is bad", True, False)

    # ASSERT
    assert isinstance(failure, str)
    assert failure.startswith("the response is bad; ")
    assert "N ORDERS SLIT EDGE" in failure


def test_both_slit_edge_checks_are_named_when_both_fail(log: Any) -> None:
    # ACT
    failure = slit_edge_failure(log, False, True, True)

    # ASSERT
    assert "N ORDERS SLIT EDGE" in failure
    assert "N ORDERS NEAR SLIT EDGE" in failure


@pytest.mark.parametrize("response", [False, True, "the response is bad"])
def test_the_response_failure_stands_when_no_slit_edge_check_failed(log: Any, response: bool | str) -> None:
    assert slit_edge_failure(log, response, False, False) == response
    assert log.messages == []


def test_a_bare_response_failure_gives_way_to_the_slit_edge_message(log: Any) -> None:
    assert "N ORDERS NEAR SLIT EDGE" in slit_edge_failure(log, True, False, True)


def test_each_failed_slit_edge_check_is_logged_as_an_error(log: Any) -> None:
    # ACT
    slit_edge_failure(log, False, True, True)

    # ASSERT
    errors = [message for level, message in log.messages if level == "error"]
    assert errors == [SLIT_EDGE_STANDARD_MESSAGE, NEAR_SLIT_EDGE_STANDARD_MESSAGE]


def test_a_failed_recipe_with_no_qc_table_does_not_raise() -> None:
    reducerModule = import_module("soxspipe.commonutils.reducer")

    assert reducerModule._with_forced_failure(None, True) is None


def test_a_failure_is_copied_onto_the_qc_table_and_the_original_is_left_alone() -> None:
    # ARRANGE
    reducerModule = import_module("soxspipe.commonutils.reducer")
    qcTable = pd.DataFrame({"qc_flag": ["pass"], "qc_name": ["RON"]})

    # ACT
    result = reducerModule._with_forced_failure(qcTable, "failed")

    # ASSERT
    assert result.attrs[reducerModule.FORCED_FAILURE_ATTR] == "failed"
    assert qcTable.attrs == {}


def test_the_margin_failure_holds_the_nod_position_and_the_real_slit_end(log: Any) -> None:
    # ARRANGE
    detail = "order 3: the object at nod position B is at +4.30 arcsec, 0.70 arcsec from the usable slit end"

    # ACT
    failure = slit_edge_failure(log, False, False, True, nearSlitEdgeDetail=detail)

    # ASSERT
    assert "N ORDERS NEAR SLIT EDGE" in failure
    assert detail in failure
