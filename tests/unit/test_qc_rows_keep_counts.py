"""QC rows appended by the toolkit and response QC functions leave an integer count an integer (DY-2588).

A table of counts only (bad pixel numbers, orders at the slit edge) holds an ``int64`` ``qc_value`` column, and a plain
``pd.concat`` of float rows onto it turns every count into a float. Each function below appends through
``concat_tables``, which keeps the count.
"""

from __future__ import annotations

from types import SimpleNamespace
from typing import Any

import numpy as np
import pandas as pd
import pytest

import soxspipe.commonutils as commonutils
from soxspipe.commonutils import toolkit
from soxspipe.commonutils.response_function import QC_COLUMNS
from soxspipe.commonutils.response_qc import response_qc_rows
from soxspipe.commonutils.toolkit import append_qc

pytestmark = pytest.mark.unit

RECIPE = "soxs-stare"
OBS_DATE = "2024-01-02T03:04:05"
COUNT_NAME = "N ORDERS SLIT EDGE"
COUNT_VALUE = 3


def _count_table() -> pd.DataFrame:
    """Return a QC table that holds one count and nothing else, so its ``qc_value`` column is ``int64``."""
    return append_qc(
        pd.DataFrame(),
        recipeName=RECIPE,
        qcName=COUNT_NAME,
        qcValue=COUNT_VALUE,
        qcComment="count",
        obsDateUtc=OBS_DATE,
        reductionDateUtc=OBS_DATE,
        toHeader=True,
    )


def _spy_on_concat_tables(monkeypatch: pytest.MonkeyPatch) -> list[int]:
    """Wrap ``toolkit.concat_tables`` and return the list that holds one entry per call."""
    calls: list[int] = []
    realConcat = toolkit.concat_tables

    def recording_concat(tables: list[pd.DataFrame], **kwargs: Any) -> pd.DataFrame:
        calls.append(len(tables))
        return realConcat(tables, **kwargs)

    monkeypatch.setattr(toolkit, "concat_tables", recording_concat)
    return calls


def _assert_count_kept_and_rows_float(result: pd.DataFrame, addedRows: int) -> None:
    """Check the count row is an integer still and the rows after it are floats."""
    values = result["qc_value"].tolist()
    assert result["qc_name"].iloc[0] == COUNT_NAME
    assert values[0] == COUNT_VALUE
    assert isinstance(values[0], int | np.integer)
    assert len(values) == 1 + addedRows
    assert all(isinstance(value, float) for value in values[1:])


def _spectrum() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "WAVE": [400.0, 450.0, 550.0, 600.0],
            "SNR": [10.0, 20.0, 30.0, 40.0],
            "EFFICIENCY": [0.1, 0.2, 0.3, 0.4],
        }
    )


def test_add_snr_efficiency_qcs_keeps_a_count_an_integer(log: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE: EFF MEDIAN, 2 EFF ORDER ROWS, SNR MEDIAN, 2 SNR ORDER ROWS AND THE ORDER JOIN ROWS ARE SEVEN APPENDS
    qcTable = _count_table()
    calls = _spy_on_concat_tables(monkeypatch)

    # ACT
    result = toolkit.add_snr_efficiency_qcs(log, _spectrum(), qcTable, {"10-11": 500.0}, RECIPE, OBS_DATE, "NIR")

    # ASSERT
    _assert_count_kept_and_rows_float(result, addedRows=7)
    assert len(calls) == 7


def test_add_snr_efficiency_qcs_leaves_the_table_alone_when_no_order_joins_were_supplied(log: Any) -> None:
    # ARRANGE
    qcTable = _count_table()

    # ACT
    result = toolkit.add_snr_efficiency_qcs(log, _spectrum(), qcTable, None, RECIPE, OBS_DATE, "NIR")

    # ASSERT
    assert result is qcTable


def _order_table_frame() -> SimpleNamespace:
    header = {"SEQ_ARM": "VIS", "DATE_OBS": OBS_DATE, "INSTRUME": "SOXS", "WIN_BINX": 1, "WIN_BINY": 1}
    return SimpleNamespace(
        data=np.arange(16, dtype=float).reshape(4, 4), mask=np.zeros((4, 4), dtype=bool), header=header
    )


def _stub_order_table(monkeypatch: pytest.MonkeyPatch) -> None:
    """Replace the keyword, detector and order-table lookups the inner-order QC reads."""

    class StubDetectorLookup:
        def __init__(self, **kwargs: object) -> None:
            pass

        def get(self, arm: str) -> dict[str, str]:
            return {"dispersion-axis": "x"}

    pixels = pd.DataFrame({"xcoord_edgeup": [3, 4], "xcoord_edgelow": [1, 0], "ycoord": [1, 2]})
    monkeypatch.setattr(toolkit, "keyword_lookup", lambda **kwargs: SimpleNamespace(get=lambda key: key))
    monkeypatch.setattr(commonutils, "detector_lookup", StubDetectorLookup)
    monkeypatch.setattr(toolkit, "unpack_order_table", lambda **kwargs: (None, pixels, None))


def test_spectroscopic_image_quality_checks_keeps_a_count_an_integer(log: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE
    _stub_order_table(monkeypatch)
    qcTable = _count_table()
    calls = _spy_on_concat_tables(monkeypatch)

    # ACT
    result = toolkit.spectroscopic_image_quality_checks(
        log, _order_table_frame(), "unused-order-table.fits", {}, RECIPE, qcTable
    )

    # ASSERT
    _assert_count_kept_and_rows_float(result, addedRows=2)
    assert result["qc_name"].tolist()[1:] == ["INNER ORDER PIX MEAN", "INNER ORDER PIX SUM"]
    assert len(calls) == 2


def test_response_qc_rows_keeps_a_count_an_integer(monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE
    measures = {"clipFrac": 0.04, "maxGap": 152.0, "selfCal": [([360, 380], 0.012)]}
    qcTable = _count_table()
    calls = _spy_on_concat_tables(monkeypatch)

    # ACT
    result = response_qc_rows(qcTable, measures, RECIPE, OBS_DATE)

    # ASSERT
    _assert_count_kept_and_rows_float(result, addedRows=3)
    assert len(calls) == 1


@pytest.mark.parametrize("columns", [None, "schema"])
def test_response_qc_rows_into_an_empty_table_keeps_its_columns_and_row_dtypes(columns: str | None) -> None:
    # ARRANGE

    emptyTable = pd.DataFrame(columns=QC_COLUMNS) if columns else pd.DataFrame()
    measures = {"clipFrac": 0.04, "maxGap": 152.0, "selfCal": []}

    # ACT
    result = response_qc_rows(emptyTable, measures, RECIPE, OBS_DATE)

    # ASSERT
    assert len(result) == 2
    assert result["qc_value"].tolist() == [0.04, 152.0]
    assert result["qc_value"].map(type).eq(float).all()
    assert result["qc_name"].tolist() == ["RESP BIN CLIP FRAC", "RESP MAX GAP"]
    assert result["to_header"].tolist() == [True, True]
    if columns:
        assert list(result.columns) == list(QC_COLUMNS)
