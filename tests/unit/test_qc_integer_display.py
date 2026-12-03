"""Count QCs stay integers from the QC table to the displayed report and the FITS header (DY-2112)."""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits

from soxspipe.commonutils import toolkit
from soxspipe.commonutils.phase3 import add_qc_to_header
from soxspipe.commonutils.toolkit import append_qc, concat_tables
from soxspipe.recipes.base_recipe import base_recipe
from tests.factories import qc_table

pytestmark = pytest.mark.unit

RECIPE = "soxs-mflat"
OBS_DATE = "2024-01-02T03:04:05"
REDUCTION_DATE = "2024-01-02T04:05:06"


def _display(values: list) -> list[str]:
    """Render ``values`` as the stdout QC table does and return the displayed strings."""
    qcRows = pd.DataFrame(
        {"qc_name": [f"Q{i}" for i in range(len(values))], "qc_value": pd.Series(values, dtype=object)}
    )
    return base_recipe._format_qc_for_display(qcRows)["qc_value"].tolist()


def _append(qcTable: pd.DataFrame, name: str, value: object) -> pd.DataFrame:
    return append_qc(
        qcTable,
        recipeName=RECIPE,
        qcName=name,
        qcValue=value,
        qcComment="comment",
        obsDateUtc=OBS_DATE,
        reductionDateUtc=REDUCTION_DATE,
        qcUnit="pixels",
        toHeader=True,
    )


def test_display_writes_a_python_integer_with_no_decimals() -> None:
    assert _display([1234]) == ["1234"]


def test_display_writes_a_numpy_integer_with_no_decimals() -> None:
    assert _display([np.int64(1234), np.int32(7)]) == ["1234", "7"]


def test_display_keeps_four_decimals_for_a_float_equal_to_two() -> None:
    assert _display([2.0, np.float64(2.0), 0.5]) == ["2.0000", "2.0000", "0.5000"]


def test_display_leaves_text_values_alone() -> None:
    assert _display(["boxcar"]) == ["boxcar"]


def test_display_keeps_four_decimals_for_a_numeric_string() -> None:
    assert _display(["1234", "2.5"]) == ["1234.0000", "2.5000"]


def test_display_writes_a_negative_integer_with_no_decimals() -> None:
    assert _display([-3]) == ["-3"]


def test_integer_qc_appended_after_a_float_keeps_its_type() -> None:
    # ARRANGE
    qcTable = _append(qc_table().iloc[0:0].copy(), "RON", 3.5)

    # ACT
    qcTable = _append(qcTable, "N LOW SENS", 1234)

    # ASSERT
    values = dict(zip(qcTable["qc_name"], qcTable["qc_value"], strict=True))
    assert values["N LOW SENS"] == 1234
    assert isinstance(values["N LOW SENS"], int)
    assert isinstance(values["RON"], float)


def test_integer_qc_row_displays_with_no_decimals_beside_floats() -> None:
    # ARRANGE
    qcTable = _append(qc_table().iloc[0:0].copy(), "RON", 2.0)
    qcTable = _append(qcTable, "N LOW SENS", 2)

    # ACT
    displayed = base_recipe._format_qc_for_display(qcTable[["qc_name", "qc_value"]])

    # ASSERT
    assert dict(zip(displayed["qc_name"], displayed["qc_value"], strict=True)) == {"RON": "2.0000", "N LOW SENS": "2"}


def test_float_qc_appended_after_an_integer_keeps_its_decimals() -> None:
    # ARRANGE
    qcTable = _append(qc_table().iloc[0:0].copy(), "N LOW SENS", 2)

    # ACT
    qcTable = _append(qcTable, "RON", 2.0)

    # ASSERT
    displayed = base_recipe._format_qc_for_display(qcTable[["qc_name", "qc_value"]])
    assert dict(zip(displayed["qc_name"], displayed["qc_value"], strict=True)) == {"N LOW SENS": "2", "RON": "2.0000"}


def test_all_float_qc_table_keeps_its_float_dtype() -> None:
    # ARRANGE
    qcTable = _append(qc_table().iloc[0:0].copy(), "RON", 3.5)

    # ACT
    qcTable = _append(qcTable, "FLUX", 4.5)

    # ASSERT
    assert pd.api.types.is_float_dtype(qcTable["qc_value"])


def test_concat_tables_keeps_an_integer_qc_value_beside_a_float_table() -> None:
    # ARRANGE
    floats = pd.DataFrame({"qc_name": ["RON"], "qc_value": [3.5]})
    counts = pd.DataFrame({"qc_name": ["N ORDERS"], "qc_value": [12]})

    # ACT
    joined = concat_tables([floats, counts], ignore_index=True)

    # ASSERT
    assert [type(value) for value in joined["qc_value"]] == [float, int]


def test_integer_qc_is_written_to_the_header_as_an_integer_card() -> None:
    # ARRANGE
    qcTable = _append(qc_table().iloc[0:0].copy(), "RON", 3.5)
    qcTable = _append(qcTable, "N LOW SENS", 1234)
    header = fits.Header()

    # ACT
    add_qc_to_header(header, qcTable)

    # ASSERT
    assert header["ESO QC N LOW SENS"] == 1234
    assert isinstance(header["ESO QC N LOW SENS"], int)
    assert "1234.0" not in header.cards["ESO QC N LOW SENS"].image
    assert isinstance(header["ESO QC RON"], float)


def _value_types(qcTable: pd.DataFrame) -> dict[str, type]:
    return {name: type(value) for name, value in zip(qcTable["qc_name"], qcTable["qc_value"], strict=True)}


def test_bad_pixel_count_stays_an_integer_beside_the_bad_pixel_fraction(
    monkeypatch: pytest.MonkeyPatch, log: object
) -> None:
    # ARRANGE
    monkeypatch.setattr(toolkit, "keyword_lookup", lambda **kwargs: SimpleNamespace(get=lambda key: key))
    frame = SimpleNamespace(
        mask=np.array([[False, True], [True, False]]),
        header={"SEQ_ARM": "VIS", "DATE_OBS": "2024-01-02T03:04:05"},
    )

    # ACT
    result = toolkit.generic_quality_checks(log, frame, {}, "soxs-stare", pd.DataFrame())

    # ASSERT
    assert _value_types(result) == {"BADPIX NUM": int, "BADPIX FRAC": float}
    assert base_recipe._format_qc_for_display(result[["qc_name", "qc_value"]])["qc_value"].tolist() == ["2", "0.5000"]


def _recipe(log: object) -> base_recipe:
    recipe = base_recipe.__new__(base_recipe)
    recipe.log = log
    recipe.recipeName = RECIPE
    recipe.dateObs = OBS_DATE
    recipe.qc = qc_table().iloc[0:0].copy()
    return recipe


def test_add_qc_keeps_a_count_an_integer_after_float_rows(log: object) -> None:
    # ARRANGE
    recipe = _recipe(log)
    recipe.add_qc(qcName="RON", qcValue=2.0, qcComment="read noise", reductionDateUtc=REDUCTION_DATE)

    # ACT
    recipe.add_qc(qcName="COSMIC RAY PIX NUM", qcValue=40, qcComment="count", reductionDateUtc=REDUCTION_DATE)

    # ASSERT
    assert _value_types(recipe.qc) == {"RON": float, "COSMIC RAY PIX NUM": int}


def test_range_check_verdicts_are_the_same_for_integer_and_float_qcs(log: object) -> None:
    # ARRANGE: A COUNT AND A MEASURE, EACH ONE OUT OF RANGE, AND EACH ONE IN RANGE
    recipe = _recipe(log)
    recipe.inst = "UNKNOWN"
    recipe.recipeSettings = {
        "qc-acceptable-ranges": {"n-low-sens": [0, 100], "ron": [0.0, 3.0], "n-order-edge": [0, 10], "flux": [0, 5.0]}
    }
    for name, value in [("N LOW SENS", 150), ("RON", 3.5), ("N ORDER EDGE", 4), ("FLUX", 2.5)]:
        recipe.add_qc(qcName=name, qcValue=value, qcComment="c", reductionDateUtc=REDUCTION_DATE, toHeader=True)

    # ACT
    recipe.flag_poor_data()

    # ASSERT
    assert recipe.qc.set_index("qc_name")["qc_flag"].to_dict() == {
        "N LOW SENS": "fail",
        "RON": "fail",
        "N ORDER EDGE": "pass",
        "FLUX": "pass",
    }
