"""Contracts for the per-row isolated sky-line flag built from the blend-merge rule (DY-2725)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.toolkit import flag_isolated_skylines

pytestmark = pytest.mark.unit


def _catalogue(*lines: tuple[float, float]) -> pd.DataFrame:
    return pd.DataFrame({"WAVELENGTH": [w for w, _ in lines], "FLUX": [f for _, f in lines]})


def test_every_row_of_an_isolated_doublet_is_flagged_in_input_order() -> None:
    # ARRANGE
    # ROWS ARE NOT SORTED: THE X-SHOOTER TABLE IS NOT SORTED BY WAVELENGTH EITHER
    catalogue = _catalogue((620.0, 30.0), (600.00, 10.0), (640.0, 1.0), (600.03, 12.0))

    # ACT
    isIsolated = flag_isolated_skylines(catalogue)

    # ASSERT
    # 640 NM IS FAINTER THAN THE GROUP FLUX FLOOR OF 5, SO IT IS NOT A CALIBRATION LINE
    assert isIsolated.tolist() == [True, True, False, True]
    assert isIsolated.dtype == bool


def test_rows_of_groups_with_a_comparable_neighbour_are_not_flagged() -> None:
    # ARRANGE
    # 600.0 AND 600.2 EACH HAVE MORE THAN 20 PERCENT OF THE OTHER'S FLUX WITHIN 0.35 NM
    catalogue = _catalogue((600.0, 20.0), (600.2, 25.0), (610.0, 20.0))

    # ACT
    isIsolated = flag_isolated_skylines(catalogue)

    # ASSERT
    assert isIsolated.tolist() == [False, False, True]


def test_a_component_below_the_line_floor_is_not_flagged_beside_an_isolated_line() -> None:
    # ARRANGE
    catalogue = _catalogue((600.0, 30.0), (600.05, 0.4))

    # ACT
    isIsolated = flag_isolated_skylines(catalogue)

    # ASSERT
    assert isIsolated.tolist() == [True, False]


def test_rows_with_missing_or_non_numeric_values_are_not_flagged() -> None:
    # ARRANGE
    catalogue = pd.DataFrame(
        {
            "WAVELENGTH": pd.Series([600.0, pd.NA, "bad", 610.0], dtype=object),
            "FLUX": pd.Series([30.0, 40.0, 40.0, np.inf], dtype=object),
        }
    )

    # ACT
    isIsolated = flag_isolated_skylines(catalogue)

    # ASSERT
    assert isIsolated.tolist() == [True, False, False, False]


@pytest.mark.parametrize(
    ("mergeNm", "isolationNm", "expected"),
    [
        # DEFAULT WIDTHS: 0.15 NM IS NOT A BLEND AND IS INSIDE 0.35 NM, SO NEITHER LINE IS ISOLATED
        (0.1, 0.35, [False, False]),
        # NARROWER ISOLATION WINDOW: BOTH LINES ARE ISOLATED
        (0.1, 0.12, [True, True]),
        # WIDER MERGE GAP: THE PAIR IS ONE ISOLATED BLEND
        (0.2, 0.35, [True, True]),
    ],
)
def test_the_merge_and_isolation_widths_are_honoured(mergeNm: float, isolationNm: float, expected: list[bool]) -> None:
    # ARRANGE
    catalogue = _catalogue((600.0, 20.0), (600.15, 25.0))

    # ACT
    isIsolated = flag_isolated_skylines(catalogue, mergeNm=mergeNm, isolationNm=isolationNm)

    # ASSERT
    assert isIsolated.tolist() == expected


def test_an_empty_catalogue_gives_an_empty_flag_array() -> None:
    # ACT
    isIsolated = flag_isolated_skylines(_catalogue())

    # ASSERT
    assert isIsolated.tolist() == []


def test_the_input_table_is_not_modified() -> None:
    # ARRANGE
    catalogue = _catalogue((600.05, 30.0), (600.0, 30.0))
    before = catalogue.copy()

    # ACT
    flag_isolated_skylines(catalogue)

    # ASSERT
    pd.testing.assert_frame_equal(catalogue, before)
