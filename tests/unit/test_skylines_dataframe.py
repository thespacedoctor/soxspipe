"""The sky-line table `get_skylines_dataframe` returns has the same columns for SOXS and for X-Shooter (DY-2693)."""

from __future__ import annotations

import pytest

from soxspipe.commonutils.toolkit import get_skylines_dataframe

pytestmark = pytest.mark.unit


@pytest.mark.parametrize(
    ("instrument", "arm"),
    [("soxs", "NIR"), ("xsh", "NIR"), ("xsh", "VIS")],
)
def test_the_skyline_table_has_a_boolean_isolated_column_for_every_instrument(log, instrument, arm) -> None:
    # ARRANGE
    settings = {"instrument": instrument}

    # ACT
    skylinesDF = get_skylines_dataframe(log, settings, arm)

    # ASSERT
    assert "ISOLATED" in skylinesDF.columns
    assert skylinesDF["ISOLATED"].dtype == bool
