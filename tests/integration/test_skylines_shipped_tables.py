"""The sky-line tables shipped with the package give `get_skylines_dataframe` a boolean `ISOLATED` column (DY-2693)."""

from __future__ import annotations

import pytest

from soxspipe.commonutils.toolkit import get_skylines_dataframe

pytestmark = pytest.mark.integration

# A BRIGHTNESS CUT BELOW EVERY LINE, SO THE WHOLE TABLE COMES BACK
NO_CUT = -1
SHIPPED_TABLE_LINES = 795
# THE X-SHOOTER TABLE FLAGS 552 DISTINCT LINES: 143 IN THE VIS RANGE AND 440 IN THE NIR RANGE, 31 OF THEM IN BOTH
# (DY-2725; tests/unit/test_build_xsh_skyline_isolated_flag.py PINS THE COUNT PER ARM)
XSH_ISOLATED_LINES = 552


@pytest.mark.parametrize(
    ("instrument", "arm"),
    [("soxs", "VIS"), ("soxs", "NIR"), ("xsh", "UVB"), ("xsh", "VIS"), ("xsh", "NIR")],
)
def test_the_shipped_skyline_table_has_a_boolean_isolated_column(log, instrument, arm) -> None:
    # ARRANGE
    settings = {"instrument": instrument}

    # ACT
    skylinesDF = get_skylines_dataframe(log, settings, arm, minBrightnessVIS=NO_CUT, minBrightnessNIR=NO_CUT)

    # ASSERT
    assert len(skylinesDF) == SHIPPED_TABLE_LINES
    assert skylinesDF["ISOLATED"].dtype == bool


@pytest.mark.parametrize("arm", ["UVB", "VIS", "NIR"])
def test_every_xshooter_arm_reads_the_isolated_flags_that_dy_2725_built(log, arm) -> None:
    # ARRANGE
    settings = {"instrument": "xsh"}

    # ACT
    skylinesDF = get_skylines_dataframe(log, settings, arm, minBrightnessVIS=NO_CUT, minBrightnessNIR=NO_CUT)

    # ASSERT
    assert int(skylinesDF["ISOLATED"].sum()) == XSH_ISOLATED_LINES
