"""The sky-line tables shipped with the package give `get_skylines_dataframe` a boolean `ISOLATED` column (DY-2693)."""

from __future__ import annotations

import pytest

from soxspipe.commonutils.toolkit import get_skylines_dataframe

pytestmark = pytest.mark.integration

# A BRIGHTNESS CUT BELOW EVERY LINE, SO THE WHOLE TABLE COMES BACK
NO_CUT = -1
SHIPPED_TABLE_LINES = 795
# THE X-SHOOTER TABLE FLAGS ONLY THE TWO COMPONENTS OF THE OH DOUBLET NEAR 1924 nm
XSH_ISOLATED_WAVELENGTH_NM = 1924.5
XSH_ISOLATED_TOLERANCE_NM = 0.1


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
def test_the_xshooter_table_flags_only_the_two_lines_near_1924_nm_as_isolated(log, arm) -> None:
    # ARRANGE
    settings = {"instrument": "xsh"}

    # ACT
    skylinesDF = get_skylines_dataframe(log, settings, arm, minBrightnessVIS=NO_CUT, minBrightnessNIR=NO_CUT)
    isolated = skylinesDF.loc[skylinesDF["ISOLATED"], "WAVELENGTH"]

    # ASSERT
    assert len(isolated) == 2
    assert (isolated - XSH_ISOLATED_WAVELENGTH_NM).abs().max() < XSH_ISOLATED_TOLERANCE_NM
