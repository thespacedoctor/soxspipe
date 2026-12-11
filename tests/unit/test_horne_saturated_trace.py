"""Unit tests for the saturated-trace count of the optimal extraction (DY-2721)."""

from __future__ import annotations

from types import SimpleNamespace
from typing import Any

import numpy as np
import pytest

from soxspipe.commonutils.horne_extraction import horne_extraction

pytestmark = pytest.mark.unit

NROWS = 30
NCOLS = 20


def _extractor(
    log: Any, saturatedMask: np.ndarray | None, notFlattened: str = "", recipeName: str = "soxs-stare"
) -> horne_extraction:
    """A bare extractor with a one-order 2D map: slit -4.75 to +4.75 arcsec across, 700-702.9 nm along the rows."""
    extractor = horne_extraction.__new__(horne_extraction)
    extractor.log = log
    extractor.recipeName = recipeName
    extractor.sofName = "20250603T013341_VIS_STARE_300S"
    extractor.noddingSequence = ""
    extractor.saturatedMask = saturatedMask
    extractor.notFlattened = notFlattened
    extractor.dispersionAxis = "y"
    slit = np.tile((np.arange(NCOLS) - 9.5) * 0.5, (NROWS, 1))
    wavelength = np.tile((700.0 + 0.1 * np.arange(NROWS))[:, None], (1, NCOLS))
    extractor.twoDMap = {
        "ORDER": SimpleNamespace(data=np.full((NROWS, NCOLS), 5.0)),
        "WAVELENGTH": SimpleNamespace(data=wavelength),
        "SLIT": SimpleNamespace(data=slit),
    }
    return extractor


def _transformer(centreArcsec: float = 0.0) -> SimpleNamespace:
    """A transformer stub: order 5 centred at a fixed slit position, its window rows 5-24."""
    return SimpleNamespace(
        uniqueOrders=[5], orderSlitCentreCoeffs=[np.array([centreArcsec])], wlMinMax=[(700.5, 702.4)]
    )


def test_the_flattened_extraction_counts_the_saturated_trace_pixels_inside_the_window(log: Any) -> None:
    # ARRANGE: A CORE SATURATED OVER ROWS 0-29, OF WHICH ROWS 5-24 LIE IN THE WINDOW
    mask = np.zeros((NROWS, NCOLS), dtype=bool)
    mask[:, 9:11] = True

    # ACT
    count = _extractor(log, mask)._count_saturated_trace(_transformer())

    # ASSERT
    assert count == 20


def test_a_trace_off_the_saturated_core_counts_nothing(log: Any) -> None:
    # ARRANGE
    mask = np.zeros((NROWS, NCOLS), dtype=bool)
    mask[:, 9:11] = True

    # ACT / ASSERT
    assert _extractor(log, mask)._count_saturated_trace(_transformer(centreArcsec=-4.0)) == 0


@pytest.mark.parametrize(
    ("mask", "notFlattened"),
    [(None, ""), (np.ones((NROWS, NCOLS), dtype=bool), "_NOTFLAT")],
    ids=["no mask", "not-flattened extraction"],
)
def test_no_count_without_a_mask_or_in_the_not_flattened_extraction(
    log: Any, mask: np.ndarray | None, notFlattened: str
) -> None:
    # ACT / ASSERT
    assert _extractor(log, mask, notFlattened)._count_saturated_trace(_transformer()) is None


def test_a_mask_of_the_wrong_shape_is_refused(log: Any) -> None:
    # ARRANGE
    extractor = _extractor(log, np.zeros((NROWS + 1, NCOLS), dtype=bool))

    # ACT / ASSERT
    with pytest.raises(ValueError, match="saturated-pixel mask has shape"):
        extractor._count_saturated_trace(_transformer())


def test_no_trace_row_is_added_when_nothing_was_counted(log: Any) -> None:
    # ARRANGE
    extractor = _extractor(log, None)
    extractor.qc = False

    # ACT / ASSERT: A BOOLEAN QC TABLE AND A COUNT OF NONE BOTH LEAVE THE TABLE ALONE
    extractor._record_saturated_trace_qc()
    assert extractor.qc is False


def _saturated_core(rows: int) -> np.ndarray:
    """A mask whose trace core saturates over ``rows`` rows inside the window."""
    mask = np.zeros((NROWS, NCOLS), dtype=bool)
    mask[5 : 5 + rows, 9:11] = True
    return mask


def _warnings(log: Any) -> list[str]:
    return [message for level, message in log.messages if level == "warning"]


@pytest.mark.parametrize("recipeName", ["soxs-stare", "soxs-nod", "soxs-offset"])
def test_a_saturated_science_trace_logs_one_warning_naming_the_frame_and_count(log: Any, recipeName: str) -> None:
    # ACT
    count = _extractor(log, _saturated_core(12), recipeName=recipeName)._count_saturated_trace(_transformer())

    # ASSERT: ONE WARNING THAT NAMES THE FRAME AND THE COUNT, AND DOES NOT SAY THE RECIPE FAILS
    warnings = _warnings(log)
    assert count == 12
    assert len(warnings) == 1
    assert "20250603T013341_VIS_STARE_300S" in warnings[0]
    assert "12 dispersion pixels" in warnings[0]
    assert "saturated" in warnings[0]
    assert "fail" not in warnings[0]


@pytest.mark.parametrize("recipeName", ["soxs-stare", "soxs-stare-std"])
def test_a_trace_saturated_over_fewer_than_ten_dispersion_pixels_logs_no_warning(log: Any, recipeName: str) -> None:
    # ACT
    count = _extractor(log, _saturated_core(9), recipeName=recipeName)._count_saturated_trace(_transformer())

    # ASSERT
    assert count == 9
    assert _warnings(log) == []


def test_a_saturated_standard_trace_warns_that_the_recipe_fails(log: Any) -> None:
    # ACT
    _extractor(log, _saturated_core(12), recipeName="soxs-nod-std")._count_saturated_trace(_transformer())

    # ASSERT
    warnings = _warnings(log)
    assert len(warnings) == 1
    assert "fails" in warnings[0]
