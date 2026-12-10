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


def _extractor(log: Any, saturatedMask: np.ndarray | None, notFlattened: str = "") -> horne_extraction:
    """A bare extractor with a one-order 2D map: slit -4.75 to +4.75 arcsec across, 700-702.9 nm along the rows."""
    extractor = horne_extraction.__new__(horne_extraction)
    extractor.log = log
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
