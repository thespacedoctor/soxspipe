"""Contracts for the shared per-order slit-illumination offset and its source (DY-2646)."""

from __future__ import annotations

import logging
from typing import Any

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.log_levels import RECIPE_LOG_LEVEL
from soxspipe.commonutils.slit_illumination import OFFSET_COLUMNS
from soxspipe.commonutils.slit_illumination_offsets import resolve_order_offsets

pytestmark = pytest.mark.unit


def _row(order: int, offset: float = np.nan, status: str = "failed", **extra: Any) -> dict[str, Any]:
    """One row of the offsets table that ``measure_slit_illumination`` returns."""
    return {
        "order": order,
        "offset": offset,
        "offsetErr": extra.pop("offsetErr", 0.02),
        "scienceWidth": 0.15,
        "nBins": 100,
        "status": status,
        "reason": "" if status == "fitted" else "a failed gate",
        "borrowedFrom": np.nan,
        "method": extra.pop("method", "skyline"),
        "blueOffset": extra.pop("blueOffset", np.nan),
        "redOffset": extra.pop("redOffset", np.nan),
    }


def _offsets(*rows: dict[str, Any]) -> pd.DataFrame:
    return pd.DataFrame(list(rows), columns=OFFSET_COLUMNS)


def _resolve(log: Any, offsets: pd.DataFrame, arm: str = "NIR", instrument: str = "SOXS") -> dict[int, Any]:
    return resolve_order_offsets(log, offsets, arm=arm, instrument=instrument, maxOffsetErrArcsec=0.3)


def _warnings(log: Any) -> list[str]:
    return [message for level, message in log.messages if level == "warning"]


def _recipe_log_messages(log: Any) -> list[str]:
    recipeLevel = logging.getLevelName(RECIPE_LOG_LEVEL).lower()
    return [message for level, message in log.messages if level == recipeLevel]


def test_an_order_with_its_own_fitted_offset_is_measured(log: Any) -> None:
    # ARRANGE
    offsets = _offsets(_row(11, 0.42, "fitted", offsetErr=0.03))

    # ACT
    resolved = _resolve(log, offsets)

    # ASSERT
    assert resolved[11].offset == pytest.approx(0.42)
    assert resolved[11].offsetErr == pytest.approx(0.03)
    assert resolved[11].source == "measured"


def test_a_continuum_order_rejected_by_the_halves_gate_takes_the_mean_of_its_halves(log: Any) -> None:
    """SwiftJ0840 NIR order 11: halves 0.21 arcsec apart, both positive, rejected at the 0.15 arcsec gate."""
    # ARRANGE
    offsets = _offsets(_row(11, 0.5, "failed", method="continuum", blueOffset=0.40, redOffset=0.61))

    # ACT
    resolved = _resolve(log, offsets)

    # ASSERT
    assert resolved[11].offset == pytest.approx(0.505)
    assert resolved[11].offsetErr == pytest.approx(0.105)
    assert resolved[11].source == "halves"


def test_a_nir_order_with_no_offset_of_its_own_borrows_nothing(log: Any) -> None:
    """Dave, 2026-12-05: a borrowed frame-median offset moved other NIR orders by up to 124% on SwiftJ0840 041050."""
    # ARRANGE
    offsets = _offsets(
        _row(11),
        _row(12, 0.30, "fitted"),
        _row(13, 0.50, "fitted"),
        _row(14, 0.0, "failed", method="continuum", blueOffset=0.30, redOffset=0.50),
    )

    # ACT
    resolved = _resolve(log, offsets, arm="NIR")

    # ASSERT
    assert resolved[11].source == "none"
    assert np.isnan(resolved[11].offset)
    assert resolved[14].source == "halves"


def test_halves_that_differ_by_more_than_twice_the_largest_offset_error_are_not_used(log: Any) -> None:
    """A halves error of half the difference must pass ``max-order-scatter-arcsec`` (0.3 arcsec), like a fit's."""
    # ARRANGE
    offsets = _offsets(
        _row(11, 0.5, "failed", method="continuum", blueOffset=0.10, redOffset=0.80),
        _row(12, -0.20, "fitted"),
    )

    # ACT
    resolved = _resolve(log, offsets, arm="NIR")

    # ASSERT
    assert resolved[11].source == "none"


def test_halves_on_a_skyline_row_are_never_used(log: Any) -> None:
    # ARRANGE
    offsets = _offsets(_row(11, method="skyline", blueOffset=0.40, redOffset=0.50))

    # ACT
    resolved = _resolve(log, offsets, arm="NIR")

    # ASSERT
    assert resolved[11].source == "none"


@pytest.mark.parametrize(("borrower", "lender"), [(2, 3), (3, 2), (1, 4), (4, 1)])
def test_a_vis_order_with_no_offset_of_its_own_takes_its_partners_offset_unchanged(
    log: Any, borrower: int, lender: int
) -> None:
    """Partners share the same slit direction, so the offset is used as it is, with no sign change."""
    # ARRANGE
    offsets = _offsets(_row(borrower), _row(lender, -0.35, "fitted", offsetErr=0.04))

    # ACT
    resolved = _resolve(log, offsets, arm="VIS")

    # ASSERT
    assert resolved[borrower].offset == pytest.approx(-0.35)
    assert resolved[borrower].offsetErr == pytest.approx(0.04)
    assert resolved[borrower].source == "partner"


def test_a_vis_partner_lends_an_offset_from_its_halves(log: Any) -> None:
    # ARRANGE
    offsets = _offsets(_row(2), _row(3, 0.0, "failed", method="continuum", blueOffset=0.20, redOffset=0.30))

    # ACT
    resolved = _resolve(log, offsets, arm="VIS")

    # ASSERT
    assert resolved[2].offset == pytest.approx(0.25)
    assert resolved[2].source == "partner"


def test_a_vis_order_never_borrows_from_the_other_pair(log: Any) -> None:
    # ARRANGE
    offsets = _offsets(_row(1), _row(4), _row(2, 0.6, "fitted"), _row(3, 0.7, "fitted"))

    # ACT
    resolved = _resolve(log, offsets, arm="VIS")

    # ASSERT
    assert resolved[1].source == "none"
    assert resolved[4].source == "none"
    assert np.isnan(resolved[1].offset)


def test_an_order_with_no_offset_is_logged_to_the_recipe_log_that_its_slit_ends_are_not_masked(log: Any) -> None:
    # ARRANGE
    offsets = _offsets(_row(11), _row(12))

    # ACT
    _resolve(log, offsets, arm="NIR")

    # ASSERT: AT THE RECIPE LOG LEVEL, NOT AS A WARNING (DY-2657)
    recipeMessages = _recipe_log_messages(log)
    assert len(recipeMessages) == 2
    assert "order 11" in recipeMessages[0]
    assert "not masked" in recipeMessages[0]
    assert _warnings(log) == []


def test_a_fallback_offset_is_logged_at_info_with_its_source(log: Any) -> None:
    # ARRANGE
    offsets = _offsets(_row(11, 0.0, "failed", method="continuum", blueOffset=0.25, redOffset=0.35))

    # ACT
    _resolve(log, offsets, arm="NIR")

    # ASSERT
    infos = [message for level, message in log.messages if level == "info"]
    assert any("order 11" in message and "halves" in message and "+0.300" in message for message in infos)
    assert _warnings(log) == []
    assert _recipe_log_messages(log) == []


@pytest.mark.parametrize("instrument", ["XSH", "xsh"])
def test_x_shooter_keeps_only_its_own_fitted_or_borrowed_offsets_with_no_fallback_and_no_warning(
    log: Any, instrument: str
) -> None:
    """DY-123: X-Shooter is dormant, not dead. Its orders get no halves or partner fallback offset."""
    # ARRANGE
    borrowed = {**_row(3, 0.2, "borrowed"), "borrowedFrom": 2}
    offsets = _offsets(
        _row(1, 0.0, "failed", method="continuum", blueOffset=0.30, redOffset=0.40),
        _row(2, 0.2, "fitted"),
        borrowed,
        _row(4),
    )

    # ACT
    resolved = _resolve(log, offsets, arm="VIS", instrument=instrument)

    # ASSERT
    assert {order: entry.source for order, entry in resolved.items()} == {
        1: "none",
        2: "measured",
        3: "partner",
        4: "none",
    }
    assert resolved[3].offset == pytest.approx(0.2)
    assert _warnings(log) == []


def test_an_empty_offsets_table_resolves_to_no_orders(log: Any) -> None:
    # ACT
    resolved = _resolve(log, _offsets())

    # ASSERT
    assert resolved == {}
    assert _warnings(log) == []
