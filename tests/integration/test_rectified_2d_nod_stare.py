"""A nodding SOF reduced as stare writes the 2D spectrum of its two nod positions (DY-2367).

The sof map predicts ``<SOF>_STAREMODE_2D.fits`` for it, and the join takes it as a nod product. Each position is
extracted and rectified on its own. The two are merged at the joins of the combined 1D spectrum and averaged, as the 1D
stack of two spectra is.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pytest

from soxspipe.commonutils.stack_counts import CountedStack, StackCounts
from soxspipe.recipes.nod_stare_stacking import position_stack
from tests.factories import synthetic_ccd
from tests.factories.nod_stare_positions import (
    JOINS,
    OFFSET_KEYWORD,
    position_extraction,
    position_stacks,
    spy_finish,
    tail_inputs,
    tail_recipe,
)

pytestmark = pytest.mark.integration


def test_a_position_stack_carries_the_counts_of_its_flat_fielded_stack(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE FLAT-FIELDED STACK OF THE POSITION CLIPPED 3 OF ITS 4 FRAMES AT ONE PIXEL
    recipe = tail_recipe(log)
    frame = synthetic_ccd(seed=3, prepared=True)
    frame.header[OFFSET_KEYWORD] = 2.1
    stacked = synthetic_ccd(seed=4, prepared=True)
    clipped = np.zeros(stacked.data.shape, dtype=np.uint16)
    clipped[2, 3] = 3
    counts = StackCounts(clipped, np.full(stacked.data.shape, 4, dtype=np.uint16))
    monkeypatch.setattr(recipe, "_stack_aligned_frames", lambda frames: CountedStack(stacked, counts))

    # ACT
    stack = recipe._stack_position("A", [frame], [frame], [{10: 0.5}], None, False, ["a.fits"])

    # ASSERT
    assert stack.stackCounts is counts
    assert stack.flattened is stacked
    # THE ALIGNMENT MOVED THE FRAME, AND THE OBJECT IN IT, 0.5 ARCSEC DOWN THE SLIT (DY-2746)
    assert stack.expectedSlitPosition == -2.6


def test_a_position_is_extracted_with_its_counts_and_the_request_for_a_2d_spectrum(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe = tail_recipe(log)
    counts = StackCounts(np.zeros((4, 4)), np.full((4, 4), 4.0))
    stack = position_stack("A", [], None, None, None, (), counts, -2.1)
    seen: list[dict[str, Any]] = []

    def extract_stack(*args: Any, **kwargs: Any) -> Any:
        seen.append(kwargs)
        return position_extraction("A", ())

    monkeypatch.setattr(recipe, "_extract_stack", extract_stack)
    monkeypatch.setattr(recipe, "_extract_not_flattened_of_standard", lambda extraction: extraction)

    # ACT
    recipe._extract_position(stack, tail_inputs(), False, isRectified=True)

    # ASSERT
    assert seen[0]["stackCounts"] is counts
    assert seen[0]["isRectified"] is True
    assert seen[0]["noTraceCentreArcsec"] == -2.1


@pytest.mark.parametrize("isFinal", [True, False])
def test_the_final_spectrum_asks_each_position_for_its_2d_spectrum_and_a_frame_on_its_own_does_not(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, isFinal: bool
) -> None:
    # ARRANGE: THE POSITIONS ARE NOT REALLY EXTRACTED. EACH EXTRACTION IS A DOUBLE THAT NOTES WHAT IT WAS ASKED FOR
    recipe = tail_recipe(log)
    asked: list[bool] = []

    def extract_position(stack: Any, inputs: Any, rawFrames: Any, isRectified: bool = False) -> Any:
        asked.append(isRectified)
        return position_extraction(stack.position)

    monkeypatch.setattr(recipe, "_extract_position", extract_position)
    monkeypatch.setattr(recipe, "_combine_extractions", lambda extractions: position_extraction("B"))
    monkeypatch.setattr(recipe, "_finish_extraction", lambda *args, **kwargs: False)

    # ACT
    recipe._reduce_nod_positions(position_stacks(), [], False, tail_inputs(), isFinal=isFinal)

    # ASSERT
    assert asked == [isFinal, isFinal]


def test_the_combined_extraction_holds_the_rectified_orders_of_the_positions_that_are_in_the_1d_spectrum(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE A POSITION FOUND NO TRACE, SO ONLY B IS IN THE 1D SPECTRUM
    recipe = tail_recipe(log)
    monkeypatch.setattr(recipe, "stack_extractions", lambda *args, **kwargs: (None, "flat.fits"))
    both = {
        "A": position_extraction("A", ("A ORDERS",), traceFallback=True),
        "B": position_extraction("B", ("B ORDERS",)),
    }

    # ACT
    combined = recipe._combine_extractions(both)

    # ASSERT
    assert combined.rectified == ("B ORDERS",)
    assert combined.orderJoins == JOINS["B"]


def test_both_positions_give_their_rectified_orders_in_position_order(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe = tail_recipe(log)
    monkeypatch.setattr(recipe, "stack_extractions", lambda *args, **kwargs: (None, "flat.fits"))
    both = {"A": position_extraction("A", ("A ORDERS",)), "B": position_extraction("B", ("B ORDERS",))}

    # ACT
    combined = recipe._combine_extractions(both)

    # ASSERT: THE 2D MERGE USES THE JOINS OF THE LAST POSITION, AS THE 1D STACK DOES
    assert combined.rectified == ("A ORDERS", "B ORDERS")
    assert combined.orderJoins == JOINS["B"]


def test_the_combined_spectrum_is_finished_with_a_2d_spectrum_merged_at_its_joins(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe = tail_recipe(log)
    spy_finish(recipe, monkeypatch)
    merged: list[Any] = []
    written: list[Any] = []
    monkeypatch.setattr(
        recipe, "_merge_rectified", lambda extractions, joins: merged.append((extractions, joins)) or "SET"
    )
    monkeypatch.setattr(recipe, "_write_rectified_2d_products", written.append)
    monkeypatch.setattr(recipe, "_report_unwritten_2d", lambda **_: None)
    monkeypatch.setattr(recipe, "_barycentre_science_spectrum", lambda *args, **kwargs: None)
    extraction = position_extraction("B", ("A ORDERS", "B ORDERS"))

    # ACT
    recipe._finish_extraction(extraction, [], False)

    # ASSERT
    assert merged == [(("A ORDERS", "B ORDERS"), JOINS["B"])]
    assert written == ["SET"]


def test_with_no_trace_at_either_position_the_2d_spectrum_is_made_from_both_boxcars(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe = tail_recipe(log)
    monkeypatch.setattr(recipe, "stack_extractions", lambda *args, **kwargs: (None, "flat.fits"))
    both = {
        position: position_extraction(position, (f"{position} ORDERS",), traceFallback=True) for position in ("A", "B")
    }

    # ACT
    combined = recipe._combine_extractions(both)

    # ASSERT
    assert combined.rectified == ("A ORDERS", "B ORDERS")
    assert combined.traceFallback is True
