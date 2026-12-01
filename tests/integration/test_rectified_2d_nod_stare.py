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

from soxspipe.recipes.nod_stare_stacking import position_stack, stack_extraction
from tests.factories import synthetic_ccd
from tests.integration.test_soxs_stare_nod_mode import _tail_inputs, _tail_recipe
from tests.integration.test_soxs_stare_nod_positions import JOINS, _recipe, _spy_finish, _stacks

pytestmark = pytest.mark.integration


def _extraction(position: str, rectified: tuple[Any, ...], traceFallback: bool = False) -> stack_extraction:
    """Return the extraction of one position, with the rectified orders it kept."""
    return stack_extraction(
        productPath=None,
        combinedObject=synthetic_ccd(seed=7, prepared=True),
        mergedSpectrum=None,
        orderJoins=JOINS[position],
        extractionPath=False,
        responseInputs=None,
        notFlatPath=None,
        notFlatSpectrum=None,
        traceFallback=traceFallback,
        slitEdgeSpill=False,
        extractionNotes=[],
        rectified=rectified,
    )


def test_a_position_stack_carries_the_clipped_fraction_of_its_flat_fielded_stack(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE FLAT-FIELDED STACK OF THE POSITION CLIPPED 3 OF ITS 4 FRAMES AT ONE PIXEL
    recipe, _, _ = _tail_recipe(log, tmp_path, monkeypatch)
    frame = synthetic_ccd(seed=3, prepared=True)
    stacked = synthetic_ccd(seed=4, prepared=True)
    stacked.clippedCount = np.zeros(stacked.data.shape, dtype=np.uint16)
    stacked.clippedCount[2, 3] = 3
    stacked.contributingCount = np.full(stacked.data.shape, 4, dtype=np.uint16)
    monkeypatch.setattr(recipe, "_stack_aligned_frames", lambda frames: stacked)

    # ACT
    stack = recipe._stack_position("A", [frame], [frame], [{}], None, False, ["a.fits"])

    # ASSERT
    assert stack.clippedFraction[2, 3] == pytest.approx(0.75)
    assert stack.clippedFraction.sum() == pytest.approx(0.75)


def test_a_position_is_extracted_with_its_rejections_and_the_request_for_a_2d_spectrum(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, _, _ = _tail_recipe(log, tmp_path, monkeypatch)
    rejected = np.zeros((4, 4), dtype=bool)
    stack = position_stack("A", [], None, None, None, (), rejected)
    seen: list[dict[str, Any]] = []

    def extract_stack(*args: Any, **kwargs: Any) -> Any:
        seen.append(kwargs)
        return _extraction("A", ())

    monkeypatch.setattr(recipe, "_extract_stack", extract_stack)
    monkeypatch.setattr(recipe, "_extract_not_flattened_of_standard", lambda extraction: extraction)

    # ACT
    recipe._extract_position(stack, _tail_inputs(), False, isRectified=True)

    # ASSERT
    assert seen[0]["clippedFraction"] is rejected
    assert seen[0]["isRectified"] is True


@pytest.mark.parametrize("isFinal", [True, False])
def test_the_final_spectrum_asks_each_position_for_its_2d_spectrum_and_a_frame_on_its_own_does_not(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, isFinal: bool
) -> None:
    # ARRANGE
    recipe, _ = _recipe(log, tmp_path, monkeypatch)
    _spy_finish(recipe, monkeypatch)
    asked: list[bool] = []
    real = recipe._extract_position_keeping_its_qc_only_with_a_trace

    def spy(stack: Any, inputs: Any, rawFrames: Any, isRectified: bool = False) -> Any:
        asked.append(isRectified)
        return real(stack, inputs, rawFrames, isRectified)

    monkeypatch.setattr(recipe, "_extract_position_keeping_its_qc_only_with_a_trace", spy)
    monkeypatch.setattr(recipe, "_write_rectified_2d_products", lambda merged: None)
    # THE EXTRACTOR DOUBLE HAS NO TRACE TABLE, SO NOTHING IS RECTIFIED. ONLY THE REQUEST IS CHECKED HERE
    monkeypatch.setattr(recipe, "_rectify_extraction", lambda *args, **kwargs: None)

    # ACT
    recipe._reduce_nod_positions(_stacks(), [], False, _tail_inputs(), isFinal=isFinal)

    # ASSERT
    assert asked == [isFinal, isFinal]


def test_the_combined_extraction_holds_the_rectified_orders_of_the_positions_that_are_in_the_1d_spectrum(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE A POSITION FOUND NO TRACE, SO ONLY B IS IN THE 1D SPECTRUM
    recipe, _ = _recipe(log, tmp_path, monkeypatch)
    monkeypatch.setattr(recipe, "stack_extractions", lambda *args, **kwargs: (None, "flat.fits"))
    both = {"A": _extraction("A", ("A ORDERS",), traceFallback=True), "B": _extraction("B", ("B ORDERS",))}

    # ACT
    combined = recipe._combine_extractions(both)

    # ASSERT
    assert combined.rectified == ("B ORDERS",)
    assert combined.orderJoins == JOINS["B"]


def test_both_positions_give_their_rectified_orders_in_position_order(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, _ = _recipe(log, tmp_path, monkeypatch)
    monkeypatch.setattr(recipe, "stack_extractions", lambda *args, **kwargs: (None, "flat.fits"))
    both = {"A": _extraction("A", ("A ORDERS",)), "B": _extraction("B", ("B ORDERS",))}

    # ACT
    combined = recipe._combine_extractions(both)

    # ASSERT: THE 2D MERGE USES THE JOINS OF THE LAST POSITION, AS THE 1D STACK DOES
    assert combined.rectified == ("A ORDERS", "B ORDERS")
    assert combined.orderJoins == JOINS["B"]


def test_the_combined_spectrum_is_finished_with_a_2d_spectrum_merged_at_its_joins(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, _ = _recipe(log, tmp_path, monkeypatch)
    _spy_finish(recipe, monkeypatch)
    merged: list[Any] = []
    written: list[Any] = []
    monkeypatch.setattr(
        recipe, "_merge_rectified", lambda extractions, joins: merged.append((extractions, joins)) or "SET"
    )
    monkeypatch.setattr(recipe, "_write_rectified_2d_products", written.append)
    monkeypatch.setattr(recipe, "_barycentre_science_spectrum", lambda *args, **kwargs: None)
    extraction = _extraction("B", ("A ORDERS", "B ORDERS"))

    # ACT
    recipe._finish_extraction(extraction, [], False)

    # ASSERT
    assert merged == [(("A ORDERS", "B ORDERS"), JOINS["B"])]
    assert written == ["SET"]
