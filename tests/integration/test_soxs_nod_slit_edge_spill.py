"""A nod flux standard that spills over the slit edge fails the recipe, as a stare standard does (DY-2482).

The slit-edge check of the optimal extraction (DY-802) reports the orders where the object is cut off by the slit
edge. A response curve built from such a standard is wrong, so the recipe is forced to fail and the response is not
used to flux-calibrate other frames.
"""

from __future__ import annotations

from importlib import import_module
from pathlib import Path
from typing import Any

import pytest

from tests.integration.test_soxs_nod_shift_and_add import (
    SINGLE_PAIR,
    _install_alignment,
    _nod_recipe,
    _patch,
    _real_cycle,
    _set_aperture,
    _StubResponse,
)

pytestmark = pytest.mark.integration

# ORDER, FIRST WAVELENGTH, LAST WAVELENGTH AND SPILLED FRACTION OF SLICES, AS horne_extraction.slitEdgeOrders HOLDS THEM
SPILLED_ORDERS = [(11, 560.0, 600.0, 0.59)]


def _nod_run(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    *,
    isStandard: bool,
    slitEdgeOrders: list[tuple[int, float, float, float]],
    notFlattenedOrders: list[tuple[int, float, float, float]] | None = None,
    isReused: bool = False,
) -> dict[str, Any]:
    """Run the stacked nod path with extractors that report ``slitEdgeOrders``, and return the recorded calls.

    A not-flattened pass reports ``notFlattenedOrders`` when given. ``isReused`` leaves a spill from an earlier run
    on the recipe instance.
    """
    recipe, _ = _nod_recipe(log, tmp_path, SINGLE_PAIR)
    if isReused:
        recipe.slitEdgeSpill = True
    _set_aperture(recipe)
    recipe.generateReponseCurve = isStandard
    _, captured = _patch(recipe, monkeypatch, tmp_path)
    _install_alignment(monkeypatch, 1.5, -1.5)
    monkeypatch.setattr(import_module("soxspipe.commonutils"), "response_function", _StubResponse)
    _real_cycle(recipe, monkeypatch)

    recordingExtractor = import_module("soxspipe.commonutils").horne_extraction

    class SpillingExtractor(recordingExtractor):
        def __init__(self, **kwargs: object) -> None:
            super().__init__(**kwargs)
            isNotFlattened = bool(kwargs.get("notFlattened", False))
            if isNotFlattened and notFlattenedOrders is not None:
                self.slitEdgeOrders = notFlattenedOrders
            else:
                self.slitEdgeOrders = slitEdgeOrders

    monkeypatch.setattr(import_module("soxspipe.commonutils"), "horne_extraction", SpillingExtractor)
    recipe.produce_product()
    return captured


def test_a_nod_standard_that_spills_over_the_slit_edge_fails_the_recipe(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE AND ACT
    captured = _nod_run(log, tmp_path, monkeypatch, isStandard=True, slitEdgeOrders=SPILLED_ORDERS)

    # ASSERT
    assert captured["clean_up"] == [{"forceFail": True}]


def test_a_nod_standard_that_stays_inside_the_slit_does_not_fail_the_recipe(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE AND ACT
    captured = _nod_run(log, tmp_path, monkeypatch, isStandard=True, slitEdgeOrders=[])

    # ASSERT
    assert captured["clean_up"] == [{"forceFail": False}]


def test_a_nod_science_target_that_spills_over_the_slit_edge_does_not_fail_the_recipe(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE AND ACT
    captured = _nod_run(log, tmp_path, monkeypatch, isStandard=False, slitEdgeOrders=SPILLED_ORDERS)

    # ASSERT: NO RESPONSE IS BUILT FROM A SCIENCE TARGET, SO THERE IS NO RESPONSE TO KEEP OUT OF USE
    assert captured["clean_up"] == [{"forceFail": False}]


def test_a_spill_reported_only_by_the_not_flattened_pass_does_not_fail_the_recipe(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE AND ACT
    captured = _nod_run(
        log, tmp_path, monkeypatch, isStandard=True, slitEdgeOrders=[], notFlattenedOrders=SPILLED_ORDERS
    )

    # ASSERT: ONLY THE FLAT-FIELDED PASS DECIDES, AS IT DOES IN THE STARE RECIPE
    assert captured["clean_up"] == [{"forceFail": False}]


def test_a_spill_left_on_a_reused_recipe_does_not_fail_a_standard_that_stays_inside_the_slit(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE AND ACT
    captured = _nod_run(log, tmp_path, monkeypatch, isStandard=True, slitEdgeOrders=[], isReused=True)

    # ASSERT
    assert captured["clean_up"] == [{"forceFail": False}]
