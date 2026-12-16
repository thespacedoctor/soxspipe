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

from soxspipe.commonutils.slit_end_margin import near_slit_end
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
# THE SAME ORDER WITH THE OBJECT AT NOD B TOO CLOSE TO A SLIT END, AS horne_extraction.nearSlitEdgeOrders HOLDS IT
NEAR_ORDERS = [near_slit_end(11, 560.0, 600.0, 0.59, "B", 4.3, 5.0)]


def _nod_run(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    *,
    isStandard: bool,
    slitEdgeOrders: list[tuple[int, float, float, float]],
    notFlattenedOrders: list[tuple[int, float, float, float]] | None = None,
    isReused: bool = False,
    nearSlitEdgeOrders: list[near_slit_end] | None = None,
    notFlattenedNearOrders: list[near_slit_end] | None = None,
    isNearReused: bool = False,
    margin: float | None = None,
) -> dict[str, Any]:
    """Run the stacked nod path with extractors that report ``slitEdgeOrders``, and return the recorded calls.

    A not-flattened pass reports ``notFlattenedOrders`` when given. ``isReused`` leaves a spill from an earlier run
    on the recipe instance. ``nearSlitEdgeOrders`` (and ``notFlattenedNearOrders``) are the orders within the slit-end
    margin, and ``isNearReused`` leaves one from an earlier run. ``margin`` is the ``slit-end-margin-arcsec`` setting.
    """
    recipe, _ = _nod_recipe(log, tmp_path, SINGLE_PAIR)
    if isReused:
        recipe.slitEdgeSpill = True
    if isNearReused:
        recipe.nearSlitEdge = True
    recipe.recipeSettings = {**recipe.recipeSettings, "slit-end-margin-arcsec": margin}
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
            captured.setdefault("margins", []).append(kwargs.get("slitEndMarginArcsec", "missing"))
            captured.setdefault("positions", []).append(kwargs.get("objectPositions"))
            if isNotFlattened and notFlattenedOrders is not None:
                self.slitEdgeOrders = notFlattenedOrders
            else:
                self.slitEdgeOrders = slitEdgeOrders
            if isNotFlattened and notFlattenedNearOrders is not None:
                self.nearSlitEdgeOrders = notFlattenedNearOrders
            else:
                self.nearSlitEdgeOrders = nearSlitEdgeOrders or []

    monkeypatch.setattr(import_module("soxspipe.commonutils"), "horne_extraction", SpillingExtractor)
    recipe.produce_product()
    return captured


def test_a_nod_standard_that_spills_over_the_slit_edge_fails_the_recipe(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE AND ACT
    captured = _nod_run(log, tmp_path, monkeypatch, isStandard=True, slitEdgeOrders=SPILLED_ORDERS)

    # ASSERT: THE MESSAGE IS STORED IN `error_message`, SO IT NAMES THE QC THAT FAILED THE RECIPE (DY-2642)
    [cleanUp] = captured["clean_up"]
    assert "N ORDERS SLIT EDGE" in cleanUp["forceFail"]
    assert "N ORDERS NEAR SLIT EDGE" not in cleanUp["forceFail"]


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


def test_a_nod_standard_within_the_slit_end_margin_fails_the_recipe(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE AND ACT: NO SPILL, BUT THE OBJECT IS WITHIN THE MARGIN (DY-2509)
    captured = _nod_run(
        log, tmp_path, monkeypatch, isStandard=True, slitEdgeOrders=[], nearSlitEdgeOrders=NEAR_ORDERS, margin=1.2
    )

    # ASSERT
    [cleanUp] = captured["clean_up"]
    assert "N ORDERS NEAR SLIT EDGE" in cleanUp["forceFail"]
    assert "nod position B is at +4.30 arcsec" in cleanUp["forceFail"]
    assert "the usable slit end at +5.00 arcsec" in cleanUp["forceFail"]
    errors = [message for level, message in log.messages if level == "error"]
    assert any(
        "slit image moves with the rotator" in message and "slit-end-margin-arcsec" in message for message in errors
    )


def test_the_combined_nod_frame_is_checked_at_a_and_at_b_one_throw_away(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE AND ACT: THE OBJECT SITS AT +1.5 ARCSEC IN A AND AT -1.5 ARCSEC IN B
    captured = _nod_run(log, tmp_path, monkeypatch, isStandard=True, slitEdgeOrders=[], margin=1.2)

    # ASSERT
    positionA, positionB = captured["positions"][0]
    assert (positionA.name, dict(positionA.slitOffsets)) == ("A", {})
    assert positionB.name == "B"
    assert positionB.slitOffsets
    assert set(positionB.slitOffsets.values()) == {-3.0}


def test_a_nod_standard_with_no_margin_extracts_with_none_and_stays_a_pass(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE AND ACT
    captured = _nod_run(log, tmp_path, monkeypatch, isStandard=True, slitEdgeOrders=[], margin=None)

    # ASSERT: THE FLAT-FIELDED AND NOT-FLATTENED PASSES GET NO MARGIN
    assert set(captured["margins"]) == {None}
    assert captured["clean_up"] == [{"forceFail": False}]


def test_only_the_flat_fielded_pass_of_a_nod_standard_gets_the_margin(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE AND ACT
    captured = _nod_run(log, tmp_path, monkeypatch, isStandard=True, slitEdgeOrders=[], margin=1.2)

    # ASSERT: THE FLAT-FIELDED PASS KEEPS THE MARGIN, THE NOT-FLATTENED REPEAT OF IT DOES NOT
    assert captured["margins"] == [1.2, None]


def test_a_nod_science_target_within_the_slit_end_margin_is_not_failed_and_gets_no_margin(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE AND ACT
    captured = _nod_run(
        log, tmp_path, monkeypatch, isStandard=False, slitEdgeOrders=[], nearSlitEdgeOrders=NEAR_ORDERS, margin=1.2
    )

    # ASSERT
    assert set(captured["margins"]) == {None}
    assert captured["clean_up"] == [{"forceFail": False}]


def test_a_margin_reported_only_by_the_not_flattened_pass_does_not_fail_the_recipe(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE AND ACT
    captured = _nod_run(
        log,
        tmp_path,
        monkeypatch,
        isStandard=True,
        slitEdgeOrders=[],
        notFlattenedNearOrders=NEAR_ORDERS,
        margin=1.2,
    )

    # ASSERT
    assert captured["clean_up"] == [{"forceFail": False}]


def test_a_margin_failure_left_on_a_reused_recipe_does_not_fail_a_standard_that_keeps_clear_of_the_slit_end(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE AND ACT
    captured = _nod_run(log, tmp_path, monkeypatch, isStandard=True, slitEdgeOrders=[], margin=1.2, isNearReused=True)

    # ASSERT
    assert captured["clean_up"] == [{"forceFail": False}]
