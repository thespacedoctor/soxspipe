"""Contracts for the object test of the stare frames before they are stacked (DY-2446).

A frame with no object on the slit is left out of the stack, with a warning that names it. When no frame holds an
object, every frame is stacked, a warning says so and the ``OBJECT DETECTED`` QC is 0. The test never fails the science
recipe; the standard-star range is tested in ``tests/unit/test_stare_std_object_detected_qc.py`` (DY-2720).
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pytest

from soxspipe.recipes.stare_object_check import DEFAULT_MIN_CONTRAST, MIN_CONTRAST_SETTING
from tests.factories.stare_recipes import patch_stare
from tests.integration.test_observing_recipe_orchestration import _route, _write_prepared_frame
from tests.integration.test_soxs_stare_reduction_characterization import STARE_TECHNIQUE, _stare_recipe

pytestmark = pytest.mark.integration

OBJECT_SEEDS = (701, 702, 703)
FRAME_NAMES = ["raw-object-1.fits", "raw-object-2.fits", "raw-object-3.fits"]
DETECTED = 60.0
EMPTY = 1.5


def _recipe(
    log: Any,
    tmpPath: Path,
    monkeypatch: pytest.MonkeyPatch,
    contrasts: list[float] | None,
    extraSettings: dict[str, object] | None = None,
) -> tuple[Any, dict[str, list[Any]]]:
    """A stare recipe with three object frames, whose object test measures the given contrasts in turn."""
    paths = [
        str(
            _write_prepared_frame(
                tmpPath / f"raw-object-{index}_pre.fits",
                seed=seed,
                headerOverrides={"DPR_TYPE": "OBJECT", "DPR_TECH": STARE_TECHNIQUE},
            )
        )
        for index, seed in enumerate(OBJECT_SEEDS, start=1)
    ]
    recipe = _stare_recipe(
        log,
        tmpPath,
        extraRoutes={_route(DPR_TYPE="OBJECT", DPR_TECH=STARE_TECHNIQUE): paths},
        recipeSettings={"use_flat": True, "sky-subtraction": {"subtract_sky": False}, **(extraSettings or {})},
    )
    captured = patch_stare(recipe, monkeypatch, tmpPath, objectContrasts=contrasts)
    captured["keywords"] = []
    monkeypatch.setattr(
        recipe, "update_fits_keywords", lambda frame, rawFrames=False: captured["keywords"].append(rawFrames)
    )
    return recipe, captured


def _warnings(log: Any) -> list[str]:
    return [message for level, message in log.messages if level == "warning"]


def _qc_value(qcTable: Any, name: str) -> Any:
    values = qcTable.loc[qcTable["qc_name"] == name, "qc_value"].tolist()
    assert len(values) == 1, f"{name}: {values}"
    return values[0]


def test_frames_with_no_object_are_left_out_of_the_stack(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, captured = _recipe(log, tmp_path, monkeypatch, [DETECTED, EMPTY, EMPTY])

    # ACT
    _, qcTable = recipe.produce_product()

    # ASSERT
    assert len(captured["contrast"]) == 3
    assert len(captured["stack"]) == 1
    assert len(captured["stack"][0]["frames"]) == 1
    # THE PRODUCT HEADER LISTS ONLY THE FRAME IN THE STACK
    assert captured["keywords"] == [["raw-object-1.fits"]]
    assert [entry.sourceName for entry in recipe.onTargetFrames] == ["raw-object-1.fits"]
    # ONE WARNING FOR EACH EMPTY FRAME, AND NO SUMMARY WARNING FROM THE ON-TARGET LIST
    leftOut = [message for message in _warnings(log) if "left out" in message]
    assert len(leftOut) == 2
    assert all("left out of the stack" in message for message in leftOut)
    assert not any("on-target list" in message for message in _warnings(log))
    assert "raw-object-2.fits" in leftOut[0] and "1.5" in leftOut[0]
    assert "raw-object-3.fits" in leftOut[1]
    assert _qc_value(qcTable, "N FRAMES NO OBJECT") == 2
    assert _qc_value(qcTable, "OBJECT DETECTED") == 1
    assert captured["cleanUp"] == [{"forceFail": False}]


def test_every_frame_is_stacked_with_a_warning_when_none_holds_an_object(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, captured = _recipe(log, tmp_path, monkeypatch, [EMPTY, EMPTY, EMPTY])

    # ACT
    _, qcTable = recipe.produce_product()

    # ASSERT
    assert len(captured["extractor"]) == 1
    assert len(captured["stack"][0]["frames"]) == 3
    assert captured["keywords"] == [False]
    assert any("No object was detected in any of the 3 frames" in message for message in _warnings(log))
    assert not any("left out of the stack" in message for message in _warnings(log))
    assert _qc_value(qcTable, "N FRAMES NO OBJECT") == 3
    assert _qc_value(qcTable, "OBJECT DETECTED") == 0
    assert captured["cleanUp"] == [{"forceFail": False}]


def test_a_frame_at_the_threshold_is_stacked(log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE
    recipe, captured = _recipe(log, tmp_path, monkeypatch, [DETECTED, DEFAULT_MIN_CONTRAST, EMPTY])

    # ACT
    recipe.produce_product()

    # ASSERT
    assert len(captured["stack"][0]["frames"]) == 2
    assert captured["keywords"] == [["raw-object-1.fits", "raw-object-2.fits"]]


def test_a_frame_whose_contrast_cannot_be_measured_is_stacked(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, captured = _recipe(log, tmp_path, monkeypatch, [DETECTED, float("nan"), EMPTY])

    # ACT
    recipe.produce_product()

    # ASSERT
    assert len(captured["stack"][0]["frames"]) == 2
    assert any("raw-object-2.fits could not be measured" in message for message in _warnings(log))


def test_the_object_test_is_off_when_the_setting_is_null(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, captured = _recipe(log, tmp_path, monkeypatch, [EMPTY, EMPTY, EMPTY], {MIN_CONTRAST_SETTING: None})

    # ACT
    _, qcTable = recipe.produce_product()

    # ASSERT
    assert captured["contrast"] == []
    assert len(captured["stack"][0]["frames"]) == 3
    assert "OBJECT DETECTED" not in set(qcTable["qc_name"])


def test_each_frame_extracted_on_its_own_is_tested_and_never_left_out(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, captured = _recipe(
        log, tmp_path, monkeypatch, [DETECTED, EMPTY, DETECTED], {"stack_before_extraction": False}
    )

    # ACT
    _, qcTable = recipe.produce_product()

    # ASSERT
    assert [len(call["frames"]) for call in captured["stack"]] == [1, 1, 1]
    detected = qcTable.loc[qcTable["qc_name"] == "OBJECT DETECTED", "qc_value"]
    assert detected.tolist() == [1, 0, 1]
