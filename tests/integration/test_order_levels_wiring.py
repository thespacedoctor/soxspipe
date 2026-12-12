"""The stare and nod recipes measure the order levels on a flux standard and apply them to science (DY-2485).

The recipes are driven with their collaborators stubbed. The measurement and the application are tested in
``tests/unit/test_order_join_levels.py`` and ``tests/unit/test_horne_order_levels.py``. These tests check what each
recipe hands on: the extractor flags, the measured join ratios to the response, and the response's factors to the
extractor.
"""

from __future__ import annotations

import math
from importlib import import_module
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits

from soxspipe.commonutils.order_blaze_curves import order_curve, order_curves_hdu
from soxspipe.commonutils.order_join_levels import join_ratio, levels_from_ratios, order_levels_hdus
from soxspipe.recipes import soxs_nod
from tests.factories import synthetic_ccd
from tests.factories.bare_recipes import bare_recipe
from tests.factories.stare_recipes import patch_stare, stare_recipe

pytestmark = pytest.mark.integration

LEVEL_SETTINGS = {
    "order-join-levels": {
        "vis": {"reference-order": 3, "overlap-bins": 8, "max-ratio-error": 0.05, "curve-orders": [4]}
    }
}
JOINS = {"4-1": 672.9}
MEASURED = (join_ratio(4, 1, 0.9, 0.003),)
# STAND-INS FOR THE CURVE SAMPLES A STANDARD COLLECTS AND THE CURVES A RESPONSE HOLDS (DY-2717)
SAMPLES = ("order 4 samples",)
CURVES = {4: order_curve((667.5, 672.5), (1.0, 1.2), (0.0, 0.01))}


def _fake_extractor(captured: list[dict[str, Any]]) -> type:
    """A ``horne_extraction`` stand-in that records its arguments and reports the ratios a standard measures."""

    class FakeExtractor:
        slitEdgeOrders: list = []
        nearSlitEdgeOrders = ()
        # NO PER-ORDER TABLE ROW, MATCHING horne_extraction.ordersTableProduct (DY-2718)
        ordersTableProduct = None
        extractionNotes: list = []
        flatPassHandoff = None
        orderPixelTable = None
        traceFallback = False

        def __init__(self, **kwargs: Any) -> None:
            captured.append(kwargs)
            self.joinRatios = MEASURED if kwargs.get("measureOrderLevels") else ()
            self.curveSamples = SAMPLES if kwargs.get("measureOrderLevels") else ()

        def extract(self) -> tuple[Any, Any, Any, dict[str, float], str]:
            return "qc", "products", pd.DataFrame({"WAVE": [500.0]}), JOINS, "extraction.fits"

    return FakeExtractor


def _nod(log: Any, monkeypatch: pytest.MonkeyPatch, captured: list[dict[str, Any]]) -> Any:
    """Return a nod recipe whose Horne extraction is a stand-in."""
    recipe = bare_recipe(
        soxs_nod,
        log,
        recipeSettings={},
        recipeName="soxs-nod",
        flatPassHandoffs={},
        extractionNotes=(),
        slitEdgeSpill=False,
        twoDMap="map.fits",
        dispMap="disp.fits",
        settings=LEVEL_SETTINGS,
        scienceHeaders=[],
        sofName="SOF",
        startNightDate="2024-01-02",
        qc="qc",
        generateReponseCurve=False,
    )
    monkeypatch.setattr(import_module("soxspipe.commonutils"), "horne_extraction", _fake_extractor(captured))
    monkeypatch.setattr(recipe, "_extraction_read_noise", lambda frame: 3.0)
    monkeypatch.setattr(recipe, "_collect_extraction_notes", lambda *_: None)
    return recipe


def test_the_flat_fielded_extractions_of_a_nod_standard_measure_and_collect_the_join_ratios(
    log: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    captured: list[dict[str, Any]] = []
    recipe = _nod(log, monkeypatch, captured)
    recipe.generateReponseCurve = True
    frame = synthetic_ccd(seed=560, prepared=True)

    # ACT: THE A-B AND B-A FRAMES, THEN THE NOT-FLATTENED REPEAT OF THE A-B FRAME
    recipe._extract_difference(frame, frame, frame, "products", (1, "A"), False)
    recipe._extract_difference(frame, frame, frame, "products", (1, "B"), False)
    recipe._extract_difference(frame, frame, frame, "products", (1, "A"), True)

    # ASSERT
    assert [call["measureOrderLevels"] for call in captured] == [True, True, False]
    assert recipe.orderJoinRatios == MEASURED + MEASURED
    assert recipe.orderCurveSamples == SAMPLES + SAMPLES


def test_a_nod_science_extraction_applies_the_factors_of_its_response(
    log: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    captured: list[dict[str, Any]] = []
    recipe = _nod(log, monkeypatch, captured)
    recipe.orderLevelFactors = {4: 1 / 0.9}
    recipe.orderCurves = CURVES
    frame = synthetic_ccd(seed=561, prepared=True)

    # ACT
    recipe._extract_difference(frame, frame, frame, "products", (1, "A"), False)

    # ASSERT
    assert captured[0]["measureOrderLevels"] is False
    assert captured[0]["orderLevelFactors"] == {4: 1 / 0.9}
    assert captured[0]["orderCurves"] == CURVES
    assert recipe.orderJoinRatios == ()
    assert recipe.orderCurveSamples == ()


def _response_file(tmp_path: Path, log: Any) -> Path:
    path = tmp_path / "STD_RESP.fits"
    levels = levels_from_ratios([join_ratio(4, 1, 0.9, 0.003), join_ratio(1, 3, 1.0, math.nan, "noisy")], 3, log)
    fits.HDUList([fits.PrimaryHDU(), *order_levels_hdus(levels), order_curves_hdu(CURVES)]).writeto(path)
    return path


@pytest.mark.parametrize("recipeModule", ["soxspipe.recipes.soxs_nod", "soxspipe.recipes.soxs_offset"])
def test_the_nod_and_offset_recipes_read_the_factors_of_the_response_they_locate(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, recipeModule: str
) -> None:
    # ARRANGE
    from soxspipe.commonutils.order_join_levels import response_order_level_factors

    path = _response_file(tmp_path, log)

    # ACT
    factors = response_order_level_factors(str(path), LEVEL_SETTINGS, "VIS", log)

    # ASSERT: THE RECIPES CALL THIS HELPER WHERE THEY LOCATE THE RESPONSE
    assert factors == pytest.approx({4: 1 / 0.9, 1: 1.0, 3: 1.0})
    source = Path(import_module(recipeModule).__file__).read_text()
    assert "self._read_order_level_factors(responseFunctionPath, arm)" in source


def test_a_response_made_before_the_correction_leaves_every_order_at_one_with_a_warning(
    log: Any, tmp_path: Path
) -> None:
    # ARRANGE
    from soxspipe.commonutils.order_join_levels import response_order_level_factors

    path = tmp_path / "OLD_RESP.fits"
    fits.HDUList([fits.PrimaryHDU()]).writeto(path)

    # ACT
    factors = response_order_level_factors(str(path), LEVEL_SETTINGS, "VIS", log)

    # ASSERT
    assert factors is None
    assert any("no order level factors" in message for level, message in log.messages if level == "warning")


def test_the_stare_recipe_reads_the_factors_and_hands_them_to_the_science_extraction(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: A SCIENCE SOF WITH A RESPONSE THAT CARRIES ORDER LEVELS
    from tests.factories.stare_recipes import route

    responsePath = _response_file(tmp_path, log)
    recipe = stare_recipe(
        log,
        tmp_path,
        recipeSettings={"use_flat": False, "sky-subtraction": {"subtract_sky": False}},
        extraRoutes={route(PRO_CATG="RESP_TAB_VIS"): [str(responsePath)]},
        settingsOverrides=LEVEL_SETTINGS,
    )
    monkeypatch.setattr(
        import_module("soxspipe.commonutils.response_basis"), "require_response_product_basis", lambda path: None
    )

    # ACT
    *_, foundResponse = recipe._locate_calibration_tables(recipe.kw, "VIS")

    # ASSERT
    assert foundResponse == str(responsePath)
    assert recipe.orderLevelFactors == pytest.approx({4: 1 / 0.9, 1: 1.0, 3: 1.0})
    assert recipe.orderCurves == CURVES


def test_a_stare_standard_measures_the_levels_and_its_response_gets_the_ratios(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: A FLUX STANDARD WITH NO RESPONSE IN ITS SOF
    recipe = stare_recipe(log, tmp_path, recipeSettings={"use_flat": False, "sky-subtraction": {"subtract_sky": False}})
    captured = patch_stare(recipe, monkeypatch, tmp_path)
    recipe.generateReponseCurve = True
    recipe.subtractSky = False
    recipe.scienceHeaders = []
    extractors: list[dict[str, Any]] = []
    fake = _fake_extractor(extractors)
    monkeypatch.setattr(import_module("soxspipe.commonutils"), "horne_extraction", fake)
    responses: list[dict[str, Any]] = []

    class FakeResponse:
        def __init__(self, **kwargs: Any) -> None:
            responses.append(kwargs)

        def get(self) -> tuple[Any, Any, bool]:
            return recipe.qc, recipe.products, False

    monkeypatch.setattr(import_module("soxspipe.commonutils"), "response_function", FakeResponse)
    sequence = import_module("soxspipe.commonutils.sequence_airmass")
    monkeypatch.setattr(sequence, "mean_airmass", lambda *_: 1.2)
    monkeypatch.setattr(sequence, "one_frame_exposure_time", lambda *_: 60.0)
    monkeypatch.setattr(sequence, "require_equal_exposure_times", lambda *_: None)
    frame = synthetic_ccd(seed=562, prepared=True)

    # ACT
    recipe._reduce_object_frames([frame])

    # ASSERT: THE FLAT-FIELDED EXTRACTION MEASURES, THE NOT-FLATTENED ONE DOES NOT, AND THE RESPONSE GETS THE RATIOS
    assert [call.get("measureOrderLevels", False) for call in extractors] == [True, False]
    assert extractors[0]["orderLevelFactors"] is None
    assert extractors[0]["orderCurves"] is None
    assert responses[0]["orderJoinRatios"] == MEASURED
    assert responses[0]["orderCurveSamples"] == SAMPLES
    assert captured["extractor"] == []
    np.testing.assert_equal(len(responses), 1)


def test_the_response_of_a_nod_standard_gets_the_ratios_of_its_flat_fielded_pass_only(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: RATIOS LEFT BY AN EARLIER CYCLE, ONE FROM THE FLAT-FIELDED PASS, AND ONE FROM THE NOT-FLATTENED PASS,
    # WHICH MUST NOT REACH THE RESPONSE
    from tests.integration.test_rectified_2d_wiring import _counts, _extracting_nod, _stacked_pair_recipe

    recipe, _ = _extracting_nod(log, tmp_path, monkeypatch)
    _stacked_pair_recipe(recipe, monkeypatch, [_counts(), _counts()])
    recipe.generateReponseCurve = True
    recipe.orderJoinRatios = (join_ratio(9, 8, 2.0, 0.1),)
    recipe.orderCurveSamples = ("stale samples",)
    late = join_ratio(1, 3, 1.5, 0.01)

    def extract(notFlattened: bool = False, **_: Any) -> tuple[Any, Any, dict[str, float]]:
        recipe.orderJoinRatios = (*recipe.orderJoinRatios, late if notFlattened else MEASURED[0])
        recipe.orderCurveSamples = (*recipe.orderCurveSamples, "late samples" if notFlattened else SAMPLES[0])
        return pd.DataFrame(), False, JOINS

    responses: list[dict[str, Any]] = []

    class FakeResponse:
        def __init__(self, **kwargs: Any) -> None:
            responses.append(kwargs)

        def get(self) -> tuple[Any, Any, bool]:
            return "qc", "products", False

    monkeypatch.setattr(recipe, "process_single_ab_nodding_cycle", extract)
    # THE OBJECT-DETECTION QCS (DY-2727) ARE NOT UNDER TEST HERE
    monkeypatch.setattr(recipe, "_record_nod_object_detection", lambda *_: None)
    monkeypatch.setattr(import_module("soxspipe.commonutils"), "response_function", FakeResponse)
    sequence = import_module("soxspipe.commonutils.sequence_airmass")
    monkeypatch.setattr(sequence, "mean_airmass", lambda *_: 1.2)
    monkeypatch.setattr(sequence, "one_frame_exposure_time", lambda *_: 60.0)
    monkeypatch.setattr(sequence, "require_equal_exposure_times", lambda *_: None)
    recipe.products = "products"
    recipe.kw = lambda key: key
    recipe.settings = {}

    # ACT
    frame = SimpleNamespace(header={})
    recipe._reduce_stacked_ab_pair([frame], [frame], "order.fits", False)

    # ASSERT
    assert responses[0]["orderJoinRatios"] == MEASURED
    assert responses[0]["orderCurveSamples"] == SAMPLES
