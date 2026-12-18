"""The stare, nod and offset recipes keep the 2D spectrum of their stacked extraction and write it last (DY-2367).

The recipes are driven with their collaborators stubbed, as the other recipe characterization tests do. The 2D mixin
itself is tested in ``tests/unit/test_rectified_2d_output.py``, so here a spy stands in for it. These tests check what
each recipe hands to it: the frame it extracted, the joins, the stack counts, and the order of the steps.
"""

from __future__ import annotations

from dataclasses import replace
from importlib import import_module
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.stack_counts import CountedStack, StackCounts
from soxspipe.recipes import soxs_nod, soxs_offset
from tests.factories import synthetic_ccd
from tests.factories.bare_recipes import bare_recipe
from tests.factories.flux_calibration import fake_flux_calibrator
from tests.factories.science_flow import nod_flow_recipe, offset_flow_recipe, order_spy
from tests.factories.stare_recipes import patch_stare, stare_recipe

pytestmark = pytest.mark.integration

JOINS = {"10-11": 11}


def _spy_2d(recipe: Any, monkeypatch: pytest.MonkeyPatch, calls: list[str]) -> list[dict[str, Any]]:
    """Replace the mixin's rectify, merge and write steps with spies, and return the arguments of every rectify."""
    kept: list[dict[str, Any]] = []

    def rectify(
        extractor: Any, frame: Any, stackCounts: Any = None, unsubtractedFrame: Any = None, detectedFraction: Any = None
    ) -> str:
        calls.append("rectify_2d")
        kept.append({"frame": frame, "stackCounts": stackCounts, "unsubtractedFrame": unsubtractedFrame})
        return "RECTIFIED"

    def merge(extractions: Any, orderJoins: Any) -> str:
        calls.append("merge_2d")
        kept.append({"extractions": list(extractions), "orderJoins": orderJoins})
        return "MERGED"

    def write(merged: Any) -> None:
        calls.append(f"write_2d:{merged}")

    monkeypatch.setattr(recipe, "_rectify_extraction", rectify)
    monkeypatch.setattr(recipe, "_merge_rectified", merge)
    monkeypatch.setattr(recipe, "_write_rectified_2d_products", write)
    monkeypatch.setattr(recipe, "_report_unwritten_2d", lambda **_: None)
    return kept


def _counts(*positions: tuple[int, int], frames: int = 2, shape: tuple[int, int] = (6, 6)) -> StackCounts:
    """Return the counts of a stack of ``frames`` frames that clipped one frame at each of the positions."""
    clipped = np.zeros(shape, dtype=np.uint16)
    for row, column in positions:
        clipped[row, column] = 1
    return StackCounts(clipped, np.full(shape, frames, dtype=np.uint16))


def _counted_stack(seed: int, *positions: tuple[int, int]) -> CountedStack:
    """Return a stack of 2 frames that carries a clip count of 1 at each of the positions."""
    frame = synthetic_ccd(seed=seed, prepared=True)
    return CountedStack(frame, _counts(*positions, shape=frame.data.shape))


# STARE


def test_the_stare_recipe_rectifies_the_sky_subtracted_and_the_unsubtracted_frame_and_writes_after_the_shift(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipeSettings = {"use_flat": False, "sky-subtraction": {"subtract_sky": True}}
    recipe = stare_recipe(log, tmp_path, recipeSettings=recipeSettings)
    detrended = synthetic_ccd(seed=520, prepared=True)
    skySubtracted = synthetic_ccd(seed=522, prepared=True)
    skySubtracted.mask = np.zeros(skySubtracted.data.shape, dtype=bool)
    skySubtracted.mask[1, 1] = True
    captured = patch_stare(
        recipe,
        monkeypatch,
        tmp_path,
        detrended=detrended,
        skyResult=(synthetic_ccd(seed=521, prepared=True), skySubtracted, synthetic_ccd(seed=523, prepared=True)),
    )
    stack = _counted_stack(510, (2, 3))
    monkeypatch.setattr(recipe, "clip_and_stack_with_counts", lambda **kwargs: stack)
    calls: list[str] = []
    kept = _spy_2d(recipe, monkeypatch, calls)
    monkeypatch.setattr(recipe, "_barycentre_science_spectrum", lambda *_, **__: calls.append("barycentre"))

    # ACT
    recipe.produce_product()

    # ASSERT: THE EXTRACTION IS RECTIFIED, AND THE FILE IS WRITTEN AFTER THE BARYCENTRIC SHIFT, FROM THE 1D JOINS
    assert len(kept) == 2
    assert kept[0]["frame"] is skySubtracted
    # ONE OF THE TWO FRAMES OF THE STACK WAS CLIPPED AT (2, 3), AND THE COUNTS ARE THE STACK'S OWN
    assert kept[0]["stackCounts"] is stack.counts
    assert kept[1] == {"extractions": ["RECTIFIED"], "orderJoins": JOINS}
    assert calls == ["rectify_2d", "barycentre", "merge_2d", "write_2d:MERGED"]
    # THE FRAME BEFORE SKY SUBTRACTION HOLDS THE DETRENDED DATA, FLAGGED AS THE SKY-SUBTRACTED FRAME IS
    unsubtracted = kept[0]["unsubtractedFrame"]
    assert unsubtracted.data is detrended.data
    assert unsubtracted.mask[1, 1]
    assert captured["extractor"]


def test_the_stare_recipe_with_no_sky_model_writes_the_frame_before_sky_subtraction_from_the_same_frame(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: NO SKY WAS SUBTRACTED, SO THE EXTRACTED FRAME IS THE FRAME BEFORE SKY SUBTRACTION, AND THE SOF MAP
    # PREDICTS BOTH FILES
    recipe = stare_recipe(log, tmp_path, recipeSettings={"use_flat": False, "sky-subtraction": {"subtract_sky": False}})
    patch_stare(recipe, monkeypatch, tmp_path)
    kept = _spy_2d(recipe, monkeypatch, [])

    # ACT
    recipe.produce_product()

    # ASSERT
    assert kept[0]["unsubtractedFrame"] is kept[0]["frame"]
    assert kept[0]["stackCounts"].clipped.sum() == 0


def test_the_stare_frames_of_a_run_that_extracts_each_frame_keep_no_2d_spectrum(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE _F<n> SPECTRUM OF ONE FRAME IS NOT THE FINAL ONE
    recipe = stare_recipe(log, tmp_path, recipeSettings={"use_flat": False, "sky-subtraction": {"subtract_sky": False}})
    patch_stare(recipe, monkeypatch, tmp_path)
    kept = _spy_2d(recipe, monkeypatch, [])
    recipe.subtractSky = False
    recipe.scienceHeaders = []
    frames = [synthetic_ccd(seed=540, prepared=True)]

    # ACT
    recipe._reduce_object_frames(frames, rawFrames=["frame.fits"], isFinal=False)

    # ASSERT: NOTHING WAS RECTIFIED, SO THE MERGE GETS NO EXTRACTION
    assert [call for call in kept if "frame" in call] == []
    assert [call["extractions"] for call in kept if "extractions" in call] == [[]]


def test_the_stare_flux_calibration_hands_its_factors_to_the_2d_spectrum(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe = stare_recipe(log, tmp_path)
    recipe.detectorParams = {"extinction": "extinction.dat"}
    recipe.productDir = str(tmp_path)
    monkeypatch.setattr(recipe, "_merged_spectrum_header", lambda header=None: header)
    monkeypatch.setattr(import_module("soxspipe.recipes.soxs_stare"), "get_calibrations_path", lambda **_: "/cal")
    monkeypatch.setattr(import_module("soxspipe.commonutils"), "flux_calibration", fake_flux_calibrator(recipe, []))
    frame = synthetic_ccd(seed=530, prepared=True)
    frame.header["EXPTIME"] = 60.0
    monkeypatch.setattr(import_module("soxspipe.commonutils.sequence_airmass"), "mean_airmass", lambda *_: 1.2)
    monkeypatch.setattr(
        import_module("soxspipe.commonutils.sequence_airmass"), "require_equal_exposure_times", lambda *_: None
    )

    # ACT
    recipe._flux_calibrate_spectrum("RESP.fits", pd.DataFrame(), frame, [frame])

    # ASSERT: THE CALIBRATOR THAT RAN IS THE ONE THE MIXIN READS ITS FACTORS FROM
    assert type(recipe.rectifiedCalibrator).__name__ == "FakeFluxCalibrator"


# NOD AND OFFSET


class _FakeExtractor:
    """A ``horne_extraction`` stand-in that extracts nothing and returns the order joins."""

    slitEdgeOrders: list = []
    extractionNotes: list = []
    flatPassHandoff = None
    # NO ORDER-LEVEL JOIN RATIOS MEASURED, MATCHING horne_extraction.joinRatios (DY-2485)
    joinRatios = ()
    curveSamples = ()
    # NO ORDER WITHIN THE SLIT-END MARGIN, MATCHING horne_extraction.nearSlitEdgeOrders (DY-2509)
    nearSlitEdgeOrders = ()
    # NO PER-ORDER TABLE ROW, MATCHING horne_extraction.ordersTableProduct (DY-2718)
    ordersTableProduct = None
    detectedFraction = 0.9

    def __init__(self, **kwargs: Any) -> None:
        self.kwargs = kwargs

    def extract(self) -> tuple[Any, Any, Any, dict[str, float], str]:
        return pd.DataFrame(), "products", pd.DataFrame({"WAVE": [500.0]}), JOINS, "extraction.fits"


def _extracting_nod(log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> tuple[Any, list[dict[str, Any]]]:
    """Return a nod recipe whose Horne extraction is a stand-in, with the keep step spied."""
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
        settings={},
        scienceHeaders=[],
        sofName="SOF",
        startNightDate="2024-01-02",
        qc=pd.DataFrame(),
    )
    monkeypatch.setattr(import_module("soxspipe.commonutils"), "horne_extraction", _FakeExtractor)
    monkeypatch.setattr(recipe, "_extraction_read_noise", lambda frame: 3.0)
    monkeypatch.setattr(recipe, "_collect_extraction_notes", lambda *_: None)
    kept = _spy_2d(recipe, monkeypatch, [])
    return recipe, kept


def test_only_the_flat_fielded_a_extraction_inside_a_request_is_kept(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, kept = _extracting_nod(log, tmp_path, monkeypatch)
    frame, counts = synthetic_ccd(seed=550, prepared=True), _counts((1, 1), shape=(6, 6))

    # ACT: THE A-B FRAME, THE B-A FRAME, THE NOT-FLATTENED REPEAT, AND AN EXTRACTION OUTSIDE ANY REQUEST
    with recipe._rectifying_extractions(counts) as keptExtractions:
        recipe._extract_difference(frame, frame, frame, "products", (1, "A"), False)
        recipe._extract_difference(frame, frame, frame, "products", (1, "B"), False)
        recipe._extract_difference(frame, frame, frame, "products", (1, "A"), True)
    recipe._extract_difference(frame, frame, frame, "products", (1, "A"), False)

    # ASSERT: ONE RECTIFICATION, WITH NO JOINS YET, AND THE REQUEST HOLDS ITS RESULT
    assert len(kept) == 1
    assert kept[0]["frame"] is frame
    assert kept[0]["stackCounts"] is counts
    assert keptExtractions() == ("RECTIFIED",)


def _stacked_pair_recipe(recipe: Any, monkeypatch: pytest.MonkeyPatch, counts: list[StackCounts]) -> list[Any]:
    """Stub the stacking and the extraction of a stacked pair, and return the request each extraction found open."""
    asked: list[Any] = []
    stacks = iter(counts)

    def stack(**_: Any) -> CountedStack:
        frame = SimpleNamespace(header={}, data=np.zeros((6, 6)), mask=None)
        return CountedStack(frame, next(stacks))

    def extract(**_: Any) -> tuple[Any, Any, dict[str, float]]:
        asked.append(recipe._rectify_request)
        return pd.DataFrame(), False, JOINS

    recipe.recipeSettings = {"use_flat": False}
    recipe.generateReponseCurve = False
    monkeypatch.setattr(recipe, "clip_and_stack_with_counts", stack)
    monkeypatch.setattr(recipe, "update_fits_keywords", lambda **_: None)
    monkeypatch.setattr(recipe, "process_single_ab_nodding_cycle", extract)
    # THE OBJECT-DETECTION QCS (DY-2727) ARE NOT UNDER TEST HERE
    monkeypatch.setattr(recipe, "_record_nod_object_detection", lambda *_: None)
    monkeypatch.setattr(recipe, "_record_host_contamination", lambda *_: None)
    monkeypatch.setattr(recipe, "_leave_untraced_frames_out", lambda *_: None)
    monkeypatch.setattr(recipe, "stack_extractions", lambda *_, **__: (pd.DataFrame(), "spectrum.fits"))
    return asked


def test_the_nod_recipe_asks_for_the_2d_spectrum_of_the_pair_with_the_counts_of_both_stacks(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE A STACK CLIPPED A FRAME AT (1, 1), THE B STACK AT (4, 2). EACH HAS 4 FRAMES
    recipe, _ = _extracting_nod(log, tmp_path, monkeypatch)
    asked = _stacked_pair_recipe(recipe, monkeypatch, [_counts((1, 1), frames=4), _counts((4, 2), frames=4)])

    # ACT
    recipe._reduce_stacked_ab_pair([object()], [object()], "order.fits", False)

    # ASSERT: ONE REQUEST, OPEN DURING THE FLAT-FIELDED EXTRACTION AND CLOSED AFTER IT. THE COUNTS ARE POOLED OVER THE
    # 8 FRAMES OF THE TWO STACKS: 1 OF 8 CLIPPED AT EACH OF THE TWO PIXELS
    assert len(asked) == 1
    counts = asked[0].stackCounts
    assert sorted(map(tuple, np.argwhere(counts.clipped))) == [(1, 1), (4, 2)]
    assert counts.clipped[1, 1] / counts.contributing[1, 1] == pytest.approx(1 / 8)
    assert recipe._rectify_request is None


def test_a_nod_pair_that_is_shifted_and_added_asks_with_its_counts_combined_with_those_of_its_shifted_copy(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, _ = _extracting_nod(log, tmp_path, monkeypatch)
    asked = _stacked_pair_recipe(recipe, monkeypatch, [_counts((1, 1), frames=4), _counts(frames=1)])
    plan = SimpleNamespace(orderShifts={1: 0.4}, mapImages="map images")
    combined = _counts(frames=9)
    received: list[Any] = []

    def combine(counts: Any, orderShifts: Any, mapImages: Any) -> StackCounts:
        received.append((counts, orderShifts, mapImages))
        return combined

    monkeypatch.setattr(import_module("soxspipe.recipes.soxs_nod"), "combine_shifted_counts", combine)

    # ACT
    recipe._reduce_stacked_ab_pair([object()], [object()], "order.fits", False, shiftAndAdd=plan)

    # ASSERT
    assert asked[0].stackCounts is combined
    # THE A STACK CLIPPED 1 OF 4 FRAMES AT (1, 1) AND THE B SIDE IS ONE UNCLIPPED FRAME: 1 OF 5
    pooled = received[0][0]
    assert pooled.clipped[1, 1] == 1
    assert pooled.contributing[1, 1] == 5
    assert received[0][1:] == ({1: 0.4}, "map images")


def test_the_nod_2d_merges_at_the_joins_the_1d_stack_uses_and_hands_the_merge_back_with_the_spectrum(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE A-B EXTRACTION KEEPS ITS ORDERS ON THE REQUEST, AND THE PASS RETURNS THE JOINS OF THE B-A EXTRACTION
    recipe, kept = _extracting_nod(log, tmp_path, monkeypatch)
    _stacked_pair_recipe(recipe, monkeypatch, [_counts(), _counts()])
    finalJoins = {"10-11": 99}
    stacked: list[Any] = []

    def extract(**_: Any) -> tuple[Any, Any, dict[str, float]]:
        recipe._rectify_request = replace(recipe._rectify_request, extraction="A-B ORDERS")
        return pd.DataFrame(), False, finalJoins

    def stack_extractions(*_: Any, **kwargs: Any) -> tuple[Any, str]:
        stacked.append(kwargs["orderJoins"])
        return pd.DataFrame(), "spectrum.fits"

    monkeypatch.setattr(recipe, "process_single_ab_nodding_cycle", extract)
    # THE OBJECT-DETECTION QCS (DY-2727) ARE NOT UNDER TEST HERE
    monkeypatch.setattr(recipe, "_record_nod_object_detection", lambda *_: None)
    monkeypatch.setattr(recipe, "stack_extractions", stack_extractions)

    # ACT
    rectified = recipe._reduce_stacked_ab_pair([object()], [object()], "order.fits", False).rectified

    # ASSERT: THE 2D MERGE GETS EXACTLY THE JOINS THE 1D STACK GOT, AND THE MERGE COMES BACK AS A VALUE
    merge = next(call for call in kept if "extractions" in call)
    assert merge == {"extractions": ["A-B ORDERS"], "orderJoins": finalJoins}
    assert stacked == [finalJoins]
    assert rectified == "MERGED"
    assert not hasattr(recipe, "rectifiedMerged")


def test_a_nod_pair_of_single_frames_asks_with_counts_that_flag_nothing(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: A STACK OF ONE FRAME CLIPPED NOTHING
    recipe, _ = _extracting_nod(log, tmp_path, monkeypatch)
    asked = _stacked_pair_recipe(recipe, monkeypatch, [_counts(frames=1), _counts(frames=1)])

    # ACT
    recipe._reduce_stacked_ab_pair([object()], [object()], "order.fits", False)

    # ASSERT
    assert asked[0].stackCounts.clipped.sum() == 0


def test_the_offset_recipe_asks_for_the_2d_spectrum_of_the_on_off_frame_with_the_counts_of_both_stacks(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, _ = _extracting_nod(log, tmp_path, monkeypatch)
    recipe.__class__ = soxs_offset
    asked = _stacked_pair_recipe(recipe, monkeypatch, [_counts((0, 5)), _counts((3, 3))])

    # ACT
    rectified = recipe._reduce_stacked_offset_pair([object()], [object()], "order.fits", False).rectified

    # ASSERT: THE MERGE COMES BACK WITH THE SPECTRUM, NOT THROUGH THE RECIPE
    assert sorted(map(tuple, np.argwhere(asked[0].stackCounts.clipped))) == [(0, 5), (3, 3)]
    assert recipe._rectify_request is None
    assert rectified == "MERGED"


def test_the_nod_recipe_writes_the_merge_of_its_stacked_pass_after_the_shift_and_the_ascii_file(
    log: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE STACKED PASS HANDS BACK ITS MERGED 2D COUNTS WITH THE SPECTRUM
    calls: list[str] = []
    recipe = nod_flow_recipe(log, monkeypatch, "MERGED")
    order_spy(recipe, monkeypatch, calls)
    monkeypatch.setattr(recipe, "_write_rectified_2d_products", lambda merged: calls.append(f"write_2d:{merged}"))

    # ACT
    recipe.produce_product()

    # ASSERT
    assert calls == ["barycentre", "ascii", "write_2d:MERGED"]


def test_the_offset_recipe_writes_the_merge_of_its_stacked_pass_after_the_shift_and_the_ascii_file(
    log: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    calls: list[str] = []
    recipe = offset_flow_recipe(log, monkeypatch, "MERGED")
    order_spy(recipe, monkeypatch, calls)
    monkeypatch.setattr(recipe, "_write_rectified_2d_products", lambda merged: calls.append(f"write_2d:{merged}"))

    # ACT
    recipe.produce_product()

    # ASSERT
    assert calls == ["barycentre", "ascii", "write_2d:MERGED"]


def test_a_nod_run_with_no_stack_writes_no_2d_spectrum(log: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE: THE RUN EXTRACTS EACH CYCLE ON ITS OWN, WHICH HAS NO STACKED PAIR AND SO NO MERGED COUNTS
    calls: list[str] = []
    recipe = nod_flow_recipe(log, monkeypatch, "MERGED")
    monkeypatch.setattr(recipe, "_should_align_and_stack", lambda: False)
    monkeypatch.setattr(recipe, "_reduce_each_nodding_cycle", lambda *args, **kwargs: ("STACK", JOINS))
    monkeypatch.setattr(recipe, "_write_rectified_2d_products", lambda merged: calls.append(f"write_2d:{merged}"))

    # ACT
    recipe.produce_product()

    # ASSERT
    assert calls == ["write_2d:None"]


def test_the_nod_and_offset_flux_calibrations_hand_their_factors_to_the_2d_spectrum(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    calibrators: list[Any] = []
    for recipeClass, method, moduleName in [
        (soxs_nod, "_flux_calibrate_nod_stack", "soxspipe.recipes.soxs_nod"),
        (soxs_offset, "_flux_calibrate_stack", "soxspipe.recipes.soxs_offset"),
    ]:
        recipe = bare_recipe(
            recipeClass,
            log,
            settings={},
            arm="VIS",
            detectorParams={"extinction": "extinction.dat"},
            kw=lambda keyword: keyword,
            products=pd.DataFrame(),
            sofName="SOF",
            startNightDate="2024-01-02",
            recipeName="soxs-nod",
            qc=None,
        )
        monkeypatch.setattr(recipe, "_merged_spectrum_header", lambda header=None: None)
        monkeypatch.setattr(import_module(moduleName), "get_calibrations_path", lambda **_: "/cal")
        monkeypatch.setattr(
            import_module("soxspipe.commonutils.flux_calibration"), "flux_calibration", fake_flux_calibrator(recipe, [])
        )
        sequence = import_module("soxspipe.commonutils.sequence_airmass")
        monkeypatch.setattr(sequence, "mean_airmass", lambda *_: 1.2)
        monkeypatch.setattr(sequence, "require_equal_exposure_times", lambda *_: None)
        recipe.productDir = str(tmp_path)
        recipe.filenameTemplate = "SOF.fits"
        frame = SimpleNamespace(header={"EXPTIME": 60.0})

        # ACT
        if recipeClass is soxs_nod:
            getattr(recipe, method)("RESP.fits", pd.DataFrame(), [frame], [frame])
        else:
            getattr(recipe, method)("RESP.fits", pd.DataFrame(), [frame])
        calibrators.append(recipe.rectifiedCalibrator)

    # ASSERT
    assert [type(calibrator).__name__ for calibrator in calibrators] == ["FakeFluxCalibrator", "FakeFluxCalibrator"]
