"""The stare, nod and offset recipes keep the 2D spectrum of their stacked extraction and write it last (DY-2367).

The recipes are driven with their collaborators stubbed, as the other recipe characterization tests do. The 2D mixin
itself is tested in ``tests/unit/test_rectified_2d_output.py``, so here a spy stands in for it. These tests check what
each recipe hands to it: the frame it extracted, the joins, the stack-rejection map, and the order of the steps.
"""

from __future__ import annotations

from importlib import import_module
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import pandas as pd
import pytest

from soxspipe.recipes import soxs_nod, soxs_offset
from tests.factories import synthetic_ccd
from tests.integration.test_barycentric_final_spectrum import _calibrating_nod_recipe, _fake_calibrator, _order_spy
from tests.integration.test_soxs_offset_reduction_characterization import SINGLE_PAIR as SINGLE_PAIR_OFFSET
from tests.integration.test_soxs_offset_reduction_characterization import _offset_recipe
from tests.integration.test_soxs_offset_reduction_characterization import _patch as _patch_offset
from tests.integration.test_soxs_stare_reduction_characterization import _patch_stare, _stare_recipe

pytestmark = pytest.mark.integration

JOINS = {"10-11": 11}


def _spy_2d(recipe: Any, monkeypatch: pytest.MonkeyPatch, calls: list[str]) -> list[dict[str, Any]]:
    """Replace the mixin's rectify, merge and write steps with spies, and return the arguments of every rectify."""
    kept: list[dict[str, Any]] = []

    def rectify(extractor: Any, frame: Any, clippedFraction: Any = None, unsubtractedFrame: Any = None) -> str:
        calls.append("rectify_2d")
        kept.append({"frame": frame, "clippedFraction": clippedFraction, "unsubtractedFrame": unsubtractedFrame})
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
    return kept


def _stack_with_clip(seed: int, *positions: tuple[int, int]) -> Any:
    """Return a stack of 2 frames that carries a clip count of 1 at each of the positions."""
    frame = synthetic_ccd(seed=seed, prepared=True)
    frame.clippedCount = _clipped(*positions, shape=frame.data.shape)
    frame.contributingCount = np.full(frame.data.shape, 2, dtype=np.uint16)
    return frame


def _clipped(*positions: tuple[int, int], shape: tuple[int, int] = (6, 6)) -> np.ndarray:
    """Return a clip count of one frame removed at each of the positions."""
    count = np.zeros(shape, dtype=np.uint16)
    for row, column in positions:
        count[row, column] = 1
    return count


# STARE


def test_the_stare_recipe_rectifies_the_sky_subtracted_and_the_unsubtracted_frame_and_writes_after_the_shift(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipeSettings = {"use_flat": False, "sky-subtraction": {"subtract_sky": True}}
    recipe = _stare_recipe(log, tmp_path, recipeSettings=recipeSettings)
    detrended = synthetic_ccd(seed=520, prepared=True)
    skySubtracted = synthetic_ccd(seed=522, prepared=True)
    skySubtracted.mask = np.zeros(skySubtracted.data.shape, dtype=bool)
    skySubtracted.mask[1, 1] = True
    captured = _patch_stare(
        recipe,
        monkeypatch,
        tmp_path,
        detrended=detrended,
        skyResult=(synthetic_ccd(seed=521, prepared=True), skySubtracted, synthetic_ccd(seed=523, prepared=True)),
    )
    stack = _stack_with_clip(510, (2, 3))
    monkeypatch.setattr(recipe, "clip_and_stack", lambda **kwargs: stack)
    calls: list[str] = []
    kept = _spy_2d(recipe, monkeypatch, calls)
    monkeypatch.setattr(recipe, "_barycentre_science_spectrum", lambda *_, **__: calls.append("barycentre"))

    # ACT
    recipe.produce_product()

    # ASSERT: THE EXTRACTION IS RECTIFIED, AND THE FILE IS WRITTEN AFTER THE BARYCENTRIC SHIFT, FROM THE 1D JOINS
    assert len(kept) == 2
    assert kept[0]["frame"] is skySubtracted
    # ONE OF THE TWO FRAMES OF THE STACK WAS CLIPPED AT (2, 3)
    assert kept[0]["clippedFraction"][2, 3] == pytest.approx(0.5)
    assert kept[0]["clippedFraction"].sum() == pytest.approx(0.5)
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
    recipe = _stare_recipe(
        log, tmp_path, recipeSettings={"use_flat": False, "sky-subtraction": {"subtract_sky": False}}
    )
    _patch_stare(recipe, monkeypatch, tmp_path)
    kept = _spy_2d(recipe, monkeypatch, [])

    # ACT
    recipe.produce_product()

    # ASSERT
    assert kept[0]["unsubtractedFrame"] is kept[0]["frame"]
    assert kept[0]["clippedFraction"] is None


def test_the_stare_frames_of_a_run_that_extracts_each_frame_keep_no_2d_spectrum(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE _F<n> SPECTRUM OF ONE FRAME IS NOT THE FINAL ONE
    recipe = _stare_recipe(
        log, tmp_path, recipeSettings={"use_flat": False, "sky-subtraction": {"subtract_sky": False}}
    )
    _patch_stare(recipe, monkeypatch, tmp_path)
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
    recipe = _stare_recipe(log, tmp_path)
    recipe.detectorParams = {"extinction": "extinction.dat"}
    recipe.productDir = str(tmp_path)
    noted: list[Any] = []
    monkeypatch.setattr(recipe, "_note_rectified_calibration", noted.append)
    monkeypatch.setattr(recipe, "_merged_spectrum_header", lambda header=None: header)
    monkeypatch.setattr(import_module("soxspipe.recipes.soxs_stare"), "get_calibrations_path", lambda **_: "/cal")
    monkeypatch.setattr(import_module("soxspipe.commonutils"), "flux_calibration", _fake_calibrator(recipe, []))
    frame = synthetic_ccd(seed=530, prepared=True)
    frame.header["EXPTIME"] = 60.0
    monkeypatch.setattr(import_module("soxspipe.commonutils.sequence_airmass"), "mean_airmass", lambda *_: 1.2)
    monkeypatch.setattr(
        import_module("soxspipe.commonutils.sequence_airmass"), "require_equal_exposure_times", lambda *_: None
    )

    # ACT
    recipe._flux_calibrate_spectrum("RESP.fits", pd.DataFrame(), frame, [frame])

    # ASSERT: THE CALIBRATOR THAT RAN IS THE ONE THE MIXIN READS ITS FACTORS FROM
    assert len(noted) == 1
    assert type(noted[0]).__name__ == "FakeFluxCalibrator"


# NOD AND OFFSET


class _FakeExtractor:
    """A ``horne_extraction`` stand-in that extracts nothing and returns the order joins."""

    slitEdgeOrders: list = []
    extractionNotes: list = []
    flatPassHandoff = None

    def __init__(self, **kwargs: Any) -> None:
        self.kwargs = kwargs

    def extract(self) -> tuple[Any, Any, Any, dict[str, float], str]:
        return "qc", "products", pd.DataFrame({"WAVE": [500.0]}), JOINS, "extraction.fits"


def _extracting_nod(log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> tuple[Any, list[dict[str, Any]]]:
    """Return a nod recipe whose Horne extraction is a stand-in, with the keep step spied."""
    recipe = soxs_nod.__new__(soxs_nod)
    recipe.log = log
    recipe.recipeSettings = {}
    recipe.recipeName = "soxs-nod"
    recipe.flatPassHandoffs = {}
    recipe.extractionNotes = ()
    recipe.slitEdgeSpill = False
    recipe.twoDMap = "map.fits"
    recipe.dispMap = "disp.fits"
    recipe.settings = {}
    recipe.scienceHeaders = []
    recipe.sofName = "SOF"
    recipe.startNightDate = "2024-01-02"
    recipe.debug = False
    recipe.turnOffMP = True
    recipe.qc = "qc"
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
    frame, rejected = synthetic_ccd(seed=550, prepared=True), _clipped((1, 1))

    # ACT: THE A-B FRAME, THE B-A FRAME, THE NOT-FLATTENED REPEAT, AND AN EXTRACTION OUTSIDE ANY REQUEST
    with recipe._rectifying_extractions(rejected) as request:
        recipe._extract_difference(frame, frame, frame, "products", (1, "A"), False)
        recipe._extract_difference(frame, frame, frame, "products", (1, "B"), False)
        recipe._extract_difference(frame, frame, frame, "products", (1, "A"), True)
    recipe._extract_difference(frame, frame, frame, "products", (1, "A"), False)

    # ASSERT: ONE RECTIFICATION, WITH NO JOINS YET, AND THE REQUEST HOLDS ITS RESULT
    assert len(kept) == 1
    assert kept[0]["frame"] is frame
    assert kept[0]["clippedFraction"] is rejected
    assert request.extraction == "RECTIFIED"


def _stacked_pair_recipe(recipe: Any, monkeypatch: pytest.MonkeyPatch, counts: list[Any]) -> list[Any]:
    """Stub the stacking and the extraction of a stacked pair, and return what each extraction was asked for."""
    asked: list[Any] = []
    stacks = iter(counts)

    def stack(**_: Any) -> Any:
        frame = SimpleNamespace(header={}, data=np.zeros((6, 6)), mask=None)
        count = next(stacks)
        # A STACK OF 4 FRAMES CARRIES ITS COUNTS, AND A STACK OF ONE FRAME CARRIES NONE
        if count is not None:
            frame.clippedCount = count
            frame.contributingCount = np.full((6, 6), 4, dtype=np.uint16)
        return frame

    def extract(**_: Any) -> tuple[Any, Any, dict[str, float]]:
        asked.append(recipe._rectify_request)
        return pd.DataFrame(), False, JOINS

    recipe.recipeSettings = {"use_flat": False}
    recipe.generateReponseCurve = False
    monkeypatch.setattr(recipe, "clip_and_stack", stack)
    monkeypatch.setattr(recipe, "update_fits_keywords", lambda **_: None)
    monkeypatch.setattr(recipe, "process_single_ab_nodding_cycle", extract)
    monkeypatch.setattr(recipe, "_record_host_contamination", lambda *_: None)
    monkeypatch.setattr(recipe, "_leave_untraced_frames_out", lambda *_: None)
    monkeypatch.setattr(recipe, "stack_extractions", lambda *_, **__: (pd.DataFrame(), "spectrum.fits"))
    return asked


def test_the_nod_recipe_asks_for_the_2d_spectrum_of_the_pair_with_the_rejections_of_both_stacks(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE A STACK CLIPPED A FRAME AT (1, 1), THE B STACK AT (4, 2)
    recipe, _ = _extracting_nod(log, tmp_path, monkeypatch)
    asked = _stacked_pair_recipe(recipe, monkeypatch, [_clipped((1, 1)), _clipped((4, 2))])

    # ACT
    recipe._reduce_stacked_ab_pair([object()], [object()], "order.fits", False)

    # ASSERT: ONE REQUEST, OPEN DURING THE FLAT-FIELDED EXTRACTION AND CLOSED AFTER IT. THE FRACTION IS POOLED OVER THE
    # 8 FRAMES OF THE TWO STACKS: 1 OF 8 CLIPPED AT EACH OF THE TWO PIXELS
    assert len(asked) == 1
    fraction = asked[0].clippedFraction
    assert sorted(map(tuple, np.argwhere(fraction))) == [(1, 1), (4, 2)]
    assert fraction[1, 1] == pytest.approx(1 / 8)
    assert recipe._rectify_request is None


def test_a_nod_pair_that_is_shifted_and_added_asks_with_the_clipped_fraction_averaged_with_its_shifted_copy(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, _ = _extracting_nod(log, tmp_path, monkeypatch)
    asked = _stacked_pair_recipe(recipe, monkeypatch, [_clipped((1, 1)), None])
    plan = SimpleNamespace(orderShifts={1: 0.4}, mapImages="map images")
    combined = np.ones((6, 6), dtype=np.float32)
    received: list[Any] = []

    def combine(rejected: Any, orderShifts: Any, mapImages: Any) -> np.ndarray:
        received.append((rejected, orderShifts, mapImages))
        return combined

    monkeypatch.setattr(import_module("soxspipe.recipes.soxs_nod"), "combine_shifted_fractions", combine)

    # ACT
    recipe._reduce_stacked_ab_pair([object()], [object()], "order.fits", False, shiftAndAdd=plan)

    # ASSERT
    assert asked[0].clippedFraction is combined
    # THE A STACK CLIPPED 1 OF 4 FRAMES AT (1, 1) AND THE B SIDE IS ONE UNCLIPPED FRAME: 1 OF 5
    assert received[0][0][1, 1] == pytest.approx(1 / 5)
    assert received[0][1:] == ({1: 0.4}, "map images")


def test_the_nod_2d_merges_at_the_joins_the_1d_stack_uses_not_those_of_the_a_b_extraction(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE A-B EXTRACTION KEEPS ITS ORDERS ON THE REQUEST, AND THE PASS RETURNS THE JOINS OF THE B-A EXTRACTION
    recipe, kept = _extracting_nod(log, tmp_path, monkeypatch)
    _stacked_pair_recipe(recipe, monkeypatch, [None, None])
    finalJoins = {"10-11": 99}
    stacked: list[Any] = []

    def extract(**_: Any) -> tuple[Any, Any, dict[str, float]]:
        recipe._rectify_request.extraction = "A-B ORDERS"
        return pd.DataFrame(), False, finalJoins

    def stack_extractions(*_: Any, **kwargs: Any) -> tuple[Any, str]:
        stacked.append(kwargs["orderJoins"])
        return pd.DataFrame(), "spectrum.fits"

    monkeypatch.setattr(recipe, "process_single_ab_nodding_cycle", extract)
    monkeypatch.setattr(recipe, "stack_extractions", stack_extractions)

    # ACT
    recipe._reduce_stacked_ab_pair([object()], [object()], "order.fits", False)

    # ASSERT: THE 2D MERGE GETS EXACTLY THE JOINS THE 1D STACK GOT
    merge = next(call for call in kept if "extractions" in call)
    assert merge == {"extractions": ["A-B ORDERS"], "orderJoins": finalJoins}
    assert stacked == [finalJoins]
    assert recipe.rectifiedMerged == "MERGED"


def test_a_nod_pair_with_no_rejections_asks_with_no_map(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: TWO STACKS OF A SINGLE FRAME EACH HAVE NO CLIP COUNT
    recipe, _ = _extracting_nod(log, tmp_path, monkeypatch)
    asked = _stacked_pair_recipe(recipe, monkeypatch, [None, None])

    # ACT
    recipe._reduce_stacked_ab_pair([object()], [object()], "order.fits", False)

    # ASSERT
    assert asked[0].clippedFraction is None


def test_the_offset_recipe_asks_for_the_2d_spectrum_of_the_on_off_frame_with_the_rejections_of_both_stacks(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, _ = _extracting_nod(log, tmp_path, monkeypatch)
    recipe.__class__ = soxs_offset
    asked = _stacked_pair_recipe(recipe, monkeypatch, [_clipped((0, 5)), _clipped((3, 3))])

    # ACT
    recipe._reduce_stacked_offset_pair([object()], [object()], "order.fits", False)

    # ASSERT
    assert sorted(map(tuple, np.argwhere(asked[0].clippedFraction))) == [(0, 5), (3, 3)]
    assert recipe._rectify_request is None


def test_the_nod_recipe_writes_the_2d_spectrum_after_the_shift_and_the_ascii_file(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, calls = _calibrating_nod_recipe(log, tmp_path, monkeypatch)
    _order_spy(recipe, monkeypatch, calls)
    monkeypatch.setattr(recipe, "_write_rectified_2d_products", lambda merged: calls.append("write_2d"))

    # ACT
    recipe.produce_product()

    # ASSERT
    assert calls[calls.index("calibrate") + 1 : calls.index("calibrate") + 4] == ["barycentre", "ascii", "write_2d"]


def test_the_offset_recipe_writes_the_2d_spectrum_after_the_shift_and_the_ascii_file(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, _ = _offset_recipe(log, tmp_path, SINGLE_PAIR_OFFSET)
    calls, _ = _patch_offset(recipe, monkeypatch, tmp_path)
    _order_spy(recipe, monkeypatch, calls)
    monkeypatch.setattr(recipe, "_write_rectified_2d_products", lambda merged: calls.append("write_2d"))

    # ACT
    recipe.produce_product()

    # ASSERT
    assert calls.index("barycentre") < calls.index("ascii") < calls.index("write_2d")


def test_the_nod_and_offset_flux_calibrations_hand_their_factors_to_the_2d_spectrum(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    noted: list[Any] = []
    for recipeClass, method, moduleName in [
        (soxs_nod, "_flux_calibrate_nod_stack", "soxspipe.recipes.soxs_nod"),
        (soxs_offset, "_flux_calibrate_stack", "soxspipe.recipes.soxs_offset"),
    ]:
        recipe = recipeClass.__new__(recipeClass)
        recipe.log = log
        recipe.settings = {}
        recipe.arm = "VIS"
        recipe.detectorParams = {"extinction": "extinction.dat"}
        recipe.kw = lambda keyword: keyword
        recipe.products = pd.DataFrame()
        recipe.sofName = "SOF"
        recipe.startNightDate = "2024-01-02"
        recipe.recipeName = "soxs-nod"
        recipe.debug = False
        recipe.qc = None
        monkeypatch.setattr(recipe, "_merged_spectrum_header", lambda header=None: None)
        monkeypatch.setattr(recipe, "_note_rectified_calibration", noted.append)
        monkeypatch.setattr(import_module(moduleName), "get_calibrations_path", lambda **_: "/cal")
        monkeypatch.setattr(
            import_module("soxspipe.commonutils.flux_calibration"), "flux_calibration", _fake_calibrator(recipe, [])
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

    # ASSERT
    assert [type(calibrator).__name__ for calibrator in noted] == ["FakeFluxCalibrator", "FakeFluxCalibrator"]
