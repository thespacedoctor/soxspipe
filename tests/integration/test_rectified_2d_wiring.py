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
    """Replace the mixin's keep and write steps with spies, and return the arguments of every keep."""
    kept: list[dict[str, Any]] = []

    def keep(extractor: Any, frame: Any, orderJoins: Any, stackRejected: Any = None, unsubtractedFrame: Any = None):
        calls.append("keep_2d")
        kept.append(
            {
                "frame": frame,
                "orderJoins": orderJoins,
                "stackRejected": stackRejected,
                "unsubtractedFrame": unsubtractedFrame,
            }
        )

    monkeypatch.setattr(recipe, "_stash_rectified_2d", keep)
    monkeypatch.setattr(recipe, "_write_rectified_2d_products", lambda: calls.append("write_2d"))
    return kept


def _clipped(*positions: tuple[int, int], shape: tuple[int, int] = (6, 6)) -> np.ndarray:
    """Return a clip count of one frame removed at each of the positions."""
    count = np.zeros(shape, dtype=np.uint8)
    for row, column in positions:
        count[row, column] = 1
    return count


# STARE


def test_the_stare_recipe_keeps_the_sky_subtracted_and_the_unsubtracted_frame_and_writes_after_the_shift(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipeSettings = {"use_flat": False, "sky-subtraction": {"subtract_sky": True}}
    recipe = _stare_recipe(log, tmp_path, recipeSettings=recipeSettings)
    detrended = synthetic_ccd(seed=520, prepared=True)
    skySubtracted = synthetic_ccd(seed=522, prepared=True)
    _patch_stare(
        recipe,
        monkeypatch,
        tmp_path,
        detrended=detrended,
        skyResult=(synthetic_ccd(seed=521, prepared=True), skySubtracted, synthetic_ccd(seed=523, prepared=True)),
    )
    calls: list[str] = []
    kept = _spy_2d(recipe, monkeypatch, calls)
    monkeypatch.setattr(recipe, "_barycentre_science_spectrum", lambda *_, **__: calls.append("barycentre"))
    recipe.stackClippedCount = _clipped((2, 3))

    # ACT
    recipe.produce_product()

    # ASSERT: THE EXTRACTION FEEDS THE KEEP, AND THE FILE IS WRITTEN AFTER THE BARYCENTRIC SHIFT
    assert len(kept) == 1
    assert kept[0]["frame"] is skySubtracted
    assert kept[0]["unsubtractedFrame"] is detrended
    assert kept[0]["orderJoins"] == JOINS
    assert kept[0]["stackRejected"].tolist() == _clipped((2, 3)).astype(bool).tolist()
    assert calls == ["keep_2d", "barycentre", "write_2d"]


def test_the_stare_recipe_with_no_sky_model_keeps_one_frame_only(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: NO SKY WAS SUBTRACTED, SO THE FRAME BEFORE SKY SUBTRACTION WOULD BE THE SAME FRAME
    recipe = _stare_recipe(
        log, tmp_path, recipeSettings={"use_flat": False, "sky-subtraction": {"subtract_sky": False}}
    )
    _patch_stare(recipe, monkeypatch, tmp_path)
    kept = _spy_2d(recipe, monkeypatch, [])

    # ACT
    recipe.produce_product()

    # ASSERT
    assert len(kept) == 1
    assert kept[0]["unsubtractedFrame"] is None
    assert kept[0]["stackRejected"] is None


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

    # ASSERT
    assert kept == []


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
    with recipe._rectifying_extractions(rejected):
        recipe._extract_difference(frame, frame, frame, "products", (1, "A"), False)
        recipe._extract_difference(frame, frame, frame, "products", (1, "B"), False)
        recipe._extract_difference(frame, frame, frame, "products", (1, "A"), True)
    recipe._extract_difference(frame, frame, frame, "products", (1, "A"), False)

    # ASSERT
    assert len(kept) == 1
    assert kept[0]["frame"] is frame
    assert kept[0]["orderJoins"] == JOINS
    assert kept[0]["stackRejected"] is rejected


def _stacked_pair_recipe(recipe: Any, monkeypatch: pytest.MonkeyPatch, counts: list[Any]) -> list[Any]:
    """Stub the stacking and the extraction of a stacked pair, and return what each extraction was asked for."""
    asked: list[Any] = []
    stacks = iter(counts)

    def stack(**_: Any) -> Any:
        recipe.stackClippedCount = next(stacks)
        return SimpleNamespace(header={})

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

    # ASSERT: ONE REQUEST, OPEN DURING THE FLAT-FIELDED EXTRACTION AND CLOSED AFTER IT
    assert len(asked) == 1
    assert sorted(map(tuple, np.argwhere(asked[0].stackRejected))) == [(1, 1), (4, 2)]
    assert recipe._rectify_request is None


def test_a_nod_pair_that_is_shifted_and_added_asks_with_the_rejections_shifted_too(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, _ = _extracting_nod(log, tmp_path, monkeypatch)
    asked = _stacked_pair_recipe(recipe, monkeypatch, [_clipped((1, 1)), None])
    plan = SimpleNamespace(orderShifts={1: 0.4}, mapImages="map images")
    combined = np.ones((6, 6), dtype=bool)
    received: list[Any] = []

    def combine(rejected: Any, orderShifts: Any, mapImages: Any) -> np.ndarray:
        received.append((rejected, orderShifts, mapImages))
        return combined

    monkeypatch.setattr(import_module("soxspipe.recipes.soxs_nod"), "combine_shifted_rejections", combine)

    # ACT
    recipe._reduce_stacked_ab_pair([object()], [object()], "order.fits", False, shiftAndAdd=plan)

    # ASSERT
    assert asked[0].stackRejected is combined
    assert received[0][0].tolist() == _clipped((1, 1)).astype(bool).tolist()
    assert received[0][1:] == ({1: 0.4}, "map images")


def test_a_nod_pair_with_no_rejections_asks_with_no_map(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: TWO STACKS OF A SINGLE FRAME EACH HAVE NO CLIP COUNT
    recipe, _ = _extracting_nod(log, tmp_path, monkeypatch)
    asked = _stacked_pair_recipe(recipe, monkeypatch, [None, None])

    # ACT
    recipe._reduce_stacked_ab_pair([object()], [object()], "order.fits", False)

    # ASSERT
    assert asked[0].stackRejected is None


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
    assert sorted(map(tuple, np.argwhere(asked[0].stackRejected))) == [(0, 5), (3, 3)]
    assert recipe._rectify_request is None


def test_the_nod_recipe_writes_the_2d_spectrum_after_the_shift_and_the_ascii_file(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    recipe, calls = _calibrating_nod_recipe(log, tmp_path, monkeypatch)
    _order_spy(recipe, monkeypatch, calls)
    monkeypatch.setattr(recipe, "_write_rectified_2d_products", lambda: calls.append("write_2d"))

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
    monkeypatch.setattr(recipe, "_write_rectified_2d_products", lambda: calls.append("write_2d"))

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
