"""Characterization of `soxs_nod.process_single_ab_nodding_cycle` and `stack_extractions`.

These two methods are due to split (`process_single_ab_nodding_cycle`, 216
lines) and to have their timestamp and two product rows converted to shared
helpers (`stack_extractions`). These tests pin call order, arguments, the
frames written to disk, and the exact numeric output of both methods before
that refactor, so a later commit can prove it changed nothing observable.

Where the pinned behaviour looks like a defect, the test name says so and it
is reported rather than "fixed" here — characterization tests describe what
the code does today, not what it should do.
"""

from __future__ import annotations

import re
from importlib import import_module
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest
from astropy import units as u
from astropy.io import fits

from soxspipe.commonutils.log_wavelength_grid import grid_index, grid_wavelength
from soxspipe.recipes import soxs_nod
from tests.factories import pipeline_settings, qc_row, qc_table, synthetic_ccd
from tests.factories.bare_recipes import bare_recipe

pytestmark = pytest.mark.integration

# THE READ NOISE (E-) THE RECIPE HOLDS IN ITS DETECTOR PARAMETERS, AS THE NDSAMPLES LOOKUP LEAVES IT
NOD_RECIPE_READ_NOISE = 5.5
# THE STEP OF THE LOG-WAVELENGTH GRID OF THE VIS ARM, WHICH A STACK READS (KM/S PER UNBINNED PIXEL)
LOG_STEP_KMS = 17.83


def _cycle_recipe(
    log: Any,
    tmp_path: Path,
    *,
    recipeName: str = "soxs-nod",
    saveSingleFrameExtractions: object = False,
) -> soxs_nod:
    """Return an unconstructed recipe configured for `process_single_ab_nodding_cycle`."""
    recipe = bare_recipe(
        soxs_nod,
        log,
        recipeName=recipeName,
        sofName="SYNTHETIC",
        qc=pd.DataFrame(),
        products=pd.DataFrame(),
        settings={"instrument": "soxs"},
        recipeSettings={"save_single_frame_extractions": saveSingleFrameExtractions},
        twoDMap="two-d-map.fits",
        dispMap="dispersion-map.fits",
        startNightDate="2024-01-02",
        arm="VIS",
        detectorParams={"ron": NOD_RECIPE_READ_NOISE * u.electron},
    )
    # produce_product SETS THIS FROM THE RAW FRAMES; FALSE LETS THE EXTRACTOR USE ITS OWN FRAME HEADER
    recipe.scienceHeaders = False
    productDir = tmp_path / "products"
    productDir.mkdir(exist_ok=True)
    recipe.productDir = str(productDir)
    return recipe


def _ab_frames(
    *,
    aOverrides: dict[str, object] | None = None,
    bOverrides: dict[str, object] | None = None,
) -> tuple[Any, Any]:
    """Return one deterministic A frame and one deterministic B frame."""
    aFrame = synthetic_ccd(shape=(3, 3), seed=11, prepared=True, headerOverrides=aOverrides or {})
    bFrame = synthetic_ccd(shape=(3, 3), seed=12, prepared=True, headerOverrides=bOverrides or {})
    return aFrame, bFrame


def _patch_extraction_collaborators(
    monkeypatch: pytest.MonkeyPatch,
    recipe: soxs_nod,
    *,
    joins: list[dict[int, int]] | None = None,
) -> tuple[list[dict[str, object]], list[tuple[str, dict[str, object]]]]:
    """Patch `horne_extraction` and the two QC functions, recording call order and kwargs."""
    commonutils = import_module("soxspipe.commonutils")
    nodModule = import_module("soxspipe.recipes.soxs_nod")
    extractCalls: list[dict[str, object]] = []
    qcCalls: list[tuple[str, dict[str, object]]] = []
    joinSequence = joins or [{"10-11": 1}]

    class RecordingExtractor:
        # NO ORDER-LEVEL JOIN RATIOS MEASURED, MATCHING horne_extraction.joinRatios (DY-2485)
        joinRatios = ()
        curveSamples = ()
        # NO ORDER WITHIN THE SLIT-END MARGIN, MATCHING horne_extraction.nearSlitEdgeOrders (DY-2509)
        nearSlitEdgeOrders = ()
        # NO PER-ORDER TABLE ROW, MATCHING horne_extraction.ordersTableProduct (DY-2718)
        ordersTableProduct = None
        # NO TRACE SAMPLED, MATCHING horne_extraction.detectedFraction (DY-2649)
        detectedFraction = None
        noddingSequence = ""
        # NO TRACE TABLE, LIKE AN EXTRACTION THAT FOUND NO TRACE: THE RECIPE KEEPS NO 2D SPECTRUM OF IT (DY-2367)
        orderPixelTable = None
        extractionNotes: list = []
        slitEdgeOrders: list = []

        def __init__(self, **kwargs: object) -> None:
            extractCalls.append(kwargs)
            # A DISTINCT HAND-OFF PER EXTRACTION, SO A TEST CAN TELL WHICH FLAT PASS A NOT-FLAT PASS WAS GIVEN
            self.flatPassHandoff = ("flat-pass hand-off", len(extractCalls) - 1)

        def extract(self) -> tuple[Any, Any, pd.DataFrame, dict[int, int], str]:
            index = len(extractCalls) - 1
            spectrum = pd.DataFrame({"WAVE": [500.0 + index]})
            join = joinSequence[min(index, len(joinSequence) - 1)]
            return recipe.qc, recipe.products, spectrum, join, f"extraction_{index}.fits"

    def record_generic_checks(**kwargs: object) -> Any:
        qcCalls.append(("generic", kwargs))
        return kwargs["qcTable"]

    def record_spectroscopic_checks(**kwargs: object) -> Any:
        qcCalls.append(("spectroscopic", kwargs))
        return kwargs["qcTable"]

    monkeypatch.setattr(commonutils, "horne_extraction", RecordingExtractor)
    monkeypatch.setattr(nodModule, "generic_quality_checks", record_generic_checks)
    monkeypatch.setattr(nodModule, "spectroscopic_image_quality_checks", record_spectroscopic_checks)
    return extractCalls, qcCalls


def _patch_detrend(monkeypatch: pytest.MonkeyPatch, recipe: soxs_nod) -> list[dict[str, object]]:
    """Replace `detrend` with a recorder that returns a copy of the frame it was given."""
    detrendCalls: list[dict[str, object]] = []

    def record_detrend(**kwargs: object) -> Any:
        detrendCalls.append(kwargs)
        return kwargs["inputFrame"].copy()

    monkeypatch.setattr(recipe, "detrend", record_detrend)
    return detrendCalls


def test_nod_cycle_writes_ab_and_ba_difference_frames_with_expected_data_and_headers(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The nod branch writes both directional differences, each stamped with its own source header."""
    recipe = _cycle_recipe(log, tmp_path)
    _patch_extraction_collaborators(monkeypatch, recipe)
    aFrame, bFrame = _ab_frames(aOverrides={"OBJECT": "FRAME-A"}, bOverrides={"OBJECT": "FRAME-B"})

    recipe.process_single_ab_nodding_cycle(
        aFrame=aFrame, bFrame=bFrame, locationSetIndex=1, orderTablePath="orders.fits"
    )

    productDir = Path(recipe.productDir)
    assert sorted(path.name for path in productDir.iterdir()) == [
        "SYNTHETIC_AB_1.fits",
        "SYNTHETIC_BA_1.fits",
    ]
    with fits.open(productDir / "SYNTHETIC_AB_1.fits") as hdus:
        assert hdus[0].header["OBJECT"] == "FRAME-A"
        assert hdus[0].data == pytest.approx(aFrame.data - bFrame.data, rel=1e-12)
    with fits.open(productDir / "SYNTHETIC_BA_1.fits") as hdus:
        assert hdus[0].header["OBJECT"] == "FRAME-B"
        assert hdus[0].data == pytest.approx(bFrame.data - aFrame.data, rel=1e-12)


@pytest.mark.parametrize("recipeName", ["soxs-nod", "soxs-offset"])
def test_the_cycle_extraction_is_handed_the_read_noise_the_recipe_resolved(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    recipeName: str,
) -> None:
    """The Horne sky-line S/N gate uses the resolved read noise, not the detector default (DY-2323)."""
    recipe = _cycle_recipe(log, tmp_path, recipeName=recipeName)
    extractCalls, _ = _patch_extraction_collaborators(monkeypatch, recipe)
    aFrame, bFrame = _ab_frames()

    recipe.process_single_ab_nodding_cycle(
        aFrame=aFrame, bFrame=bFrame, locationSetIndex=1, orderTablePath="orders.fits"
    )

    assert extractCalls[0]["readNoise"] == NOD_RECIPE_READ_NOISE


def test_nod_cycle_prints_the_flattened_cycle_banner(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The flattened-pass banner has a trailing space where the not-flattened text would go."""
    recipe = _cycle_recipe(log, tmp_path)
    _patch_extraction_collaborators(monkeypatch, recipe)
    aFrame, bFrame = _ab_frames()

    recipe.process_single_ab_nodding_cycle(
        aFrame=aFrame, bFrame=bFrame, locationSetIndex=1, orderTablePath="orders.fits"
    )

    assert ("print", "\n# PROCESSING AB NODDING CYCLE 1 ") in log.messages


def test_nod_cycle_prints_not_flattened_extra_text_when_requested(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The not-flattened pass appends its efficiency-calculation explanation to the banner."""
    recipe = _cycle_recipe(log, tmp_path)
    _patch_extraction_collaborators(monkeypatch, recipe)
    aFrame, bFrame = _ab_frames()

    recipe.process_single_ab_nodding_cycle(
        aFrame=aFrame,
        bFrame=bFrame,
        locationSetIndex=2,
        orderTablePath="orders.fits",
        notFlattened=True,
    )

    expected = "\n# PROCESSING AB NODDING CYCLE 2  (not flattened this time - needed to calculate efficiency)"
    assert ("print", expected) in log.messages


def test_offset_named_recipe_writes_only_the_onoff_frame_with_a_single_extraction(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A recipe name without `nod` takes the offset branch: one file, one extraction, no B spectrum."""
    recipe = _cycle_recipe(log, tmp_path, recipeName="soxs-offset")
    extractCalls, _ = _patch_extraction_collaborators(monkeypatch, recipe)
    aFrame, bFrame = _ab_frames()

    _, mergedB, _ = recipe.process_single_ab_nodding_cycle(
        aFrame=aFrame, bFrame=bFrame, locationSetIndex=1, orderTablePath="orders.fits"
    )

    assert sorted(path.name for path in Path(recipe.productDir).iterdir()) == ["SYNTHETIC_ONOFF_1.fits"]
    assert ("print", "\n# PROCESSING ON-OFF OFFSET CYCLE 1 ") in log.messages
    assert mergedB is False
    assert len(extractCalls) == 1


def test_quality_checks_run_generic_then_spectroscopic_on_the_ab_difference_frame(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Both QC functions see the A-minus-B frame, generic first, and only spectroscopic gets the order table."""
    recipe = _cycle_recipe(log, tmp_path)
    _, qcCalls = _patch_extraction_collaborators(monkeypatch, recipe)
    aFrame, bFrame = _ab_frames()

    recipe.process_single_ab_nodding_cycle(
        aFrame=aFrame, bFrame=bFrame, locationSetIndex=1, orderTablePath="orders.fits"
    )

    assert [name for name, _ in qcCalls] == ["generic", "spectroscopic"]
    expectedData = aFrame.data - bFrame.data
    assert qcCalls[0][1]["frame"].data == pytest.approx(expectedData, rel=1e-12)
    assert qcCalls[1][1]["frame"].data == pytest.approx(expectedData, rel=1e-12)
    assert qcCalls[1][1]["orderTablePath"] == "orders.fits"


def test_nod_cycle_detrends_four_frames_in_order_when_flattening_with_a_master_flat(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A real master flat with flattening requested detrends A-B, B-A, bFrame, then aFrame, in that order."""
    recipe = _cycle_recipe(log, tmp_path)
    detrendCalls = _patch_detrend(monkeypatch, recipe)
    extractCalls, _ = _patch_extraction_collaborators(monkeypatch, recipe, joins=[{"10-11": 1}, {"20-21": 2}])
    aFrame, bFrame = _ab_frames()
    masterFlat = synthetic_ccd(shape=(3, 3), seed=99, prepared=True)

    recipe.process_single_ab_nodding_cycle(
        aFrame=aFrame,
        bFrame=bFrame,
        locationSetIndex=1,
        orderTablePath="orders.fits",
        masterFlat=masterFlat,
    )

    assert len(detrendCalls) == 4
    expectedInputs = [aFrame.data - bFrame.data, bFrame.data - aFrame.data, bFrame.data, aFrame.data]
    for call, expected in zip(detrendCalls, expectedInputs, strict=True):
        assert call["inputFrame"].data == pytest.approx(expected, rel=1e-12)
        assert call["master_flat"] is masterFlat
        assert call["order_table"] == "orders.fits"
    assert extractCalls[0]["skySubtractedFrame"].data == pytest.approx(detrendCalls[0]["inputFrame"].data, rel=1e-12)
    assert extractCalls[0]["subtractedFrame"].data == pytest.approx(detrendCalls[2]["inputFrame"].data, rel=1e-12)
    assert extractCalls[0]["unflattenedFrame"].data == pytest.approx(aFrame.data - bFrame.data, rel=1e-12)
    assert extractCalls[1]["subtractedFrame"].data == pytest.approx(detrendCalls[3]["inputFrame"].data, rel=1e-12)


def test_nod_cycle_skips_detrend_when_there_is_no_master_flat(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A false master flat leaves the not-flattened differences as the extracted frames."""
    recipe = _cycle_recipe(log, tmp_path)
    detrendCalls: list[dict[str, object]] = []
    monkeypatch.setattr(recipe, "detrend", lambda **kwargs: detrendCalls.append(kwargs))
    _patch_extraction_collaborators(monkeypatch, recipe)
    aFrame, bFrame = _ab_frames()

    recipe.process_single_ab_nodding_cycle(
        aFrame=aFrame, bFrame=bFrame, locationSetIndex=1, orderTablePath="orders.fits", masterFlat=False
    )

    assert detrendCalls == []


def test_nod_cycle_skips_detrend_when_not_flattened_even_with_a_master_flat(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """`notFlattened=True` skips detrending regardless of a supplied master flat."""
    recipe = _cycle_recipe(log, tmp_path)
    detrendCalls: list[dict[str, object]] = []
    monkeypatch.setattr(recipe, "detrend", lambda **kwargs: detrendCalls.append(kwargs))
    _patch_extraction_collaborators(monkeypatch, recipe)
    aFrame, bFrame = _ab_frames()
    masterFlat = synthetic_ccd(shape=(3, 3), seed=99, prepared=True)

    recipe.process_single_ab_nodding_cycle(
        aFrame=aFrame,
        bFrame=bFrame,
        locationSetIndex=1,
        orderTablePath="orders.fits",
        masterFlat=masterFlat,
        notFlattened=True,
    )

    assert detrendCalls == []


def test_offset_named_cycle_detrends_three_frames_without_a_ba_pass(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The offset branch detrends A-B, bFrame and aFrame; it has no B-A pass to detrend."""
    recipe = _cycle_recipe(log, tmp_path, recipeName="soxs-offset")
    detrendCalls = _patch_detrend(monkeypatch, recipe)
    _patch_extraction_collaborators(monkeypatch, recipe)
    aFrame, bFrame = _ab_frames()
    masterFlat = synthetic_ccd(shape=(3, 3), seed=99, prepared=True)

    recipe.process_single_ab_nodding_cycle(
        aFrame=aFrame,
        bFrame=bFrame,
        locationSetIndex=1,
        orderTablePath="orders.fits",
        masterFlat=masterFlat,
    )

    assert len(detrendCalls) == 3


@pytest.mark.parametrize(
    ("saveSetting", "extractorSeesFalse", "productsReplaced"),
    [
        (True, False, True),
        (False, True, False),
        (None, False, False),
        (0, True, False),
        (1, False, True),
        ("yes", False, False),
    ],
)
def test_save_single_frame_extractions_e712_comparison_controls_the_products_table(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    saveSetting: object,
    extractorSeesFalse: bool,
    productsReplaced: bool,
) -> None:
    """`== False`/`== True` comparisons, not truthiness, decide the extractor's input and `self.products`.

    `save_single_frame_extractions` is compared with `==` rather than `is`, so `0` reads as `False` on the
    way in (the extractor gets `False`) but not on the way out (the result is dropped), and `1`/`None`/`"yes"`
    each land on a different side of that same asymmetry. This test pins the six-way split exactly as it
    behaves today; it looks like a footgun, not a specification.
    """
    recipe = _cycle_recipe(log, tmp_path, saveSingleFrameExtractions=saveSetting)
    originalProducts = pd.DataFrame({"marker": ["ORIGINAL"]})
    recipe.products = originalProducts
    productsSeen: list[object] = []
    commonutils = import_module("soxspipe.commonutils")
    nodModule = import_module("soxspipe.recipes.soxs_nod")
    calls = {"count": 0}

    class SequencedExtractor:
        noddingSequence = ""
        extractionNotes: list = []
        slitEdgeOrders: list = []
        flatPassHandoff = None
        # NO ORDER-LEVEL JOIN RATIOS MEASURED, MATCHING horne_extraction.joinRatios (DY-2485)
        joinRatios = ()
        curveSamples = ()
        # NO ORDER WITHIN THE SLIT-END MARGIN, MATCHING horne_extraction.nearSlitEdgeOrders (DY-2509)
        nearSlitEdgeOrders = ()
        # NO PER-ORDER TABLE ROW, MATCHING horne_extraction.ordersTableProduct (DY-2718)
        ordersTableProduct = None

        def __init__(self, **kwargs: object) -> None:
            productsSeen.append(kwargs["productsTable"])
            calls["count"] += 1

        def extract(self) -> tuple[Any, Any, pd.DataFrame, dict[int, int], str]:
            returned = pd.DataFrame({"marker": [f"RETURNED-{calls['count']}"]})
            return recipe.qc, returned, pd.DataFrame({"WAVE": [500.0]}), {"10-11": 1}, "extraction.fits"

    monkeypatch.setattr(commonutils, "horne_extraction", SequencedExtractor)
    monkeypatch.setattr(nodModule, "generic_quality_checks", lambda **kwargs: kwargs["qcTable"])
    monkeypatch.setattr(nodModule, "spectroscopic_image_quality_checks", lambda **kwargs: kwargs["qcTable"])
    aFrame, bFrame = _ab_frames()

    recipe.process_single_ab_nodding_cycle(
        aFrame=aFrame, bFrame=bFrame, locationSetIndex=1, orderTablePath="orders.fits"
    )

    assert (productsSeen[0] is False) is extractorSeesFalse
    assert (recipe.products is originalProducts) is (not productsReplaced)
    if productsReplaced:
        assert recipe.products["marker"].tolist() == ["RETURNED-2"]


@pytest.mark.parametrize(("notFlattenedValue", "detrendRuns"), [(0, True), (None, False)])
def test_not_flattened_e712_comparison_controls_whether_detrend_runs(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    notFlattenedValue: object,
    detrendRuns: bool,
) -> None:
    """`notFlattened == False`, not `not notFlattened`, gates detrending: `0` runs it, `None` does not."""
    recipe = _cycle_recipe(log, tmp_path)
    detrendCalls = _patch_detrend(monkeypatch, recipe)
    _patch_extraction_collaborators(monkeypatch, recipe)
    aFrame, bFrame = _ab_frames()
    masterFlat = synthetic_ccd(shape=(3, 3), seed=99, prepared=True)

    recipe.process_single_ab_nodding_cycle(
        aFrame=aFrame,
        bFrame=bFrame,
        locationSetIndex=1,
        orderTablePath="orders.fits",
        masterFlat=masterFlat,
        notFlattened=notFlattenedValue,
    )

    assert bool(detrendCalls) is detrendRuns


def test_process_cycle_returns_order_joins_from_the_last_extraction(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The returned `orderJoins` is the B-minus-A extraction's, overwriting the A-minus-B one."""
    recipe = _cycle_recipe(log, tmp_path)
    _patch_extraction_collaborators(monkeypatch, recipe, joins=[{"10-11": 1}, {"20-21": 2}])
    aFrame, bFrame = _ab_frames()

    _, _, orderJoins = recipe.process_single_ab_nodding_cycle(
        aFrame=aFrame, bFrame=bFrame, locationSetIndex=1, orderTablePath="orders.fits"
    )

    assert orderJoins == {"20-21": 2}


@pytest.mark.parametrize("locationSetIndex", [1, "STACK"])
def test_the_not_flattened_nod_pass_gets_the_flat_hand_off_of_the_same_difference(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    locationSetIndex: object,
) -> None:
    """DY-1680: the not-flat A-B and B-A extractions reuse the sky shifts of the flat A-B and B-A extractions."""
    # ARRANGE
    recipe = _cycle_recipe(log, tmp_path)
    extractCalls, _ = _patch_extraction_collaborators(monkeypatch, recipe)
    aFrame, bFrame = _ab_frames()

    # ACT
    for notFlattened in (False, True):
        recipe.process_single_ab_nodding_cycle(
            aFrame=aFrame,
            bFrame=bFrame,
            locationSetIndex=locationSetIndex,
            orderTablePath="orders.fits",
            notFlattened=notFlattened,
        )

    # ASSERT: EXTRACTIONS 0/1 ARE FLAT A-B/B-A, 2/3 NOT-FLAT A-B/B-A
    assert [call["flatPass"] for call in extractCalls] == [
        None,
        None,
        ("flat-pass hand-off", 0),
        ("flat-pass hand-off", 1),
    ]


def test_the_not_flattened_offset_pass_gets_the_flat_hand_off(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """DY-1680: an offset run has one difference per pass, and its not-flat extraction reuses the flat one."""
    # ARRANGE
    recipe = _cycle_recipe(log, tmp_path, recipeName="soxs-offset")
    extractCalls, _ = _patch_extraction_collaborators(monkeypatch, recipe)
    aFrame, bFrame = _ab_frames()

    # ACT
    for notFlattened in (False, True):
        recipe.process_single_ab_nodding_cycle(
            aFrame=aFrame,
            bFrame=bFrame,
            locationSetIndex="STACK",
            orderTablePath="orders.fits",
            notFlattened=notFlattened,
        )

    # ASSERT
    assert [call["flatPass"] for call in extractCalls] == [None, ("flat-pass hand-off", 0)]


def test_a_combined_nod_frame_hands_its_flat_pass_to_the_combined_not_flat_extraction(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """DY-1680: with shift-and-add, each pass extracts one combined frame, and the hand-off pairs them."""
    # ARRANGE
    recipe = _cycle_recipe(log, tmp_path)
    extractCalls, _ = _patch_extraction_collaborators(monkeypatch, recipe)
    aFrame, bFrame = _ab_frames()
    combinedFrames = (aFrame, aFrame, bFrame)

    # ACT
    for notFlattened in (False, True):
        recipe._extract_cycle_spectra(
            aFrame,
            bFrame,
            aFrame,
            bFrame,
            aFrame,
            bFrame,
            theseProducts=False,
            locationSetIndex=1,
            notFlattened=notFlattened,
            combinedFrames=combinedFrames,
        )

    # ASSERT
    assert [call["flatPass"] for call in extractCalls] == [None, ("flat-pass hand-off", 0)]


def test_a_new_flat_pass_replaces_the_hand_off_of_an_earlier_one(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A second flat pass over the same cycle hands on its own shifts, not those of the first."""
    # ARRANGE
    recipe = _cycle_recipe(log, tmp_path, recipeName="soxs-offset")
    extractCalls, _ = _patch_extraction_collaborators(monkeypatch, recipe)
    aFrame, bFrame = _ab_frames()

    # ACT
    for notFlattened in (False, False, True):
        recipe.process_single_ab_nodding_cycle(
            aFrame=aFrame,
            bFrame=bFrame,
            locationSetIndex=1,
            orderTablePath="orders.fits",
            notFlattened=notFlattened,
        )

    # ASSERT
    assert extractCalls[-1]["flatPass"] == ("flat-pass hand-off", 1)


@pytest.fixture
def passthrough_snr_qcs(monkeypatch: pytest.MonkeyPatch) -> None:
    """Replace `add_snr_efficiency_qcs` with a pass-through, which most stack tests do not exercise."""

    def pass_through(**kwargs: object) -> Any:
        return kwargs["qcTable"]

    monkeypatch.setattr(import_module("soxspipe.commonutils.toolkit"), "add_snr_efficiency_qcs", pass_through)


def _stack_recipe(log: Any, tmp_path: Path, *, recipeName: str = "soxs-nod") -> soxs_nod:
    """Return an unconstructed recipe configured for `stack_extractions`, with declared-empty tables."""
    return bare_recipe(
        soxs_nod,
        log,
        arm="VIS",
        detectorParams={"ron": NOD_RECIPE_READ_NOISE * u.electron, "log-wavelength-step-kms": LOG_STEP_KMS},
        recipeName=recipeName,
        sofName="SYNTHETIC",
        settings=pipeline_settings(tmp_path),
        productDir=str(tmp_path),
        # THE BUILDER KEEPS THE DECLARED EMPTY PRODUCT TABLE, NOT THE TEST-FACTORY ONE, SO THE PRODUCT-COLUMN ORDER
        # MATCHES WHAT A REAL RECIPE STARTS WITH
        qc=qc_table().iloc[0:0].copy(),
        masterHeaderFrame=synthetic_ccd(shape=(3, 3), prepared=True),
        update_fits_keywords=lambda **_: None,
    )


# THE BINS OF THE LOG-WAVELENGTH GRID THE SPECTRA OF `_spectrum_frames` SIT ON: TWO NEIGHBOURS NEAR 500.1 NM, AND 700 NM
BIN_INDICES = grid_index(np.array([500.12, 700.0]), LOG_STEP_KMS)
GRID_WAVELENGTHS = grid_wavelength(np.array([BIN_INDICES[0], BIN_INDICES[0] + 1, BIN_INDICES[1]]), LOG_STEP_KMS)


def _spectrum_frames() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return the two order-merged spectra whose medians and roundings this file pins.

    Each wavelength is a grid point of the arm moved by 1e-5 nm, as the old 4-decimal rounding left it, so the two
    spectra agree on the bin of the first and the last wavelength and not on the middle one.
    """
    low, middle, high = GRID_WAVELENGTHS
    first = pd.DataFrame(
        {
            "WAVE": [(low - 1e-5) * u.nm, middle * u.nm, high * u.nm],
            "FLUX_COUNTS": [9.0, 55.0, 42.0],
            "ERR_COUNTS": [3.0, 2.0, 7.0],
            "FLUX_DENSITY_COUNTS": [1.111, 3.001, 9.5],
        }
    )
    second = pd.DataFrame(
        {
            "WAVE": [(low + 1e-5) * u.nm, high * u.nm],
            "FLUX_COUNTS": [15.6913, 58.0],
            "ERR_COUNTS": [3.0, 7.0],
            "FLUX_DENSITY_COUNTS": [3.3334, 10.5],
        }
    )
    return first, second


def test_stack_extractions_takes_per_column_medians_and_rounds_only_the_snr(
    log: Any,
    tmp_path: Path,
    passthrough_snr_qcs: None,
) -> None:
    """The bin index decides merge-vs-split, then SNR is rounded and the counts are not.

    The first wavelength of each spectrum is in the same bin and merges (median), although the two values differ by
    2e-5 nm; the middle wavelength is in a bin of its own. WAVE is the exact grid wavelength of the bin (DY-2349), not
    rounded to 2 dp, which moved a log-grid point by up to half a bin (DY-2348). SOXS keeps FLUX_COUNTS and
    FLUX_DENSITY_COUNTS at full precision (DY-2350), so the median 12.34565 stays as it is, and only SNR is rounded to
    2 dp.
    """
    recipe = _stack_recipe(log, tmp_path)
    first, second = _spectrum_frames()

    stacked, _ = recipe.stack_extractions([first, second], orderJoins={"10-11": 1})

    assert len(stacked) == 3
    assert stacked["WAVE"].tolist() == GRID_WAVELENGTHS.tolist()
    assert stacked["FLUX_COUNTS"].tolist() == pytest.approx([12.34565, 55.0, 50.0], rel=1e-12)
    assert stacked["FLUX_DENSITY_COUNTS"].tolist() == pytest.approx([2.2222, 3.001, 10.0], rel=1e-12)
    # THE VARIANCE OF A TWO-SPECTRUM MEDIAN IS SUM(VAR) / 4 (DY-1675): 12.34565 / SQRT(4.5) AND 50 / SQRT(24.5)
    assert stacked["SNR"].tolist() == pytest.approx([5.82, 27.5, 10.10], rel=1e-12)


def test_stack_extractions_writes_notflat_suffixed_files_when_requested(
    log: Any,
    tmp_path: Path,
    passthrough_snr_qcs: None,
) -> None:
    """`notFlattened=True` names both product files with the `_NOTFLAT` suffix."""
    recipe = _stack_recipe(log, tmp_path)
    first, second = _spectrum_frames()

    _, fitsPath = recipe.stack_extractions([first, second], notFlattened=True, orderJoins={"10-11": 1})

    assert Path(fitsPath).name == "SYNTHETIC_SPECTRUM_NOTFLAT.fits"
    assert (tmp_path / "SYNTHETIC_SPECTRUM_NOTFLAT.txt").is_file()
    assert recipe.filenameTemplate == "SYNTHETIC.fits"


def test_stack_extractions_sets_the_reduced_header_keywords_and_date_obs(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    passthrough_snr_qcs: None,
) -> None:
    """The written header carries PRO_TYPE REDUCED and PRO_CATG SCI_SLIT_FLUX_<ARM>, and dateObs comes from it."""
    recipe = _stack_recipe(log, tmp_path)
    keywordCalls: list[dict[str, object]] = []
    monkeypatch.setattr(recipe, "update_fits_keywords", lambda **kwargs: keywordCalls.append(kwargs))
    first, second = _spectrum_frames()

    _, fitsPath = recipe.stack_extractions([first, second], orderJoins={"10-11": 1})

    assert keywordCalls == [{"frame": recipe.masterHeaderFrame}]
    with fits.open(fitsPath) as hdus:
        assert hdus[0].header["ESO PRO TYPE"] == "REDUCED"
        assert hdus[0].header["ESO PRO CATG"] == "SCI_SLIT_FLUX_VIS"
    assert recipe.dateObs == recipe.masterHeaderFrame.header["DATE-OBS"]


def test_stack_extractions_writes_no_ascii_for_the_flattened_stack(
    log: Any,
    tmp_path: Path,
    passthrough_snr_qcs: None,
) -> None:
    """The flattened ASCII spectrum is written by the recipe after flux calibration, not while stacking (DY-1361)."""
    recipe = _stack_recipe(log, tmp_path)
    first, second = _spectrum_frames()

    _, fitsPath = recipe.stack_extractions([first, second], orderJoins={"10-11": 1})

    assert not list(tmp_path.glob("*.txt"))
    assert recipe.products["product_label"].tolist() == ["SPECTRUM_TABLE"]


def test_stack_extractions_writes_wave_in_angstrom_with_two_decimal_formatting_for_the_notflat_ascii(
    log: Any,
    tmp_path: Path,
    passthrough_snr_qcs: None,
) -> None:
    """The NOTFLAT ASCII companion converts the nm WAVE to Angstrom (x10) and formats it to 2 decimals."""
    recipe = _stack_recipe(log, tmp_path)
    first, second = _spectrum_frames()

    _, fitsPath = recipe.stack_extractions([first, second], notFlattened=True, orderJoins={"10-11": 1})

    # THE FIRST LINE IS THE AIR-WAVELENGTH COMMENT (DY-2256)
    asciiLines = Path(fitsPath.replace(".fits", ".txt")).read_text().splitlines()[1:]
    assert asciiLines[0] == "WAVE FLUX_COUNTS ERR_COUNTS FLUX_DENSITY_COUNTS SNR"
    # THE LITERAL IS INDEPENDENT OF THE GRID CODE: THE GRID POINT 1000 NM * EXP(-11650 * 17.83 / C) = 500.1348 NM
    assert asciiLines[1].startswith("5001.35 ")
    assert asciiLines[1].startswith(f"{GRID_WAVELENGTHS[0] * 10:.2f} ")
    assert asciiLines[3].startswith(f"{GRID_WAVELENGTHS[2] * 10:.2f} ")


def test_stack_extractions_appends_product_rows_that_push_desc_to_the_last_column(
    log: Any,
    tmp_path: Path,
    passthrough_snr_qcs: None,
) -> None:
    """Concatenating onto the declared empty table moves `product_desc` after `label`, not before `file_path`.

    The declared empty product table (`base_recipe._empty_qc_and_product_tables`) has no `product_desc`
    column, unlike the test factory's `product_table()`. `pd.concat` appends brand-new columns after the
    receiving frame's own columns, so the literal dict order in the source — `product_desc` before
    `file_path` — is not the column order a real recipe ends up with. This looks like a defect worth a
    human's attention before the split.
    """
    recipe = _stack_recipe(log, tmp_path)
    first, second = _spectrum_frames()

    _, fitsPath = recipe.stack_extractions([first, second], notFlattened=True, orderJoins={"10-11": 1})

    assert list(recipe.products.columns) == [
        "soxspipe_recipe",
        "product_label",
        "file_name",
        "file_type",
        "obs_date_utc",
        "reduction_date_utc",
        "file_path",
        "label",
        "product_desc",
    ]
    tableRow, asciiRow = recipe.products.to_dict("records")
    assert tableRow["product_label"] == "SPECTRUM_TABLE"
    assert tableRow["file_type"] == "FITS"
    assert tableRow["product_desc"] == "Table of the extracted, order-merged spectrum. All nodding cycles combined."
    assert tableRow["file_path"] == fitsPath
    assert tableRow["label"] == "PROD"
    assert tableRow["obs_date_utc"] == recipe.dateObs
    assert asciiRow["obs_date_utc"] == recipe.dateObs
    assert asciiRow["product_label"] == "SPECTRUM_ASCII"
    assert asciiRow["file_type"] == "TXT"
    assert asciiRow["product_desc"] == "Ascii version of extracted source spectrum"
    assert asciiRow["file_path"] == fitsPath.replace(".fits", ".txt")


def test_stack_extractions_stamps_both_product_rows_with_one_whole_second_timestamp(
    log: Any,
    tmp_path: Path,
    passthrough_snr_qcs: None,
) -> None:
    """By contract, not by patching the clock: one whole-second UTC string feeds both rows and `self.utcnow`.

    The next commit moves the timestamp source from a function-local `datetime.utcnow()` to
    `toolkit.utcnow_string()`; a test that patches `datetime` would only pass against one revision. Asserting
    the shape and the shared value, without touching the clock, survives that change.
    """
    recipe = _stack_recipe(log, tmp_path)
    first, second = _spectrum_frames()

    recipe.stack_extractions([first, second], notFlattened=True, orderJoins={"10-11": 1})

    reductionDates = recipe.products["reduction_date_utc"].tolist()
    assert re.fullmatch(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}", reductionDates[0])
    assert len(set(reductionDates)) == 1
    assert recipe.utcnow == reductionDates[0]


def test_stack_extractions_reads_the_clock_exactly_once(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Both product rows share one reading of `utcnow_string`, not one reading each.

    A format assertion cannot catch a second mint, so this stubs the clock at the name the module imported
    and counts the reads. It holds only after the conversion, which is why it is separate from the contract
    test written against the old source.
    """
    toolkit = import_module("soxspipe.commonutils.toolkit")
    stackingModule = import_module("soxspipe.recipes.extraction_stacking")
    monkeypatch.setattr(toolkit, "add_snr_efficiency_qcs", lambda **kwargs: kwargs["qcTable"])
    reads: list[str] = []

    def counting_clock(**kwargs: object) -> str:
        reads.append("read")
        return f"2024-01-02T03:04:0{len(reads)}"

    monkeypatch.setattr(stackingModule, "utcnow_string", counting_clock)
    recipe = _stack_recipe(log, tmp_path)
    first, second = _spectrum_frames()

    recipe.stack_extractions([first, second], notFlattened=True, orderJoins={"10-11": 1})

    assert reads == ["read"]
    assert recipe.products["reduction_date_utc"].tolist() == ["2024-01-02T03:04:01"] * 2


@pytest.mark.parametrize("recipeName", ["soxs-nod-std", "soxs-offset"])
def test_stack_extractions_stamps_product_rows_with_the_current_recipe_name(
    log: Any,
    tmp_path: Path,
    recipeName: str,
    passthrough_snr_qcs: None,
) -> None:
    """`stack_extractions` is inherited by `soxs_offset`; both recipe names flow into its product rows."""
    recipe = _stack_recipe(log, tmp_path, recipeName=recipeName)
    first, second = _spectrum_frames()

    recipe.stack_extractions([first, second], notFlattened=True, orderJoins={"10-11": 1})

    assert recipe.products["soxspipe_recipe"].tolist() == [recipeName, recipeName]


def test_stack_extractions_calls_add_snr_efficiency_qcs_and_writes_its_qc_to_the_header(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """`add_snr_efficiency_qcs` sees the grouped frame and order joins, and its return reaches the FITS header."""
    toolkit = import_module("soxspipe.commonutils.toolkit")
    qcCalls: list[dict[str, object]] = []
    returnedQc = qc_row(
        recipeName="soxs-nod",
        name="SYNTHETIC QC",
        value=42.0,
        unit="electron",
        comment="Synthetic QC metric",
    )

    def fake_add_snr(**kwargs: object) -> pd.DataFrame:
        qcCalls.append(kwargs)
        return returnedQc

    monkeypatch.setattr(toolkit, "add_snr_efficiency_qcs", fake_add_snr)
    recipe = _stack_recipe(log, tmp_path)
    first, second = _spectrum_frames()

    _, fitsPath = recipe.stack_extractions([first, second], orderJoins={"10-11": 1})

    assert len(qcCalls) == 1
    assert qcCalls[0]["orderJoins"] == {"10-11": 1}
    assert qcCalls[0]["recipeName"] == "soxs-nod"
    assert qcCalls[0]["arm"] == "VIS"
    assert qcCalls[0]["dateObs"] == recipe.dateObs
    assert list(qcCalls[0]["spectrumDF"]["SNR"]) == pytest.approx([5.82, 27.5, 10.10], rel=1e-12)
    assert recipe.qc is returnedQc
    with fits.open(fitsPath) as hdus:
        assert hdus[0].header["ESO QC SYNTHETIC QC"] == pytest.approx(42.0)


def test_stack_extractions_writes_the_product_and_warns_when_the_extraction_found_no_trace(
    log: Any,
    tmp_path: Path,
) -> None:
    """B found no trace, so its spectrum and the order joins are None; the QCs are skipped and A is still written."""
    recipe = _stack_recipe(log, tmp_path)
    first, _ = _spectrum_frames()

    _, fitsPath = recipe.stack_extractions([first, None], orderJoins=None)

    assert Path(fitsPath).exists()
    assert recipe.qc.empty
    # THIS RECIPE HAS NO SLIT CARD AND NO DISPERSION MAP, SO IT ALSO WARNS THAT SPEC_RES AND THE WAVELENGTH ACCURACY ARE
    # LEFT OUT. THOSE WARNINGS HAVE THEIR OWN TESTS (DY-2358)
    warnings = [message for level, message in log.messages if level == "warning"]
    assert [message for message in warnings if "SNR and efficiency" in message] == [
        "The SNR and efficiency QCs were skipped: no order joins were supplied (no object trace found)."
    ]
