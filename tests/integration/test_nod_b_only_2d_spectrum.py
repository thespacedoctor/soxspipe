"""The 1D and 2D spectra of a stacked nod hold the same frames, also with a trace in the B position only (DY-2778).

The nod recipe runs its stacked pass, with the real difference frames, the real rectification on the synthetic map of
``_full_slit_scene`` and the real product writers. Only ``horne_extraction`` is a stand-in, because it decides which
position has an object trace.
"""

from __future__ import annotations

from importlib import import_module
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits

from soxspipe.commonutils import keyword_lookup
from soxspipe.commonutils.on_target_frames import on_target_frame
from soxspipe.commonutils.stack_counts import CountedStack, StackCounts
from tests.factories import synthetic_ccd
from tests.integration.test_soxs_nod_cycle_characterization import _spectrum_frames, _stack_recipe
from tests.unit._full_slit_scene import DETECTOR_COLUMNS, DETECTOR_PARAMS, DETECTOR_ROWS, install_synthetic_map

pytestmark = pytest.mark.integration

SHAPE = (DETECTOR_ROWS, DETECTOR_COLUMNS)
NAMES = (["a1.fits", "a2.fits"], ["b1.fits", "b2.fits"])
# THE SAME FRAMES AS THE PROV CARDS OF A PRODUCT NAME THEM
PROVENANCE = {"A": ["a1", "a2"], "B": ["b1", "b2"]}
# THE ORDERS OF THE SYNTHETIC MAP MEET HERE. EACH POSITION REPORTS ITS OWN JOINS, AS A REAL EXTRACTION DOES
JOINS = {"A": {"11-10": 550.0}, "B": {"11-10": 560.0}}
# THE COUNTS OF THE A FRAME AND OF THE B FRAME. THE SIGN OF THE FLUX TELLS THE A-B FRAME (+30) FROM THE B-A FRAME (-30)
LEVELS = {"A": 130.0, "B": 100.0}


def _entry(name: str, index: int) -> on_target_frame:
    return on_target_frame(
        sourceName=name,
        name=name,
        arcfile=name,
        mjdObs=60000.0 + index / 100,
        exposureSeconds=600.0,
        obsId=1,
        progId="P1",
        tplStart="2026-01-17T01:56:44",
    )


def _nod(
    log: Any,
    tmpPath: Path,
    monkeypatch: pytest.MonkeyPatch,
    traced: str,
    recipeName: str,
    objects: dict[str, np.ndarray] | None = None,
    traceTables: dict[str, pd.DataFrame] | None = None,
    detectedFractions: dict[str, float | None] | None = None,
) -> Any:
    """Return a nod recipe whose extraction finds an object trace in the ``traced`` positions only.

    ``objects`` gives the counts to add to the level of the A and of the B frame, and ``traceTables`` the object trace
    each extraction reports. By default a frame is flat and a trace table holds the orders alone.
    ``detectedFractions`` gives the detected fraction that each extraction measures and writes as its
    ``SAMPLES DET FRAC`` QC. An extraction with the value *None*, the default, measures none and writes no QC row.
    """
    tables = traceTables or dict.fromkeys("AB", pd.DataFrame({"order": [10, 11]}))
    recipe = _stack_recipe(log, tmpPath, recipeName=recipeName)
    recipe.detectorParams = {**recipe.detectorParams, **DETECTOR_PARAMS}
    recipe.filenameTemplate = "SYNTHETIC.fits"
    recipe.kw = keyword_lookup(log=log, settings=recipe.settings).get
    recipe.recipeSettings = {"save_single_frame_extractions": False, "use_flat": False}
    recipe.twoDMap, recipe.dispMap = "map.fits", "disp.fits"
    recipe.startNightDate = "2026-01-17"
    recipe.workspaceRootPath, recipe.currentSession = str(tmpPath), None
    recipe.scienceHeaders = False
    recipe.generateReponseCurve = False
    recipe.inst = "soxs"
    recipe.onTargetFrames = tuple(_entry(name, index) for index, name in enumerate([*NAMES[0], *NAMES[1]]))
    spectra = dict(zip("AB", _spectrum_frames(), strict=True))

    class StubExtractor:
        flatPassHandoff = None
        joinRatios = ()
        curveSamples = ()
        nearSlitEdgeOrders = ()
        ordersTableProduct = None
        noddingSequence = ""
        extractionNotes: tuple = ()
        slitEdgeOrders: list = []
        twoDMapPath = "map.fits"
        dispersionMap = "disp.fits"
        skyShiftsNm = None
        skyCorrections = None
        telluricCorrection = None
        clipRejectMask = None

        def __init__(self, **kwargs: Any) -> None:
            self.position = "A" if np.nanmedian(kwargs["skySubtractedFrame"].data) > 0 else "B"
            isTraced = self.position in traced
            self.orderPixelTable = tables[self.position] if isTraced else None
            self.detectedFraction = (detectedFractions or {}).get(self.position)

        def extract(self) -> tuple[Any, Any, Any, Any, Any]:
            if self.detectedFraction is not None:
                row = {"qc_name": "SAMPLES DET FRAC", "qc_value": self.detectedFraction}
                recipe.qc = pd.concat([recipe.qc, pd.DataFrame([row])], ignore_index=True)
            if self.orderPixelTable is None:
                return recipe.qc, recipe.products, None, None, None
            return recipe.qc, recipe.products, spectra[self.position], JOINS[self.position], "extraction.fits"

    def stack(frames: Any, **_: Any) -> CountedStack:
        frame = synthetic_ccd(shape=SHAPE, prepared=True)
        frame.data = np.full(SHAPE, LEVELS[frames[0]]) + (0.0 if objects is None else objects[frames[0]])
        return CountedStack(frame, StackCounts(np.zeros(SHAPE, dtype=np.uint16), np.full(SHAPE, 2, dtype=np.uint16)))

    def pass_through(**kwargs: Any) -> Any:
        return kwargs["qcTable"]

    nodModule = import_module("soxspipe.recipes.soxs_nod")
    monkeypatch.setattr(import_module("soxspipe.commonutils"), "horne_extraction", StubExtractor)
    monkeypatch.setattr(nodModule, "generic_quality_checks", pass_through)
    monkeypatch.setattr(nodModule, "spectroscopic_image_quality_checks", pass_through)
    monkeypatch.setattr(import_module("soxspipe.commonutils.toolkit"), "add_snr_efficiency_qcs", pass_through)
    monkeypatch.setattr(recipe, "clip_and_stack_with_counts", stack)
    monkeypatch.setattr(recipe, "_record_host_contamination", lambda *_: None)
    install_synthetic_map(monkeypatch, lambda: DETECTOR_PARAMS)
    return recipe


def _reduce(recipe: Any) -> None:
    """Run the stacked pass and the last product writes, in the order ``produce_product`` makes them."""
    stacked = recipe._reduce_stacked_ab_pair(["A", "A"], ["B", "B"], "orders.fits", False, frameNames=NAMES)
    recipe._write_rectified_2d_products(stacked.rectified)
    recipe._report_unwritten_2d()


def _provenance(path: Path) -> list[str]:
    header = fits.getheader(path, 0)
    return [header[f"PROV{index}"] for index in range(1, 10) if f"PROV{index}" in header]


def _flux(path: Path) -> np.ndarray:
    flux = fits.getdata(path, "FLUX")
    return flux[np.isfinite(flux) & (flux != 0)]


def _warnings(log: Any) -> list[str]:
    return [str(message) for level, message in log.messages if level == "warning"]


@pytest.mark.parametrize(
    ("traced", "frames", "sign", "join"),
    [
        ("B", PROVENANCE["B"], -1, JOINS["B"]),
        ("A", PROVENANCE["A"], 1, JOINS["A"]),
        ("AB", [*PROVENANCE["A"], *PROVENANCE["B"]], 1, JOINS["B"]),
    ],
    ids=["b-only", "a-only", "both"],
)
def test_the_1d_and_2d_spectra_of_a_science_nod_list_the_frames_of_the_positions_with_a_trace(
    log: Any,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    traced: str,
    frames: list[str],
    sign: int,
    join: dict[str, float],
) -> None:
    # ARRANGE
    recipe = _nod(log, tmp_path, monkeypatch, traced, "soxs-nod")
    merges: list[Any] = []
    merge = recipe._merge_rectified
    monkeypatch.setattr(recipe, "_merge_rectified", lambda kept, joins: merges.append(joins) or merge(kept, joins))

    # ACT
    _reduce(recipe)

    # ASSERT
    spectrum, image = tmp_path / "SYNTHETIC_SPECTRUM.fits", tmp_path / "SYNTHETIC_2D.fits"
    assert _provenance(spectrum) == frames
    assert _provenance(image) == frames
    assert np.sign(np.median(_flux(image))) == sign
    assert merges == [join]
    assert recipe.unwrittenProducts == ()
    # THE TRACE TABLES OF THIS HARNESS HOLD NO SLIT POSITIONS, SO THE ORDERS ARE PLACED UNCORRECTED (DY-2649)
    about2d = [message for message in _warnings(log) if "2D" in message]
    assert len(about2d) == 1
    assert "uncorrected" in about2d[0]


def test_a_standard_with_a_trace_in_b_only_lists_the_b_frames_and_has_no_2d_spectrum_or_warning(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: A STANDARD STAR HAS NO 2D SPECTRUM BY DESIGN, SO NONE IS MISSING
    recipe = _nod(log, tmp_path, monkeypatch, "B", "soxs-nod-std")

    # ACT
    _reduce(recipe)

    # ASSERT
    assert _provenance(tmp_path / "SYNTHETIC_SPECTRUM.fits") == PROVENANCE["B"]
    assert not (tmp_path / "SYNTHETIC_2D.fits").exists()
    assert recipe.unwrittenProducts == ()
    assert not any("2D" in message for message in _warnings(log))


def test_a_nod_whose_2d_spectrum_cannot_be_merged_warns_and_names_the_missing_file(
    log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE 2D SPECTRUM IS LOST AFTER THE EXTRACTION, SO THE 1D SPECTRUM IS STILL GOOD
    recipe = _nod(log, tmp_path, monkeypatch, "B", "soxs-nod")
    monkeypatch.setattr(recipe, "_merge_rectified", lambda *_: None)

    # ACT
    _reduce(recipe)

    # ASSERT
    assert (tmp_path / "SYNTHETIC_SPECTRUM.fits").is_file()
    assert recipe.unwrittenProducts == ("SYNTHETIC_2D.fits",)
    assert sum("SYNTHETIC_2D.fits" in message for message in _warnings(log)) == 1
