"""The master bias, dark and flat recipes record why each pixel is bad as QUAL reason bits (DY-1322).

The bias and dark stacks run for real on synthetic frames: every masked pixel was clipped, so it carries the hot- or
cold-pixel bit, and a pixel in the bad-pixel map carries that bit as well. The flat masking records the bad-pixel map,
the upstream master bits, low sensitivity and the order edge, and the UV stitch carries each lamp's bits.
"""

from __future__ import annotations

from importlib import import_module
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest
from astropy import units as u
from astropy.io import fits
from astropy.nddata import CCDData, StdDevUncertainty

from soxspipe.commonutils.keyword_lookup import keyword_lookup
from soxspipe.commonutils.master_qual import MASTER_QUAL_DTYPE, check_qual_matches_mask
from soxspipe.commonutils.qual_bits import (
    QUAL_BAD_PIXEL_MAP,
    QUAL_COLD_PIXEL,
    QUAL_HOT_PIXEL,
    QUAL_LOW_SENSITIVITY,
    QUAL_ORDER_EDGE,
)
from soxspipe.recipes.soxs_mbias import soxs_mbias
from soxspipe.recipes.soxs_mdark import soxs_mdark
from tests.factories import instrument_header, product_table, qc_table
from tests.unit.test_mflat_helpers import _frame as _flat_frame
from tests.unit.test_mflat_helpers import _recipe as _flat_recipe
from tests.unit.test_mflat_helpers import _stitch_lamps

pytestmark = pytest.mark.unit

mflatModule = import_module("soxspipe.recipes.soxs_mflat")

SHAPE = (30, 30)
HOT_PIXEL = (5, 7)
COLD_PIXEL = (12, 20)
MAP_ONLY_PIXEL = (25, 25)


class _Frames:
    """Expose the image-collection surface the bias and dark stacks read."""

    def __init__(self, frames: list[CCDData]) -> None:
        self.files = [f"frame_{index}.fits" for index in range(len(frames))]
        self._frames = frames

    def ccds(self, *, ccd_kwargs: dict[str, str]) -> list[CCDData]:
        return self._frames


def _raw_frames(dprType: str) -> list[CCDData]:
    """Three frames with one hot and one cold pixel, and a bad-pixel map flagging the hot pixel and one normal pixel."""
    badPixelMap = np.zeros(SHAPE, dtype=bool)
    badPixelMap[HOT_PIXEL] = badPixelMap[MAP_ONLY_PIXEL] = True
    frames = []
    for seed in range(3):
        data = np.random.default_rng(seed).normal(20.0, 3.0, size=SHAPE).astype(np.float32)
        data[HOT_PIXEL] = 4000.0
        data[COLD_PIXEL] = -4000.0
        frames.append(
            CCDData(
                data,
                unit=u.electron,
                meta=instrument_header(overrides={"DPR_TYPE": dprType}),
                mask=badPixelMap.copy(),
                uncertainty=StdDevUncertainty(np.full(SHAPE, 3.0), unit=u.electron),
            )
        )
    return frames


def _stack_recipe(recipeClass: type, log: Any, dprType: str) -> Any:
    """Return the state the bias or dark stack reads, around three synthetic frames."""
    recipe = recipeClass.__new__(recipeClass)
    recipe.log = log
    recipe.arm = "VIS"
    recipe.settings = {"instrument": "soxs"}
    recipe.kw = keyword_lookup(log=log, settings=recipe.settings).get
    recipe.imageType = dprType
    recipe.debug = False
    recipe.verbose = False
    recipe.qc = qc_table().iloc[0:0].copy()
    recipe.products = product_table().iloc[0:0].copy()
    recipe.recipeSettings = {
        "frame-clipping-sigma": 3,
        "frame-clipping-iterations": 3,
        "stacked-clipping-sigma": 5,
        "stacked-clipping-iterations": 3,
    }
    recipe.inputFrames = _Frames(_raw_frames(dprType))
    return recipe


@pytest.mark.parametrize(
    ("recipeClass", "dprType", "combine"),
    [(soxs_mbias, "BIAS", "_combine_bias_frames"), (soxs_mdark, "DARK", "_combine_dark_frames")],
)
def test_master_bias_and_dark_record_clip_and_bad_pixel_map_bits(
    log: Any, recipeClass: type, dprType: str, combine: str
) -> None:
    """The hot pixel carries hot and bad-pixel-map bits, the cold pixel the cold bit, and QUAL follows the mask."""
    # ARRANGE
    recipe = _stack_recipe(recipeClass, log, dprType)

    # ACT
    master = getattr(recipe, combine)()[0]

    # ASSERT
    qual = recipe.masterQual
    assert qual.dtype == MASTER_QUAL_DTYPE
    assert qual[HOT_PIXEL] == QUAL_HOT_PIXEL | QUAL_BAD_PIXEL_MAP
    assert qual[COLD_PIXEL] == QUAL_COLD_PIXEL
    check_qual_matches_mask(qual, master.mask)
    # THE FRAME CLIP REPLACES THE BAD-PIXEL MAP, SO A NORMAL PIXEL IN THE MAP STAYS GOOD, AS BEFORE
    assert not master.mask[MAP_ONLY_PIXEL]
    assert qual[MAP_ONLY_PIXEL] == 0
    assert set(np.unique(qual)) <= {0, QUAL_HOT_PIXEL, QUAL_COLD_PIXEL, QUAL_HOT_PIXEL | QUAL_BAD_PIXEL_MAP}


def _orders() -> pd.DataFrame:
    """One order across columns 1 to 3 of rows 0 to 4."""
    return pd.DataFrame({"order": [10] * 5, "xcoord_edgeup": [4] * 5, "xcoord_edgelow": [1] * 5, "ycoord": range(5)})


def test_master_flat_masking_records_every_reason(log: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    """Map, upstream, low-sensitivity and order-edge bits land on the right pixels, two reasons giving both bits."""
    # ARRANGE
    recipe = _flat_recipe(log)
    monkeypatch.setattr(mflatModule, "unpack_order_table", lambda **kwargs: (None, _orders(), None))
    monkeypatch.setattr(mflatModule, "quicklook_image", lambda **kwargs: None)
    frame = _flat_frame(np.full((5, 5), 10.0))
    frame.data[2, 2] = 0.0
    # (0, 0) IS IN THE BAD-PIXEL MAP; (4, 4) IS FLAGGED BY THE MASTER BIAS; (3, 4) WAS CLIPPED IN THE STACK
    frame.mask[0, 0] = frame.mask[4, 4] = frame.mask[3, 4] = True
    recipe.detectorBadPixels = np.zeros((5, 5), dtype=bool)
    recipe.detectorBadPixels[0, 0] = True
    recipe.upstreamQual = np.zeros((5, 5), dtype=MASTER_QUAL_DTYPE)
    recipe.upstreamQual[4, 4] = QUAL_HOT_PIXEL

    # ACT
    masked = recipe.mask_low_sens_pixels(frame, "orders.fits", writeQC=False)

    # ASSERT
    qual = recipe.masterQual
    assert qual[0, 0] == QUAL_BAD_PIXEL_MAP
    assert qual[4, 4] == QUAL_HOT_PIXEL
    assert qual[3, 4] == QUAL_COLD_PIXEL
    assert qual[2, 2] == QUAL_LOW_SENSITIVITY | QUAL_ORDER_EDGE
    check_qual_matches_mask(qual, masked.mask)


def test_uv_stitch_passes_each_lamps_bits_on_its_side_of_the_stitch(log: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    """The final masking inherits the D-lamp bits left of the stitch in row 1 and the QTH-lamp bits elsewhere."""
    # ARRANGE
    recipe = _flat_recipe(log)
    recipe.settings = {}
    recipe.sofName = "UVB"
    recipe.startNightDate = "2024-01-01"
    recipe.binRatioX = recipe.binRatioY = 1
    lamps = _stitch_lamps(dEdges=None, qEdges=None)
    for tag, bit in (("_DLAMP", QUAL_HOT_PIXEL), ("_QLAMP", QUAL_COLD_PIXEL)):
        lamps[tag].masterFlat.mask[:] = True
        lamps[tag] = mflatModule.lamp_products(
            orderTablePath=lamps[tag].orderTablePath,
            masterFlat=lamps[tag].masterFlat,
            qual=np.full((4, 6), bit, dtype=MASTER_QUAL_DTYPE),
        )
    recipe.lampProducts = lamps
    edgePixels = pd.DataFrame({"order": [11], "xcoord_edgeup": [1], "ycoord": [1]})
    monkeypatch.setattr(mflatModule, "unpack_order_table", lambda **kwargs: (None, edgePixels, None))
    monkeypatch.setattr(mflatModule, "quicklook_image", lambda **kwargs: None)

    class FakeEdges:
        def __init__(self, **kwargs: object) -> None:
            self.qc = kwargs["qcTable"]

        def get(self) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, int]]:
            products = pd.DataFrame({"product_label": ["ORDER_LOC"], "file_path": ["edges.fits"]})
            return products, self.qc, {"detected": 1}

    monkeypatch.setattr(mflatModule, "detect_order_edges", FakeEdges)
    captured: dict[str, np.ndarray] = {}

    def fake_mask(frame: CCDData, orderTablePath: str, inheritedQual: np.ndarray | None = None) -> CCDData:
        captured["qual"] = inheritedQual
        return frame

    recipe.mask_low_sens_pixels = fake_mask
    orderFluxes = pd.DataFrame({"order": [10, 11], "_QLAMP": [10.0, 5.0], "_DLAMP": [9.0, 10.0]})

    # ACT
    recipe.stitch_uv_mflats(orderFluxes, "original.fits")

    # ASSERT: THE STITCH POSITION IS COLUMN 5 OF ROW 1 (EDGE 1 PLUS 4)
    expected = np.full((4, 6), QUAL_COLD_PIXEL, dtype=MASTER_QUAL_DTYPE)
    expected[1, :5] = QUAL_HOT_PIXEL
    np.testing.assert_array_equal(captured["qual"], expected)


class _Masters:
    """Return the master files of each category, as the image collection does."""

    def __init__(self, pathsByCategory: dict[str, list[str]]) -> None:
        self._pathsByCategory = pathsByCategory
        self.files: list[str] = []

    def filter(self, **filters: str) -> _Masters:
        found = _Masters({})
        found.files = self._pathsByCategory.get(filters["PRO_CATG"], [])
        return found

    def files_filtered(self, *, include_path: bool) -> list[str]:
        assert include_path
        return list(self.files)


def test_upstream_master_bits_are_ored_and_a_boolean_master_adds_none(log: Any, tmp_path: Path) -> None:
    """The master bias bits carry over and an older boolean master dark records no reason."""
    # ARRANGE
    biasQual = np.zeros((2, 2), dtype=np.int32)
    biasQual[0, 0] = QUAL_HOT_PIXEL | QUAL_BAD_PIXEL_MAP
    darkQual = np.zeros((2, 2), dtype=np.uint8)
    darkQual[1, 1] = 1
    paths = {}
    for name, qual in (("MASTER_BIAS_VIS", biasQual), ("MASTER_DARK_VIS", darkQual)):
        path = tmp_path / f"{name}.fits"
        fits.HDUList([fits.PrimaryHDU(np.zeros((2, 2))), fits.ImageHDU(qual, name="QUAL")]).writeto(path)
        paths[name] = [str(path)]
    recipe = mflatModule.soxs_mflat.__new__(mflatModule.soxs_mflat)
    recipe.arm = "VIS"
    recipe.inputFrames = _Masters(paths)

    # ACT
    upstream = recipe._upstream_master_qual(lambda key: key, (2, 2))

    # ASSERT
    assert upstream.tolist() == [[QUAL_HOT_PIXEL | QUAL_BAD_PIXEL_MAP, 0], [0, 0]]
