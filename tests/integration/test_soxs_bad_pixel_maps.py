"""The shipped SOXS bad-pixel maps, read the way a recipe reads them (DY-1337)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from astropy import units as u
from astropy.io import fits
from astropy.nddata import CCDData

from soxspipe.commonutils import detector_lookup
from soxspipe.recipes import base_recipe

pytestmark = pytest.mark.integration

MAP_FOLDER = Path(__file__).resolve().parents[2] / "soxspipe" / "resources" / "static_calibrations" / "soxs"
RAW_SHAPE = {"NIR": (2048, 2048), "VIS": (4096, 908)}
# PIXELS THAT ARE BOTH HOT AND LOW COUNT ONCE IN THE TOTAL
NIR_HOT, NIR_LOW, NIR_BAD = 462, 398, 819
# THE TWO HOT PIXELS AND THE LOW-RESPONSE PAIR OF THE VIS 1x1 MAP, AS (ROW, COLUMN) OF THE TRIMMED FRAME
VIS_HOT = [(323, 586), (2055, 169)]
VIS_LOW = [(2354, 304), (2354, 305)]


def _recipe(log: object, arm: str, binx: int, biny: int, calibrationRoot: Path = MAP_FOLDER) -> base_recipe:
    """A recipe with the real SOXS detector parameters and only the attributes the trim and the map read need."""
    recipe = base_recipe.__new__(base_recipe)
    recipe.log = log
    recipe.kw = lambda name: {"WIN_BINX": "BINX", "WIN_BINY": "BINY"}[name]
    recipe.arm = arm
    recipe.inst = "SOXS"
    recipe.detectorParams = {
        **detector_lookup(log=log, settings={"instrument": "soxs"}).get(arm),
        "binning": [biny, binx],
    }
    recipe.calibrationRootPath = str(calibrationRoot)
    return recipe


def _mask_of_a_raw_frame(recipe: base_recipe, arm: str, binx: int, biny: int) -> tuple[np.ndarray, tuple[int, ...]]:
    """The mask the recipe gives a blank raw frame, and the shape of that frame after the trim."""
    rows, cols = RAW_SHAPE[arm]
    raw = CCDData(np.zeros((rows // biny, cols // binx), dtype=np.float32), unit=u.adu)
    if arm == "VIS":
        raw.header["BINX"], raw.header["BINY"] = binx, biny
    trimmed = recipe._trim_frame(raw)
    return np.asarray(recipe._bad_pixel_mask(trimmed)), trimmed.shape


@pytest.mark.parametrize(
    ("arm", "binx", "biny", "shape", "flagged"),
    [
        ("NIR", 1, 1, (2040, 2040), NIR_BAD),
        ("VIS", 1, 1, (4096, 808), 4),
        ("VIS", 2, 1, (4096, 404), 3),
        ("VIS", 2, 2, (2048, 404), 3),
    ],
)
def test_each_shipped_map_fits_the_trimmed_frame_and_flags_its_pixels(
    log: object, arm: str, binx: int, biny: int, shape: tuple[int, int], flagged: int
) -> None:
    mask, frameShape = _mask_of_a_raw_frame(_recipe(log, arm, binx, biny), arm, binx, biny)

    assert mask.shape == frameShape == shape
    assert mask.dtype == bool
    assert int(mask.sum()) == flagged


def test_the_vis_map_flags_the_four_measured_pixels() -> None:
    with fits.open(MAP_FOLDER / "BP_MAP_RP_VIS_1x1.fits") as hdus:
        reason = hdus["REASON"].data

    assert [tuple(map(int, pixel)) for pixel in np.argwhere(reason == 1)] == VIS_HOT
    assert [tuple(map(int, pixel)) for pixel in np.argwhere(reason == 4)] == VIS_LOW


@pytest.mark.parametrize(("binx", "biny"), [(2, 1), (2, 2)])
def test_the_binned_vis_maps_flag_the_pixels_over_the_1x1_ones(binx: int, biny: int) -> None:
    binned = fits.getdata(MAP_FOLDER / f"BP_MAP_RP_VIS_{binx}x{biny}.fits")

    expected = {(row // biny, col // binx) for row, col in VIS_HOT + VIS_LOW}
    assert {tuple(map(int, pixel)) for pixel in np.argwhere(binned)} == expected


def test_the_nir_map_counts_its_pixels_per_reason() -> None:
    with fits.open(MAP_FOLDER / "BP_MAP_RP_NIR.fits") as hdus:
        bad, reason, header = hdus[0].data, hdus["REASON"].data, hdus[0].header

    assert int((reason & 1 > 0).sum()) == header["NHOT"] == NIR_HOT
    assert int((reason & 4 > 0).sum()) == header["NLOW"] == NIR_LOW
    np.testing.assert_array_equal(bad > 0, reason > 0)
    assert header["TICKET"] == "DY-1337"


def test_the_map_loader_reads_the_primary_image_and_ignores_the_reason_image(log: object, tmp_path: Path) -> None:
    # ARRANGE: THE PRIMARY FLAGS ONE PIXEL AND THE REASON IMAGE ANOTHER
    primary = np.zeros((2040, 2040), dtype=np.float32)
    reason = np.zeros((2040, 2040), dtype=np.uint8)
    primary[10, 20] = 1
    reason[30, 40] = 4
    fits.HDUList([fits.PrimaryHDU(primary), fits.ImageHDU(reason, name="REASON")]).writeto(
        tmp_path / "BP_MAP_RP_NIR.fits"
    )

    # ACT
    mask, _ = _mask_of_a_raw_frame(_recipe(log, "NIR", 1, 1, calibrationRoot=tmp_path), "NIR", 1, 1)

    # ASSERT
    assert np.argwhere(mask).tolist() == [[10, 20]]
