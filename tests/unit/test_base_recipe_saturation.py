"""Unit tests for the saturated-pixel mask of frame preparation and the saturation QCs of a recipe (DY-2721).

The ``N SATURATED TRACE`` row is added by the extraction into the recipe's QC table; the tests here check that the
recipe's ``qc-acceptable-ranges`` then fail or pass it.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest
from astropy import units as u
from astropy.io import fits
from astropy.nddata import CCDData

from soxspipe.commonutils.horne_extraction import horne_extraction
from soxspipe.commonutils.saturation import (
    SATURATED_PIXELS_QC,
    SATURATED_TRACE_QC,
    count_saturated_trace_pixels,
    order_trace,
    saturated_frame,
    saturated_pixel_mask,
)
from tests.factories.prepared_frames import bad_pixel_map_file as _bad_pixel_map
from tests.factories.prepared_frames import prepare_frame_recipe
from tests.factories.prepared_frames import raw_frame_file as _raw_frame
from tests.factories.shipped_settings import shipped_settings

pytestmark = pytest.mark.unit

VIS_LEVEL = 65535.0
NIR_LEVEL = 45000.0
MJD = 60829.06


def _recipe(log: Any, tmpPath: Path, *, recipeName: str, arm: str = "VIS", **params: Any) -> Any:
    """A bare recipe that prepares a synthetic 8x8 frame, with saturation detector parameters."""
    recipe = prepare_frame_recipe(log, tmpPath, recipeName=recipeName, arm=arm)
    recipe.detectorParams = {**recipe.detectorParams, **params}
    recipe.saturatedFrames = ()
    return recipe


def _raw_frame_with(tmpPath: Path, data: np.ndarray) -> str:
    """A synthetic raw object frame in ADU holding the given 8x8 data."""
    rawPath = _raw_frame(tmpPath, dprType="OBJECT", MJDOBS=MJD)
    with fits.open(rawPath, mode="update") as hdul:
        hdul[0].data = data.astype(np.float32)
    return rawPath


def _prepared_mask(path: str) -> np.ndarray:
    return CCDData.read(path, hdu=0, unit=u.electron, hdu_uncertainty="ERRS", hdu_mask="QUAL").mask


def test_a_science_recipe_masks_saturated_vis_pixels_and_keeps_their_record(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    _bad_pixel_map(tmp_path / "calibrations")
    recipe = _recipe(log, tmp_path, recipeName="soxs-stare", saturation=VIS_LEVEL)
    data = np.full((8, 8), 1000.0)
    data[2, 3] = VIS_LEVEL
    data[5, 5] = VIS_LEVEL
    rawPath = _raw_frame_with(tmp_path, data)

    # ACT
    preparedPath = recipe._prepare_single_frame(rawPath)

    # ASSERT
    mask = _prepared_mask(preparedPath)
    assert mask[2, 3] and mask[5, 5]
    assert mask.sum() == 2
    (record,) = recipe.saturatedFrames
    assert record.key == MJD
    assert record.pixelCount == 2
    assert record.mask.sum() == 2


def test_nir_holes_next_to_saturated_pixels_are_masked(log: Any, tmp_path: Path) -> None:
    # ARRANGE: A SATURATED NIR CORE WITH A HOLE NEAR 0 IN ITS MIDDLE
    _bad_pixel_map(tmp_path / "calibrations")
    recipe = _recipe(log, tmp_path, recipeName="soxs-stare", arm="NIR", saturation=NIR_LEVEL)
    recipe.detectorParams["saturation-holes"] = True
    data = np.full((8, 8), 200.0)
    data[2:5, 2:5] = 47000.0
    data[3, 3] = 12.0
    rawPath = _raw_frame_with(tmp_path, data)

    # ACT
    preparedPath = recipe._prepare_single_frame(rawPath)

    # ASSERT
    mask = _prepared_mask(preparedPath)
    assert mask[3, 3]
    assert mask[2:5, 2:5].all()
    assert mask.sum() == 9


def test_a_vis_lamp_flat_recipe_keeps_the_saturated_pixels_without_masking_them(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    _bad_pixel_map(tmp_path / "calibrations")
    recipe = _recipe(log, tmp_path, recipeName="soxs-mflat", saturation=VIS_LEVEL)
    data = np.full((8, 8), 1000.0)
    data[0, 0:3] = VIS_LEVEL
    rawPath = _raw_frame_with(tmp_path, data)

    # ACT
    preparedPath = recipe._prepare_single_frame(rawPath)

    # ASSERT -- THE MASK IS KEPT SO THE MASTER FLAT CAN COUNT THE SATURATED IN-ORDER PIXELS (DY-2749)
    assert _prepared_mask(preparedPath).sum() == 0
    (record,) = recipe.saturatedFrames
    assert (record.key, record.pixelCount) == (MJD, 3)
    assert np.array_equal(np.nonzero(record.mask), (np.array([0, 0, 0]), np.array([0, 1, 2])))


def test_a_nir_lamp_flat_recipe_counts_saturated_pixels_without_keeping_them(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    _bad_pixel_map(tmp_path / "calibrations")
    recipe = _recipe(log, tmp_path, recipeName="soxs-mflat", arm="NIR", saturation=NIR_LEVEL)
    data = np.full((8, 8), 1000.0)
    data[0, 0:3] = NIR_LEVEL
    rawPath = _raw_frame_with(tmp_path, data)

    # ACT
    preparedPath = recipe._prepare_single_frame(rawPath)

    # ASSERT
    assert _prepared_mask(preparedPath).sum() == 0
    assert recipe.saturatedFrames == (saturated_frame(MJD, 3, None),)


@pytest.mark.parametrize(
    ("recipeName", "params"),
    [("soxs-mbias", {"saturation": VIS_LEVEL}), ("soxs-stare", {})],
    ids=["a recipe that does not look", "an arm with no saturation level"],
)
def test_no_saturation_is_looked_for_when_the_recipe_or_arm_has_none(
    log: Any, tmp_path: Path, recipeName: str, params: dict[str, Any]
) -> None:
    # ARRANGE
    _bad_pixel_map(tmp_path / "calibrations")
    recipe = _recipe(log, tmp_path, recipeName=recipeName, **params)
    data = np.full((8, 8), VIS_LEVEL)
    rawPath = _raw_frame_with(tmp_path, data)

    # ACT
    preparedPath = recipe._prepare_single_frame(rawPath)

    # ASSERT
    assert _prepared_mask(preparedPath).sum() == 0
    assert recipe.saturatedFrames == ()


SCIENCE_RECIPES = ["soxs-stare", "soxs-nod", "soxs-offset"]
STANDARD_RECIPES = ["soxs-stare-std", "soxs-nod-std"]


def _science_recipe(log: Any, tmp_path: Path, arm: str = "vis", recipeName: str = "soxs-stare") -> Any:
    """A bare recipe with the shipped SOXS QC ranges of the recipe and arm, and no QC rows."""
    recipe = _recipe(log, tmp_path, recipeName=recipeName, saturation=VIS_LEVEL)
    recipe.inst = "xsh"
    # THE QC TABLE A RECIPE STARTS WITH
    recipe.qc, recipe.products = recipe._empty_qc_and_product_tables(pd)
    recipe.dateObs = "2025-06-03T01:33:41"
    # A SCIENCE ARM MAY HAVE NO RANGES AT ALL
    armSettings = shipped_settings("soxs_default_settings.yaml")[recipeName][arm]
    recipe.recipeSettings = {"qc-acceptable-ranges": armSettings.get("qc-acceptable-ranges", {})}
    return recipe


def _flags(recipe: Any) -> dict[str, tuple[Any, str]]:
    recipe.flag_poor_data()
    rows = recipe.qc.drop_duplicates(subset=["qc_name", "qc_order"], keep="last")
    return {row.qc_name: (row.qc_value, row.qc_flag) for row in rows.itertuples()}


def _record_trace_count(recipe: Any, traceCount: int) -> None:
    """Let a bare extractor add its ``N SATURATED TRACE`` row to the recipe's QC table, as an extraction does."""
    extractor = horne_extraction.__new__(horne_extraction)
    extractor.qc = recipe.qc
    extractor.recipeName = recipe.recipeName
    extractor.dateObs = recipe.dateObs
    extractor.saturatedTraceCount = traceCount
    extractor._record_saturated_trace_qc()
    recipe.qc = extractor.qc


def _synthetic_vis_trace_count(saturatedRows: int) -> int:
    """The saturated-trace count of a synthetic VIS frame whose trace core saturates over ``saturatedRows`` rows."""
    nRows, nCols = 60, 21
    raw = np.full((nRows, nCols), 2000.0)
    raw[20 : 20 + saturatedRows, 9:12] = VIS_LEVEL
    slitImage = np.tile((np.arange(nCols) - 10) * 0.28, (nRows, 1))
    wavelengthImage = np.tile((600.0 + 0.01 * np.arange(nRows))[:, None], (1, nCols))
    orderImage = np.ones((nRows, nCols))
    traces = {1: order_trace(np.array([0.0]), 600.0, 601.0)}
    return count_saturated_trace_pixels(
        saturated_pixel_mask(raw, VIS_LEVEL), orderImage, wavelengthImage, slitImage, traces, dispersionAxis="y"
    )


@pytest.mark.parametrize("arm", ["vis", "nir"])
@pytest.mark.parametrize("recipeName", STANDARD_RECIPES)
def test_a_standard_whose_trace_saturates_over_ten_dispersion_pixels_fails(
    log: Any, tmp_path: Path, arm: str, recipeName: str
) -> None:
    # ARRANGE
    recipe = _science_recipe(log, tmp_path, arm, recipeName)
    traceCount = _synthetic_vis_trace_count(saturatedRows=12)

    # ACT
    _record_trace_count(recipe, traceCount)

    # ASSERT
    assert _flags(recipe)[SATURATED_TRACE_QC] == (12, "fail")


@pytest.mark.parametrize("arm", ["vis", "nir"])
@pytest.mark.parametrize("recipeName", SCIENCE_RECIPES)
def test_a_science_frame_whose_trace_saturates_over_ten_dispersion_pixels_passes(
    log: Any, tmp_path: Path, arm: str, recipeName: str
) -> None:
    # ARRANGE: A SCIENCE FRAME WARNS ON A SATURATED TRACE BUT DOES NOT FAIL (DY-2721 RULING 2026-12-11)
    recipe = _science_recipe(log, tmp_path, arm, recipeName)
    traceCount = _synthetic_vis_trace_count(saturatedRows=12)

    # ACT
    _record_trace_count(recipe, traceCount)

    # ASSERT
    assert _flags(recipe)[SATURATED_TRACE_QC] == (12, "pass")


def test_a_saturated_cosmic_ray_blob_of_fewer_than_ten_dispersion_pixels_passes(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    recipe = _science_recipe(log, tmp_path)
    traceCount = _synthetic_vis_trace_count(saturatedRows=3)

    # ACT
    _record_trace_count(recipe, traceCount)

    # ASSERT
    assert _flags(recipe)[SATURATED_TRACE_QC] == (3, "pass")


def test_the_pixel_count_is_the_most_saturated_frame_and_never_fails(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    recipe = _science_recipe(log, tmp_path)
    recipe.saturatedFrames = (saturated_frame(1.0, 220664, None), saturated_frame(2.0, 8, None))

    # ACT
    recipe._record_saturated_pixels_qc()

    # ASSERT
    flags = _flags(recipe)
    assert flags[SATURATED_PIXELS_QC] == (220664, "pass")
    assert SATURATED_TRACE_QC not in flags


def test_a_later_extraction_with_fewer_hits_keeps_the_largest_trace_count(log: Any, tmp_path: Path) -> None:
    # ARRANGE: THE A-B EXTRACTION OF A NOD STANDARD HITS THE TRACE 15 TIMES, THE B-A EXTRACTION 2 TIMES
    recipe = _science_recipe(log, tmp_path, recipeName="soxs-nod-std")

    # ACT
    _record_trace_count(recipe, 15)
    _record_trace_count(recipe, 2)

    # ASSERT
    assert _flags(recipe)[SATURATED_TRACE_QC] == (15, "fail")


def test_the_mask_and_count_of_named_frames_come_from_their_mjd(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    recipe = _science_recipe(log, tmp_path)
    first = np.zeros((2, 2), dtype=bool)
    first[0, 0] = True
    second = np.ones((2, 2), dtype=bool)
    recipe.saturatedFrames = (saturated_frame(1.0, 1, first), saturated_frame(2.0, 4, second))
    frame = CCDData(np.zeros((2, 2)), unit=u.electron)
    frame.header["MJDOBS"] = 1.0

    # ACT
    mask = recipe._saturated_mask([frame])
    recipe._record_saturated_pixels_qc([frame])

    # ASSERT
    assert mask.tolist() == first.tolist()
    assert recipe._saturated_mask().all()
    assert _flags(recipe)[SATURATED_PIXELS_QC] == (1, "pass")


@pytest.mark.parametrize("recipeName", ["soxs-disp-solution", "soxs-spat-solution"])
def test_a_nir_arc_recipe_keeps_the_saturated_pixels_without_masking_them(
    log: Any, tmp_path: Path, recipeName: str
) -> None:
    # ARRANGE: A SATURATED CORE WITH A HOLE (DY-2722)
    _bad_pixel_map(tmp_path / "calibrations")
    recipe = _recipe(log, tmp_path, recipeName=recipeName, arm="NIR", saturation=NIR_LEVEL)
    recipe.detectorParams["saturation-holes"] = True
    data = np.full((8, 8), 200.0)
    data[2:5, 2:5] = 47000.0
    data[3, 3] = 12.0
    rawPath = _raw_frame_with(tmp_path, data)

    # ACT
    preparedPath = recipe._prepare_single_frame(rawPath)

    # ASSERT
    prepared = CCDData.read(preparedPath, hdu=0, unit=u.electron, hdu_uncertainty="ERRS", hdu_mask="QUAL")
    assert prepared.mask.sum() == 0
    arcMask = recipe._saturated_mask([prepared])
    assert arcMask[2:5, 2:5].all()
    assert arcMask.sum() == 9


def test_a_vis_arc_recipe_does_not_look_for_saturated_pixels(log: Any, tmp_path: Path) -> None:
    # ARRANGE
    _bad_pixel_map(tmp_path / "calibrations")
    recipe = _recipe(log, tmp_path, recipeName="soxs-disp-solution", saturation=VIS_LEVEL)
    rawPath = _raw_frame_with(tmp_path, np.full((8, 8), VIS_LEVEL))

    # ACT
    recipe._prepare_single_frame(rawPath)

    # ASSERT
    assert recipe.saturatedFrames == ()
    assert recipe._saturated_mask() is None
