"""QUAL_MASKED_PIXEL and QUAL_CLIP_REJECTED need more than a set share of the extraction weight of a bin (DY-2741).

An optimal extraction gives each slice a masked share and a clip-rejected share: the Horne weight (profile squared over
variance) of the affected pixels over the weight of every contributing pixel. The merge averages each share with the
weights of the flux, and tests the share of the bin once against ``qual-weight-threshold``.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.horne_extraction import (
    _slice_quality,
    compute_boxcar_extractions,
    compute_extractions,
    extract_single_order,
    read_qual_weight_threshold,
)
from soxspipe.commonutils.log_wavelength_grid import grid_index
from soxspipe.commonutils.qual_bits import (
    CLIP_REJECTED_SHARE_COLUMN,
    MASKED_SHARE_COLUMN,
    QUAL_CLIP_REJECTED,
    QUAL_MASKED_PIXEL,
    QUAL_SLIT_EDGE,
    SLICE_SHARE_COLUMNS,
)
from tests.factories import soxs_merge_extractor

pytestmark = pytest.mark.unit

PROFILE = np.array([0.1, 0.2, 0.4, 0.2, 0.1])
WEIGHTS = PROFILE**2 / np.sum(PROFILE**2)
NIR_STEP_KMS = 13.16
BITS = [QUAL_MASKED_PIXEL, QUAL_CLIP_REJECTED]
# THE POSITION OF THE SLICE AT 1005.0 NM, AND THE WAVELENGTH WHERE IT MEETS THE NEXT SLICE
SLICE = 100
SLICE_WAVELENGTH = 1005.0
SLICE_EDGE = 1005.025


def _three_slices() -> tuple[pd.DataFrame, dict[str, np.ndarray]]:
    """Three noiseless slices with the same profile, flux and variance, and no pixel masked."""
    profile = np.tile(PROFILE[:, np.newaxis], (1, 3))
    images = {
        "fluxRaw": profile * 1000.0,
        "objectProfile": profile,
        "variance": np.full_like(profile, 4.0),
        "wavelength": np.tile(np.array([500.0, 501.0, 502.0]), (PROFILE.size, 1)),
        "mask": np.zeros_like(profile, dtype=bool),
    }
    return pd.DataFrame({"order": np.full(3, 24), "pixelScaleNm": np.full(3, 0.1)}), images


def _shares(images: dict[str, np.ndarray], slices: pd.DataFrame, column: str) -> np.ndarray:
    return compute_extractions(slices, images, order=24).extractions[column].to_numpy()


def test_the_masked_share_is_the_horne_weight_of_the_masked_pixels_over_that_of_all_pixels() -> None:
    # ARRANGE: ROW 1 OF THE MIDDLE SLICE IS MASKED
    slices, images = _three_slices()
    images["mask"][1, 1] = True

    # ACT
    result = compute_extractions(slices, images, order=24).extractions

    # ASSERT: THE qual COLUMN STILL SAYS THAT THE SLICE HAS A MASKED PIXEL, HOWEVER SMALL ITS SHARE IS
    np.testing.assert_allclose(result[MASKED_SHARE_COLUMN], [0.0, WEIGHTS[1], 0.0])
    np.testing.assert_array_equal(result[CLIP_REJECTED_SHARE_COLUMN], 0.0)
    assert result["qual"].tolist() == [0, QUAL_MASKED_PIXEL, 0]


def test_the_share_uses_the_variance_of_each_pixel() -> None:
    # ARRANGE: THE MASKED PIXEL HAS 4 TIMES THE VARIANCE OF THE OTHERS, SO A QUARTER OF THE WEIGHT
    slices, images = _three_slices()
    images["mask"][1, 1] = True
    images["variance"][1, 1] = 16.0
    expected = (WEIGHTS[1] / 4) / (1 - WEIGHTS[1] + WEIGHTS[1] / 4)

    # ACT
    shares = _shares(images, slices, MASKED_SHARE_COLUMN)

    # ASSERT
    assert shares[1] == pytest.approx(expected)


def test_a_masked_pixel_and_a_clip_reject_have_separate_shares_of_one_total() -> None:
    # ARRANGE: ROW 1 IS MASKED, AND THE RESIDUAL CLIP REJECTS A COSMIC RAY IN ROW 3
    slices, images = _three_slices()
    images["mask"][1, 1] = True
    images["fluxRaw"][3, 1] += 500.0

    # ACT
    result = compute_extractions(slices, images, order=24).extractions

    # ASSERT
    assert result[MASKED_SHARE_COLUMN].iloc[1] == pytest.approx(WEIGHTS[1])
    assert result[CLIP_REJECTED_SHARE_COLUMN].iloc[1] == pytest.approx(WEIGHTS[3])


@pytest.mark.parametrize("badVariance", [0.0, np.nan, np.inf, -1.0])
def test_a_masked_pixel_with_no_usable_variance_takes_the_median_variance_of_its_slice(badVariance: float) -> None:
    # ARRANGE
    slices, images = _three_slices()
    images["mask"][2, 1] = True
    images["variance"][2, 1] = badVariance

    # ACT
    shares = _shares(images, slices, MASKED_SHARE_COLUMN)

    # ASSERT
    np.testing.assert_allclose(shares, [0.0, WEIGHTS[2], 0.0])


def test_a_masked_pixel_outside_the_profile_or_off_the_order_has_no_share() -> None:
    # ARRANGE: ROW 0 OF SLICE 0 HAS NO PROFILE WEIGHT. ROW 4 OF SLICE 1 IS OFF THE ORDER
    slices, images = _three_slices()
    images["objectProfile"][0, 0] = 0.0
    images["fluxRaw"][4, 1] = np.nan
    images["mask"][0, 0] = images["mask"][4, 1] = True

    # ACT
    shares = _shares(images, slices, MASKED_SHARE_COLUMN)

    # ASSERT
    np.testing.assert_array_equal(shares, 0.0)


def test_a_slice_with_no_pixel_on_the_order_has_a_finite_share_of_zero() -> None:
    # ARRANGE: THE FIRST SLICE IS OFF THE ORDER, SO ITS PROFILE IS NAN. IT HAS NO FLUX, AND THE CLEAN-UP DROPS IT
    slices, images = _three_slices()
    images["fluxRaw"][:, 0] = images["objectProfile"][:, 0] = np.nan
    images["mask"][:, 0] = True

    # ACT
    qual = _slice_quality(
        images["mask"], np.zeros_like(images["mask"]), images["fluxRaw"], images["objectProfile"], images["variance"]
    )
    result = compute_extractions(slices, images, order=24).extractions

    # ASSERT
    assert all(np.isfinite(values).all() for values in qual.values())
    assert qual[MASKED_SHARE_COLUMN][0] == 0.0
    assert result["wavelengthMean"].tolist() == [501.0, 502.0]


@pytest.mark.parametrize(("layer", "value"), [("objectProfile", np.inf), ("variance", 1e-320)])
def test_a_pixel_whose_weight_would_be_infinite_gives_a_finite_share(layer: str, value: float) -> None:
    # ARRANGE
    _, images = _three_slices()
    images["mask"][1, 1] = True
    images[layer][3, 1] = value

    # ACT
    shares = _slice_quality(
        images["mask"], np.zeros_like(images["mask"]), images["fluxRaw"], images["objectProfile"], images["variance"]
    )[MASKED_SHARE_COLUMN]

    # ASSERT: A PIXEL WITH NO FINITE PROFILE HAS NO WEIGHT. ONE WITH NO USABLE VARIANCE TAKES THE SLICE MEDIAN
    expected = WEIGHTS[1] / (1 - WEIGHTS[3]) if layer == "objectProfile" else WEIGHTS[1]
    np.testing.assert_allclose(shares, [0.0, expected, 0.0])


def test_a_boxcar_extraction_has_no_shares_and_keeps_the_any_masked_pixel_bits() -> None:
    # ARRANGE
    slices, images = _three_slices()
    images["mask"][0, 1] = True

    # ACT
    result = compute_boxcar_extractions(slices, images)

    # ASSERT
    assert not set(SLICE_SHARE_COLUMNS.values()) & set(result.columns)
    assert result["qual"].tolist() == [0, QUAL_MASKED_PIXEL, 0]


@pytest.mark.parametrize("boxcarOnly", [False, True])
def test_only_the_optimal_extraction_of_an_order_hands_the_shares_on(log: Any, boxcarOnly: bool) -> None:
    # ARRANGE: A SMOOTH TRACE ALONG 80 SLICES, WITH ONE MASKED CORE PIXEL
    profile = np.tile(PROFILE[:, np.newaxis], (1, 80))
    bpMask = np.zeros(profile.shape, dtype=int)
    bpMask[2, 40] = 1
    images = {
        "fluxRaw": profile * 1000.0,
        "variance": np.full(profile.shape, 4.0),
        "wavelength": np.tile(600.0 - 0.1 * np.arange(80), (PROFILE.size, 1)),
        "bpMask": bpMask,
    }

    # ACT
    result = extract_single_order(
        (pd.DataFrame({"order": [10] * 80}), images),
        log,
        slitHalfLength=2,
        clippingSigma=3.0,
        clippingIterationLimit=5,
        axisA="y",
        axisB="x",
        hornePolyOrder=0,
        boxcarOnly=boxcarOnly,
    ).extractions

    # ASSERT
    hasShares = set(SLICE_SHARE_COLUMNS.values()) <= set(result.columns)
    assert hasShares is not boxcarOnly


def _orders(shares: dict[str, float] | None, qual: int, start: float = 1000.0) -> pd.DataFrame:
    """An extracted order whose slice 100 (1005.0 nm) has the given bits and shares."""
    table = pd.DataFrame(
        {
            "order": 10,
            "wavelengthMean": start + 0.05 * np.arange(400),
            "pixelScaleNm": 0.05,
            "extractedFluxOptimal": 50.0,
            "extractedFluxBoxcar": 50.0,
            "extractedFluxBoxcarRobust": 50.0,
            "varianceSpectrum": 4.0,
            "skyFlux": 1.5,
            "qual": 0,
        }
    )
    table.loc[SLICE, "qual"] = qual
    if shares is not None:
        for column in SLICE_SHARE_COLUMNS.values():
            table[column] = 0.0
            table.loc[SLICE, column] = shares.get(column, 0.0)
    return table


def _qual_at(log: Any, orders: pd.DataFrame, wavelength: float, threshold: float | None = None) -> int:
    extractor = soxs_merge_extractor(log, "NIR")
    if threshold is not None:
        extractor.recipeSettings = {"qual-weight-threshold": threshold}
    merged, _ = extractor.merge_extracted_orders(orders)
    firstIndex = int(grid_index(merged["WAVE"].values.value[0], NIR_STEP_KMS))
    return int(np.asarray(merged["QUAL"])[int(grid_index(wavelength, NIR_STEP_KMS)) - firstIndex])


@pytest.mark.parametrize("bit", BITS)
@pytest.mark.parametrize(("share", "isFlagged"), [(0.04, False), (0.05, False), (0.06, True)])
def test_a_bit_is_set_only_when_its_share_is_above_the_default_threshold(
    log: Any, bit: int, share: float, isFlagged: bool
) -> None:
    # ARRANGE: EVERY SLICE HAS THE SAME SHARE, SO EVERY BIN HAS IT TOO
    orders = _orders({}, qual=0)
    orders["qual"] = bit
    orders[SLICE_SHARE_COLUMNS[bit]] = share

    # ACT
    merged, _ = soxs_merge_extractor(log, "NIR").merge_extracted_orders(orders)

    # ASSERT
    np.testing.assert_array_equal(np.asarray(merged["QUAL"]), bit if isFlagged else 0)


def test_the_two_bits_are_tested_separately(log: Any) -> None:
    # ARRANGE: EACH SHARE IS BELOW THE THRESHOLD, BUT THEIR SUM IS ABOVE IT
    bothBits = QUAL_MASKED_PIXEL | QUAL_CLIP_REJECTED
    below = _orders({MASKED_SHARE_COLUMN: 0.04, CLIP_REJECTED_SHARE_COLUMN: 0.04}, qual=bothBits)
    maskedOnly = _orders({MASKED_SHARE_COLUMN: 0.9, CLIP_REJECTED_SHARE_COLUMN: 0.04}, qual=bothBits)

    # ACT AND ASSERT
    assert _qual_at(log, below, SLICE_WAVELENGTH) == 0
    assert _qual_at(log, maskedOnly, SLICE_WAVELENGTH) == QUAL_MASKED_PIXEL


def test_a_bin_over_one_flagged_and_one_clean_slice_takes_the_flux_weighted_share(log: Any) -> None:
    # ARRANGE: THE BIN AT 1005.025 NM OVERLAPS THE FULLY MASKED SLICE 100 AND THE CLEAN SLICE 101. THE SKY COLUMN HOLDS
    # THE SHARES TOO, SO THE MERGED SKY, WHICH IS RESAMPLED AS THE FLUX IS, GIVES THE EXPECTED SHARE OF THE BIN
    orders = _orders({MASKED_SHARE_COLUMN: 1.0}, qual=QUAL_MASKED_PIXEL)
    orders["skyFlux"] = orders[MASKED_SHARE_COLUMN]
    merged, _ = soxs_merge_extractor(log, "NIR").merge_extracted_orders(orders)
    firstIndex = int(grid_index(merged["WAVE"].values.value[0], NIR_STEP_KMS))
    binShare = float(merged["SKY_COUNTS"].values.value[int(grid_index(SLICE_EDGE, NIR_STEP_KMS)) - firstIndex])
    assert 0.0 < binShare < 1.0

    # ACT AND ASSERT: THE BIN IS FLAGGED JUST BELOW ITS MEAN SHARE AND NOT JUST ABOVE IT
    assert _qual_at(log, orders, SLICE_EDGE, threshold=binShare - 0.01) == QUAL_MASKED_PIXEL
    assert _qual_at(log, orders, SLICE_EDGE, threshold=binShare + 0.01) == 0


def test_the_slit_edge_bit_needs_no_share(log: Any) -> None:
    # ARRANGE
    orders = _orders({MASKED_SHARE_COLUMN: 0.01}, qual=QUAL_SLIT_EDGE | QUAL_MASKED_PIXEL)

    # ACT AND ASSERT
    assert _qual_at(log, orders, SLICE_WAVELENGTH) == QUAL_SLIT_EDGE


def test_a_boxcar_table_flags_every_bin_that_a_masked_slice_overlaps(log: Any) -> None:
    # ARRANGE: A TABLE WITH NO SHARE COLUMNS, AS THE BOXCAR FALLBACK WRITES IT
    orders = _orders(None, qual=QUAL_MASKED_PIXEL)

    # ACT AND ASSERT: THE THRESHOLD DOES NOT APPLY
    assert _qual_at(log, orders, SLICE_WAVELENGTH, threshold=0.9) == QUAL_MASKED_PIXEL
    assert _qual_at(log, orders, SLICE_EDGE, threshold=0.9) == QUAL_MASKED_PIXEL


def test_the_shares_change_no_other_column_of_the_merged_spectrum(log: Any) -> None:
    # ARRANGE
    flagged = _orders({MASKED_SHARE_COLUMN: 0.9}, qual=QUAL_MASKED_PIXEL)
    clean = _orders(None, qual=0)

    # ACT
    withShares, _ = soxs_merge_extractor(log, "NIR").merge_extracted_orders(flagged)
    without, _ = soxs_merge_extractor(log, "NIR").merge_extracted_orders(clean)

    # ASSERT
    assert list(withShares.columns) == list(without.columns)
    for column in [name for name in without.columns if name != "QUAL"]:
        np.testing.assert_array_equal(withShares[column].values.value, without[column].values.value)


def test_the_threshold_setting_is_read_and_defaults_to_five_percent() -> None:
    # ACT AND ASSERT
    assert read_qual_weight_threshold({}) == 0.05
    assert read_qual_weight_threshold({"qual-weight-threshold": 0}) == 0.0
    assert read_qual_weight_threshold({"qual-weight-threshold": 0.2}) == 0.2


@pytest.mark.parametrize("value", [-0.1, 1, 1.5, True, "0.05", None, float("nan")])
def test_a_threshold_outside_0_to_1_is_refused(value: object) -> None:
    # ACT AND ASSERT
    with pytest.raises(ValueError, match="qual-weight-threshold"):
        read_qual_weight_threshold({"qual-weight-threshold": value})
