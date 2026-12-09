"""Each extracted slice carries the QUAL bits of its pixels (DY-2352).

``QUAL_MASKED_PIXEL``: a pixel that contributes to the slice was masked (bad pixel or cosmic ray in the input mask).
``QUAL_SLIT_EDGE``: the object is cut off by the slit edge in the slice. ``QUAL_CLIP_REJECTED``: the residual clip of
the extraction rejected a pixel that contributes to the slice (DY-2626). A pixel contributes when it is on the order
and, for the optimal extraction, has weight in the object profile.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.horne_extraction import (
    OrderExtraction,
    compute_boxcar_extractions,
    compute_extractions,
    extract_single_order,
)
from soxspipe.commonutils.qual_bits import QUAL_CLIP_REJECTED, QUAL_MASKED_PIXEL, QUAL_SLIT_EDGE
from tests.unit.test_horne_extraction_helpers import _slit_edge_images

pytestmark = pytest.mark.unit


# A FIVE-ROW SLIT PROFILE, NORMALISED TO 1, WITH THE OBJECT IN ROWS 1 TO 4 AND A FAINT WING IN ROW 0
PROFILE = np.array([0.002, 0.2, 0.3, 0.3, 0.198])
AMPLITUDE = 1000.0
VARIANCE = 4.0
COSMIC_RAY = 500.0


def _three_slices() -> tuple[pd.DataFrame, dict[str, np.ndarray]]:
    """Three noiseless slices at 500, 501 and 502 nm with the same profile and flux, and no pixel masked."""
    profile = np.tile(PROFILE[:, np.newaxis], (1, 3))
    images = {
        "fluxRaw": profile * AMPLITUDE,
        "objectProfile": profile,
        "variance": np.full_like(profile, VARIANCE),
        "wavelength": np.tile(np.array([500.0, 501.0, 502.0]), (PROFILE.size, 1)),
        "mask": np.zeros_like(profile, dtype=bool),
    }
    slices = pd.DataFrame({"order": np.full(3, 24), "pixelScaleNm": np.full(3, 0.1)})
    return slices, images


def test_an_unmasked_slice_has_no_bits() -> None:
    # ARRANGE
    slices, images = _three_slices()

    # ACT
    result, _ = compute_extractions(slices, images, order=24)

    # ASSERT
    assert result["qual"].tolist() == [0, 0, 0]


def test_a_masked_pixel_with_profile_weight_sets_masked_pixel_bit_on_its_slice_only() -> None:
    # ARRANGE: ROW 2 OF THE MIDDLE SLICE IS A MASKED BAD PIXEL
    slices, images = _three_slices()
    images["mask"][2, 1] = True

    # ACT
    result, _ = compute_extractions(slices, images, order=24)

    # ASSERT
    assert result["qual"].tolist() == [0, QUAL_MASKED_PIXEL, 0]


def test_a_pixel_the_residual_clip_rejects_sets_clip_rejected_bit_and_not_masked_pixel_bit() -> None:
    # ARRANGE: A COSMIC RAY IN ROW 2 OF THE MIDDLE SLICE IS NOT IN THE INPUT MASK, BUT THE EXTRACTION REJECTS IT
    slices, images = _three_slices()
    images["fluxRaw"][2, 1] += COSMIC_RAY

    # ACT
    result, _ = compute_extractions(slices, images, order=24)

    # ASSERT
    assert result["qual"].tolist() == [0, QUAL_CLIP_REJECTED, 0]


def test_a_masked_pixel_and_a_clip_reject_in_one_slice_set_masked_pixel_and_clip_rejected() -> None:
    # ARRANGE: ROW 1 IS A MASKED BAD PIXEL AND ROW 2 A COSMIC RAY THE CLIP REJECTS, BOTH IN THE MIDDLE SLICE
    slices, images = _three_slices()
    images["mask"][1, 1] = True
    images["fluxRaw"][2, 1] += COSMIC_RAY

    # ACT
    result, _ = compute_extractions(slices, images, order=24)

    # ASSERT
    assert result["qual"].tolist() == [0, QUAL_MASKED_PIXEL | QUAL_CLIP_REJECTED, 0]


def test_a_clip_reject_with_no_profile_weight_sets_no_bit() -> None:
    # ARRANGE: THE PROFILE GIVES ROW 0 OF THE MIDDLE SLICE NO WEIGHT, SO A DEVIANT PIXEL THERE DOES NOT CONTRIBUTE
    slices, images = _three_slices()
    images["objectProfile"][0, 1] = 0.0
    images["fluxRaw"][0, 1] += COSMIC_RAY

    # ACT
    result, _ = compute_extractions(slices, images, order=24)

    # ASSERT
    assert not result["qual"].tolist()[1] & QUAL_CLIP_REJECTED


def test_compute_extractions_returns_the_clip_rejects_on_the_rectified_grid_of_the_order() -> None:
    # ARRANGE: THE WAVELENGTH FALLS ALONG THE SLICES, SO THE SORT REVERSES THEM. ROW 1 OF THE INPUT MASK IS A BAD
    # PIXEL, AND ROW 2 OF THE MIDDLE SLICE IS A COSMIC RAY THAT THE CLIP REJECTS
    slices, images = _three_slices()
    images["wavelength"] = np.tile(np.array([502.0, 501.0, 500.0]), (PROFILE.size, 1))
    images["mask"][1, 0] = True
    images["fluxRaw"][2, 1] += COSMIC_RAY

    # ACT
    result, clipRejects = compute_extractions(slices, images, order=24)

    # ASSERT: ONLY THE CLIP REJECT IS THERE, AT ITS PLACE IN THE UNSORTED GRID
    expected = np.zeros(images["mask"].shape, dtype=bool)
    expected[2, 1] = True
    np.testing.assert_array_equal(clipRejects, expected)
    assert not result.attrs


def test_the_extraction_of_an_order_returns_its_clip_rejects_beside_the_extractions(log: object) -> None:
    # ARRANGE: A COSMIC RAY IN THE OBJECT CORE OF SLICE 40
    slices, images = _spill_images()
    images["fluxRaw"][8, 40] += 1e5

    # ACT
    orderExtraction = _extract_order(slices, images, log)

    # ASSERT
    clipRejects = orderExtraction.clipRejects
    assert clipRejects.shape == images["mask"].shape
    assert clipRejects[8, 40]
    assert not (clipRejects & images["mask"]).any()


def test_a_masked_pixel_with_no_profile_weight_sets_no_bit() -> None:
    # ARRANGE: THE PROFILE GIVES ROW 4 OF THE MIDDLE SLICE NO WEIGHT, SO THE MASKED PIXEL DOES NOT CONTRIBUTE
    slices, images = _three_slices()
    images["objectProfile"][4, 1] = 0.0
    images["mask"][4, 1] = True

    # ACT
    result, _ = compute_extractions(slices, images, order=24)

    # ASSERT
    assert result["qual"].tolist() == [0, 0, 0]


def test_the_bits_stay_with_their_slice_when_the_slices_are_sorted_by_wavelength() -> None:
    # ARRANGE: THE WAVELENGTH FALLS ALONG THE SLICES, SO THE SORT REVERSES THEM. THE FIRST SLICE (502 NM) IS MASKED
    slices, images = _three_slices()
    images["wavelength"] = np.tile(np.array([502.0, 501.0, 500.0]), (PROFILE.size, 1))
    images["mask"][2, 0] = True

    # ACT
    result, _ = compute_extractions(slices, images, order=24)

    # ASSERT
    assert result["wavelengthMean"].tolist() == [500.0, 501.0, 502.0]
    assert result["qual"].tolist() == [0, 0, QUAL_MASKED_PIXEL]


def test_a_masked_pixel_sets_masked_pixel_bit_in_a_boxcar_extraction() -> None:
    # ARRANGE
    slices, images = _three_slices()
    images["mask"][2, 1] = True

    # ACT
    result = compute_boxcar_extractions(slices, images)

    # ASSERT
    assert result["qual"].tolist() == [0, QUAL_MASKED_PIXEL, 0]


def test_an_off_order_pixel_sets_no_bit_in_a_boxcar_extraction() -> None:
    # ARRANGE: ROW 0 OF THE MIDDLE SLICE IS OFF THE ORDER (NAN), WHICH THE MASK ALSO HOLDS
    slices, images = _three_slices()
    images["fluxRaw"][0, 1] = np.nan
    images["mask"][0, 1] = True

    # ACT
    result = compute_boxcar_extractions(slices, images)

    # ASSERT
    assert result["qual"].tolist() == [0, 0, 0]


def _spill_images() -> tuple[pd.DataFrame, dict[str, np.ndarray]]:
    images = _slit_edge_images(columns=80)
    bpMask = images["mask"].astype(int)
    bpMask[:4, :] = 0
    images["fluxRaw"][:4, :] = np.nan
    images.update(
        {
            "bpMask": bpMask,
            "variance": np.ones((13, 80)),
            "wavelength": np.tile(600.0 - 0.1 * np.arange(80), (13, 1)),
        }
    )
    return pd.DataFrame({"order": [10] * 80}), images


def _extract_order(
    slices: pd.DataFrame, images: dict[str, np.ndarray], log: object, **kwargs: object
) -> OrderExtraction:
    return extract_single_order(
        (slices, images),
        log,
        slitHalfLength=6,
        clippingSigma=3.0,
        clippingIterationLimit=5,
        axisA="y",
        axisB="x",
        hornePolyOrder=0,
        **kwargs,
    )


def _extract(slices: pd.DataFrame, images: dict[str, np.ndarray], log: object, **kwargs: object) -> pd.DataFrame:
    return _extract_order(slices, images, log, **kwargs).extractions


def test_a_slice_cut_off_by_the_slit_edge_gets_slit_edge_bit(log: object) -> None:
    # ARRANGE
    slices, images = _spill_images()

    # ACT
    result = _extract(slices, images, log)

    # ASSERT: THE SLICES THE SPILL TEST FLAGS ARE THE ONES WITH QUAL_SLIT_EDGE
    assert result["slitEdgeTruncated"].any()
    np.testing.assert_array_equal((result["qual"] & QUAL_SLIT_EDGE) != 0, result["slitEdgeTruncated"])


def test_a_slice_with_a_masked_pixel_and_a_slit_edge_cut_gets_both_bits(log: object) -> None:
    # ARRANGE: THE MASKED PIXEL SITS IN THE OBJECT CORE (ROW 7, THE PEAK OF THE PROFILE) OF SLICE 40, WHICH THE SLIT
    # EDGE CUTS
    slices, images = _spill_images()
    images["bpMask"][7, 40] = 1

    # ACT
    result = _extract(slices, images, log)

    # ASSERT: THE CLIP MAY REJECT A NEIGHBOUR OF THE MASKED CORE, SO ONLY QUAL_MASKED_PIXEL AND QUAL_SLIT_EDGE
    # ARE PINNED
    row = result.loc[np.isclose(result["wavelengthMean"], 600.0 - 0.1 * 40)].iloc[0]
    assert row["qual"] & (QUAL_MASKED_PIXEL | QUAL_SLIT_EDGE) == QUAL_MASKED_PIXEL | QUAL_SLIT_EDGE


def test_a_slice_the_slit_edge_does_not_cut_gets_no_slit_edge_bit(log: object) -> None:
    # ARRANGE: A BOXCAR-ONLY EXTRACTION MEASURES NO SPILL
    slices, images = _spill_images()

    # ACT
    result = _extract(slices, images, log, boxcarOnly=True)

    # ASSERT
    assert not (result["qual"] & QUAL_SLIT_EDGE).any()


def test_a_boxcar_only_extraction_has_no_clip_rejects(log: object) -> None:
    # ARRANGE
    slices, images = _spill_images()

    # ACT
    orderExtraction = _extract_order(slices, images, log, boxcarOnly=True)

    # ASSERT
    assert orderExtraction.clipRejects is None


def test_the_extractions_of_two_orders_can_be_concatenated() -> None:
    # ARRANGE: PANDAS COMPARES THE ATTRIBUTES OF THE FRAMES IT CONCATENATES, AND ARRAYS THAT DIFFER CANNOT BE COMPARED
    slices, images = _three_slices()
    firstImages = {key: value.copy() for key, value in images.items()}
    firstImages["fluxRaw"][2, 1] += COSMIC_RAY
    first, firstRejects = compute_extractions(slices, firstImages, order=24)
    second, secondRejects = compute_extractions(slices, images, order=25)

    # ACT
    combined = pd.concat([first, second], ignore_index=True)

    # ASSERT
    assert firstRejects.any()
    assert not secondRejects.any()
    assert len(combined) == len(first) + len(second)
