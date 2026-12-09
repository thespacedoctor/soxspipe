"""The QUAL image of a master calibration records why each pixel is bad, as int32 reason bits (DY-1322).

The bits are information only. A reader treats any non-zero QUAL as a bad pixel, so an older product with a boolean
QUAL reads the same, and writing the bits changes no other value of the product.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pytest
from astropy import units as u
from astropy.io import fits
from astropy.nddata import CCDData, StdDevUncertainty

from soxspipe.commonutils import qual_bits
from soxspipe.commonutils.master_qual import (
    MASTER_QUAL_DTYPE,
    check_qual_matches_mask,
    clipped_master_qual,
    flat_master_qual,
    flat_stack_qual,
    hot_cold_bits,
    label_unexplained,
    read_reason_bits,
    reason_bits,
)
from soxspipe.commonutils.qual_bits import (
    IMAGE_REASON_BITS,
    QUAL_BAD_PIXEL_MAP,
    QUAL_COLD_PIXEL,
    QUAL_HOT_PIXEL,
    QUAL_LOW_SENSITIVITY,
    QUAL_ORDER_EDGE,
    bad_pixels,
)
from soxspipe.recipes.soxs_mbias import soxs_mbias
from tests.factories import qc_table

pytestmark = pytest.mark.unit


def _mask(*pixels: tuple[int, int], shape: tuple[int, int] = (3, 3)) -> np.ndarray:
    mask = np.zeros(shape, dtype=bool)
    for pixel in pixels:
        mask[pixel] = True
    return mask


def test_the_bit_values_rise_along_the_reduction_cascade() -> None:
    """The bits set first in the cascade have the lowest values: prep, masters, extraction, merge, stack."""
    # ARRANGE
    cascade = [
        QUAL_BAD_PIXEL_MAP,
        QUAL_HOT_PIXEL,
        QUAL_COLD_PIXEL,
        QUAL_LOW_SENSITIVITY,
        QUAL_ORDER_EDGE,
        qual_bits.QUAL_MASKED_PIXEL,
        qual_bits.QUAL_CLIP_REJECTED,
        qual_bits.QUAL_SLIT_EDGE,
        qual_bits.QUAL_NO_DATA,
        qual_bits.QUAL_STACK_REJECTED,
    ]

    # ACT
    imageBits = cascade[:5]

    # ASSERT
    assert cascade == [1, 2, 4, 8, 16, 32, 64, 128, 256, 512]
    assert sum(imageBits) == IMAGE_REASON_BITS


def test_bad_pixels_is_any_non_zero_value_of_a_boolean_or_integer_qual() -> None:
    """A legacy boolean QUAL and an int32 QUAL with only a high bit set both read as bad."""
    # ARRANGE
    legacy = np.array([[0, 1]], dtype=np.uint8)
    withBits = np.array([[0, QUAL_LOW_SENSITIVITY | QUAL_ORDER_EDGE]], dtype=np.int32)
    boolean = np.array([[False, True]])

    # ACT
    results = [bad_pixels(qual).tolist() for qual in (legacy, withBits, boolean)]
    noMask = bad_pixels(None)

    # ASSERT
    assert results == [[[False, True]]] * 3
    assert not noMask


def test_reason_bits_sets_each_reason_only_on_masked_pixels() -> None:
    """A pixel flagged by two reasons carries both bits, and an unmasked pixel carries none."""
    # ARRANGE
    mask = _mask((0, 0), (1, 1))
    badPixelMap = _mask((0, 0), (2, 2))
    lowSensitivity = _mask((0, 0))

    # ACT
    qual = reason_bits(mask, {QUAL_BAD_PIXEL_MAP: badPixelMap, QUAL_LOW_SENSITIVITY: lowSensitivity, 4096: None})

    # ASSERT
    assert qual.dtype == MASTER_QUAL_DTYPE
    assert qual[0, 0] == QUAL_BAD_PIXEL_MAP | QUAL_LOW_SENSITIVITY
    assert qual[1, 1] == 0
    assert qual[2, 2] == 0


def test_hot_cold_bits_labels_masked_pixels_by_their_side_of_the_frame_centre() -> None:
    """Above the median of the good pixels is hot; at or below it, or not finite, is cold."""
    # ARRANGE
    data = np.array([[50.0, -50.0, np.nan], [1.0, 2.0, 3.0], [2.0, 2.0, 2.0]])
    mask = _mask((0, 0), (0, 1), (0, 2), (2, 2))

    # ACT
    qual = hot_cold_bits(data, mask)

    # ASSERT
    assert qual[0].tolist() == [QUAL_HOT_PIXEL, QUAL_COLD_PIXEL, QUAL_COLD_PIXEL]
    assert qual[2, 2] == QUAL_COLD_PIXEL
    assert not qual[1].any()


def test_label_unexplained_labels_only_masked_pixels_with_no_bit() -> None:
    """Recorded reasons are kept, unexplained masked pixels get hot or cold, and bits outside the mask go."""
    # ARRANGE
    data = np.array([[9.0, -9.0, 0.0]])
    mask = np.array([[True, True, False]])
    qual = np.array([[QUAL_BAD_PIXEL_MAP, 0, QUAL_ORDER_EDGE]], dtype=MASTER_QUAL_DTYPE)

    # ACT
    labelled = label_unexplained(qual, data, mask)

    # ASSERT
    assert labelled.tolist() == [[QUAL_BAD_PIXEL_MAP, QUAL_COLD_PIXEL, 0]]


def test_clipped_master_qual_gives_a_map_only_pixel_only_the_map_bit() -> None:
    """A masked pixel the bad-pixel map flags, with a value near the frame centre, carries only bit 1."""
    # ARRANGE
    data = np.array([[0.0, 1.0, -1.0, 0.5]])
    mask = np.array([[True, False, False, False]])
    badPixelMap = np.array([[True, False, False, False]])

    # ACT
    qual = clipped_master_qual(data, mask, badPixelMap)

    # ASSERT
    assert qual.tolist() == [[QUAL_BAD_PIXEL_MAP, 0, 0, 0]]


def test_clipped_master_qual_gives_a_clip_only_pixel_the_hot_or_cold_bit() -> None:
    """A masked pixel outside the bad-pixel map was clipped, so it carries the hot or cold bit and not bit 1."""
    # ARRANGE
    data = np.array([[8.0, -8.0, 0.0, 0.5]])
    mask = np.array([[True, True, False, False]])
    badPixelMap = np.zeros((1, 4), dtype=bool)

    # ACT
    qual = clipped_master_qual(data, mask, badPixelMap)

    # ASSERT
    assert qual.tolist() == [[QUAL_HOT_PIXEL, QUAL_COLD_PIXEL, 0, 0]]


def test_clipped_master_qual_gives_a_pixel_in_the_map_and_the_clip_only_the_map_bit() -> None:
    """A clipped pixel the bad-pixel map also flags keeps only bit 1; a map pixel the stack left good stays 0."""
    # ARRANGE
    data = np.array([[8.0, -8.0, 0.0, 0.5]])
    mask = np.array([[True, True, False, False]])
    badPixelMap = np.array([[True, True, True, False]])

    # ACT
    qual = clipped_master_qual(data, mask, badPixelMap)

    # ASSERT
    assert qual.tolist() == [[QUAL_BAD_PIXEL_MAP, QUAL_BAD_PIXEL_MAP, 0, 0]]
    check_qual_matches_mask(qual, mask)


def test_clipped_master_qual_without_a_bad_pixel_map_labels_every_masked_pixel_hot_or_cold() -> None:
    """With no bad-pixel map every masked pixel was clipped and still gets a non-zero bit."""
    # ARRANGE
    data = np.array([[8.0, -8.0, 0.0]])
    mask = np.array([[True, True, False]])

    # ACT
    qual = clipped_master_qual(data, mask, None)

    # ASSERT
    assert qual.tolist() == [[QUAL_HOT_PIXEL, QUAL_COLD_PIXEL, 0]]


def test_flat_master_qual_records_each_master_flat_reason() -> None:
    """Map and upstream bits on stack-masked pixels, low sensitivity and order edge, and clip labels otherwise."""
    # ARRANGE
    data = np.array([[1.0, 1.0, 0.1, 0.4, 5.0, 1.0]])
    stackMask = np.array([[True, True, False, False, True, False]])
    upstream = np.array([[QUAL_HOT_PIXEL, 0, QUAL_COLD_PIXEL, 0, 0, 0]], dtype=MASTER_QUAL_DTYPE)
    badPixelMap = np.array([[True, False, False, False, False, False]])
    lowSensitivity = np.array([[False, False, True, False, False, False]])
    orderEdge = np.array([[False, False, True, True, False, False]])
    mask = stackMask | lowSensitivity | orderEdge

    # ACT
    stackQual = flat_stack_qual(stackMask, badPixelMap, upstream)
    qual = flat_master_qual(mask, data, stackMask, stackQual, lowSensitivity, orderEdge)

    # ASSERT
    assert qual.tolist() == [
        [
            QUAL_BAD_PIXEL_MAP | QUAL_HOT_PIXEL,
            QUAL_COLD_PIXEL,
            QUAL_LOW_SENSITIVITY | QUAL_ORDER_EDGE,
            QUAL_ORDER_EDGE,
            QUAL_HOT_PIXEL,
            0,
        ]
    ]
    check_qual_matches_mask(qual, mask)


def test_flat_stack_qual_without_upstream_masters_uses_only_the_bad_pixel_map() -> None:
    """With no master bias or dark the stack bits come from the bad-pixel map alone."""
    # ARRANGE
    stackMask = np.array([[True, True]])

    # ACT
    qual = flat_stack_qual(stackMask, np.array([[False, True]]), None)

    # ASSERT
    assert qual.tolist() == [[0, QUAL_BAD_PIXEL_MAP]]


def test_check_qual_matches_mask_raises_when_a_masked_pixel_has_no_bit() -> None:
    """A masked pixel with QUAL 0 would read as good downstream, so the write is refused."""
    # ARRANGE
    mask = np.array([[True, False]])

    # ACT / ASSERT
    with pytest.raises(ValueError, match="disagree at 1 pixels"):
        check_qual_matches_mask(np.zeros((1, 2), dtype=MASTER_QUAL_DTYPE), mask)
    with pytest.raises(ValueError, match="shape"):
        check_qual_matches_mask(np.zeros((2, 2), dtype=MASTER_QUAL_DTYPE), mask)


def test_read_reason_bits_keeps_image_bits_and_reads_a_boolean_qual_as_no_reason(log: Any, tmp_path: Path) -> None:
    """A new master gives its bits back; an older boolean QUAL records no reason."""
    # ARRANGE
    bits = np.array([[QUAL_HOT_PIXEL | QUAL_BAD_PIXEL_MAP, 0]], dtype=np.int32)
    newPath = tmp_path / "new.fits"
    oldPath = tmp_path / "old.fits"
    fits.HDUList([fits.PrimaryHDU(np.zeros((1, 2))), fits.ImageHDU(bits, name="QUAL")]).writeto(newPath)
    legacy = np.array([[1, 0]], dtype=np.uint8)
    fits.HDUList([fits.PrimaryHDU(np.zeros((1, 2))), fits.ImageHDU(legacy, name="QUAL")]).writeto(oldPath)

    # ACT / ASSERT
    assert read_reason_bits(log, str(newPath), (1, 2)).tolist() == bits.tolist()
    assert read_reason_bits(log, str(oldPath), (1, 2)).tolist() == [[0, 0]]


def test_read_reason_bits_of_a_master_with_no_qual_extension_is_zeros(log: Any, tmp_path: Path) -> None:
    """A master with no QUAL extension records no reason, as an older boolean master."""
    # ARRANGE
    path = tmp_path / "noqual.fits"
    fits.HDUList([fits.PrimaryHDU(np.zeros((2, 3)))]).writeto(path)

    # ACT
    qual = read_reason_bits(log, str(path), (2, 3))

    # ASSERT
    assert qual.dtype == MASTER_QUAL_DTYPE
    assert qual.tolist() == np.zeros((2, 3), dtype=int).tolist()


def test_read_reason_bits_warns_and_gives_zeros_when_the_shape_differs(log: Any, tmp_path: Path) -> None:
    """A QUAL image of the wrong shape is not used: the reader warns and records no reason."""
    # ARRANGE
    path = tmp_path / "wrong.fits"
    bits = np.full((1, 2), QUAL_HOT_PIXEL, dtype=np.int32)
    fits.HDUList([fits.PrimaryHDU(np.zeros((1, 2))), fits.ImageHDU(bits, name="QUAL")]).writeto(path)

    # ACT
    qual = read_reason_bits(log, str(path), (2, 2))

    # ASSERT
    assert qual.dtype == MASTER_QUAL_DTYPE
    assert qual.tolist() == [[0, 0], [0, 0]]
    assert any(level == "warning" and "shape" in message for level, message in log.messages)


def _writer(log: Any) -> soxs_mbias:
    """Return the minimal state ``_write`` reads."""
    recipe = soxs_mbias.__new__(soxs_mbias)
    recipe.log = log
    recipe.qc = qc_table().iloc[0:0].copy()
    recipe.settings = {}
    return recipe


def _frame() -> CCDData:
    random = np.random.default_rng(7)
    data = random.normal(100.0, 5.0, size=(6, 5)).astype(np.float32)
    mask = np.zeros(data.shape, dtype=bool)
    mask[1, 2] = mask[4, 0] = mask[5, 4] = True
    return CCDData(
        data,
        unit=u.electron,
        mask=mask,
        meta=fits.Header({"OBJECT": "MASTER"}),
        uncertainty=StdDevUncertainty(np.full(data.shape, 2.5, dtype=np.float32), unit=u.electron),
    )


def test_write_with_reason_bits_changes_only_the_qual_values_and_dtype(log: Any, tmp_path: Path) -> None:
    """FLUX and ERRS match the boolean write at rtol 1e-12, and both QUAL images read as the same mask."""
    # ARRANGE
    recipe = _writer(log)
    frame = _frame()
    qual = np.zeros(frame.shape, dtype=MASTER_QUAL_DTYPE)
    qual[1, 2] = QUAL_LOW_SENSITIVITY
    qual[4, 0] = QUAL_ORDER_EDGE | QUAL_BAD_PIXEL_MAP
    qual[5, 4] = QUAL_COLD_PIXEL

    # ACT
    oldPath = recipe._write(frame.copy(), str(tmp_path), filename="old.fits", product=False)
    newPath = recipe._write(frame.copy(), str(tmp_path), filename="new.fits", product=False, qual=qual)

    # ASSERT
    with fits.open(oldPath) as old, fits.open(newPath) as new:
        assert new["QUAL"].data.dtype == np.dtype(">i4")
        assert old["QUAL"].data.dtype == np.dtype("uint8")
        assert new["QUAL"].data.tolist() == qual.tolist()
        np.testing.assert_allclose(new["FLUX"].data, old["FLUX"].data, rtol=1e-12, atol=0)
        np.testing.assert_allclose(new["ERRS"].data, old["ERRS"].data, rtol=1e-12, atol=0)
    oldRead = CCDData.read(oldPath, hdu=0, hdu_mask="QUAL", hdu_uncertainty="ERRS", hdu_flags=None)
    newRead = CCDData.read(newPath, hdu=0, hdu_mask="QUAL", hdu_uncertainty="ERRS", hdu_flags=None)
    assert newRead.mask.tolist() == oldRead.mask.tolist() == frame.mask.tolist()


def test_write_refuses_reason_bits_that_disagree_with_the_mask(log: Any, tmp_path: Path) -> None:
    """A master whose bits miss a masked pixel is not written."""
    # ARRANGE
    recipe = _writer(log)

    # ACT / ASSERT
    with pytest.raises(ValueError, match="disagree"):
        recipe._write(_frame(), str(tmp_path), filename="bad.fits", product=False, qual=np.zeros((6, 5), np.int32))
    assert not (tmp_path / "bad.fits").exists()


def test_write_refuses_reason_bits_for_a_frame_with_no_mask(log: Any, tmp_path: Path) -> None:
    """Reason bits need a frame mask to match, so a frame with no mask is not written."""
    # ARRANGE
    recipe = _writer(log)
    frame = _frame()
    frame.mask = None

    # ACT / ASSERT
    with pytest.raises(ValueError, match="no mask"):
        recipe._write(frame, str(tmp_path), filename="nomask.fits", product=False, qual=np.zeros((6, 5), np.int32))
    assert not (tmp_path / "nomask.fits").exists()


def test_a_legacy_boolean_qual_reads_the_same_bad_pixels_as_before(tmp_path: Path) -> None:
    """An older master with a uint8 0/1 QUAL gives the same mask as the same pixels as int32 reason bits."""
    # ARRANGE
    data = np.ones((2, 3), dtype=np.float32)
    legacy = np.array([[0, 1, 0], [1, 0, 0]], dtype=np.uint8)
    bits = np.array([[0, QUAL_LOW_SENSITIVITY, 0], [QUAL_ORDER_EDGE, 0, 0]], dtype=np.int32)
    paths = []
    for name, qual in (("legacy.fits", legacy), ("bits.fits", bits)):
        path = tmp_path / name
        fits.HDUList(
            [fits.PrimaryHDU(data, header=fits.Header({"BUNIT": "electron"})), fits.ImageHDU(qual, name="QUAL")]
        ).writeto(path)
        paths.append(path)

    # ACT
    legacyMask, bitsMask = (CCDData.read(path, hdu=0, hdu_mask="QUAL", hdu_flags=None).mask for path in paths)

    # ASSERT
    assert legacyMask.tolist() == bitsMask.tolist() == bad_pixels(legacy).tolist()
