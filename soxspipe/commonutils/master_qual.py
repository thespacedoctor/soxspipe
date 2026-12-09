#!/usr/bin/env python
"""
*Build the int32 ``QUAL`` image of a master calibration from the masks its recipe computed (DY-1322)*

Each bad pixel of a master bias, dark or flat carries the bitwise OR of every reason that flagged it (the image-mask
bits of ``qual_bits``). The bits record reasons the recipes already compute. They change no processing: the frame
mask stays boolean, and ``QUAL`` is non-zero exactly where the mask is set (``check_qual_matches_mask``).

Author
: David Young

Date Created
: December 9, 2026
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import numpy as np

from soxspipe.commonutils.qual_bits import (
    IMAGE_REASON_BITS,
    QUAL_BAD_PIXEL_MAP,
    QUAL_COLD_PIXEL,
    QUAL_HOT_PIXEL,
    QUAL_LOW_SENSITIVITY,
    QUAL_ORDER_EDGE,
    bad_pixels,
)

# THE PIXEL TYPE OF A MASTER CALIBRATION QUAL IMAGE
MASTER_QUAL_DTYPE = np.int32


def bits_within(mask: Any, qual: Any) -> np.ndarray:
    """*the bits of ``qual`` on the masked pixels, and 0 elsewhere, as a new int32 image*"""
    return np.where(np.asarray(mask, dtype=bool), np.asarray(qual, dtype=MASTER_QUAL_DTYPE), 0).astype(
        MASTER_QUAL_DTYPE
    )


def reason_bits(mask: Any, reasons: Mapping[int, Any]) -> np.ndarray:
    """*the reason bits of the masked pixels: each bit where its reason flags a masked pixel*

    **Key Arguments:**

    - ``mask`` -- the boolean mask of the frame
    - ``reasons`` -- each reason bit mapped to the boolean image of the pixels that reason flags. A reason of *None*
      flags nothing

    **Return:**

    - ``qual`` -- int32 image, the bitwise OR of the bits of every reason that flags the pixel. Pixels outside
      ``mask`` are 0
    """
    isMasked = np.asarray(mask, dtype=bool)
    qual = np.zeros(isMasked.shape, dtype=MASTER_QUAL_DTYPE)
    for bit, flagged in reasons.items():
        if flagged is not None:
            qual[isMasked & bad_pixels(flagged)] |= bit
    return qual


def hot_cold_bits(data: Any, mask: Any, which: Any = None) -> np.ndarray:
    """*the hot- or cold-pixel bit of clipped pixels, from the side of the frame centre their value lies on*

    The centre is the median of the finite, unmasked pixels (0 when there are none). A pixel above it is hot; a pixel
    at or below it, or with no finite value, is cold.

    **Key Arguments:**

    - ``data`` -- the frame data the clip saw
    - ``mask`` -- the boolean mask of the frame
    - ``which`` -- the boolean image of the pixels to label. Default *None*: every masked pixel

    **Return:**

    - ``qual`` -- int32 image with ``QUAL_HOT_PIXEL`` or ``QUAL_COLD_PIXEL`` on each labelled pixel, 0 elsewhere
    """
    values = np.asarray(data, dtype=np.float64)
    isMasked = np.asarray(mask, dtype=bool)
    isLabelled = isMasked if which is None else isMasked & np.asarray(which, dtype=bool)
    goodValues = values[~isMasked & np.isfinite(values)]
    centre = float(np.median(goodValues)) if goodValues.size else 0.0
    # A NAN COMPARES FALSE, SO A PIXEL WITH NO FINITE VALUE IS COLD
    isHot = values > centre
    qual = np.zeros(isMasked.shape, dtype=MASTER_QUAL_DTYPE)
    qual[isLabelled & isHot] = QUAL_HOT_PIXEL
    qual[isLabelled & ~isHot] = QUAL_COLD_PIXEL
    return qual


def label_unexplained(qual: Any, data: Any, mask: Any) -> np.ndarray:
    """*give every masked pixel with no reason bit the hot- or cold-pixel bit (see ``hot_cold_bits``)*

    A masked pixel that no recorded reason explains was clipped while the frames were stacked, so it is labelled by
    the side of the frame centre its value lies on. Bits outside the mask are cleared.

    **Key Arguments:**

    - ``qual`` -- the reason bits recorded so far
    - ``data`` -- the frame data
    - ``mask`` -- the boolean mask of the frame

    **Return:**

    - ``qual`` -- a new int32 image, non-zero exactly where ``mask`` is set
    """
    isMasked = np.asarray(mask, dtype=bool)
    explained = bits_within(isMasked, qual)
    return explained | hot_cold_bits(data, isMasked, which=explained == 0)


def read_reason_bits(log: Any, path: str, shape: tuple[int, ...]) -> np.ndarray:
    """*the image-mask reason bits of the ``QUAL`` image of a master calibration file*

    **Key Arguments:**

    - ``log`` -- logger
    - ``path`` -- the path of the FITS file
    - ``shape`` -- the shape the image must have

    **Return:**

    - ``qual`` -- int32 image of the reason bits. A master that records no reason gives 0 everywhere: one with no
      ``QUAL`` extension, or an older one with a boolean ``QUAL`` (an 8-bit image, as astropy writes a mask), whose 1
      is not ``QUAL_BAD_PIXEL_MAP``. A ``QUAL`` image that does not have ``shape`` is not used: a warning is logged
      and 0 is given everywhere
    """
    from astropy.io import fits

    noReason = np.zeros(tuple(shape), dtype=MASTER_QUAL_DTYPE)
    with fits.open(path, memmap=False) as hdus:
        if "QUAL" not in hdus:
            return noReason
        stored = np.asarray(hdus["QUAL"].data)
    if stored.shape != tuple(shape):
        log.warning(
            f"the QUAL image of {path} has shape {stored.shape}, the frame has shape {tuple(shape)}; "
            "its reason bits are not carried over"
        )
        return noReason
    # A BOOLEAN QUAL IS AN 8-BIT IMAGE; REASON BITS ARE ALWAYS WRITTEN AS INT32
    if stored.dtype.itemsize == 1:
        return noReason
    return (stored.astype(np.int64) & IMAGE_REASON_BITS).astype(MASTER_QUAL_DTYPE)


def check_qual_matches_mask(qual: Any, mask: Any) -> None:
    """*raise ``ValueError`` unless ``qual`` is non-zero exactly where ``mask`` is set*

    A masked pixel with no bit would read as good downstream, and a bit outside the mask would add a bad pixel, so a
    mismatch would change what later recipes do.

    **Key Arguments:**

    - ``qual`` -- the int32 ``QUAL`` image
    - ``mask`` -- the boolean mask of the frame
    """
    isFlagged = bad_pixels(qual)
    isMasked = np.asarray(mask, dtype=bool)
    if isFlagged.shape != isMasked.shape:
        raise ValueError(f"the QUAL image has shape {isFlagged.shape}, the frame mask has shape {isMasked.shape}")
    mismatches = int(np.count_nonzero(isFlagged != isMasked))
    if mismatches:
        raise ValueError(f"the QUAL image and the frame mask disagree at {mismatches} pixels")


def clipped_master_qual(data: Any, mask: Any, badPixelMap: Any) -> np.ndarray:
    """*the ``QUAL`` reason bits of a master bias or dark*

    A masked pixel the detector bad-pixel map flags carries only ``QUAL_BAD_PIXEL_MAP``, whether or not the stack clip
    also masked it. Every other masked pixel was masked by the stack clip, and gets the hot- or cold-pixel bit
    (``hot_cold_bits``).

    **Key Arguments:**

    - ``data`` -- the stacked, mean-subtracted frame, before its masked pixels are filled
    - ``mask`` -- the boolean mask of the stacked frame
    - ``badPixelMap`` -- the bad-pixel map of the prepared input frames, or *None*

    **Return:**

    - ``qual`` -- int32 image, non-zero exactly where ``mask`` is set
    """
    inMap = bad_pixels(badPixelMap)
    return reason_bits(mask, {QUAL_BAD_PIXEL_MAP: badPixelMap}) | hot_cold_bits(data, mask, which=~inMap)


def frame_bad_pixel_map(frame: Any) -> np.ndarray | None:
    """*a boolean copy of the mask of a prepared frame (its bad-pixel map), or None when it has no mask*

    The master bias and dark take the copy before ``subtract_mean_flux_level`` replaces the mask with the clip mask.
    """
    if frame.mask is None:
        return None
    return np.array(frame.mask, dtype=bool)


def flat_master_qual(
    mask: Any,
    data: Any,
    stackMask: Any,
    stackQual: Any,
    lowSensitivity: Any,
    orderEdge: Any,
) -> np.ndarray:
    """*the ``QUAL`` reason bits of a master flat*

    **Key Arguments:**

    - ``mask`` -- the final boolean mask of the master flat
    - ``data`` -- the master flat data
    - ``stackMask`` -- the mask the flat had before the low-sensitivity and order-edge masking
    - ``stackQual`` -- the reason bits of the ``stackMask`` pixels (``flat_stack_qual``, or the stitched lamp bits)
    - ``lowSensitivity`` -- the pixels clipped as low sensitivity
    - ``orderEdge`` -- the partly illuminated order-edge pixels

    **Return:**

    - ``qual`` -- int32 image, non-zero exactly where ``mask`` is set. A masked pixel with no recorded reason was
      clipped in the stack, and gets the hot- or cold-pixel bit (``label_unexplained``)
    """
    qual = bits_within(stackMask, stackQual)
    qual |= reason_bits(mask, {QUAL_LOW_SENSITIVITY: lowSensitivity, QUAL_ORDER_EDGE: orderEdge})
    return label_unexplained(qual, data, mask)


def flat_stack_qual(stackMask: Any, badPixelMap: Any, upstreamQual: Any) -> np.ndarray:
    """*the reason bits of the pixels a stacked flat masks: the detector bad-pixel map and the upstream masters*

    The master bias and dark masks are joined to each flat frame when it is detrended, so their reasons carry over by
    bitwise OR.

    **Key Arguments:**

    - ``stackMask`` -- the boolean mask of the stacked flat
    - ``badPixelMap`` -- the bad-pixel map of the prepared flat frames, or *None*
    - ``upstreamQual`` -- the reason bits of the master bias and dark the flats were detrended with, or *None*

    **Return:**

    - ``qual`` -- int32 image, 0 outside ``stackMask``. A masked pixel can still have no bit here
    """
    qual = reason_bits(stackMask, {QUAL_BAD_PIXEL_MAP: badPixelMap})
    if upstreamQual is not None:
        qual |= bits_within(stackMask, upstreamQual)
    return qual
