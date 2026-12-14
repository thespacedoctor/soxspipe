"""
*decide which VIS lamp flats are too saturated to enter the master flat (DY-2749)*

A saturated VIS lamp flat puts a flat plateau at the ADC ceiling into the stacked master flat, and the normalised flat
is then far too low over the blaze peak of the brightest orders (DY-2723). A VIS lamp flat (QTH or DOME) is saturated
when more than ``SATURATED_FLAT_PIXEL_LIMIT`` of its in-order pixels are saturated raw pixels. The small bright spot
seen in some flats holds at most 149 such pixels, so those frames are kept. ``soxs_mflat`` leaves saturated frames out
of the stack, and fails when the frames left are fewer than the minimum a SOXS flat set needs.

The rule applies to SOXS VIS only. The NIR detector has no hard ceiling: its up-the-ramp fit compresses the values
instead.

:Author:
    David Young & Marco Landoni

:Date Created:
    December 14, 2026
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from typing import Any

import numpy as np

from soxspipe.commonutils.saturation import saturated_frame

# A LAMP FLAT WITH MORE SATURATED IN-ORDER PIXELS THAN THIS IS LEFT OUT OF THE STACK. THE DY-2723 ARCHIVE SCAN HAS A
# GAP: HARMLESS BRIGHT SPOTS HOLD AT MOST 149 PIXELS, REAL SATURATION STARTS AT 241
SATURATED_FLAT_PIXEL_LIMIT = 200
SATURATED_FLATS_QC = "N SATURATED FLATS"
SATURATED_FLATS_QC_COMMENT = f"Lamp flats dropped: over {SATURATED_FLAT_PIXEL_LIMIT} saturated in-order pixels"
SATURATED_ORDER_PIXELS_QC = "N SATURATED ORDER PIX"
SATURATED_ORDER_PIXELS_QC_COMMENT = "Saturated in-order pixels per input flat, median over the flats"


def frame_record(frames: Iterable[saturated_frame], key: Any) -> saturated_frame | None:
    """*the saturation record of one frame, or None when no record has its key*

    **Key Arguments:**

    - ``frames`` -- the ``saturated_frame`` records of the recipe
    - ``key`` -- the MJD-OBS of the frame

    **Return:**

    - ``record`` -- the record of that frame, or *None*
    """
    return next((frame for frame in frames if frame.key == key), None)


def in_order_saturated_count(saturatedMask: np.ndarray, outsideOrders: np.ndarray) -> int:
    """*the number of saturated pixels that lie inside the orders*

    **Key Arguments:**

    - ``saturatedMask`` -- boolean image of the saturated raw pixels of one frame
    - ``outsideOrders`` -- boolean image, True where a pixel is outside every order

    **Return:**

    - ``count`` -- the number of saturated in-order pixels
    """
    return int(np.count_nonzero(saturatedMask & ~outsideOrders))


def select_unsaturated_flats(inOrderCounts: Sequence[int]) -> tuple[tuple[int, ...], tuple[int, ...]]:
    """*split the flats into those kept and those dropped for saturation*

    **Key Arguments:**

    - ``inOrderCounts`` -- the number of saturated in-order pixels of each flat. A flat with more than
      ``SATURATED_FLAT_PIXEL_LIMIT`` is dropped

    **Return:**

    - ``keptIndices`` -- the indices of the flats kept, in order
    - ``droppedIndices`` -- the indices of the flats dropped, in order
    """
    keptIndices = tuple(index for index, count in enumerate(inOrderCounts) if count <= SATURATED_FLAT_PIXEL_LIMIT)
    droppedIndices = tuple(index for index, count in enumerate(inOrderCounts) if count > SATURATED_FLAT_PIXEL_LIMIT)
    return keptIndices, droppedIndices


def too_few_flats_message(droppedCount: int, frameCount: int, minFrames: int) -> str | None:
    """*the failure message when dropping saturated flats leaves too few to build the master flat*

    **Key Arguments:**

    - ``droppedCount`` -- the number of flats dropped for saturation
    - ``frameCount`` -- the number of input flats
    - ``minFrames`` -- the fewest flats a master flat needs

    **Return:**

    - ``message`` -- the failure message, or *None* when nothing was dropped or enough flats are left
    """
    leftCount = frameCount - droppedCount
    if not droppedCount or leftCount >= minFrames:
        return None
    return (
        f"{droppedCount} of {frameCount} flats saturated (more than {SATURATED_FLAT_PIXEL_LIMIT} saturated in-order "
        f"pixels); too few left to build the master flat ({leftCount} left, at least {minFrames} needed)"
    )
