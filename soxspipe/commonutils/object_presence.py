"""*test whether a stare science frame holds an object before it is stacked (DY-2446)*

A frame taken with no target on the slit holds only sky. Stacked with good frames it lowers the S/N of the stack, and
on its own it gives a spectrum of noise that passes every QC. The test runs on each detrended frame (bias or dark
removed, flat-fielded), before the stack.

The test builds one cross-slit profile per order: the median flux of each slit-position bin over the whole order. The
sky fills the slit evenly, so it gives a flat profile; an object adds a peak. The slit ends are left out, because the
illumination falls off there. Each order's profile, less its median, is divided by its own robust scatter, and the
scaled profiles of all orders are added and divided by the square root of their number. A faint object seen in many
orders still stands out. The ``object contrast`` is the peak of that summed profile, in units of the scatter.

This module imports nothing from a recipe.

Author
: David Young

Date Created
: December 9, 2026
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

# MEDIAN ABSOLUTE DEVIATION TO GAUSSIAN STANDARD DEVIATION
MAD_TO_SIGMA = 1.4826
# AN ORDER NEEDS THIS MANY SLIT BINS WITH FLUX TO GIVE A PROFILE
MIN_BINS_PER_ORDER = 5
# A SLIT BIN NEEDS THIS MANY PIXELS FOR ITS MEDIAN TO COUNT
MIN_PIXELS_PER_BIN = 20


@dataclass(frozen=True)
class frame_presence:
    """*the object test of one stare frame*

    **Key Arguments:**

    - ``name`` -- the raw file name of the frame
    - ``contrast`` -- the object contrast of the frame (NaN when it could not be measured)
    - ``hasObject`` -- True when the frame holds an object, or its contrast could not be measured
    """

    name: str
    contrast: float
    hasObject: bool


def slit_profile_contrast(
    flux: np.ndarray,
    slitPosition: np.ndarray,
    order: np.ndarray,
    slitLength: float,
    binWidthArcsec: float,
    slitEndMarginArcsec: float,
) -> float:
    """*the object contrast of a frame: the peak of its summed cross-slit profile, in units of the profiles' scatter*

    **Key Arguments:**

    - ``flux`` -- the flux of each pixel of the frame that sits in an order, as a 1D array. NaN pixels are ignored
    - ``slitPosition`` -- the slit position of each pixel (arcsec, 0 at the slit centre)
    - ``order`` -- the echelle order of each pixel
    - ``slitLength`` -- the length of the slit (arcsec)
    - ``binWidthArcsec`` -- the width of each slit-position bin (arcsec)
    - ``slitEndMarginArcsec`` -- the length at each slit end that is left out (arcsec)

    **Return:**

    - ``contrast`` -- the object contrast, or NaN when no order gives a profile

    **Usage:**

    ```python
    contrast = slit_profile_contrast(flux, slitPosition, order, 11.0, binWidthArcsec=0.25, slitEndMarginArcsec=2.0)
    ```
    """
    flux = np.asarray(flux, dtype=float)
    slitPosition = np.asarray(slitPosition, dtype=float)
    order = np.asarray(order)

    halfLength = slitLength / 2 - slitEndMarginArcsec
    edges = np.arange(-halfLength, halfLength + binWidthArcsec / 2, binWidthArcsec)
    binCount = len(edges) - 1
    keep = np.isfinite(flux) & np.isfinite(slitPosition) & (np.abs(slitPosition) <= halfLength)
    flux, order = flux[keep], order[keep]
    binIndex = np.clip(np.digitize(slitPosition[keep], edges) - 1, 0, binCount - 1)

    scaledProfiles = [
        scaled
        for scaled in (
            _scaled_order_profile(flux[order == thisOrder], binIndex[order == thisOrder], binCount)
            for thisOrder in np.unique(order)
        )
        if scaled is not None
    ]
    if not scaledProfiles:
        return float("nan")

    # BINS THAT AN ORDER DID NOT FILL ADD NOTHING TO THE SUM
    summed = np.nansum(scaledProfiles, axis=0) / np.sqrt(len(scaledProfiles))
    return float(np.max(summed))


def _scaled_order_profile(flux: np.ndarray, binIndex: np.ndarray, binCount: int) -> np.ndarray | None:
    """*the cross-slit profile of one order, less its median and divided by its robust scatter*

    **Key Arguments:**

    - ``flux`` -- the flux of the order's pixels
    - ``binIndex`` -- the slit bin of each pixel
    - ``binCount`` -- the number of slit bins

    **Return:**

    - ``scaled`` -- the scaled profile (NaN in bins with too few pixels), or None when the order gives no profile
    """
    profile = np.full(binCount, np.nan)
    for index in np.unique(binIndex):
        values = flux[binIndex == index]
        if len(values) >= MIN_PIXELS_PER_BIN:
            profile[index] = np.median(values)
    if np.count_nonzero(np.isfinite(profile)) < MIN_BINS_PER_ORDER:
        return None
    residual = profile - np.nanmedian(profile)
    sigma = MAD_TO_SIGMA * np.nanmedian(np.abs(residual))
    if not np.isfinite(sigma) or sigma <= 0:
        return None
    return residual / sigma


def stacked_frame_mask(presences: Sequence[frame_presence]) -> tuple[bool, ...]:
    """*which frames to stack: those that hold an object, or every frame when none does*

    **Key Arguments:**

    - ``presences`` -- the object test of each frame

    **Return:**

    - ``mask`` -- True for each frame to stack, in the order given

    **Usage:**

    ```python
    mask = stacked_frame_mask(presences)
    ```
    """
    mask = tuple(presence.hasObject for presence in presences)
    return mask if any(mask) else tuple(True for _ in presences)
