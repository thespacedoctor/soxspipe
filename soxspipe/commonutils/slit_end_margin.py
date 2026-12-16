#!/usr/bin/env python
"""
*Find the usable slit ends of an order, and tell when a flux standard sits too close to one of them*

The slit image moves along the slit with the rotator, so the slit ends of the rotator-0 flat and 2D map can lie under
the object of a night frame. A flux standard must therefore keep a margin from each usable slit end (DY-2509). The
distance is measured from the object centre, and the ends on the whole slit of the 2D map, not in the extraction window
(DY-2739).

:Author:
    David Young

:Date Created:
    December 16, 2026
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from types import MappingProxyType
from typing import NamedTuple

import numpy as np

# THE STEP (ARCSEC) OF THE SLIT POSITIONS AT WHICH THE GOOD FRACTION IS MEASURED
SLIT_STEP_ARCSEC = 0.05
# THE PIXELS THAT SHARE A GOOD FRACTION: ABOUT ONE PIXEL ALONG THE SLIT, 51 ALONG THE DISPERSION AXIS
SLIT_WINDOW_STEPS = 7
DISPERSION_WINDOW_PIXELS = 51
# A SLIT POSITION IS USABLE WHEN AT LEAST THIS FRACTION OF ITS PIXELS IS NOT FLAGGED
MINIMUM_GOOD_FRACTION = 0.5
# THE SLIT ENDS WHERE ITS OUTERMOST USABLE STRETCH OF THIS LENGTH ENDS. THE FLAT FLAGS ITS ROLL-OFF AT THE SLIT END BUT
# NOT THE SLIVER BEYOND IT, AND THAT SLIVER IS SHORTER THAN THIS
MINIMUM_USABLE_STRETCH_ARCSEC = 1.0


class two_d_map(NamedTuple):
    """*the images of the 2D dispersion map, at the binning of the frame*"""

    order: np.ndarray
    wavelength: np.ndarray
    slit: np.ndarray
    # THE ``dispersion-axis`` DETECTOR PARAMETER. "x" (SOXS VIS): ONE WAVELENGTH PER ROW. "y" (SOXS NIR): ONE PER COLUMN
    dispersionAxis: str


class slit_ends(NamedTuple):
    """*the usable slit ends (arcsec) of an order at each dispersion pixel that has them, in wavelength order*"""

    wavelength: np.ndarray
    lower: np.ndarray
    upper: np.ndarray


class object_position(NamedTuple):
    """*where an object sits on the slit of one difference frame*

    ``name`` is the nod position, or an empty string for a frame with one object. ``mask`` is the bad-pixel mask of the
    frame that holds the object there, before any shift along the slit. ``slitOffsets`` is the distance (arcsec) of each
    order from the object trace to this position, 0 for an order it does not hold.
    """

    name: str
    mask: np.ndarray | None
    slitOffsets: Mapping[int, float] = MappingProxyType({})


class near_slit_end(NamedTuple):
    """*an order where the object is within the margin of a usable slit end*

    ``fraction`` is the share of the slices within the margin. ``objectArcsec`` and ``slitEndArcsec`` are the medians
    of the object centre and of the nearest usable slit end over those slices.
    """

    order: int
    wavelengthMin: float
    wavelengthMax: float
    fraction: float
    position: str
    objectArcsec: float
    slitEndArcsec: float


def usable_slit_ends(mask: np.ndarray | None, images: two_d_map, order: int) -> slit_ends:
    """*find the two ends of the usable slit at each dispersion pixel of an order*

    The end is the last slit position, going outwards, where at least half of the pixels around it are not flagged. A
    masked band with usable slit beyond it is not an end.

    **Key Arguments:**

    - ``mask`` -- the bad-pixel mask of the frame, True where a pixel is flagged, or *None* for no flagged pixel
    - ``images`` -- the ``two_d_map`` of the frame
    - ``order`` -- the order number

    **Return:**

    - ``ends`` -- the ``slit_ends`` of the order, empty when it has no usable slit

    **Usage:**

    ```python
    ends = usable_slit_ends(frame.mask, images, order=3)
    ```
    """
    from scipy.ndimage import binary_opening, uniform_filter

    isOrder = (np.rint(np.nan_to_num(images.order)) == int(order)) & np.isfinite(images.slit)
    rows, columns = np.nonzero(isOrder)
    if not rows.size:
        return slit_ends(*(np.empty(0) for _ in range(3)))
    dispersionPixels = rows if images.dispersionAxis == "x" else columns
    isGood = np.ones(rows.size) if mask is None else 1.0 - (np.asarray(mask)[rows, columns] != 0)

    # COUNT ALL THE PIXELS AND THE GOOD ONES ON A GRID OF DISPERSION PIXEL AGAINST SLIT POSITION
    lines = dispersionPixels - dispersionPixels.min()
    steps = np.rint(images.slit[rows, columns] / SLIT_STEP_ARCSEC).astype(int)
    firstStep = steps.min()
    shape = (lines.max() + 1, steps.max() - firstStep + 1)
    cells = np.ravel_multi_index((lines, steps - firstStep), shape)
    size = (DISPERSION_WINDOW_PIXELS, SLIT_WINDOW_STEPS)

    def count(weights: np.ndarray) -> np.ndarray:
        image = np.bincount(cells, weights=weights, minlength=shape[0] * shape[1]).reshape(shape)
        return np.rint(uniform_filter(image, size=size, mode="constant") * size[0] * size[1])

    pixelCount = count(np.ones(rows.size))
    isUsable = (pixelCount > 0) & (count(isGood) >= MINIMUM_GOOD_FRACTION * pixelCount)
    stretch = round(MINIMUM_USABLE_STRETCH_ARCSEC / SLIT_STEP_ARCSEC)
    isUsable = binary_opening(isUsable, structure=np.ones((1, stretch)))

    # THE WAVELENGTH OF A DISPERSION PIXEL IS THE MEAN OVER THE PIXELS OF THE ORDER ACROSS THE SLIT
    pixelsPerLine = np.bincount(lines, minlength=shape[0])
    wavelengthSum = np.bincount(lines, weights=images.wavelength[rows, columns], minlength=shape[0])
    hasEnds = isUsable.any(axis=1) & (pixelsPerLine > 0)
    isUsable = isUsable[hasEnds]
    wavelength = wavelengthSum[hasEnds] / pixelsPerLine[hasEnds]
    lower = (firstStep + np.argmax(isUsable, axis=1)) * SLIT_STEP_ARCSEC
    upper = (firstStep + shape[1] - 1 - np.argmax(isUsable[:, ::-1], axis=1)) * SLIT_STEP_ARCSEC
    byWavelength = np.argsort(wavelength)
    return slit_ends(wavelength[byWavelength], lower[byWavelength], upper[byWavelength])


def near_slit_ends(
    order: int,
    wavelengths: np.ndarray,
    centres: np.ndarray,
    positions: Sequence[object_position],
    images: two_d_map,
    marginArcsec: float,
    minimumFraction: float,
) -> list[near_slit_end] | None:
    """*find the positions of an object whose centre is within the margin of a usable slit end in one order*

    **Key Arguments:**

    - ``order`` -- the order number
    - ``wavelengths`` -- the wavelength of each extracted slice of the order
    - ``centres`` -- the slit position (arcsec) of the object trace at each slice
    - ``positions`` -- the ``object_position`` of each nod position in the extracted frame, or the one position
    - ``images`` -- the ``two_d_map`` of the frame
    - ``marginArcsec`` -- a slice is near the end when the object centre is closer than this to it, or beyond it
    - ``minimumFraction`` -- a position is returned when more than this share of the slices is near an end

    **Return:**

    - ``nearEnds`` -- a ``near_slit_end`` for each position that is too close, or *None* when the order has no usable
      slit at one of the positions, so it cannot be checked

    **Usage:**

    ```python
    nearEnds = near_slit_ends(3, wavelengths, centres, [object_position("", frame.mask)], images, 1.2, 0.2)
    ```
    """
    nearEnds = []
    for position in positions:
        ends = usable_slit_ends(position.mask, images, order)
        if not ends.wavelength.size:
            return None
        centre = np.asarray(centres, dtype=float) + position.slitOffsets.get(order, 0.0)
        lower = np.interp(wavelengths, ends.wavelength, ends.lower)
        upper = np.interp(wavelengths, ends.wavelength, ends.upper)
        isNear = np.minimum(upper - centre, centre - lower) < marginArcsec
        fraction = float(isNear.mean())
        if fraction <= minimumFraction:
            continue
        nearest = np.where(upper - centre < centre - lower, upper, lower)
        nearEnds.append(
            near_slit_end(
                order=int(order),
                wavelengthMin=float(np.min(wavelengths)),
                wavelengthMax=float(np.max(wavelengths)),
                fraction=fraction,
                position=position.name,
                objectArcsec=float(np.median(centre[isNear])),
                slitEndArcsec=float(np.median(nearest[isNear])),
            )
        )
    return nearEnds


def describe_near_slit_ends(nearEnds: Sequence[near_slit_end]) -> str:
    """*say, for an error message, where the object and the usable slit end are in each order*

    **Key Arguments:**

    - ``nearEnds`` -- the ``near_slit_end`` records

    **Return:**

    - ``description`` -- one clause for each record, separated by semicolons

    **Usage:**

    ```python
    log.error(f"The object is too close to a slit end: {describe_near_slit_ends(nearEnds)}.")
    ```
    """
    clauses = []
    for near in nearEnds:
        where = f" at nod position {near.position}" if near.position else ""
        # POSITIVE WHEN THE OBJECT IS ON THE USABLE SIDE OF THE END. THE SLIT CENTRE IS AT 0 ARCSEC
        clearance = (near.slitEndArcsec - near.objectArcsec) * np.sign(near.slitEndArcsec)
        side = "from" if clearance >= 0 else "beyond"
        clauses.append(
            f"order {near.order}: the object{where} is at {near.objectArcsec:+.2f} arcsec, {abs(clearance):.2f} "
            f"arcsec {side} the usable slit end at {near.slitEndArcsec:+.2f} arcsec"
        )
    return "; ".join(clauses)
