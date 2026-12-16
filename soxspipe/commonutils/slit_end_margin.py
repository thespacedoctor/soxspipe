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
# THE PIXELS ALONG THE DISPERSION AXIS THAT SHARE A GOOD FRACTION
DISPERSION_WINDOW_PIXELS = 51
# A SLICE IS CHECKED WHEN A MEASURED SLIT END LIES WITHIN THIS MANY DISPERSION PIXELS. THE END AT A PIXEL IS MEASURED
# FROM THE PIXELS HALF A WINDOW EACH SIDE OF IT, SO IT STILL DESCRIBES A SLICE WITHIN THAT REACH, BUT NONE BEYOND
SLIT_END_REACH_PIXELS = DISPERSION_WINDOW_PIXELS // 2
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
    """*the usable slit ends (arcsec) of an order at each of its dispersion pixels, in wavelength order*

    ``pixel`` is the pixel number along the dispersion axis. ``lower`` and ``upper`` are NaN where the pixel has no
    usable slit, so its ends are not measured.
    """

    wavelength: np.ndarray
    pixel: np.ndarray
    lower: np.ndarray
    upper: np.ndarray


class object_position(NamedTuple):
    """*where an object sits on the slit of one difference frame*

    ``name`` is the nod position, or an empty string for a frame with one object. ``mask`` is the bad-pixel mask of the
    frame that holds the object there, before any shift along the slit. ``slitOffsets`` is the distance (arcsec) of each
    order from the object trace to this position. Empty when the trace is at this position. Where it holds some orders
    only, the position of the object in the others is not known, so they cannot be checked.
    """

    name: str
    mask: np.ndarray | None
    slitOffsets: Mapping[int, float] = MappingProxyType({})


class near_slit_end(NamedTuple):
    """*an order where the object is within the margin of a usable slit end*

    ``fraction`` is the share of the checked slices within the margin. ``objectArcsec`` and ``slitEndArcsec`` are the
    medians of the object centre and of the nearest usable slit end over those slices. ``checkedFraction`` is the share
    of the slices that could be checked.
    """

    order: int
    wavelengthMin: float
    wavelengthMax: float
    fraction: float
    position: str
    objectArcsec: float
    slitEndArcsec: float
    checkedFraction: float = 1.0


class position_check(NamedTuple):
    """*the result of the margin check of one order at one nod position*

    ``checkedFraction`` is the share of the slices that have a finite object centre and a measured slit end close by.
    ``nearEnd`` is *None* when the object is clear of the margin in the checked slices, or no slice could be checked.
    """

    order: int
    position: str
    checkedFraction: float
    nearEnd: near_slit_end | None


def usable_slit_ends(mask: np.ndarray | None, images: two_d_map, order: int) -> slit_ends:
    """*find the two ends of the usable slit at each dispersion pixel of an order*

    The end is the last slit position, going outwards, where at least half of the pixels around it are not flagged. A
    masked band with usable slit beyond it is not an end.

    **Key Arguments:**

    - ``mask`` -- the bad-pixel mask of the frame, True where a pixel is flagged, or *None* for no flagged pixel
    - ``images`` -- the ``two_d_map`` of the frame
    - ``order`` -- the order number

    **Return:**

    - ``ends`` -- the ``slit_ends`` of the order, empty when the order is not in the map

    **Usage:**

    ```python
    ends = usable_slit_ends(frame.mask, images, order=3)
    ```
    """
    isOrder = (np.rint(np.nan_to_num(images.order)) == int(order)) & np.isfinite(images.slit)
    rows, columns = np.nonzero(isOrder)
    if not rows.size:
        return slit_ends(*(np.empty(0) for _ in slit_ends._fields))
    # ONE LINE IS ONE PIXEL ALONG THE DISPERSION AXIS
    linePixels = rows if images.dispersionAxis == "x" else columns
    firstLine = linePixels.min()
    lines = linePixels - firstLine
    isGood = np.ones(rows.size) if mask is None else 1.0 - (np.asarray(mask)[rows, columns] != 0)
    isUsable, firstStep = _usable_slit_steps(
        lines, images.slit[rows, columns], isGood, _slit_window_steps(images, isOrder)
    )

    hasEnds = isUsable.any(axis=1)
    lower = np.where(hasEnds, firstStep + np.argmax(isUsable, axis=1), np.nan) * SLIT_STEP_ARCSEC
    lastStep = firstStep + isUsable.shape[1] - 1
    upper = np.where(hasEnds, lastStep - np.argmax(isUsable[:, ::-1], axis=1), np.nan) * SLIT_STEP_ARCSEC

    # THE WAVELENGTH OF A LINE IS THE MEAN OVER THE PIXELS OF THE ORDER ACROSS THE SLIT
    pixelsPerLine = np.bincount(lines)
    inOrder = np.flatnonzero(pixelsPerLine)
    wavelength = np.bincount(lines, weights=images.wavelength[rows, columns])[inOrder] / pixelsPerLine[inOrder]
    byWavelength = np.argsort(wavelength)
    inOrder = inOrder[byWavelength]
    return slit_ends(wavelength[byWavelength], firstLine + inOrder, lower[inOrder], upper[inOrder])


def _slit_window_steps(images: two_d_map, isOrder: np.ndarray) -> int:
    """*the number of slit steps that share a good fraction: the smallest odd window wider than a pixel of the order*

    The pixel scale along the slit depends on the arm and the binning. A window narrower than a pixel leaves steps with
    no pixel in them, which look like the end of the slit (DY-2739).

    **Key Arguments:**

    - ``images`` -- the ``two_d_map`` of the frame
    - ``isOrder`` -- boolean image, True on the pixels of the order

    **Return:**

    - ``steps`` -- the window, in steps of ``SLIT_STEP_ARCSEC``
    """
    slit = np.where(isOrder, images.slit, np.nan)
    pixelSteps = np.abs(np.diff(slit, axis=1 if images.dispersionAxis == "x" else 0))
    pixelSteps = pixelSteps[np.isfinite(pixelSteps)]
    arcsecPerPixel = float(np.median(pixelSteps)) if pixelSteps.size else 0.0
    return 2 * int(np.ceil(arcsecPerPixel / SLIT_STEP_ARCSEC / 2)) + 1


def _usable_slit_steps(
    lines: np.ndarray, slit: np.ndarray, isGood: np.ndarray, windowSteps: int
) -> tuple[np.ndarray, int]:
    """*find the usable slit positions of each dispersion pixel of an order*

    **Key Arguments:**

    - ``lines`` -- the dispersion pixel of each pixel of the order, counted from the first one of the order
    - ``slit`` -- the slit position (arcsec) of each pixel
    - ``isGood`` -- 1 for each pixel that is not flagged, else 0
    - ``windowSteps`` -- the number of slit steps that share a good fraction

    **Return:**

    - ``isUsable`` -- boolean grid of dispersion pixel against slit step
    - ``firstStep`` -- the slit position of its first column, in steps of ``SLIT_STEP_ARCSEC``
    """
    from scipy.ndimage import binary_opening, uniform_filter

    steps = np.rint(slit / SLIT_STEP_ARCSEC).astype(int)
    firstStep = int(steps.min())
    shape = (lines.max() + 1, steps.max() - firstStep + 1)
    cells = np.ravel_multi_index((lines, steps - firstStep), shape)
    size = (DISPERSION_WINDOW_PIXELS, windowSteps)

    def count(weights: np.ndarray) -> np.ndarray:
        image = np.bincount(cells, weights=weights, minlength=shape[0] * shape[1]).reshape(shape)
        return np.rint(uniform_filter(image, size=size, mode="constant") * size[0] * size[1])

    pixelCount = count(np.ones(lines.size))
    isUsable = (pixelCount > 0) & (count(isGood) >= MINIMUM_GOOD_FRACTION * pixelCount)
    stretch = round(MINIMUM_USABLE_STRETCH_ARCSEC / SLIT_STEP_ARCSEC)
    return binary_opening(isUsable, structure=np.ones((1, stretch))), firstStep


def _ends_at(ends: slit_ends, wavelengths: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """*the measured slit ends nearest to each wavelength, NaN where none lies within ``SLIT_END_REACH_PIXELS``*

    **Key Arguments:**

    - ``ends`` -- the ``slit_ends`` of the order
    - ``wavelengths`` -- the wavelengths of the slices

    **Return:**

    - ``lower`` -- the lower slit end (arcsec) of each slice
    - ``upper`` -- the upper slit end (arcsec) of each slice
    """
    isMeasured = np.isfinite(ends.lower)
    if not isMeasured.any():
        return np.full(wavelengths.shape, np.nan), np.full(wavelengths.shape, np.nan)

    # THE DISTANCE IS COUNTED IN PIXELS. A SLICE OUTSIDE THE WAVELENGTHS OF THE ORDER IS AS MANY PIXELS FURTHER AWAY
    first, last = ends.wavelength[0], ends.wavelength[-1]
    pixels = np.interp(wavelengths, ends.wavelength, ends.pixel)
    pixelWidth = (last - first) / max(ends.wavelength.size - 1, 1)
    outside = np.clip(np.maximum(first - wavelengths, wavelengths - last), 0.0, None)

    byPixel = np.argsort(ends.pixel[isMeasured])
    measuredPixels = ends.pixel[isMeasured][byPixel]
    nearest = np.rint(np.interp(np.nan_to_num(pixels), measuredPixels, np.arange(measuredPixels.size))).astype(int)
    distance = np.abs(measuredPixels[nearest] - pixels)
    isClose = distance * pixelWidth + outside <= SLIT_END_REACH_PIXELS * pixelWidth
    return tuple(np.where(isClose, end[isMeasured][byPixel][nearest], np.nan) for end in (ends.lower, ends.upper))


def check_slit_ends(
    order: int,
    wavelengths: np.ndarray,
    centres: np.ndarray,
    positions: Sequence[object_position],
    images: two_d_map,
    marginArcsec: float,
    minimumFraction: float,
) -> list[position_check]:
    """*check at each nod position whether the object centre of one order is within the margin of a usable slit end*

    Each position is judged on its own, over the slices that can be checked there.

    **Key Arguments:**

    - ``order`` -- the order number
    - ``wavelengths`` -- the wavelength of each extracted slice of the order
    - ``centres`` -- the slit position (arcsec) of the object trace at each slice
    - ``positions`` -- the ``object_position`` of each nod position in the extracted frame, or the one position
    - ``images`` -- the ``two_d_map`` of the frame
    - ``marginArcsec`` -- a slice is near the end when the object centre is closer than this to it, or beyond it
    - ``minimumFraction`` -- the object is near an end when more than this share of the checked slices is

    **Return:**

    - ``checks`` -- one ``position_check`` for each position

    **Usage:**

    ```python
    checks = check_slit_ends(3, wavelengths, centres, [object_position("", frame.mask)], images, 1.2, 0.2)
    ```
    """
    checks = []
    for position in positions:
        offset = position.slitOffsets.get(order, np.nan) if position.slitOffsets else 0.0
        lower, upper = _ends_at(usable_slit_ends(position.mask, images, order), np.asarray(wavelengths, dtype=float))
        nearEnd, checkedFraction = _near_slit_end(
            (order, position.name), wavelengths, np.asarray(centres, dtype=float) + offset, (lower, upper), marginArcsec
        )
        isNear = nearEnd is not None and nearEnd.fraction > minimumFraction
        checks.append(position_check(int(order), position.name, checkedFraction, nearEnd if isNear else None))
    return checks


def _near_slit_end(
    orderAndPosition: tuple[int, str],
    wavelengths: np.ndarray,
    centre: np.ndarray,
    ends: tuple[np.ndarray, np.ndarray],
    marginArcsec: float,
) -> tuple[near_slit_end | None, float]:
    """*measure how much of an order has its object centre within the margin, over the slices that can be checked*

    **Key Arguments:**

    - ``orderAndPosition`` -- the order number and the name of the nod position
    - ``wavelengths`` -- the wavelength of each slice
    - ``centre`` -- the slit position (arcsec) of the object at each slice, NaN where it is not known
    - ``ends`` -- the lower and the upper slit end (arcsec) at each slice, NaN where they are not measured
    - ``marginArcsec`` -- the margin

    **Return:**

    - ``nearEnd`` -- the ``near_slit_end``, or *None* when no slice is within the margin
    - ``checkedFraction`` -- the share of the slices that could be checked
    """
    lower, upper = ends
    isChecked = np.isfinite(centre) & np.isfinite(lower) & np.isfinite(upper)
    checkedFraction = float(isChecked.mean()) if isChecked.size else 0.0
    isNear = isChecked & (np.minimum(upper - centre, centre - lower) < marginArcsec)
    if not isNear.any():
        return None, checkedFraction

    order, position = orderAndPosition
    nearest = np.where(upper - centre < centre - lower, upper, lower)
    nearEnd = near_slit_end(
        order=int(order),
        wavelengthMin=float(np.min(wavelengths)),
        wavelengthMax=float(np.max(wavelengths)),
        fraction=float(isNear.sum() / isChecked.sum()),
        position=position,
        objectArcsec=float(np.median(centre[isNear])),
        slitEndArcsec=float(np.median(nearest[isNear])),
        checkedFraction=checkedFraction,
    )
    return nearEnd, checkedFraction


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
        partly = f" ({near.checkedFraction:.0%} of the slices checked)" if near.checkedFraction < 0.995 else ""
        clauses.append(
            f"order {near.order}: the object{where} is at {near.objectArcsec:+.2f} arcsec, {abs(clearance):.2f} "
            f"arcsec {side} the usable slit end at {near.slitEndArcsec:+.2f} arcsec{partly}"
        )
    return "; ".join(clauses)
