"""
*find saturated raw pixels and count the dispersion pixels where they hit the object trace (DY-2721)*

A raw pixel is saturated when its value is at or above the ``saturation`` level of its arm in the detector parameters
(SOXS VIS 65535 ADU, SOXS NIR 45000 ADU). The SOXS NIR up-the-ramp fit also returns a wrong value near 0 in the core
of a strongly saturated pixel, so an arm whose detector parameters set ``saturation-holes`` also flags these "holes":
low pixels joined to a saturated pixel.

The science and standard recipes add the saturated pixels to the bad-pixel mask, record the most saturated raw frame
in the ``N SATURATED PIXELS`` QC (information only) and the hits on the object trace in ``N SATURATED TRACE``, which
``qc-acceptable-ranges`` fails at 10. The lamp-flat recipe records ``N SATURATED PIXELS`` and does not mask the pixels.
On VIS it keeps each frame's mask, to leave saturated flats out of the master flat (`saturated_flats`, DY-2749).
On SOXS NIR the arc recipes keep each frame's mask, to drop the arc lines with a saturated core (`saturated_arc_lines`,
DY-2722). They do not mask the pixels.

:Author:
    David Young & Marco Landoni

:Date Created:
    December 10, 2026
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from typing import Any, NamedTuple

import numpy as np

SATURATED_TRACE_QC = "N SATURATED TRACE"
SATURATED_PIXELS_QC = "N SATURATED PIXELS"
SATURATED_TRACE_QC_COMMENT = "Dispersion pixels with a saturated pixel on the object trace"
SATURATED_PIXELS_QC_COMMENT = "Saturated pixels in the most saturated raw frame"
# THE OBJECT TRACE IS THE SLIT WITHIN THIS DISTANCE (ARCSEC) OF THE FITTED OBJECT CENTRE
TRACE_HALF_WIDTH_ARCSEC = 3.0
# A NIR HOLE IS BELOW THIS FRACTION OF THE SATURATION LEVEL AND OF THE BRIGHTEST PIXEL AROUND IT
HOLE_FRACTION = 0.1
# A HOLE THAT STARTS A GROUP SITS AMONG BRIGHT PIXELS: THE MEDIAN OF ITS 8 NEIGHBOURS IS AT LEAST THIS FRACTION OF THE
# SATURATION LEVEL (ABOUT 20000 ADU AT 45000, THE DY-1375 RULE). SKY BESIDE A SATURATED PIXEL IS THEREFORE NOT A HOLE
HOLE_NEIGHBOUR_FRACTION = 0.4
# THE SIDE OF THE PIXEL NEIGHBOURHOOD THE HOLE RULE LOOKS AT (3X3)
HOLE_NEIGHBOURHOOD_SIZE = 3
# THE RECIPES THAT MASK SATURATED PIXELS AND COUNT THE SATURATED TRACE
SATURATION_MASK_RECIPES = frozenset({"soxs-stare", "soxs-stare-std", "soxs-nod", "soxs-nod-std", "soxs-offset"})
# THE RECIPES THAT RECORD THE NUMBER OF SATURATED PIXELS
SATURATION_COUNT_RECIPES = SATURATION_MASK_RECIPES | {"soxs-mflat"}
# THE ARC RECIPES KEEP THE SATURATED-PIXEL MASK OF EACH RAW FRAME ON THIS ARM, TO DROP THE SATURATED LINES (DY-2722).
# THE VIS LINE LIST ALREADY AVOIDS THE SATURATED PARTS OF A VIS ARC (DY-1375)
SATURATED_ARC_RECIPES = frozenset({"soxs-disp-solution", "soxs-spat-solution"})
SATURATED_ARC_MASK_ARM = "NIR"
# THE LAMP-FLAT RECIPE KEEPS THE SATURATED-PIXEL MASK OF EACH RAW FRAME ON THIS ARM, TO COUNT ITS SATURATED IN-ORDER
# PIXELS (DY-2749). IT DOES NOT MASK THEM
SATURATED_FLAT_MASK_ARM = "VIS"
# THE STANDARD-STAR RECIPES, WHICH FAIL ON A SATURATED TRACE THROUGH THEIR `n-saturated-trace` RANGE. A SCIENCE RECIPE
# ONLY WARNS (DY-2721 RULING 2026-12-11)
SATURATION_FAIL_RECIPES = frozenset({"soxs-stare-std", "soxs-nod-std"})
# A TRACE SATURATED OVER THIS MANY DISPERSION PIXELS OR MORE IS SATURATED, NOT HIT BY A COSMIC RAY. IT MATCHES THE UPPER
# LIMIT OF THE STANDARD-STAR `n-saturated-trace` RANGE
SATURATED_TRACE_LIMIT = 10


class order_trace(NamedTuple):
    """*the object trace of one order: its slit centre and the wavelength window extraction keeps*"""

    # POLYNOMIAL COEFFICIENTS (HIGHEST POWER FIRST) OF THE SLIT CENTRE (ARCSEC) AGAINST WAVELENGTH (NM)
    centreCoeffs: np.ndarray
    wavelengthMin: float
    wavelengthMax: float


class saturated_frame(NamedTuple):
    """*the saturated pixels of one prepared raw frame*"""

    # THE MJD-OBS OF THE FRAME, WHICH NAMES IT
    key: Any
    pixelCount: int
    # THE SATURATED PIXELS, OR NONE WHEN THE RECIPE ONLY COUNTS THEM
    mask: np.ndarray | None


def saturation_level(detectorParams: Mapping[str, Any]) -> float | None:
    """*the saturation level (ADU) of an arm, or None when its detector parameters set none*

    **Key Arguments:**

    - ``detectorParams`` -- the detector parameters of the arm, from `detector_lookup`

    **Return:**

    - ``level`` -- the ``saturation`` value as a float, or *None*
    """
    level = detectorParams.get("saturation")
    return None if level is None else float(level)


def checks_saturated_flats(instrument: str, arm: str) -> bool:
    """*say whether the lamp-flat recipe leaves saturated flats out of the master flat: SOXS VIS only (DY-2749)*

    **Key Arguments:**

    - ``instrument`` -- the instrument identifier, `soxs` or `xsh`
    - ``arm`` -- the arm of the frames

    **Return:**

    - ``checks`` -- True for SOXS VIS
    """
    from soxspipe.commonutils.instrument_identifier import SOXS_INSTRUMENT

    return instrument == SOXS_INSTRUMENT and str(arm).upper() == SATURATED_FLAT_MASK_ARM


def checks_saturated_arcs(recipeName: str, instrument: str, arm: str) -> bool:
    """*say whether an arc recipe drops the arc lines with a saturated core: SOXS NIR only (DY-2722)*

    **Key Arguments:**

    - ``recipeName`` -- the recipe name as it appears in the settings
    - ``instrument`` -- the instrument identifier, `soxs` or `xsh`
    - ``arm`` -- the arm of the frames

    **Return:**

    - ``checks`` -- True for the dispersion and spatial solution recipes on SOXS NIR
    """
    from soxspipe.commonutils.instrument_identifier import SOXS_INSTRUMENT

    return (
        recipeName in SATURATED_ARC_RECIPES
        and instrument == SOXS_INSTRUMENT
        and str(arm).upper() == SATURATED_ARC_MASK_ARM
    )


def keeps_saturated_mask(recipeName: str, instrument: str, arm: str) -> bool:
    """*say whether a recipe keeps the saturated-pixel mask of each raw frame in its saturation record*

    **Key Arguments:**

    - ``recipeName`` -- the recipe name as it appears in the settings
    - ``instrument`` -- the instrument identifier, `soxs` or `xsh`
    - ``arm`` -- the arm of the frames

    **Return:**

    - ``keeps`` -- True for the recipes that mask saturated pixels, for the lamp-flat recipe where it checks for
      saturated flats, and for the arc recipes where they check for saturated arc lines
    """
    if recipeName in SATURATION_MASK_RECIPES or checks_saturated_arcs(recipeName, instrument, arm):
        return True
    return recipeName == "soxs-mflat" and checks_saturated_flats(instrument, arm)


def saturated_pixel_mask(rawData: np.ndarray, level: float, findHoles: bool = False) -> np.ndarray:
    """*flag the raw pixels at or above the saturation level, and the NIR holes when asked*

    **Key Arguments:**

    - ``rawData`` -- the raw frame, trimmed, in ADU (before the gain correction)
    - ``level`` -- the saturation level (ADU)
    - ``findHoles`` -- also flag the low pixels joined to a saturated pixel (see `nir_hole_mask`). Default *False*

    **Return:**

    - ``mask`` -- boolean image, *True* for a saturated pixel

    **Usage:**

    ```python
    from soxspipe.commonutils.saturation import saturated_pixel_mask
    mask = saturated_pixel_mask(frame.data, 45000.0, findHoles=True)
    ```
    """
    data = np.asarray(rawData, dtype=float)
    isSaturated = data >= level
    if findHoles:
        isSaturated |= nir_hole_mask(data, isSaturated, level)
    return isSaturated


def nir_hole_mask(data: np.ndarray, isSaturated: np.ndarray, level: float) -> np.ndarray:
    """*the NIR "holes": low pixels in the core of a saturated pixel group*

    The up-the-ramp fit of a strongly saturated NIR pixel returns a value near 0. A hole candidate is below
    ``HOLE_FRACTION`` of the saturation level and below ``HOLE_FRACTION`` of the brightest pixel of its 3x3
    neighbourhood. A candidate starts a hole when it touches a saturated pixel and the median of its 8 neighbours is at
    least ``HOLE_NEIGHBOUR_FRACTION`` of the level, so it sits inside a bright core. Candidates joined (8-connected) to
    such a start are holes too. Sky beside a saturated pixel and a dead pixel away from saturation are not holes.

    **Key Arguments:**

    - ``data`` -- the raw frame (ADU)
    - ``isSaturated`` -- boolean image of the pixels at or above the level
    - ``level`` -- the saturation level (ADU)

    **Return:**

    - ``holes`` -- boolean image, *True* for a hole
    """
    from scipy import ndimage

    noHoles = np.zeros_like(isSaturated, dtype=bool)
    if not isSaturated.any():
        return noHoles

    with np.errstate(invalid="ignore"):
        localMax = ndimage.maximum_filter(data, size=HOLE_NEIGHBOURHOOD_SIZE, mode="nearest")
        isCandidate = (data < HOLE_FRACTION * level) & (data < HOLE_FRACTION * localMax) & ~isSaturated
        if not isCandidate.any():
            return noHoles
        ring = np.ones((HOLE_NEIGHBOURHOOD_SIZE, HOLE_NEIGHBOURHOOD_SIZE), dtype=bool)
        ring[HOLE_NEIGHBOURHOOD_SIZE // 2, HOLE_NEIGHBOURHOOD_SIZE // 2] = False
        neighbourMedian = ndimage.median_filter(data, footprint=ring, mode="nearest")
        isStart = (
            isCandidate
            & (neighbourMedian >= HOLE_NEIGHBOUR_FRACTION * level)
            & ndimage.binary_dilation(isSaturated, structure=np.ones((3, 3), dtype=bool))
        )
    if not isStart.any():
        return noHoles

    labels, _ = ndimage.label(isCandidate, structure=np.ones((3, 3), dtype=bool))
    return np.isin(labels, np.unique(labels[isStart]))


def count_saturated_trace_pixels(
    saturatedMask: np.ndarray,
    orderImage: np.ndarray,
    wavelengthImage: np.ndarray,
    slitImage: np.ndarray,
    traces: Mapping[int, order_trace],
    dispersionAxis: str,
    halfWidthArcsec: float = TRACE_HALF_WIDTH_ARCSEC,
) -> int:
    """*count the dispersion pixels whose object trace holds a saturated pixel*

    A saturated pixel is on the trace when it lies in an order with a trace, within ``halfWidthArcsec`` of the slit
    centre the trace gives at its wavelength, and inside the ``wavelengthMin``-``wavelengthMax`` window of the order.
    Each (order, dispersion pixel) pair counts once, however many of its pixels are saturated.

    **Key Arguments:**

    - ``saturatedMask`` -- boolean image of the saturated pixels
    - ``orderImage`` -- the order of each pixel (NaN or 0 between the orders), from the 2D dispersion map
    - ``wavelengthImage`` -- the wavelength (nm) of each pixel
    - ``slitImage`` -- the slit position (arcsec) of each pixel
    - ``traces`` -- ``{order: order_trace}`` of the orders with an object trace
    - ``dispersionAxis`` -- ``"y"`` when the dispersion runs along the rows, ``"x"`` along the columns
    - ``halfWidthArcsec`` -- the half width of the trace. Default ``TRACE_HALF_WIDTH_ARCSEC``

    **Return:**

    - ``count`` -- the number of (order, dispersion pixel) pairs with a saturated trace pixel
    """
    rows, cols = np.nonzero(saturatedMask)
    if not rows.size:
        return 0

    orders = np.asarray(orderImage, dtype=float)[rows, cols]
    wavelengths = np.asarray(wavelengthImage, dtype=float)[rows, cols]
    slitPositions = np.asarray(slitImage, dtype=float)[rows, cols]
    dispersionPixels = rows if dispersionAxis == "y" else cols

    isOnTrace = np.zeros(rows.size, dtype=bool)
    with np.errstate(invalid="ignore"):
        roundedOrders = np.rint(orders)
        for order, trace in traces.items():
            inOrder = roundedOrders == int(order)
            if not inOrder.any():
                continue
            orderWavelengths = wavelengths[inOrder]
            centre = np.polyval(trace.centreCoeffs, orderWavelengths)
            isOnTrace[inOrder] = (
                (orderWavelengths >= trace.wavelengthMin)
                & (orderWavelengths <= trace.wavelengthMax)
                & (np.abs(slitPositions[inOrder] - centre) <= halfWidthArcsec)
            )

    if not isOnTrace.any():
        return 0
    pairs = np.column_stack([roundedOrders[isOnTrace].astype(int), dispersionPixels[isOnTrace]])
    return int(len(np.unique(pairs, axis=0)))


def transformer_order_traces(transformer: Any) -> dict[int, order_trace]:
    """*the object trace of each order an ``image_transformer`` rectifies: its slit-centre curve and wavelength window*

    **Key Arguments:**

    - ``transformer`` -- the ``image_transformer`` of an extraction

    **Return:**

    - ``traces`` -- ``{order: order_trace}``
    """
    return {
        int(order): order_trace(np.asarray(coeffs, dtype=float), float(window[0]), float(window[1]))
        for order, coeffs, window in zip(
            transformer.uniqueOrders, transformer.orderSlitCentreCoeffs, transformer.wlMinMax, strict=True
        )
    }


def _chosen_frames(frames: Sequence[saturated_frame], keys: Iterable[Any] | None) -> list[saturated_frame]:
    """*the frames named by ``keys``; every frame when ``keys`` is None or names none of them*

    Falling back to every frame keeps the count conservative when a frame lost the card that names it.

    **Key Arguments:**

    - ``frames`` -- the ``saturated_frame`` records of the recipe
    - ``keys`` -- the MJD-OBS of the frames to choose, or *None* for every frame

    **Return:**

    - ``chosen`` -- the chosen records
    """
    if keys is None:
        return list(frames)
    wanted = set(keys)
    chosen = [frame for frame in frames if frame.key in wanted]
    return chosen or list(frames)


def frames_mask(frames: Sequence[saturated_frame], keys: Iterable[Any] | None = None) -> np.ndarray | None:
    """*the union of the saturated-pixel masks of the named frames*

    **Key Arguments:**

    - ``frames`` -- the ``saturated_frame`` records of the recipe
    - ``keys`` -- the MJD-OBS of the frames to combine. Default *None* combines every frame; keys that name no frame
      also combine every frame

    **Return:**

    - ``mask`` -- the union of their masks, or *None* when no chosen frame kept a mask
    """
    masks = [frame.mask for frame in _chosen_frames(frames, keys) if frame.mask is not None]
    if not masks:
        return None
    return np.logical_or.reduce(masks)


def frames_pixel_count(frames: Sequence[saturated_frame], keys: Iterable[Any] | None = None) -> int | None:
    """*the number of saturated pixels in the most saturated of the named frames*

    **Key Arguments:**

    - ``frames`` -- the ``saturated_frame`` records of the recipe
    - ``keys`` -- the MJD-OBS of the frames to look at, as for `frames_mask`. Default *None*

    **Return:**

    - ``count`` -- the largest pixel count, or *None* when there are no frames
    """
    chosen = _chosen_frames(frames, keys)
    if not chosen:
        return None
    return max(frame.pixelCount for frame in chosen)


def saturated_trace_warning(count: int | None, recipeName: str, frameName: str) -> str | None:
    """*the warning for an object trace saturated over ``SATURATED_TRACE_LIMIT`` or more dispersion pixels*

    **Key Arguments:**

    - ``count`` -- the ``N SATURATED TRACE`` count, or *None* when it was not counted
    - ``recipeName`` -- the recipe name as it appears in the settings
    - ``frameName`` -- the name of the frame or SOF the extraction reduces

    **Return:**

    - ``message`` -- the warning, or *None* below the limit. A standard-star recipe also fails through its range; a
      science recipe does not
    """
    if count is None or count < SATURATED_TRACE_LIMIT:
        return None
    message = (
        f"The object trace of {frameName} is saturated over {count} dispersion pixels, so the flux in its core is lost."
    )
    if recipeName in SATURATION_FAIL_RECIPES:
        return f"{message} A standard-star recipe fails at {SATURATED_TRACE_LIMIT} or more."
    return message
