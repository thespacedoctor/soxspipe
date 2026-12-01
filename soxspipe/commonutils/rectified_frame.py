#!/usr/bin/env python
"""
*Rectify a reduced frame on the full slit and merge its orders into the 2D spectrum of an arm, in counts*

``rectified_spectrum`` merges and calibrates rectified orders that it is given. This module makes them from a frame.
The full-slit pass of ``image_transformer`` rectifies the flat-fielded counts, the squared-weight variance, the
bad-pixel mask and the clipped fraction of the frame onto the fixed arcsec slit grid. The orders are then merged at
the joins of the 1D merge.

Two cell flags come from the frame:

- the bad-pixel mask gives ``QUAL`` bit 2, as the transformer flags a cell where the flagged area exceeds 0.2
- the clipped fraction gives ``QUAL`` bit 8. At each pixel it is the number of frames the sigma clip of the stack
  removed over the number of frames that contributed (see ``clipped_fraction_of_stacks``). A cell takes the
  area-weighted mean of the fractions of its pixels, and has bit 8 when that is more than half

``calibrate_rectified`` then turns the merged counts into the spectrum to write, with the factors of the 1D flux
calibration (see ``flux_calibration.calibration_factors``).

:Author:
    David Young

:Date Created:
    December 1, 2026
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

import numpy as np

if TYPE_CHECKING:
    import logging
    from collections.abc import Mapping, Sequence

    import pandas as pd
    from astropy.nddata import CCDData

    from soxspipe.commonutils.image_transformer import image_transformer
    from soxspipe.commonutils.nir_sky_refit import order_sky_correction
    from soxspipe.commonutils.rectified_spectrum import RectifiedMerged, RectifiedOrder, RectifiedSpectrum
    from soxspipe.commonutils.slit_alignment import two_d_map_images

# A CELL IS STACK-REJECTED WHEN MORE THAN THIS FRACTION OF ITS CONTRIBUTING FRAMES WERE CLIPPED
CLIPPED_FRACTION_LIMIT = 0.5
# A MEAN OF EXACTLY HALF CAN COME OUT A ROUNDING ERROR ABOVE IT, SO THE LIMIT HAS THIS MARGIN
CLIPPED_FRACTION_MARGIN = 1e-6
# THE SLIT POSITION (ARCSEC) THE FULL-SLIT GRID IS CENTRED ON: THE MIDDLE OF THE SLIT, AS THE WCS OF THE 2D FILE ASSUMES
SLIT_CENTRE_ARCSEC = 0.0
# THE NAMES OF THE IMAGES THE FRAME IS RECTIFIED INTO, IN THE CACHE OF THE TRANSFORMER
FLUX_IMAGE = "flux"
VARIANCE_IMAGE = "variance"
CLIPPED_IMAGE = "clippedFraction"
COVERAGE_IMAGE = "coverage"


def clipped_count_of(stack: CCDData) -> np.ndarray | None:
    """*the number of frames the sigma clip removed at each pixel of a stack, or *None* when it carries none*

    ``base_recipe.clip_and_stack`` puts the count on the stack it returns. A single frame is returned as it is, with
    no count, and so is anything that is not a stacked frame.

    **Key Arguments:**

    - ``stack`` -- the frame ``clip_and_stack`` returned

    **Return:**

    - ``count`` -- the integer image of clipped frames, or *None*
    """
    return getattr(stack, "clippedCount", None)


def contributing_count_of(stack: CCDData) -> np.ndarray | None:
    """*the number of frames that went into the sigma clip at each pixel of a stack, or *None* when it carries none*

    A frame that an input mask left out at a pixel did not contribute there. ``base_recipe.clip_and_stack`` puts the
    count on the stack it returns, beside the clip count.

    **Key Arguments:**

    - ``stack`` -- the frame ``clip_and_stack`` returned

    **Return:**

    - ``count`` -- the integer image of contributing frames, or *None*
    """
    return getattr(stack, "contributingCount", None)


def clipped_fraction_of_stacks(stacks: Sequence[CCDData]) -> np.ndarray | None:
    """*the fraction of the contributing frames the sigma clip removed at each pixel, pooled over the stacks of a pair*

    A difference frame (A-B, ON-OFF) is built from two stacks, so its frames are those of both. The fraction at a pixel
    is the frames the clips removed in the two stacks over the frames that contributed to the two: one rule for the
    frame, not a flag for each stack. A stack of one frame carries no counts: it adds one contributing frame, never
    clipped, where it is not masked. A pixel that no frame contributes to has fraction 0.

    **Key Arguments:**

    - ``stacks`` -- the frames ``clip_and_stack`` returned for the stacks of one difference frame, or the one stack of
      a stare frame

    **Return:**

    - ``fraction`` -- the float32 image of the clipped fraction, or *None* when no stack carries counts (so nothing
      was clipped)

    **Usage:**

    ```python
    fraction = clipped_fraction_of_stacks([aFrame, bFrame])
    ```
    """
    if all(clipped_count_of(stack) is None for stack in stacks):
        return None
    clipped = contributing = 0
    for stack in stacks:
        count = clipped_count_of(stack)
        if count is None:
            isMasked = (
                np.zeros(np.shape(stack.data), dtype=bool) if stack.mask is None else np.asarray(stack.mask, bool)
            )
            contributing = contributing + (~isMasked).astype(np.int64)
            continue
        clipped = clipped + np.asarray(count, dtype=np.int64)
        contributing = contributing + np.asarray(contributing_count_of(stack), dtype=np.int64)
    fraction = np.divide(clipped, contributing, out=np.zeros(np.shape(contributing)), where=contributing > 0)
    return fraction.astype(np.float32)


def combine_shifted_fractions(
    fraction: np.ndarray | None, orderShifts: Mapping[int, float], mapImages: two_d_map_images
) -> np.ndarray | None:
    """*the clipped fraction of a frame that averages a difference with the same difference shifted along the slit*

    A nod pair that is shifted and added makes one frame from the A-B and the B-A differences. They are made of the same
    frames, so they carry the same clipped fraction, but the B-A half is shifted onto the A-B frame and so is its
    fraction. The combined frame is the mean of the two halves, so its clipped fraction is the mean of the fraction of
    the A-B half and the (interpolated) fraction of the shifted half. A pixel whose shifted source lies off the order or
    the detector has no second half and keeps its own fraction. The shift scales values by the ratio of pixel areas, and
    the same shift of an image of ones takes that scale out.

    **Key Arguments:**

    - ``fraction`` -- the pooled clipped fraction of the pair (see ``clipped_fraction_of_stacks``), or *None*
    - ``orderShifts`` -- the slit shift in arcsec of each order, from the B-A frame to the A-B frame
    - ``mapImages`` -- the ``two_d_map_images`` of the frames' binning

    **Return:**

    - ``combined`` -- the float32 clipped fraction of the combined frame, or *None* when ``fraction`` is *None*

    **Usage:**

    ```python
    fraction = combine_shifted_fractions(fraction, shiftAndAdd.orderShifts, shiftAndAdd.mapImages)
    ```
    """
    from astropy import units as u
    from astropy.nddata import CCDData

    from soxspipe.commonutils.slit_alignment import shift_frame_along_slit

    if fraction is None:
        return None
    fraction = np.asarray(fraction, dtype=np.float32)

    def shifted(image: np.ndarray) -> CCDData:
        return shift_frame_along_slit(CCDData(image, unit=u.electron), orderShifts, mapImages)

    values, ones = shifted(fraction), shifted(np.ones_like(fraction))
    hasSource = ~np.asarray(ones.mask, dtype=bool) & (ones.data > 0)
    shiftedFraction = np.divide(values.data, ones.data, out=fraction.copy(), where=hasSource)
    return np.where(hasSource, (fraction + shiftedFraction) / 2, fraction).astype(np.float32)


def build_full_slit_transformer(
    log: logging.Logger,
    settings: Mapping[str, Any],
    orderPixelTable: pd.DataFrame,
    twoDMapPath: str,
    dispersionMap: str,
    frame: CCDData,
    skyShiftsNm: Mapping[int | str, float] | None,
    skyCorrections: Mapping[int, order_sky_correction] | None,
) -> image_transformer:
    """*the full-slit transformer of a frame, with the sky shifts the extraction applied to its wavelengths*

    The slit grid is the arm's (``slit-step-arcsec`` of the detector parameters) and is centred on the slit, so every
    frame of the arm shares it. Reading ``transformer.slitGridStepArcsec`` gives the step to write into the WCS.

    **Key Arguments:**

    - ``log`` -- logger
    - ``settings`` -- the settings dictionary
    - ``orderPixelTable`` -- the trace table of the extraction. Only its ``order`` column is used
    - ``twoDMapPath`` -- path to the 2D dispersion map image
    - ``dispersionMap`` -- path to the dispersion map table
    - ``frame`` -- a frame of the detector geometry, which gives the binning and the arm
    - ``skyShiftsNm`` -- ``{order: shift (nm)}`` the extraction's skyline tuning applied, or *None*
    - ``skyCorrections`` -- ``{order: correction}`` of the NIR global sky fit, or *None*

    **Return:**

    - ``transformer`` -- the ``image_transformer``

    **Usage:**

    ```python
    transformer = build_full_slit_transformer(
        log, settings, orderPixelTable, twoDMap, dispMap, frame, skyShiftsNm, skyCorrections
    )
    ```
    """
    from soxspipe.commonutils.image_transformer import image_transformer

    transformer = image_transformer(
        log=log,
        settings=settings,
        orderPixelTable=orderPixelTable,
        twoDMapPath=twoDMapPath,
        dispersionMap=dispersionMap,
        associatedFrame=frame,
        fixedSlitCentreArcsec=SLIT_CENTRE_ARCSEC,
        fullSlit=True,
    )
    transformer.apply_wavelength_shifts(shiftsNm=skyShiftsNm, corrections=skyCorrections)
    return transformer


def _order_numbers(
    available: Sequence[int], orderJoins: Mapping[str, float], orderNumbers: Sequence[int] | None
) -> list[int]:
    """*the orders to merge: the ones given, else the ones the joins chain, else the only order there is*

    **Key Arguments:**

    - ``available`` -- the orders that were rectified
    - ``orderJoins`` -- the joins of the 1D merge, keyed ``"<red>-<blue>"``
    - ``orderNumbers`` -- the orders to merge, or *None* to read them from the joins

    **Return:**

    - ``orders`` -- the order numbers

    **Raises:**

    - ``ValueError`` -- if the joins name an order that was not rectified, or there is no join and no single order to
      take
    """
    from soxspipe.commonutils.toolkit import parse_order_join_key

    available = [int(order) for order in available]
    if orderNumbers is not None:
        return [int(order) for order in orderNumbers]
    if not orderJoins:
        if len(available) == 1:
            return available
        raise ValueError(
            f"There is no order join, but {len(available)} orders were rectified {sorted(available)}, "
            "so the order the 1D merge used cannot be told."
        )
    named = {order for key in orderJoins for order in parse_order_join_key(key)}
    missing = sorted(named - set(available))
    if missing:
        raise ValueError(
            f"The order joins {sorted(orderJoins)} name order(s) {missing}, which are not among the rectified "
            f"orders {sorted(available)}."
        )
    return sorted(named)


def _cache_frame(transformer: image_transformer, frame: CCDData, clippedFraction: np.ndarray | None) -> None:
    """*rectify the counts, the squared-weight variance, the bad-pixel mask and the clipped fraction of a frame*

    A frame with no mask is given an empty one, so that a mask cached for an earlier frame never carries over.

    **Key Arguments:**

    - ``transformer`` -- the full-slit transformer
    - ``frame`` -- the frame, with an uncertainty
    - ``clippedFraction`` -- the image of the fraction of the contributing frames the clip removed at each pixel, or
      *None* when no frame was clipped
    """
    mask = np.zeros(np.shape(frame.data), dtype=bool) if frame.mask is None else np.asarray(frame.mask, dtype=bool)
    transformer.cache_image(FLUX_IMAGE, frame.data, associatedMask=mask)
    transformer.cache_image(VARIANCE_IMAGE, frame.uncertainty.array**2, associatedMask=mask, squaredWeights=True)
    clipped = np.zeros(mask.shape, dtype=np.float32) if clippedFraction is None else np.asarray(clippedFraction, float)
    transformer.cache_image(CLIPPED_IMAGE, clipped)
    # THE CELL TAKES THE AREA-WEIGHTED MEAN OF THE FRACTIONS OF ITS PIXELS, SO IT NEEDS THE SUM OF THE WEIGHTS TOO
    transformer.cache_image(COVERAGE_IMAGE, np.ones(mask.shape, dtype=np.float32))


def _clipped_cells(image: Mapping[str, np.ndarray]) -> np.ndarray:
    """*the cells of one order where more than half of the contributing frames were clipped*

    The cell fraction is the weighted sum of the pixel fractions over the sum of the weights, so a cell that covers
    parts of several pixels takes the area-weighted mean of their fractions.

    **Key Arguments:**

    - ``image`` -- the rectified images of the order, with the clipped fraction and the coverage

    **Return:**

    - ``isRejected`` -- boolean image, *True* where the cell fraction is more than ``CLIPPED_FRACTION_LIMIT``
    """
    coverage = image[COVERAGE_IMAGE]
    fraction = np.divide(image[CLIPPED_IMAGE], coverage, out=np.zeros(np.shape(coverage)), where=coverage > 0)
    return fraction > CLIPPED_FRACTION_LIMIT + CLIPPED_FRACTION_MARGIN


def rectify_orders(
    transformer: image_transformer, frame: CCDData, clippedFraction: np.ndarray | None = None
) -> dict[int, RectifiedOrder]:
    """*rectify a frame on the full slit, one image set for each order of the transformer*

    The orders are not merged yet, because the joins that cut them are those of the final 1D spectrum, which can be
    known only after the extractions are stacked (see ``merge_extracted_orders``). The images are small (slit rows by
    columns of each order), so a recipe can keep them while it frees its frames. The transformer is built once for the
    detector geometry and can serve several frames of it, and its wavelength layer carries the sky shifts of the
    extraction (see ``image_transformer.apply_wavelength_shifts``).

    **Key Arguments:**

    - ``transformer`` -- the full-slit ``image_transformer``
    - ``frame`` -- the frame to rectify: flat-fielded counts (electrons) with a standard-deviation uncertainty and a
      bad-pixel mask
    - ``clippedFraction`` -- the image of the fraction of the contributing frames the clip removed at each pixel (see
      ``clipped_fraction_of_stacks``). Default *None*, for a frame that is not a stack. A cell is stack-rejected when
      the area-weighted mean of that fraction over its pixels is more than 0.5

    **Return:**

    - ``orders`` -- the ``RectifiedOrder`` of each order number

    **Usage:**

    ```python
    orders = rectify_orders(transformer, skySubtractedFrame, clippedFraction)
    ```
    """
    from soxspipe.commonutils.rectified_spectrum import RectifiedOrder

    _cache_frame(transformer, frame, clippedFraction)
    images = dict(
        zip((int(order) for order in transformer.uniqueOrders), transformer.get_order_rectified(), strict=True)
    )
    return {
        number: RectifiedOrder(
            wavelength=image["wavelength"][0],
            flux=image[FLUX_IMAGE],
            variance=image[VARIANCE_IMAGE],
            badPixel=image["bpMask"],
            stackRejected=_clipped_cells(image),
        )
        for number, image in images.items()
    }


def merge_extracted_orders(
    orders: Mapping[int, RectifiedOrder],
    orderJoins: Mapping[str, float],
    stepKms: float,
    orderNumbers: Sequence[int] | None = None,
) -> RectifiedMerged:
    """*merge rectified orders at the joins of the 1D merge*

    **Key Arguments:**

    - ``orders`` -- the rectified order of each order number (see ``rectify_orders``)
    - ``orderJoins`` -- the joins the 1D merge returned, keyed ``"<red>-<blue>"``. They choose the orders that are
      merged, so an order that the 1D merge lost is left out here too
    - ``stepKms`` -- the step of the log-wavelength grid of the arm in km/s per bin
    - ``orderNumbers`` -- the orders to merge. Default *None* takes the orders that the joins chain

    **Return:**

    - ``merged`` -- the ``RectifiedMerged`` array of slit rows by bins, in counts

    **Raises:**

    - ``ValueError`` -- if the joins and the rectified orders do not agree (see ``merge_rectified_orders``)
    """
    from soxspipe.commonutils.rectified_spectrum import merge_rectified_orders

    chosen = _order_numbers(list(orders), orderJoins, orderNumbers)
    return merge_rectified_orders({number: orders[number] for number in chosen}, orderJoins, stepKms)


def rectify_frame(
    transformer: image_transformer,
    frame: CCDData,
    orderJoins: Mapping[str, float],
    stepKms: float,
    clippedFraction: np.ndarray | None = None,
    orderNumbers: Sequence[int] | None = None,
) -> RectifiedMerged:
    """*rectify a frame on the full slit and merge its orders at the joins of the 1D merge*

    This is ``rectify_orders`` followed by ``merge_extracted_orders``, for a caller that already has the final joins.

    **Key Arguments:**

    - ``transformer`` -- the full-slit ``image_transformer``
    - ``frame`` -- the frame to rectify (see ``rectify_orders``)
    - ``orderJoins`` -- the joins the 1D merge returned, keyed ``"<red>-<blue>"``
    - ``stepKms`` -- the step of the log-wavelength grid of the arm in km/s per bin
    - ``clippedFraction`` -- the clipped fraction image of the frame (see ``rectify_orders``). Default *None*
    - ``orderNumbers`` -- the orders to merge. Default *None* takes the orders that the joins chain

    **Return:**

    - ``merged`` -- the ``RectifiedMerged`` array of slit rows by bins, in counts

    **Usage:**

    ```python
    merged = rectify_frame(transformer, skySubtractedFrame, orderJoins, stepKms, clippedFraction)
    ```

    **Raises:**

    - ``ValueError`` -- if the joins and the rectified orders do not agree (see ``merge_rectified_orders``)
    """
    orders = rectify_orders(transformer, frame, clippedFraction)
    return merge_extracted_orders(orders, orderJoins, stepKms, orderNumbers)


def unsubtracted_frame(detrended: CCDData, skySubtracted: CCDData) -> CCDData:
    """*the frame before sky subtraction, flagged as the sky-subtracted frame is*

    The sky subtraction leaves out and flags pixels (the slit-illumination overlap, the pixels that not every stacked
    frame covers), and the detrended frame does not carry those flags. The 2D spectrum before sky subtraction takes
    them, so its bad-pixel bit matches the sky-subtracted one.

    **Key Arguments:**

    - ``detrended`` -- the detrended frame
    - ``skySubtracted`` -- the sky-subtracted frame of the same stack

    **Return:**

    - ``frame`` -- a shallow copy of ``detrended`` whose mask is the union of the two masks. Neither input changes

    **Usage:**

    ```python
    kept = unsubtracted_frame(combined_object, skySubtractedCCDData)
    ```
    """
    import copy

    frame = copy.copy(detrended)
    masks = [np.asarray(mask, dtype=bool) for mask in (detrended.mask, skySubtracted.mask) if mask is not None]
    frame.mask = np.logical_or.reduce(masks) if masks else None
    return frame


@dataclass(frozen=True)
class RectifiedExtraction:
    """*the rectified orders of one extracted stack, waiting for the joins of the final 1D spectrum*

    **Key Arguments:**

    - ``skySubtracted`` -- the orders of the sky-subtracted frame
    - ``noSkySub`` -- the orders of the frame before sky subtraction, or *None* when the recipe writes no such file
    - ``stepKms`` -- the step of the log-wavelength grid of the arm in km/s per bin
    - ``slitStepArcsec`` -- the width of a slit row in arcsec
    """

    skySubtracted: Mapping[int, RectifiedOrder]
    noSkySub: Mapping[int, RectifiedOrder] | None
    stepKms: float
    slitStepArcsec: float


@dataclass(frozen=True)
class RectifiedMergedSet:
    """*the merged 2D counts of a SOF, ready to be calibrated and written*

    **Key Arguments:**

    - ``skySubtracted`` -- the merged counts of the sky-subtracted frame
    - ``noSkySub`` -- the merged counts of the frame before sky subtraction, or *None* when there is no such file
    - ``stepKms`` -- the step of the log-wavelength grid of the arm in km/s per bin
    - ``slitStepArcsec`` -- the width of a slit row in arcsec
    """

    skySubtracted: RectifiedMerged
    noSkySub: RectifiedMerged | None
    stepKms: float
    slitStepArcsec: float


def mean_merged(merged: Sequence[RectifiedMerged], stepKms: float) -> RectifiedMerged:
    """*the mean of the merged 2D counts of several nod positions, cell by cell, as the 1D stack combines two spectra*

    A nodding SOF reduced as stare has one stack for each nod position, with the object at a different slit position
    in each. The 1D stack of two spectra is their mean, with the variance of a mean (sum of variances over N squared),
    so the 2D array is built the same way, and summing its slit rows gives the 1D flux. The positions can cover
    different bins, so the result is on the union of their grids. A cell takes the mean of the positions that
    contribute to it (they have data and a finite flux), and every bit that a contributor carries. As in the 1D stack,
    a bin where some but not all of the positions that have a row contribute also gets ``QUAL`` bit 8, a position
    with no bin there is not rejected, and a bin that no position contributes to has bit 1 alone, with flux 0 and
    variance 0.

    **Key Arguments:**

    - ``merged`` -- the merged counts of each position, on the log-wavelength grid of one step
    - ``stepKms`` -- the step of the grid in km/s per bin, which gives the wavelengths of the union

    **Return:**

    - ``mean`` -- the ``RectifiedMerged`` mean. One position is returned as it is

    **Usage:**

    ```python
    mean = mean_merged([positionA, positionB], stepKms)
    ```
    """
    from soxspipe.commonutils.log_wavelength_grid import grid_wavelength
    from soxspipe.commonutils.qual_bits import QUAL_NO_DATA, QUAL_STACK_REJECTED
    from soxspipe.commonutils.rectified_spectrum import RectifiedMerged

    if len(merged) == 1:
        return merged[0]
    first = min(one.firstIndex for one in merged)
    bins = max(one.firstIndex + np.shape(one.flux)[1] for one in merged) - first
    rows = np.shape(merged[0].flux)[0]
    shape = (len(merged), rows, bins)
    isPresent, isContributing = np.zeros(shape, dtype=bool), np.zeros(shape, dtype=bool)
    flux, variance, qual = np.zeros(shape), np.zeros(shape), np.zeros(shape, dtype=np.int64)
    for index, one in enumerate(merged):
        cells = slice(one.firstIndex - first, one.firstIndex - first + np.shape(one.flux)[1])
        isPresent[index, :, cells] = True
        isOn = ((one.qual & QUAL_NO_DATA) == 0) & np.isfinite(one.flux)
        isContributing[index, :, cells] = isOn
        flux[index, :, cells] = np.where(isOn, one.flux, 0.0)
        variance[index, :, cells] = np.where(isOn, one.variance, 0.0)
        qual[index, :, cells] = np.where(isOn, one.qual, 0)
    contributors = isContributing.sum(axis=0)
    rowCount = isPresent.sum(axis=0)
    combinedQual = np.bitwise_or.reduce(qual, axis=0)
    combinedQual = np.where(
        (contributors > 0) & (contributors < rowCount), combinedQual | QUAL_STACK_REJECTED, combinedQual
    )
    safeCount = np.maximum(contributors, 1)
    return RectifiedMerged(
        firstIndex=first,
        wavelength=grid_wavelength(first + np.arange(bins), stepKms),
        flux=flux.sum(axis=0) / safeCount,
        variance=variance.sum(axis=0) / safeCount**2,
        qual=np.where(contributors > 0, combinedQual, QUAL_NO_DATA).astype(np.int32),
        joinWavelengths=merged[0].joinWavelengths,
    )


def merge_extractions(
    extractions: Sequence[RectifiedExtraction], orderJoins: Mapping[str, float]
) -> RectifiedMergedSet:
    """*merge the rectified orders of each stack at the joins of the final 1D spectrum, and combine the stacks*

    **Key Arguments:**

    - ``extractions`` -- the rectified orders of each stack: one for a stare, nod or offset SOF, one for each nod
      position of a nodding SOF reduced as stare. They share a grid step and a slit step
    - ``orderJoins`` -- the joins the 1D stack used

    **Return:**

    - ``merged`` -- the ``RectifiedMergedSet``. The frame before sky subtraction is there only when every stack has it

    **Raises:**

    - ``ValueError`` -- if there is no extraction, or the joins and the orders do not agree
    """
    if not extractions:
        raise ValueError("There is no rectified extraction to merge.")
    first = extractions[0]
    skySubtracted = mean_merged(
        [merge_extracted_orders(one.skySubtracted, orderJoins, one.stepKms) for one in extractions], first.stepKms
    )
    hasNoSkySub = all(one.noSkySub is not None for one in extractions)
    noSkySub = (
        mean_merged(
            [merge_extracted_orders(one.noSkySub, orderJoins, one.stepKms) for one in extractions], first.stepKms
        )
        if hasNoSkySub
        else None
    )
    return RectifiedMergedSet(skySubtracted, noSkySub, first.stepKms, first.slitStepArcsec)


@dataclass(frozen=True)
class RectifiedCalibration:
    """*what the 1D flux calibration of a spectrum used, so the 2D spectrum can be calibrated the same way*

    **Key Arguments:**

    - ``responseFunction`` -- path to the ``_RESP.fits`` product
    - ``extinctionPath`` -- path to the observatory extinction curve
    - ``airmass`` -- the mean airmass of the frames, or *None* when there is none
    - ``exposureTime`` -- the exposure time of one frame (s)
    - ``arm`` -- the arm of the spectrum
    - ``binning`` -- the detector binning along the dispersion axis
    """

    responseFunction: str
    extinctionPath: str
    airmass: float | None
    exposureTime: float
    arm: str
    binning: int = 1


def calibrate_rectified(
    merged: RectifiedMerged, calibration: RectifiedCalibration | None, log: object
) -> RectifiedSpectrum:
    """*the 2D spectrum to write: flux calibrated when the 1D spectrum was, else the merged counts*

    **Key Arguments:**

    - ``merged`` -- the merged rectified orders, in counts
    - ``calibration`` -- what the 1D flux calibration used, or *None* for a run with no response
    - ``log`` -- logger

    **Return:**

    - ``spectrum`` -- the ``RectifiedSpectrum``

    **Usage:**

    ```python
    spectrum = calibrate_rectified(merged, calibration, self.log)
    ```
    """
    from soxspipe.commonutils.flux_calibration import calibration_factors
    from soxspipe.commonutils.rectified_spectrum import counts_spectrum, flux_calibrate_rectified

    if calibration is None:
        return counts_spectrum(merged)
    response, extinction = calibration_factors(
        merged.wavelength,
        calibration.responseFunction,
        calibration.extinctionPath,
        calibration.airmass,
        calibration.arm,
        log,
    )
    return flux_calibrate_rectified(merged, response, extinction, calibration.exposureTime, calibration.binning)
