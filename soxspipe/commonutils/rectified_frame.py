#!/usr/bin/env python
"""
*Rectify a reduced frame on the full slit and merge its orders into the 2D spectrum of an arm, in counts*

``rectified_spectrum`` merges and calibrates rectified orders that it is given. This module makes them from a frame.
The full-slit pass of ``image_transformer`` rectifies the flat-fielded counts, the squared-weight variance, the
bad-pixel mask and the clipped fraction of the frame onto the fixed arcsec slit grid. The orders are then merged at
the joins of the 1D merge.

Three cell flags come from the frame:

- the bad-pixel mask gives ``QUAL_MASKED_PIXEL``, as the transformer flags a cell where the flagged area exceeds 0.2
- the pixels that the residual clip of the optimal extraction rejected give ``QUAL_CLIP_REJECTED``, by the same rule
  (see ``horne_extraction.detector_clip_rejects``, which maps the rejects back to detector pixels)
- the stack counts give ``QUAL_STACK_REJECTED``. At each pixel the sigma clip of the stack removed some frames of the
  ones that contributed (see ``stack_counts``). A cell takes the area-weighted mean of both counts over its pixels, and
  has ``QUAL_STACK_REJECTED`` when the clipped frames are more than half of the contributing frames. Several spectra
  that are averaged (the nod positions of a SOF reduced as stare) add their counts first, and the test is on the sums

``calibrate_rectified`` then turns the merged counts into the spectrum to write, with the factors of the 1D flux
calibration (see ``flux_calibration.calibration_factors``).

:Author:
    David Young

:Date Created:
    December 1, 2026
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, Any, NamedTuple

import numpy as np

from soxspipe.commonutils.stack_counts import StackCounts, counts_of_single_frame

if TYPE_CHECKING:
    import logging
    from collections.abc import Mapping, Sequence

    from soxspipe.commonutils.order_blaze_curves import order_curve

    import pandas as pd
    from astropy.nddata import CCDData

    from soxspipe.commonutils.image_transformer import image_transformer
    from soxspipe.commonutils.nir_sky_refit import order_sky_correction
    from soxspipe.commonutils.rectified_spectrum import RectifiedMerged, RectifiedOrder, RectifiedSpectrum
    from soxspipe.commonutils.slit_alignment import two_d_map_images
    from soxspipe.commonutils.telluric_correction import telluric_correction

# THE SLIT POSITION (ARCSEC) THE FULL-SLIT GRID IS CENTRED ON: THE MIDDLE OF THE SLIT, AS THE WCS OF THE 2D FILE ASSUMES
SLIT_CENTRE_ARCSEC = 0.0
# THE NAMES OF THE IMAGES THE FRAME IS RECTIFIED INTO, IN THE CACHE OF THE TRANSFORMER
FLUX_IMAGE = "flux"
VARIANCE_IMAGE = "variance"
CLIPPED_IMAGE = "clippedFrames"
CONTRIBUTING_IMAGE = "contributingFrames"
COVERAGE_IMAGE = "coverage"
CLIP_REJECT_IMAGE = "clipRejects"


def combine_shifted_counts(
    counts: StackCounts, orderShifts: Mapping[int, float], mapImages: two_d_map_images
) -> StackCounts:
    """*the counts of a frame that averages a difference with the same difference shifted along the slit*

    A nod pair that is shifted and added makes one frame from the A-B and the B-A differences. They are made of the same
    frames, so they carry the same counts, but the B-A half is shifted onto the A-B frame and so are its counts. The
    combined frame is the mean of the two halves, so its frames are those of both halves: the counts of the A-B half
    plus the (interpolated) counts of the shifted half. Adding the counts, not averaging the two fractions, keeps the
    clipped fraction the clipped frames over all the frames when the halves hold different numbers of frames. A pixel
    whose shifted source lies off the order or the detector has no second half and keeps its own counts. The shift
    scales values by the ratio of pixel areas, and the same shift of an image of ones takes that scale out. The result
    is not a count of frames (see ``Return``): use only the ratio of its two counts.

    **Key Arguments:**

    - ``counts`` -- the pooled counts of the pair, which are already the frames of both stacks (see
      ``stack_counts.pool_stack_counts``)
    - ``orderShifts`` -- the slit shift in arcsec of each order, from the B-A frame to the A-B frame
    - ``mapImages`` -- the ``two_d_map_images`` of the frames' binning

    **Return:**

    - ``combined`` -- the ``StackCounts`` of the combined frame, as float32 arrays. They are pseudo-counts, not whole
      frames: where the shifted half has a source, each frame of the pair is counted twice (in the pooled counts and in
      the shifted copy of them), so ``contributing`` is about double the frames of the pair and ``clipped`` is double
      the clipped frames. Only their ratio, the clipped fraction, has a meaning, and it is what ``QUAL_STACK_REJECTED``
      tests

    **Usage:**

    ```python
    counts = combine_shifted_counts(counts, shiftAndAdd.orderShifts, shiftAndAdd.mapImages)
    ```
    """
    from astropy import units as u
    from astropy.nddata import CCDData

    from soxspipe.commonutils.slit_alignment import shift_frame_along_slit

    def shifted(image: np.ndarray) -> CCDData:
        return shift_frame_along_slit(CCDData(image, unit=u.electron), orderShifts, mapImages)

    clipped = np.asarray(counts.clipped, dtype=np.float32)
    contributing = np.asarray(counts.contributing, dtype=np.float32)
    ones = shifted(np.ones_like(clipped))
    hasSource = ~np.asarray(ones.mask, dtype=bool) & (ones.data > 0)

    def pooled(image: np.ndarray) -> np.ndarray:
        shiftedImage = np.divide(shifted(image).data, ones.data, out=np.zeros_like(image), where=hasSource)
        return np.where(hasSource, image + shiftedImage, image).astype(np.float32)

    return StackCounts(clipped=pooled(clipped), contributing=pooled(contributing))


def build_full_slit_transformer(
    log: logging.Logger,
    settings: Mapping[str, Any],
    orderPixelTable: pd.DataFrame,
    twoDMapPath: str,
    dispersionMap: str,
    frame: CCDData,
    skyShiftsNm: Mapping[int | str, float] | None,
    skyCorrections: Mapping[int, order_sky_correction] | None,
    slitOffsetsArcsec: Mapping[int, float] | None = None,
    telluricCorrection: telluric_correction | None = None,
) -> image_transformer:
    """*the full-slit transformer of a frame, with the sky shifts the extraction applied to its wavelengths*

    The slit grid is the arm's (``slit-step-arcsec`` of the detector parameters) and is centred on the slit, so every
    frame of the arm shares it. Reading ``transformer.slitGridStepArcsec`` gives the step to write into the WCS.

    Spatial flexure shifts the slit image of the frame along the slit by an offset that differs from order to order,
    and the slit runs in opposite directions in some orders. Each order is therefore rectified on the slit position of
    the SLIT map minus that order's offset, so every order shares one slit coordinate and the object does not jump
    along the slit at an order join (DY-2647). A positive offset means the slit image sits toward +SLIT.

    **Key Arguments:**

    - ``log`` -- logger
    - ``settings`` -- the settings dictionary
    - ``orderPixelTable`` -- the trace table of the extraction. Only its ``order`` column is used
    - ``twoDMapPath`` -- path to the 2D dispersion map image
    - ``dispersionMap`` -- path to the dispersion map table
    - ``frame`` -- a frame of the detector geometry, which gives the binning and the arm
    - ``skyShiftsNm`` -- ``{order: shift (nm)}`` the extraction's skyline tuning applied, or *None*
    - ``skyCorrections`` -- ``{order: correction}`` of the NIR global sky fit, or *None*
    - ``slitOffsetsArcsec`` -- ``{order: offset}`` in arcsec, the slit-illumination offset of each order (see
      ``slit_illumination_offsets.applied_offsets``), or *None*. An order with no offset is not shifted. Default *None*
    - ``telluricCorrection`` -- the ``telluric_correction`` the extraction applied after the sky shifts (DY-2462), or
      *None*. Default *None*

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
        orderSlitShiftsArcsec=slitOffsetsArcsec,
    )
    transformer.apply_wavelength_shifts(
        shiftsNm=skyShiftsNm, corrections=skyCorrections, telluricCorrection=telluricCorrection
    )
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


def _cache_frame(
    transformer: image_transformer, frame: CCDData, stackCounts: StackCounts, clipRejects: np.ndarray | None
) -> None:
    """*rectify the counts, the squared-weight variance, the bad-pixel mask and the stack counts of a frame*

    A frame with no mask is given an empty one, so that a mask cached for an earlier frame never carries over.

    **Key Arguments:**

    - ``transformer`` -- the full-slit transformer
    - ``frame`` -- the frame, with an uncertainty
    - ``stackCounts`` -- the clipped and contributing frames at each pixel
    - ``clipRejects`` -- the pixels the residual clip of the extraction rejected, or *None* for none, which drops the
      image of an earlier frame. They are cached as a 0 or 1 image, so a cell takes the flagged area of its pixels like
      the bad-pixel mask
    """
    mask = np.zeros(np.shape(frame.data), dtype=bool) if frame.mask is None else np.asarray(frame.mask, dtype=bool)
    transformer.cache_image(FLUX_IMAGE, frame.data, associatedMask=mask)
    transformer.cache_image(VARIANCE_IMAGE, frame.uncertainty.array**2, associatedMask=mask, squaredWeights=True)
    transformer.cache_image(CLIPPED_IMAGE, np.asarray(stackCounts.clipped, dtype=np.float32))
    transformer.cache_image(CONTRIBUTING_IMAGE, np.asarray(stackCounts.contributing, dtype=np.float32))
    # THE CELL TAKES THE AREA-WEIGHTED MEAN OF THE COUNTS OF ITS PIXELS, SO IT NEEDS THE SUM OF THE WEIGHTS TOO
    transformer.cache_image(COVERAGE_IMAGE, np.ones(mask.shape, dtype=np.float32))
    # A FRAME WITH NO CLIP REJECTS DROPS THE IMAGE, SO THE IMAGE OF AN EARLIER FRAME NEVER CARRIES OVER
    if clipRejects is None:
        transformer.uncache_image(CLIP_REJECT_IMAGE)
    else:
        transformer.cache_image(CLIP_REJECT_IMAGE, np.asarray(clipRejects, dtype=np.float32))


def _mean_count(image: Mapping[str, np.ndarray], name: str) -> np.ndarray:
    """*the area-weighted mean over the pixels of a cell of a count image, 0 where no pixel falls in the cell*"""
    coverage = image[COVERAGE_IMAGE]
    return np.divide(image[name], coverage, out=np.zeros(np.shape(coverage)), where=coverage > 0)


def rectify_orders(
    transformer: image_transformer,
    frame: CCDData,
    stackCounts: StackCounts | None = None,
    clipRejects: np.ndarray | None = None,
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
    - ``stackCounts`` -- the frames the clip of the stack removed and the frames that contributed at each pixel. Default
      *None*, for a frame that is not a stack: it is one frame, which no clip removed
    - ``clipRejects`` -- boolean image of the detector, *True* for each pixel the residual clip of the extraction
      rejected. Default *None* for none. A cell is flagged when more than ``FLAGGED_AREA_LIMIT`` of its area is
      rejected, and the merge sets ``QUAL_CLIP_REJECTED`` on the bins it overlaps

    **Return:**

    - ``orders`` -- the ``RectifiedOrder`` of each order number. Each holds the cell means of the two counts, from which
      the merge sets ``QUAL_STACK_REJECTED``

    **Usage:**

    ```python
    orders = rectify_orders(transformer, skySubtractedFrame, stackCounts)
    ```
    """
    from soxspipe.commonutils.rectified_spectrum import RectifiedOrder

    _cache_frame(transformer, frame, counts_of_single_frame(frame) if stackCounts is None else stackCounts, clipRejects)
    images = dict(
        zip((int(order) for order in transformer.uniqueOrders), transformer.get_order_rectified(), strict=True)
    )
    return {
        number: RectifiedOrder(
            wavelength=image["wavelength"][0],
            flux=image[FLUX_IMAGE],
            variance=image[VARIANCE_IMAGE],
            badPixel=image["bpMask"],
            clipRejected=None if clipRejects is None else transformer.flagged_cells(image[CLIP_REJECT_IMAGE]),
            clippedFrames=_mean_count(image, CLIPPED_IMAGE),
            contributingFrames=_mean_count(image, CONTRIBUTING_IMAGE),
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


class _PlacedPositions(NamedTuple):
    """The merged positions laid on the union of their bins. Every array has the shape (positions, rows, bins)."""

    isContributing: np.ndarray
    flux: np.ndarray
    variance: np.ndarray
    qual: np.ndarray
    clipped: np.ndarray
    contributing: np.ndarray


def _place_positions(merged: Sequence[RectifiedMerged], first: int, bins: int) -> _PlacedPositions:
    """*lay the merged positions on the grid of their union, with zero where a position is not there or has no data*

    A position contributes to a cell when the cell has data (``QUAL_NO_DATA`` is clear) and a finite flux. Its flux,
    variance, bits and counts are left out of the cell otherwise.

    **Key Arguments:**

    - ``merged`` -- the merged counts of each position
    - ``first`` -- the grid index of the first bin of the union
    - ``bins`` -- the number of bins of the union

    **Return:**

    - ``placed`` -- the ``_PlacedPositions``
    """
    from soxspipe.commonutils.qual_bits import QUAL_NO_DATA

    shape = (len(merged), np.shape(merged[0].flux)[0], bins)
    isContributing = np.zeros(shape, dtype=bool)
    flux, variance, clipped, contributing = (np.zeros(shape) for _ in range(4))
    qual = np.zeros(shape, dtype=np.int64)
    for index, one in enumerate(merged):
        cells = slice(one.firstIndex - first, one.firstIndex - first + np.shape(one.flux)[1])
        isOn = ((one.qual & QUAL_NO_DATA) == 0) & np.isfinite(one.flux)
        isContributing[index, :, cells] = isOn
        flux[index, :, cells] = np.where(isOn, one.flux, 0.0)
        variance[index, :, cells] = np.where(isOn, one.variance, 0.0)
        qual[index, :, cells] = np.where(isOn, one.qual, 0)
        clipped[index, :, cells] = np.where(isOn, one.clippedFrames, 0.0)
        contributing[index, :, cells] = np.where(isOn, one.contributingFrames, 0.0)
    return _PlacedPositions(isContributing, flux, variance, qual, clipped, contributing)


def mean_merged(merged: Sequence[RectifiedMerged], stepKms: float) -> RectifiedMerged:
    """*the mean of the merged 2D counts of several nod positions, cell by cell, as the 1D stack combines two spectra*

    A nodding SOF reduced as stare has one stack for each nod position, with the object at a different slit position
    in each. The 1D stack of two spectra is their mean, with the variance of a mean (sum of variances over N squared),
    so the 2D array is built the same way, and summing its slit rows gives the 1D flux. The positions can cover
    different bins, so the result is on the union of their grids. A cell takes the mean of the positions that
    contribute to it (they have data and a finite flux), and every bit that a contributor carries, except
    ``QUAL_STACK_REJECTED``. A bin that no position contributes to has ``QUAL_NO_DATA`` alone, with flux 0 and variance
    0.

    ``QUAL_STACK_REJECTED`` is set on the pooled frames: the clipped frames of the contributing positions added, and the
    contributing frames of those positions added, and the cell has the bit when the first sum is more than half of the
    second (see ``rectified_spectrum.stack_rejected_cells``). A position with no bin in a cell, or no data there, adds
    none of its frames and does not flag the cell.

    **Key Arguments:**

    - ``merged`` -- the merged counts of each position, on the log-wavelength grid of one step
    - ``stepKms`` -- the step of the grid in km/s per bin, which gives the wavelengths of the union

    **Return:**

    - ``mean`` -- the ``RectifiedMerged`` mean, whose frame counts are the pooled sums. One position is returned as it
      is

    **Usage:**

    ```python
    mean = mean_merged([positionA, positionB], stepKms)
    ```
    """
    from soxspipe.commonutils.log_wavelength_grid import grid_wavelength
    from soxspipe.commonutils.qual_bits import QUAL_NO_DATA, QUAL_STACK_REJECTED
    from soxspipe.commonutils.rectified_spectrum import RectifiedMerged, stack_rejected_cells

    if len(merged) == 1:
        return merged[0]
    first = min(one.firstIndex for one in merged)
    bins = max(one.firstIndex + np.shape(one.flux)[1] for one in merged) - first
    placed = _place_positions(merged, first, bins)
    contributors = placed.isContributing.sum(axis=0)
    safeCount = np.maximum(contributors, 1)
    qual = np.bitwise_or.reduce(placed.qual & ~QUAL_STACK_REJECTED, axis=0)
    clipped = placed.clipped.sum(axis=0)
    contributing = placed.contributing.sum(axis=0)
    qual = np.where(stack_rejected_cells(clipped, contributing), qual | QUAL_STACK_REJECTED, qual)
    return RectifiedMerged(
        firstIndex=first,
        wavelength=grid_wavelength(first + np.arange(bins), stepKms),
        flux=placed.flux.sum(axis=0) / safeCount,
        variance=placed.variance.sum(axis=0) / safeCount**2,
        qual=np.where(contributors > 0, qual, QUAL_NO_DATA).astype(np.int32),
        joinWavelengths=merged[0].joinWavelengths,
        clippedFrames=clipped,
        contributingFrames=contributing,
    )


def scaled_orders(
    orders: Mapping[int, RectifiedOrder],
    orderFactors: Mapping[int, float] | None,
    orderCurves: Mapping[int, order_curve] | None = None,
) -> Mapping[int, RectifiedOrder]:
    """*each rectified order with its flux times its order-level factor and curve, and its variance times their square*

    **Key Arguments:**

    - ``orders`` -- the rectified order of each order number
    - ``orderFactors`` -- the level factor of each order (DY-2485), or *None*. An order with no factor is unchanged
    - ``orderCurves`` -- the ``order_curve`` of each order (DY-2717), evaluated at the wavelength of each column, or
      *None*. Default *None*

    **Return:**

    - ``scaled`` -- the orders, as given when there is nothing to apply
    """
    orderFactors = orderFactors or {}
    orderCurves = orderCurves or {}
    if not orderFactors and not orderCurves:
        return orders
    scaled = {}
    for number, order in orders.items():
        if number not in orderFactors and number not in orderCurves:
            scaled[number] = order
            continue
        perColumn = np.full(order.wavelength.shape, float(orderFactors.get(number, 1.0)))
        if number in orderCurves:
            perColumn = perColumn * orderCurves[number].factor_at(order.wavelength)
        scaled[number] = replace(
            order, flux=order.flux * perColumn[np.newaxis, :], variance=order.variance * perColumn[np.newaxis, :] ** 2
        )
    return scaled


def _mean_of_merged_orders(
    extractions: Sequence[RectifiedExtraction],
    orderJoins: Mapping[str, float],
    imageSet: str,
    orderFactors: Mapping[int, float] | None = None,
    orderCurves: Mapping[int, order_curve] | None = None,
) -> RectifiedMerged:
    """*merge the orders of one image set of every extraction at the joins, and take the mean of the extractions*

    **Key Arguments:**

    - ``extractions`` -- the rectified orders of each stack
    - ``orderJoins`` -- the joins the 1D stack used
    - ``imageSet`` -- ``"skySubtracted"`` or ``"noSkySub"``, the attribute of an extraction that holds the orders
    - ``orderFactors`` -- the order-level factors to apply before the merge (DY-2485), or *None*. Default *None*
    - ``orderCurves`` -- the order curves to apply before the merge (DY-2717), or *None*. Default *None*
    """
    return mean_merged(
        [
            merge_extracted_orders(
                scaled_orders(getattr(one, imageSet), orderFactors, orderCurves), orderJoins, one.stepKms
            )
            for one in extractions
        ],
        extractions[0].stepKms,
    )


def merge_extractions(
    extractions: Sequence[RectifiedExtraction],
    orderJoins: Mapping[str, float],
    orderFactors: Mapping[int, float] | None = None,
    orderCurves: Mapping[int, order_curve] | None = None,
) -> RectifiedMergedSet:
    """*merge the rectified orders of each stack at the joins of the final 1D spectrum, and combine the stacks*

    **Key Arguments:**

    - ``extractions`` -- the rectified orders of each stack: one for a stare, nod or offset SOF, one for each nod
      position of a nodding SOF reduced as stare. They share a grid step and a slit step
    - ``orderJoins`` -- the joins the 1D stack used
    - ``orderFactors`` -- the order-level factors of the response (DY-2485), applied to the sky-subtracted orders only,
      as the 1D merge applies them to the object counts and not to the sky. Default *None*
    - ``orderCurves`` -- the order curves of the response (DY-2717), applied like ``orderFactors``. Default *None*

    **Return:**

    - ``merged`` -- the ``RectifiedMergedSet``. The frame before sky subtraction is there only when every stack has it

    **Raises:**

    - ``ValueError`` -- if there is no extraction, or the joins and the orders do not agree
    """
    if not extractions:
        raise ValueError("There is no rectified extraction to merge.")
    first = extractions[0]
    hasNoSkySub = all(one.noSkySub is not None for one in extractions)
    return RectifiedMergedSet(
        skySubtracted=_mean_of_merged_orders(extractions, orderJoins, "skySubtracted", orderFactors, orderCurves),
        noSkySub=_mean_of_merged_orders(extractions, orderJoins, "noSkySub") if hasNoSkySub else None,
        stepKms=first.stepKms,
        slitStepArcsec=first.slitStepArcsec,
    )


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
