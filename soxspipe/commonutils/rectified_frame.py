#!/usr/bin/env python
"""
*Rectify a reduced frame on the full slit and merge its orders into the 2D spectrum of an arm, in counts*

``rectified_spectrum`` merges and calibrates rectified orders that it is given. This module makes them from a frame.
The full-slit pass of ``image_transformer`` rectifies the flat-fielded counts, the squared-weight variance, the
bad-pixel mask and the stack-rejection map of the frame onto the fixed arcsec slit grid. The orders are then merged at
the joins of the 1D merge.

Two cell flags come from the frame:

- the bad-pixel mask gives ``QUAL`` bit 2, as the transformer flags a cell where the flagged area exceeds 0.2
- the stack-rejection map gives ``QUAL`` bit 8 by the same area rule. The map marks every pixel where the sigma clip of
  the stack removed a frame (see ``stack_rejection_map``)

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
    from collections.abc import Mapping, Sequence

    import pandas as pd
    from astropy.nddata import CCDData

    from soxspipe.commonutils.image_transformer import image_transformer
    from soxspipe.commonutils.rectified_spectrum import RectifiedMerged, RectifiedOrder, RectifiedSpectrum

# THE FRACTION OF A CELL'S AREA THAT A FLAGGED PIXEL MUST COVER FOR THE CELL TO CARRY THE FLAG: THE RULE THE TRANSFORMER
# USES FOR ITS OWN BAD-PIXEL MASK
FLAGGED_AREA_THRESHOLD = 0.2
# THE SLIT POSITION (ARCSEC) THE FULL-SLIT GRID IS CENTRED ON: THE MIDDLE OF THE SLIT, AS THE WCS OF THE 2D FILE ASSUMES
SLIT_CENTRE_ARCSEC = 0.0
# THE NAMES OF THE IMAGES THE FRAME IS RECTIFIED INTO, IN THE CACHE OF THE TRANSFORMER
FLUX_IMAGE = "flux"
VARIANCE_IMAGE = "variance"
REJECTED_IMAGE = "stackRejected"


def stack_rejection_map(clippedCounts: Sequence[np.ndarray | None]) -> np.ndarray | None:
    """*the pixels where the sigma clip of any stack removed a frame*

    A difference frame (A-B, ON-OFF) is built from two stacks, so a pixel counts as rejected when either stack clipped
    a frame there. A stack of one frame has no clip count and leaves the map as it is.

    **Key Arguments:**

    - ``clippedCounts`` -- the ``stackClippedCount`` of each stack, or *None* for a stack with none

    **Return:**

    - ``rejected`` -- boolean image, *True* where a stack clipped a frame, or *None* when no stack has a count

    **Usage:**

    ```python
    rejected = stack_rejection_map([self.stackClippedCount])
    ```
    """
    counts = [np.asarray(count) for count in clippedCounts if count is not None]
    if not counts:
        return None
    return np.any([count > 0 for count in counts], axis=0)


def combine_shifted_rejections(
    rejected: np.ndarray | None, orderShifts: Mapping[int, float], mapImages: Any
) -> np.ndarray | None:
    """*the rejection map of a frame that averages a difference with the same difference shifted along the slit*

    A nod pair that is shifted and added makes one frame from the A-B and the B-A differences, which carry the same
    stack rejections. The B-A half is shifted onto the A-B frame, so its rejections move with it. A pixel of the
    combined frame is rejected when either half is. The shift also flags pixels whose source lies off the order, which
    are not rejections, so the flags that a shift of an empty map gives are taken out.

    **Key Arguments:**

    - ``rejected`` -- boolean image of the pixels where the stacks rejected a frame, or *None* for no rejection
    - ``orderShifts`` -- the slit shift in arcsec of each order, from the B-A frame to the A-B frame
    - ``mapImages`` -- the ``two_d_map_images`` of the frames' binning

    **Return:**

    - ``combined`` -- the boolean rejection map of the combined frame, or *None* when ``rejected`` is *None*

    **Usage:**

    ```python
    stackRejected = combine_shifted_rejections(stackRejected, shiftAndAdd.orderShifts, shiftAndAdd.mapImages)
    ```
    """
    from astropy import units as u
    from astropy.nddata import CCDData

    from soxspipe.commonutils.slit_alignment import shift_frame_along_slit

    if rejected is None:
        return None
    rejected = np.asarray(rejected, dtype=bool)

    def shifted_flags(isFlagged: np.ndarray) -> np.ndarray:
        frame = CCDData(np.zeros(rejected.shape, dtype=np.float32), unit=u.electron, mask=isFlagged)
        return np.asarray(shift_frame_along_slit(frame, orderShifts, mapImages).mask, dtype=bool)

    return rejected | (shifted_flags(rejected) & ~shifted_flags(np.zeros_like(rejected)))


def build_full_slit_transformer(
    log: Any,
    settings: Mapping[str, Any],
    orderPixelTable: pd.DataFrame,
    twoDMapPath: str,
    dispersionMap: str,
    frame: CCDData,
    skyShiftsNm: Mapping[int | str, float] | None,
    skyCorrections: Mapping[int, Any] | None,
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
    transformer: image_transformer, orderJoins: Mapping[str, float], orderNumbers: Sequence[int] | None
) -> list[int]:
    """*the orders to merge: the ones given, else the ones the joins chain, else the only order of the transformer*

    **Key Arguments:**

    - ``transformer`` -- the full-slit transformer
    - ``orderJoins`` -- the joins of the 1D merge, keyed ``"<red>-<blue>"``
    - ``orderNumbers`` -- the orders to merge, or *None* to read them from the joins

    **Return:**

    - ``orders`` -- the order numbers

    **Raises:**

    - ``ValueError`` -- if the joins name an order the transformer has not rectified, or there is no join and no single
      order to take
    """
    from soxspipe.commonutils.toolkit import parse_order_join_key

    available = [int(order) for order in transformer.uniqueOrders]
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


def _cache_frame(transformer: image_transformer, frame: CCDData, stackRejected: np.ndarray | None) -> None:
    """*rectify the counts, the squared-weight variance, the bad-pixel mask and the rejection map of a frame*

    A frame with no mask is given an empty one, so that a mask cached for an earlier frame never carries over.

    **Key Arguments:**

    - ``transformer`` -- the full-slit transformer
    - ``frame`` -- the frame, with an uncertainty
    - ``stackRejected`` -- boolean image of the pixels where the stack rejected a frame, or *None*
    """
    mask = np.zeros(np.shape(frame.data), dtype=bool) if frame.mask is None else np.asarray(frame.mask, dtype=bool)
    transformer.cache_image(FLUX_IMAGE, frame.data, associatedMask=mask)
    transformer.cache_image(VARIANCE_IMAGE, frame.uncertainty.array**2, associatedMask=mask, squaredWeights=True)
    rejected = np.zeros(mask.shape, dtype=np.float32) if stackRejected is None else np.asarray(stackRejected, float)
    transformer.cache_image(REJECTED_IMAGE, rejected)


def _rectified_orders(transformer: image_transformer, orderNumbers: Sequence[int]) -> dict[int, RectifiedOrder]:
    """*the cached images of each chosen order as ``RectifiedOrder`` objects*

    **Key Arguments:**

    - ``transformer`` -- the full-slit transformer, with the frame cached
    - ``orderNumbers`` -- the orders to build

    **Return:**

    - ``orders`` -- the rectified order of each order number
    """
    from soxspipe.commonutils.rectified_spectrum import RectifiedOrder

    images = dict(
        zip((int(order) for order in transformer.uniqueOrders), transformer.get_order_rectified(), strict=True)
    )
    return {
        number: RectifiedOrder(
            wavelength=images[number]["wavelength"][0],
            flux=images[number][FLUX_IMAGE],
            variance=images[number][VARIANCE_IMAGE],
            badPixel=images[number]["bpMask"],
            stackRejected=images[number][REJECTED_IMAGE] > FLAGGED_AREA_THRESHOLD,
        )
        for number in orderNumbers
    }


def rectify_frame(
    transformer: image_transformer,
    frame: CCDData,
    orderJoins: Mapping[str, float],
    stepKms: float,
    stackRejected: np.ndarray | None = None,
    orderNumbers: Sequence[int] | None = None,
) -> RectifiedMerged:
    """*rectify a frame on the full slit and merge its orders at the joins of the 1D merge*

    The transformer is built once for the frame's detector geometry and can serve several frames of it (the sky-
    subtracted frame and the frame before sky subtraction). Its wavelength layer carries the sky shifts of the
    extraction (see ``image_transformer.apply_wavelength_shifts``).

    **Key Arguments:**

    - ``transformer`` -- the full-slit ``image_transformer``
    - ``frame`` -- the frame to rectify: flat-fielded counts (electrons) with a standard-deviation uncertainty and a
      bad-pixel mask
    - ``orderJoins`` -- the joins the 1D merge returned, keyed ``"<red>-<blue>"``
    - ``stepKms`` -- the step of the log-wavelength grid of the arm in km/s per bin
    - ``stackRejected`` -- boolean image of the pixels where the stack of the frame rejected a frame (see
      ``stack_rejection_map``). Default *None*, for a frame that is not a stack
    - ``orderNumbers`` -- the orders to merge. Default *None* takes the orders that the joins chain

    **Return:**

    - ``merged`` -- the ``RectifiedMerged`` array of slit rows by bins, in counts

    **Usage:**

    ```python
    merged = rectify_frame(transformer, skySubtractedFrame, orderJoins, stepKms, stackRejected)
    ```

    **Raises:**

    - ``ValueError`` -- if the joins and the rectified orders do not agree (see ``merge_rectified_orders``)
    """
    from soxspipe.commonutils.rectified_spectrum import merge_rectified_orders

    orders = _order_numbers(transformer, orderJoins, orderNumbers)
    _cache_frame(transformer, frame, stackRejected)
    return merge_rectified_orders(_rectified_orders(transformer, orders), orderJoins, stepKms)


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
