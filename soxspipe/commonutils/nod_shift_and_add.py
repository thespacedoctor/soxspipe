"""Shift-and-add of a nod pair: the B-A difference moves onto the A-B difference along the slit, and the two average.

The B-A difference is exactly the negative of the A-B difference, so its positive trace is the object at nod B, and
its negative trace is the object at nod A. Resampling it by the B minus A slit position puts its positive trace on the
positive trace of A-B. The mean of the two frames then holds the object once, with the noise of two exposures
averaged, so one extraction replaces the two the pair needed before.
"""

import copy
from collections.abc import Mapping
from dataclasses import dataclass, replace
from types import MappingProxyType

import numpy as np

from soxspipe.commonutils.slit_alignment import WHOLE_FRAME

NO_PLAN_MESSAGE = (
    "The slit position of the object could not be measured at both nod positions, so the A-B and B-A differences "
    "are extracted separately instead of being combined."
)

# A MEASURED SHIFT WHOSE SIZE IS FURTHER THAN THIS FROM THE COMMANDED THROW IS NOT THE OBJECT'S (RULING, 2026-12-18)
MAX_THROW_DIFFERENCE_ARCSEC = 1.0


@dataclass(frozen=True)
class shift_and_add_plan:
    """The slit shift of each order from the B-A difference to the A-B difference, and the map it applies through.

    ``orderShifts`` is copied into a read-only mapping. ``fallbackCount`` is the number of orders that took the median
    of the measured shifts because one of the two nod positions was not measured there, and ``filledOrders`` names them.
    """

    orderShifts: Mapping
    mapImages: object
    fallbackCount: int = 0
    filledOrders: tuple[int, ...] = ()

    def __post_init__(self):
        object.__setattr__(self, "orderShifts", MappingProxyType(dict(self.orderShifts)))

    def __reduce__(self):
        """*rebuild the plan from a plain dictionary, as a mapping proxy cannot be pickled*"""
        return shift_and_add_plan, (dict(self.orderShifts), self.mapImages, self.fallbackCount, self.filledOrders)


def combine_nod_differences(abDifference, baDifference, orderShifts, mapImages):
    """*average the A-B difference with the B-A difference shifted along the slit onto the A-B positive trace*

    The variance of the mean of two independent frames is ``(var_AB + var_shifted) / 4``. A pixel is flagged when it
    is flagged in either frame. The header of the A-B difference is kept.

    **Key Arguments:**

    - ``abDifference`` -- the A-B difference, with the A header and a standard-deviation uncertainty
    - ``baDifference`` -- the B-A difference, with a standard-deviation uncertainty
    - ``orderShifts`` -- the slit shift in arcsec of each order, from the B-A frame to the A-B frame: the slit
      position of the object at nod B minus its position at nod A
    - ``mapImages`` -- the ``two_d_map_images`` of the frames' binning

    **Return:**

    - ``combined`` -- the combined frame, a new float32 CCDData frame. The inputs are not changed
    """
    from astropy.nddata import CCDData, StdDevUncertainty

    from soxspipe.commonutils.slit_alignment import shift_frame_along_slit

    if abDifference.uncertainty is None or baDifference.uncertainty is None:
        raise ValueError("both differences need an uncertainty to be combined")
    shifted = shift_frame_along_slit(baDifference, orderShifts, mapImages)

    data = (np.asarray(abDifference.data, dtype=np.float32) + shifted.data) / 2
    variance = (np.asarray(abDifference.uncertainty.array, dtype=np.float32) ** 2 + shifted.uncertainty.array**2) / 4
    mask = shifted.mask.copy()
    if abDifference.mask is not None:
        mask |= np.asarray(abDifference.mask) != 0
    return CCDData(
        data,
        unit=abDifference.unit,
        meta=copy.deepcopy(abDifference.meta),
        mask=mask,
        uncertainty=StdDevUncertainty(np.sqrt(variance), unit=abDifference.uncertainty.unit),
    )


def reference_slit_positions(shifts):
    """*the slit position of the object in the reference frame of a group, for each order*

    **Key Arguments:**

    - ``shifts`` -- the shift table of a ``slit_alignment_result``

    **Return:**

    - ``positions`` -- a dictionary from order (``WHOLE_FRAME`` for a position that belongs to the whole frame) to the
      position in arcsec. An order with no reliable trace is left out
    """
    reference = shifts.loc[shifts["is_reference"] & shifts["position_arcsec"].notna()]
    return {
        int(order): float(position)
        for order, position in zip(reference["order"], reference["position_arcsec"], strict=True)
    }


def build_shift_and_add_plan(log, resultA, resultB):
    """*the slit shifts that put the B-A difference onto the A-B difference, from the measured alignment positions*

    The stack of each group is aligned to the group's reference frame, so the object sits at that frame's position
    in the A stack and in the B stack. The shift of an order is the B position minus the A position. An order that
    lacks a position in either group takes the median of the measured shifts, and the log names it.

    **Key Arguments:**

    - ``log`` -- logger
    - ``resultA`` -- the ``slit_alignment_result`` of the A frames, which were traced on A-B
    - ``resultB`` -- the ``slit_alignment_result`` of the B frames, which were traced on B-A

    **Return:**

    - ``plan`` -- a ``shift_and_add_plan``, or *None* (after a warning) when no order has a position in both groups
    """
    mapImages = resultA.mapImages if resultA.mapImages is not None else resultB.mapImages
    if mapImages is None:
        log.warning(NO_PLAN_MESSAGE)
        return None
    positionsA = reference_slit_positions(resultA.shifts)
    positionsB = reference_slit_positions(resultB.shifts)
    orderShifts = {}
    for order in mapImages.orders:
        positionA = positionsA.get(order, positionsA.get(WHOLE_FRAME, np.nan))
        positionB = positionsB.get(order, positionsB.get(WHOLE_FRAME, np.nan))
        orderShifts[order] = float(positionB - positionA)
    plan = _median_filled_plan(log, orderShifts, mapImages)
    if plan is None:
        log.warning(NO_PLAN_MESSAGE)
    return plan


def _median_filled_plan(log, orderShifts, mapImages):
    """*the plan of the measured order shifts, in which an unmeasured order takes the median of the others*

    **Key Arguments:**

    - ``log`` -- logger. A warning names the orders that took the median
    - ``orderShifts`` -- the shift in arcsec of every order of the map, NaN for an order that was not measured
    - ``mapImages`` -- the ``two_d_map_images`` of the frames' binning

    **Return:**

    - ``plan`` -- a ``shift_and_add_plan``, or *None* when no order was measured
    """
    measured = [shift for shift in orderShifts.values() if np.isfinite(shift)]
    if not measured:
        return None
    medianShift = float(np.median(measured))
    unmeasured = [order for order, shift in orderShifts.items() if not np.isfinite(shift)]
    if unmeasured:
        log.warning(
            f"No object position at both nod positions in orders {', '.join(str(order) for order in unmeasured)}, "
            f"so their shift between the nod positions is the median of the other orders ({medianShift:+.3f} arcsec)."
        )
    return shift_and_add_plan(
        {order: shift if np.isfinite(shift) else medianShift for order, shift in orderShifts.items()},
        mapImages,
        len(unmeasured),
        tuple(unmeasured),
    )


def plausible_plan(log, plan, throwArcsec):
    """*the plan without the shifts that disagree with the commanded throw*

    A false trace gives a shift that has nothing to do with the throw. Each measured order is judged on its own: it
    counts as not measured when the size of its shift differs from the throw by more than
    ``MAX_THROW_DIFFERENCE_ARCSEC``. It then takes the median of the orders that pass, as any unmeasured order does, so
    one false trace does not cost the shift of the orders that were traced well. An order that had already taken the
    median is not judged, because it measured nothing, and takes the new median. An arm with one shift for every order
    passes or fails as a whole. The signs are not compared, because the slit coordinate can run against the offset.

    **Key Arguments:**

    - ``log`` -- logger. It names the orders whose shift was rejected
    - ``plan`` -- a ``shift_and_add_plan``, or *None*
    - ``throwArcsec`` -- the commanded throw in arcsec, or *None* to skip the check

    **Return:**

    - ``plan`` -- the plan itself when nothing was rejected, else a new plan, or *None* when no measured order passes
    """
    if plan is None or throwArcsec is None:
        return plan
    measured = {order: shift for order, shift in plan.orderShifts.items() if order not in plan.filledOrders}
    passed = {
        order: shift
        for order, shift in measured.items()
        if abs(abs(shift) - throwArcsec) <= MAX_THROW_DIFFERENCE_ARCSEC
    }
    if len(passed) == len(measured):
        return plan
    rejected = ", ".join(f"order {order}: {shift:+.3f}" for order, shift in measured.items() if order not in passed)
    log.print(
        f"Slit shift between the nod positions counted as not measured, because its size differs from the commanded "
        f"throw of {throwArcsec:.3f} arcsec by more than {MAX_THROW_DIFFERENCE_ARCSEC} arcsec (arcsec): {rejected}"
    )
    if not passed:
        return None
    medianShift = float(np.median(list(passed.values())))
    filledOrders = tuple(order for order in plan.orderShifts if order not in passed)
    return replace(
        plan,
        orderShifts={order: passed.get(order, medianShift) for order in plan.orderShifts},
        fallbackCount=len(filledOrders),
        filledOrders=filledOrders,
    )


def plan_from_extraction_traces(log, traceA, traceB, mapImages, perOrder):
    """*the slit shifts that put the B-A difference onto the A-B difference, from the traces of their extractions*

    The shift of an order is its B trace minus its A trace, read from the trace fits at the middle of the wavelengths
    both cover. The fits and their quality limits are those of ``trace_slit_offsets.fit_order_traces``.

    **Key Arguments:**

    - ``log`` -- logger
    - ``traceA`` -- the object-trace samples of the A-B extraction, with the columns ``order``, ``wavelength`` (nm) and
      ``slit_position`` (arcsec)
    - ``traceB`` -- the object-trace samples of the B-A extraction
    - ``mapImages`` -- the ``two_d_map_images`` of the frames' binning
    - ``perOrder`` -- if True, each order has its own shift, and an unmeasured order takes the median of the others. If
      False, every order takes the median

    **Return:**

    - ``plan`` -- a ``shift_and_add_plan``, or *None* when no order has a usable trace in both extractions

    **Usage:**

    ```python
    plan = plan_from_extraction_traces(log, extractorA.orderPixelTable, extractorB.orderPixelTable, mapImages, True)
    ```
    """
    from soxspipe.commonutils.trace_slit_offsets import fit_order_traces

    fitsA, fitsB = fit_order_traces(traceA), fit_order_traces(traceB)
    orderShifts = dict.fromkeys(mapImages.orders, np.nan)
    for order in fitsA.keys() & fitsB.keys() & orderShifts.keys():
        first = max(fitsA[order].wavelengthMin, fitsB[order].wavelengthMin)
        last = min(fitsA[order].wavelengthMax, fitsB[order].wavelengthMax)
        if first < last:
            middle = 0.5 * (first + last)
            orderShifts[order] = fitsB[order].slit_at(middle) - fitsA[order].slit_at(middle)
    if not perOrder:
        measured = [shift for shift in orderShifts.values() if np.isfinite(shift)]
        orderShifts = dict.fromkeys(orderShifts, float(np.median(measured)) if measured else np.nan)
    return _median_filled_plan(log, orderShifts, mapImages)


def shift_flags_along_slit(flags, orderShifts, mapImages):
    """*move the flagged pixels of a frame along the slit, as ``combine_nod_differences`` moves the B-A difference*

    **Key Arguments:**

    - ``flags`` -- a boolean image of the detector
    - ``orderShifts`` -- the slit shift in arcsec of each order, from the B-A frame to the A-B frame
    - ``mapImages`` -- the ``two_d_map_images`` of the frames' binning

    **Return:**

    - ``shifted`` -- a new boolean image, *True* where a flagged pixel contributes. A pixel whose source lies off the
      order or the detector is *False*
    """
    from astropy import units as u
    from astropy.nddata import CCDData

    from soxspipe.commonutils.slit_alignment import INTERPOLATION_TOLERANCE, shift_frame_along_slit

    shifted = shift_frame_along_slit(
        CCDData(np.asarray(flags, dtype=np.float32), unit=u.dimensionless_unscaled), orderShifts, mapImages
    )
    return (shifted.data > INTERPOLATION_TOLERANCE) & ~shifted.mask


def horne_aperture_pixels(slitLength, dispersionAxis, binx, biny):
    """*the full length of the Horne extraction aperture in binned detector pixels*

    The length is divided by the binning along the axis ``horne_extraction`` divides by.

    **Key Arguments:**

    - ``slitLength`` -- the ``horne-extraction-slit-length`` setting
    - ``dispersionAxis`` -- the dispersion axis of the detector, ``x`` or ``y``
    - ``binx`` -- the binning along the x-axis
    - ``biny`` -- the binning along the y-axis

    **Return:**

    - ``aperturePixels`` -- the aperture length in binned pixels
    """
    if binx > 1 or biny > 1:
        return slitLength / (binx if dispersionAxis == "x" else biny)
    return float(slitLength)


def slit_pixel_scale(mapImages, order):
    """*the change of the slit coordinate in arcsec per pixel along the slit, in the middle of an order*

    **Key Arguments:**

    - ``mapImages`` -- the ``two_d_map_images`` of the frames' binning
    - ``order`` -- the order number

    **Return:**

    - ``scale`` -- the median over the order of the length of the gradient of the SLIT image
    """
    isOrder = mapImages.order == order
    return float(np.median(np.hypot(mapImages.slitRow[isOrder], mapImages.slitCol[isOrder])))


def plan_clears_aperture(log, plan, aperturePixels):
    """*check that every order's throw between the nod positions is at least as long as the extraction aperture*

    The half-size negative traces of the combined frame sit one throw from the positive trace, so a shorter throw
    would put them inside the aperture. The aperture in arcsec is its pixel length times the local slit scale.

    **Key Arguments:**

    - ``log`` -- logger
    - ``plan`` -- the ``shift_and_add_plan`` to check
    - ``aperturePixels`` -- the full aperture length in binned pixels, from ``horne_aperture_pixels``

    **Return:**

    - ``clears`` -- True when every order's throw is at least the aperture. Otherwise False, after a warning that
      names the orders
    """
    tooShort = [
        order
        for order, shift in plan.orderShifts.items()
        if abs(shift) < aperturePixels * slit_pixel_scale(plan.mapImages, order)
    ]
    if tooShort:
        log.warning(
            f"The throw between the nod positions is shorter than the extraction aperture in orders "
            f"{', '.join(str(order) for order in tooShort)}, so the A-B and B-A differences are extracted separately "
            "instead of being combined."
        )
    return not tooShort
