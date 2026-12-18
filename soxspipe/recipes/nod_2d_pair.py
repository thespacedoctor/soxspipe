"""
*Put both nod positions in the 2D spectrum of a nod whose A-B and B-A differences are extracted one by one (DY-2786)*

A stacked nod normally shifts the B-A difference onto the A-B difference, averages the two and extracts the average
once, so its 1D and 2D spectra come from the same frame. When the throw is shorter than the extraction aperture, or the
slit alignment measured no shift between the positions, the two differences are extracted one by one and the 1D spectrum
is the median of both. This module then makes the 2D spectrum from the same average the normal path extracts, so both
spectra hold the same frames (ruling of Dave, 2026-12-17).

The extractions are held until both have run, because only then is it known which positions have an object trace and so
are in the 1D spectrum. One position is rectified as it is (DY-2778). Two positions are averaged with the shift of, in
this order:

1. the object traces of the two extractions. They are the traces the 1D spectrum was extracted on, and they come from
   the stacks, which are deeper than the single frames the alignment traces
2. the slit alignment, which may have measured it and found the throw too short to extract the average

The order matters because B-A is the negative of A-B: a shift that is wrong and close to zero would cancel the object.
One mis-measured order is enough for the alignment to report a throw that is too short.

Either shift counts as not measured when its size is far from the throw the telescope was commanded to make, because a
false trace gives any shift (ruling of Dave, 2026-12-18). See ``plausible_plan``. The check is skipped when the headers
do not give the throw.

When neither gives a shift, the 2D spectrum is the A-B frame alone, with a warning.

Author
: David Young

Date Created
: December 18, 2026
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, Any

import numpy as np

from soxspipe.commonutils.instrument_identifier import SOXS_INSTRUMENT
from soxspipe.commonutils.log_levels import RECIPE_LOG_LEVEL
from soxspipe.commonutils.nod_shift_and_add import (
    combine_nod_differences,
    plan_from_extraction_traces,
    plausible_plan,
    shift_and_add_plan,
    shift_flags_along_slit,
)
from soxspipe.commonutils.rectified_frame import combine_shifted_counts
from soxspipe.commonutils.trace_only_slit_offsets import known_fraction

if TYPE_CHECKING:
    import pandas as pd
    from astropy.nddata import CCDData

    from soxspipe.commonutils.nir_sky_refit import order_sky_correction
    from soxspipe.commonutils.slit_alignment import two_d_map_images
    from soxspipe.commonutils.telluric_correction import telluric_correction

    from .rectified_2d_output import extractor_geometry

NO_SHIFT_MESSAGE = (
    "The slit shift between the nod positions could not be measured, so the rectified 2D spectrum is made from the A-B "
    "difference only, while the 1D spectrum is the median of the A-B and B-A extractions."
)

NO_THROW_MESSAGE = (
    "The commanded throw between the nod positions could not be read from the headers, so the measured slit shift is "
    "not checked against it."
)


@dataclass(frozen=True)
class NodPairAlignment:
    """*what the slit alignment of a stacked nod measured between the two positions*

    **Key Arguments:**

    - ``plan`` -- the ``shift_and_add_plan`` the alignment measured, also when the throw is too short to extract the
      combined frame, or *None* when it measured no shift
    - ``mapImages`` -- the ``two_d_map_images`` of the frames' binning, or *None* when the alignment read no map
    - ``throwArcsec`` -- the commanded distance between the positions, or *None* when the headers do not give it
    - ``frameShifts`` -- for the A frames and for the B frames, the ``{order: shift in arcsec}`` each frame was moved
      by. Default ``((), ())``, for frames that were not aligned
    """

    plan: shift_and_add_plan | None
    mapImages: two_d_map_images | None
    throwArcsec: float | None = None
    frameShifts: tuple[Sequence[Mapping[int, float]], Sequence[Mapping[int, float]]] = ((), ())


@dataclass(frozen=True)
class HeldPosition:
    """*the frame of one nod position that is in the 1D spectrum, and what its 2D spectrum needs of its extraction*

    It has the attributes of ``extractor_geometry``, so it stands in for the ``horne_extraction``, whose large arrays
    are then free while the other position is extracted.

    **Key Arguments:**

    - ``frame`` -- the flat-fielded difference that was extracted
    - ``detectedFraction`` -- the fraction of the trace samples in which the object was detected, or *None* when it is
      not known. For the average of two positions it is the lower one
    - the others -- see ``extractor_geometry``
    """

    frame: CCDData
    orderPixelTable: pd.DataFrame | None
    twoDMapPath: str
    dispersionMap: str
    skyShiftsNm: Mapping[int | str, float] | None
    skyCorrections: Mapping[int, order_sky_correction] | None
    telluricCorrection: telluric_correction | None
    clipRejectMask: np.ndarray | None
    detectedFraction: float | None = None


def _lower_fraction(positionA: HeldPosition, positionB: HeldPosition) -> float | None:
    """*the lower detected fraction of the two positions, the known one when only one is, or None for neither*"""
    fractions = (known_fraction(positionA.detectedFraction), known_fraction(positionB.detectedFraction))
    return min((fraction for fraction in fractions if fraction is not None), default=None)


def _combined_clip_rejects(
    positionA: HeldPosition, positionB: HeldPosition, plan: shift_and_add_plan
) -> np.ndarray | None:
    """*the pixels of the averaged frame that the residual clip of either extraction rejected*

    **Key Arguments:**

    - ``positionA`` -- the A-B extraction
    - ``positionB`` -- the B-A extraction, whose rejects move along the slit with its frame
    - ``plan`` -- the ``shift_and_add_plan`` of the pair

    **Return:**

    - ``rejects`` -- a boolean image, or *None* when neither extraction has one
    """
    rejects = positionA.clipRejectMask
    if positionB.clipRejectMask is None:
        return rejects
    shifted = shift_flags_along_slit(positionB.clipRejectMask, plan.orderShifts, plan.mapImages)
    return shifted if rejects is None else np.asarray(rejects, dtype=bool) | shifted


class nod_2d_pair:
    """
    Mixin that gives the nod recipe the 2D spectrum of the positions its 1D spectrum holds.

    The recipe class that mixes this in has the ``rectified_2d_output`` mixin, and provides ``log`` and
    ``_aligns_each_order``.
    """

    def _keep_nod_position(self: Any, extractor: extractor_geometry, frame: CCDData) -> None:
        """*keep a flat-fielded extraction that found an object trace for the 2D spectrum*

        With a ``pairAlignment`` on the open request, the position is held for ``_rectify_held_positions``. Without one,
        or for an extraction with no trace table, the first position is rectified at once and a second one is left out.
        Nothing is kept with no open request.

        **Key Arguments:**

        - ``extractor`` -- the ``horne_extraction`` that has just extracted ``frame``
        - ``frame`` -- the flat-fielded difference, or the combined frame, that was extracted
        """
        request = self._rectify_request
        if request is None:
            return
        if request.pairAlignment is None or extractor.orderPixelTable is None:
            if not self._has_kept_extraction():
                self._keep_requested_extraction(extractor, frame, extractor.detectedFraction)
            return
        held = HeldPosition(
            frame=frame,
            orderPixelTable=extractor.orderPixelTable,
            twoDMapPath=extractor.twoDMapPath,
            dispersionMap=extractor.dispersionMap,
            skyShiftsNm=extractor.skyShiftsNm,
            skyCorrections=extractor.skyCorrections,
            telluricCorrection=extractor.telluricCorrection,
            clipRejectMask=extractor.clipRejectMask,
            detectedFraction=extractor.detectedFraction,
        )
        self._rectify_request = replace(request, heldPositions=(*request.heldPositions, held))

    def _rectify_held_positions(self: Any) -> None:
        """*rectify the held position, or the average of the two held positions, on the open request*

        Call it inside the request, after both extractions. The average takes the wavelength shifts of the A-B
        extraction. Does nothing when no position was held.
        """
        request = self._rectify_request
        if request is None or not request.heldPositions:
            return
        position = request.heldPositions[0]
        if len(request.heldPositions) > 1:
            positionB = request.heldPositions[1]
            plan = self._shift_between_positions(request.pairAlignment, position, positionB)
            if plan is None:
                self.log.warning(NO_SHIFT_MESSAGE)
            else:
                shifts = ", ".join(f"order {order}: {shift:+.3f}" for order, shift in plan.orderShifts.items())
                medianNote = (
                    f". {plan.fallbackCount} of {len(plan.orderShifts)} orders took the median shift because their "
                    "own was not measured."
                    if plan.fallbackCount
                    else ""
                )
                self.log.print(f"Slit shift from nod position A to B in the 2D spectrum (arcsec): {shifts}{medianNote}")
                self._log_unknown_fraction(position, positionB)
                position, request = self._average_positions(request, position, positionB, plan)
        self._rectify_request = replace(request, heldPositions=())
        self._keep_requested_extraction(position, position.frame, position.detectedFraction)

    def _shift_between_positions(
        self: Any, alignment: NodPairAlignment, positionA: HeldPosition, positionB: HeldPosition
    ) -> shift_and_add_plan | None:
        """*the measured slit shift from the B-A frame to the A-B frame*

        **Key Arguments:**

        - ``alignment`` -- the ``NodPairAlignment`` of the pair
        - ``positionA`` -- the A-B extraction
        - ``positionB`` -- the B-A extraction

        **Return:**

        - ``plan`` -- the plan the two object traces give, else the plan of the alignment, else *None*. Both are
          checked against the commanded throw
        """
        if alignment.throwArcsec is None:
            self.log.print(NO_THROW_MESSAGE)
        if alignment.mapImages is not None:
            tracePlan = plan_from_extraction_traces(
                self.log,
                positionA.orderPixelTable,
                positionB.orderPixelTable,
                alignment.mapImages,
                perOrder=self._aligns_each_order(),
            )
            tracePlan = plausible_plan(self.log, tracePlan, alignment.throwArcsec)
            if tracePlan is not None:
                return tracePlan
        return plausible_plan(self.log, alignment.plan, alignment.throwArcsec)

    def _log_unknown_fraction(self: Any, positionA: HeldPosition, positionB: HeldPosition) -> None:
        """*write to the recipe log that the faint-object check has the detected fraction of one position only*

        With neither fraction known, ``trace_only_offsets`` logs that the check is skipped. Only SOXS has the check.
        """
        if self.settings.get("instrument", SOXS_INSTRUMENT) != SOXS_INSTRUMENT:
            return
        fractions = {
            "A-B": known_fraction(positionA.detectedFraction),
            "B-A": known_fraction(positionB.detectedFraction),
        }
        unknown = [name for name, fraction in fractions.items() if fraction is None]
        if len(unknown) != 1:
            return
        self.log.log(
            RECIPE_LOG_LEVEL,
            "The fraction of the trace samples in which the object was detected is not known for the "
            f"{unknown[0]} extraction, so the rectified 2D spectrum is checked for a faint object with the fraction of "
            "the other extraction alone",
        )

    def _average_positions(
        self: Any, request: Any, positionA: HeldPosition, positionB: HeldPosition, plan: shift_and_add_plan
    ) -> tuple[HeldPosition, Any]:
        """*the average of the A-B frame and the shifted B-A frame, as the combined extraction makes it*

        **Key Arguments:**

        - ``request`` -- the open ``RectifyRequest``, with the pooled counts of the two stacks
        - ``positionA`` -- the A-B extraction
        - ``positionB`` -- the B-A extraction
        - ``plan`` -- the ``shift_and_add_plan`` of the pair

        **Return:**

        - ``average`` -- ``positionA`` with the average frame, the clip rejects of both extractions and the lower
          detected fraction of the two
        - ``request`` -- the request with the stack counts of the average frame
        """
        average = replace(
            positionA,
            frame=combine_nod_differences(positionA.frame, positionB.frame, plan.orderShifts, plan.mapImages),
            clipRejectMask=_combined_clip_rejects(positionA, positionB, plan),
            detectedFraction=_lower_fraction(positionA, positionB),
        )
        if request.stackCounts is None:
            return average, request
        counts = combine_shifted_counts(request.stackCounts, plan.orderShifts, plan.mapImages)
        return average, replace(request, stackCounts=counts)
