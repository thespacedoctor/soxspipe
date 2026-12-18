"""
*Record whether the nod and offset recipes found an object trace, and extract a boxcar when they found none*

Each pass of the nod recipe extracts its nod positions: the A-B and the B-A difference of each cycle or of the stack,
or the one combined frame of a shift-and-add pass. A pass of the offset recipe extracts the ON-OFF difference of each
cycle or of the stack, and the stare recipe in nod mode extracts the A stack and the B stack. The ``OBJECT DETECTED``
and ``N FRAMES NO OBJECT`` QCs of the stare object check (DY-2446) record the result, with the same names.
``OBJECT DETECTED`` is 1 when at least one extraction found a trace. ``N FRAMES NO OBJECT`` counts the frames of the
extractions that found none (DY-2727).

When no extraction of a pass found a trace, the nod and offset recipes extract the pass again as a robust boxcar at
each position, so that a science SOF still has a spectrum (ruling of Dave, 2026-12-17, DY-2746). The boxcar of a nod
position is centred on the slit position its offset header predicts, and that of an offset frame on the slit centre.
The ``soxs-nod-std`` and ``soxs-stare-std`` settings give ``OBJECT DETECTED`` an acceptable range, so a standard with
no object still fails. A science SOF does not.

Author
: David Young

Date Created
: December 11, 2026
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

from soxspipe.commonutils.nod_frames import expected_slit_position
from soxspipe.commonutils.toolkit import concat_tables, utcnow_string


# THE QCS OF THE TRACE SEARCH. A BOXCAR SPECTRUM KEEPS THEM, BECAUSE THEY SAY WHY IT IS A BOXCAR
TRACE_SEARCH_QCS = ("SAMPLES TOT NUM", "SAMPLES DET NUM", "SAMPLES DET FRAC")


def no_trace_message(isOffset: bool) -> str:
    """*the warning of a pass that found no object trace anywhere*

    **Key Arguments:**

    - ``isOffset`` -- True for the offset recipe, which has no nod positions

    **Return:**

    - ``message`` -- the warning text

    **Usage:**

    ```python
    from soxspipe.recipes.nod_object_check import no_trace_message
    log.warning(no_trace_message(isOffset=False))
    ```
    """
    where = "the offset frame of any cycle" if isOffset else "either nod position of any nodding cycle"
    return (
        f"No object trace was found in {where}, so the spectrum is a robust boxcar extraction. "
        "Please check that the object is in the slit and bright enough to be traced."
    )


def traced_positions(spectra: Sequence[Any], frameCounts: Sequence[int]) -> tuple[tuple[bool, int], ...]:
    """*whether each extraction of a nod pass found an object trace, with the number of frames it holds*

    **Key Arguments:**

    - ``spectra`` -- the A and the B spectrum of the pass: a spectrum, *None* when the extraction found no trace, or
      *False* for B when the pass made one extraction of the combined frame
    - ``frameCounts`` -- the number of A frames and of B frames in the extractions

    **Return:**

    - ``positions`` -- ``(hasTrace, frameCount)`` for each extraction. A combined extraction holds every frame
    """
    spectrumA, spectrumB = spectra
    countA, countB = frameCounts
    if spectrumB is False:
        return ((spectrumA is not None, countA + countB),)
    return ((spectrumA is not None, countA), (spectrumB is not None, countB))


def has_any_trace(positions: Sequence[tuple[bool, int]]) -> bool:
    """*whether at least one extraction of a pass found an object trace*

    **Key Arguments:**

    - ``positions`` -- ``(hasTrace, frameCount)`` for each extraction of the pass

    **Return:**

    - ``hasTrace`` -- True when at least one did

    **Usage:**

    ```python
    from soxspipe.recipes.nod_object_check import has_any_trace
    isObjectDetected = has_any_trace([(True, 2), (False, 2)])
    ```
    """
    return any(hasTrace for hasTrace, _ in positions)


def _trace_search_rows(qcTable: Any) -> Any:
    """*the rows of a QC table that the trace search added*

    **Key Arguments:**

    - ``qcTable`` -- the QC table

    **Return:**

    - ``rows`` -- the rows named in ``TRACE_SEARCH_QCS``, in order
    """
    return qcTable.loc[qcTable["qc_name"].isin(TRACE_SEARCH_QCS)]


class nod_object_check:
    """*the object-detection QCs of the nod, offset and nod-as-stare reductions, and the boxcar pass of the first two*

    The recipe class that mixes this in provides ``log``, ``recipeName`` and ``add_qc``. The boxcar pass also needs
    ``kw`` and ``process_single_ab_nodding_cycle``.
    """

    # TRUE WHEN THE SPECTRUM OF THE LAST PASS IS A BOXCAR, BECAUSE NO EXTRACTION FOUND A TRACE. THE QC PLOTS SAY SO
    isBoxcarSpectrum = False

    def _record_nod_object_detection(self, positions: Sequence[tuple[bool, int]]) -> None:
        """*record the object-detection QCs of a pass, and warn when no extraction found an object trace*

        Updates ``self.qc`` and ``self.isBoxcarSpectrum``.

        **Key Arguments:**

        - ``positions`` -- ``(hasTrace, frameCount)`` for each extraction of the pass, from `traced_positions`
        """
        isObjectDetected = has_any_trace(positions)
        self.isBoxcarSpectrum = not isObjectDetected
        isOffset = "offset" in self.recipeName
        frames, where = ("ON", "ON-OFF extraction") if isOffset else ("nod", "nod position")
        reductionDateUtc = utcnow_string()
        self.add_qc(
            qcName="N FRAMES NO OBJECT",
            qcValue=sum(frameCount for hasTrace, frameCount in positions if not hasTrace),
            qcComment=f"Number of {frames} frames in {where}s with no object trace",
            reductionDateUtc=reductionDateUtc,
            qcUnit=None,
            toHeader=True,
        )
        self.add_qc(
            qcName="OBJECT DETECTED",
            qcValue=int(isObjectDetected),
            qcComment=f"1 if an object trace was found in at least one {where}, 0 if in none",
            reductionDateUtc=reductionDateUtc,
            qcUnit=None,
            toHeader=True,
        )
        if not isObjectDetected:
            self.log.warning(no_trace_message(isOffset))

    def _boxcar_centres(
        self: Any,
        framesA: Sequence[Any],
        framesB: Sequence[Any],
        frameShifts: tuple[Sequence[Mapping[int, float]], Sequence[Mapping[int, float]]] = ((), ()),
    ) -> Mapping[str, float]:
        """*the slit position (arcsec) to centre the boxcar of each nod position on*

        **Key Arguments:**

        - ``framesA`` -- the A frames in the extraction
        - ``framesB`` -- the B frames in the extraction
        - ``frameShifts`` -- the slit alignment shifts of the A frames and of the B frames, from ``NodPairAlignment``.
          Default ``((), ())``, for frames that were not aligned

        **Return:**

        - ``centres`` -- ``{"A": slitPosition, "B": slitPosition}``, the positions the offset headers predict
        """
        return {
            "A": expected_slit_position(framesA, self.kw, frameShifts[0]),
            "B": expected_slit_position(framesB, self.kw, frameShifts[1]),
        }

    def _pass_state(self: Any) -> dict[str, Any]:
        """*what the extractions of a pass add to, to put back with* ``_restore_pass_state`` *before a boxcar pass*

        **Return:**

        - ``state`` -- the attributes, by name. Their values are rebound, never changed in place
        """
        return {
            name: getattr(self, name, None)
            for name in ("qc", "products", "hostFeatures", "extractionNotes", "slitEdgeSpill")
        }

    def _restore_pass_state(self: Any, state: Mapping[str, Any]) -> None:
        """*forget the QCs, products and notes of a pass that found no trace, because the boxcar pass replaces it*

        The QCs of the trace search itself stay. Updates the attributes named in ``state``.

        **Key Arguments:**

        - ``state`` -- the state from ``_pass_state``, taken before the pass
        """
        searchedQcs = _trace_search_rows(self.qc)
        for name, value in state.items():
            setattr(self, name, value)
        newRows = searchedQcs.iloc[len(_trace_search_rows(self.qc)) :]
        if len(newRows):
            self.qc = concat_tables([self.qc, newRows], ignore_index=True)

    def _extract_cycles_as_boxcars(
        self: Any, framePairs: Sequence[tuple[Any, Any]], orderTablePath: str, masterFlat: Any
    ) -> tuple[list[Any], list[Any], Any]:
        """*extract each cycle as a robust boxcar at each position, when no cycle found an object trace*

        **Key Arguments:**

        - ``framePairs`` -- the ``(A, B)`` or ``(ON, OFF)`` frames of each cycle
        - ``orderTablePath`` -- the path to the order table
        - ``masterFlat`` -- the master flat, or False

        **Return:**

        - ``spectraA`` -- the A (or ON-OFF) spectrum of each cycle
        - ``spectraB`` -- the B spectrum of each cycle, False for an offset cycle
        - ``orderJoins`` -- the order joins of the last cycle
        """
        spectraA, spectraB, orderJoins = [], [], None
        for cycleIndex, (frameA, frameB) in enumerate(framePairs, start=1):
            spectrumA, spectrumB, orderJoins = self.process_single_ab_nodding_cycle(
                aFrame=frameA,
                bFrame=frameB,
                locationSetIndex=cycleIndex,
                orderTablePath=orderTablePath,
                masterFlat=masterFlat,
                boxcarCentres=self._boxcar_centres([frameA], [frameB]),
            )
            spectraA.append(spectrumA)
            spectraB.append(spectrumB)
        return spectraA, spectraB, orderJoins
