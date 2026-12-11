"""
*Record whether the nod recipe found an object trace, and stop the reduction cleanly when it found none (DY-2727)*

Each pass of the nod recipe extracts its nod positions: the A-B and the B-A difference of each cycle or of the stack,
or the one combined frame of a shift-and-add pass. A position whose extraction found no object trace has no spectrum.
The ``OBJECT DETECTED`` and ``N FRAMES NO OBJECT`` QCs of the stare object check (DY-2446) record the result, with
the same names. ``OBJECT DETECTED`` is 1 when at least one position found a trace. ``N FRAMES NO OBJECT`` counts the
frames of the positions that found none.

When no position found a trace there is no spectrum to stack. The QCs are recorded, and ``NoObjectTraceError`` stops the
pass so the recipe can report its QC table and fail cleanly. The ``soxs-nod-std`` settings give ``OBJECT DETECTED``
an acceptable range, as DY-2720 gives the stare standard, so a nod standard with no object fails through its QC. A
science nod has no range: it is marked failed with the no-trace message, because it has no spectrum.

Author
: David Young

Date Created
: December 11, 2026
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

from soxspipe.commonutils.toolkit import utcnow_string

# THE ERROR A PASS WITH NO OBJECT TRACE STOPS WITH. IT IS THE TEXT `stack_extractions` RAISES FOR THE SAME CASE
NO_TRACE_MESSAGE = (
    "No object trace was found in either nod position of any nodding cycle, so there is no extracted spectrum to "
    "stack. Please check that the object is in the slit and bright enough to be traced."
)


class NoObjectTraceError(Exception):
    """*no nod position of a pass found an object trace, so the pass has no spectrum*"""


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


class nod_object_check:
    """*the object-detection QCs of the nod recipe*

    The recipe class that mixes this in provides ``log`` and ``add_qc``.
    """

    def _record_nod_object_detection(self, positions: Sequence[tuple[bool, int]]) -> None:
        """*record the object-detection QCs of a nod pass, and stop the pass when no position found a trace*

        Updates ``self.qc``.

        **Key Arguments:**

        - ``positions`` -- ``(hasTrace, frameCount)`` for each extraction of the pass, from `traced_positions`

        **Raises:**

        - ``NoObjectTraceError`` -- when no extraction of the pass found an object trace
        """
        isObjectDetected = any(hasTrace for hasTrace, _ in positions)
        reductionDateUtc = utcnow_string()
        self.add_qc(
            qcName="N FRAMES NO OBJECT",
            qcValue=sum(frameCount for hasTrace, frameCount in positions if not hasTrace),
            qcComment="Number of nod frames in positions with no object trace",
            reductionDateUtc=reductionDateUtc,
            qcUnit=None,
            toHeader=True,
        )
        self.add_qc(
            qcName="OBJECT DETECTED",
            qcValue=int(isObjectDetected),
            qcComment="1 if an object trace was found in at least one nod position, 0 if in none",
            reductionDateUtc=reductionDateUtc,
            qcUnit=None,
            toHeader=True,
        )
        if not isObjectDetected:
            self.log.warning(NO_TRACE_MESSAGE)
            raise NoObjectTraceError(NO_TRACE_MESSAGE)
