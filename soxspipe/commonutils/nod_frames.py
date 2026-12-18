"""*the A and B frames of a nodding SOF: the split, the balance check and the per-order rule*

The nod recipe and the stare recipe, when it reduces the frames of a nodding SOF (DY-2194), share these functions.
"""

from __future__ import annotations

import math
import statistics
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils.instrument_identifier import SOXS_INSTRUMENT
from soxspipe.commonutils.sequence_airmass import EXPOSURE_TIME_TOLERANCE_SECONDS, labelled_exposure_times

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping, Sequence

# THE REDUCTION MODES OF A NODDING SOF. NOD MODE SUBTRACTS A-B PAIRS; STARE MODE STACKS THE A AND B FRAMES APART
NOD_MODE = "nod"
STARE_MODE = "stare"
AB_MODES = (NOD_MODE, STARE_MODE)

# HOW THE USER REDUCES A NODDING SOF IN STARE MODE, FOR THE MESSAGES ABOUT FRAMES THAT NOD MODE CANNOT PAIR (DY-2702)
STARE_MODE_HINT = "stare mode (the `--stare` option, or `reduce-as-stare: True` in the settings file)"


def split_ab_frames(allObjectFrames, allFilenames, kw):
    """*split the science frames into A and B frames by the sign of their cumulative nodding offset*

    A frame with a positive offset is an A frame. Every other frame, a zero offset included, is a B frame.

    **Key Arguments:**

    - ``allObjectFrames`` -- the science frames
    - ``allFilenames`` -- the science frames' file names, in the same order
    - ``kw`` -- the keyword lookup

    **Return:**

    - ``allFrameA``, ``allFrameB``, ``allFrameAOffsets``, ``allFrameBOffsets``, ``allFrameANames``,
      ``allFrameBNames`` -- the A and B frames, their offsets and their file names
    """
    allFrameA, allFrameB = [], []
    allFrameAOffsets, allFrameBOffsets = [], []
    allFrameANames, allFrameBNames = [], []

    # CUMOFF Y IS THE OFFSET IN THE Y DIRECTION OF THE NODDING SEQUENCE. POSITIVE A, NEGATIVE B
    for frame, filename in zip(allObjectFrames, allFilenames, strict=False):
        offset = frame.header[kw("NOD_CUMULATIVE_OFFSETY")]
        if offset > 0:
            allFrameAOffsets.append(offset)
            allFrameA.append(frame)
            allFrameANames.append(filename)
        else:
            allFrameBOffsets.append(offset)
            allFrameB.append(frame)
            allFrameBNames.append(filename)

    return (
        allFrameA,
        allFrameB,
        allFrameAOffsets,
        allFrameBOffsets,
        allFrameANames,
        allFrameBNames,
    )


def commanded_throw(allFrameA, allFrameB, kw):
    """*the distance along the slit that the telescope was commanded to move between the two nod positions*

    It is read from the earliest A frame and the earliest B frame. These are the reference frames of the slit
    alignment, so the object in each stack sits at their position, also when the offsets are jittered.

    **Key Arguments:**

    - ``allFrameA`` -- the A frames
    - ``allFrameB`` -- the B frames
    - ``kw`` -- the keyword lookup

    **Return:**

    - ``throwArcsec`` -- the throw in arcsec, without a sign, or *None* when the headers do not give it
    """
    offsets = []
    try:
        for frames in (allFrameA, allFrameB):
            mjds = [float(frame.header[kw("MJDOBS")]) for frame in frames]
            if not all(math.isfinite(mjd) for mjd in mjds):
                return None
            offsets.append(float(frames[mjds.index(min(mjds))].header[kw("NOD_CUMULATIVE_OFFSETY")]))
    except (LookupError, TypeError, ValueError):
        return None
    offsetA, offsetB = offsets
    throwArcsec = abs(offsetA - offsetB)
    return throwArcsec if math.isfinite(throwArcsec) else None


def expected_slit_position(
    frames: Sequence[Any], kw: Callable[[str], str], alignmentShifts: Sequence[Mapping[int, float]] = ()
) -> float:
    """*the slit position at which the nod offset of the headers puts the object in the stack of some frames*

    The slit coordinate runs against the cumulative offset, and its zero is the slit centre. On 180 bright SOXS nods
    (148 VIS, 32 NIR) the object sits at minus the offset in both arms, with a scatter of about 0.6 arcsec. One
    X-Shooter VIS nod agrees (DY-2746). An aligned frame is moved down the slit by its shift, so the object moves with
    it. The position is the mean over the frames, because jittered frames that were not aligned hold the object at
    different places.

    **Key Arguments:**

    - ``frames`` -- the frames of one nod position
    - ``kw`` -- the keyword lookup
    - ``alignmentShifts`` -- for each frame, the ``{order: shift in arcsec}`` the slit alignment moved it by. The median
      over the orders counts. Default *()*, for frames that were not aligned

    **Return:**

    - ``slitPosition`` -- the expected slit position of the object, in arcsec

    **Usage:**

    ```python
    from soxspipe.commonutils.nod_frames import expected_slit_position
    slitPosition = expected_slit_position(allFrameA, kw)
    ```
    """
    shifts = [statistics.median(orderShifts.values()) if orderShifts else 0.0 for orderShifts in alignmentShifts]
    positions = [
        -float(frame.header[kw("NOD_CUMULATIVE_OFFSETY")]) - shift
        for frame, shift in zip(frames, shifts or [0.0] * len(frames), strict=True)
    ]
    return sum(positions) / len(positions)


def check_ab_balance(log, allFrameAOffsets, allFrameBOffsets, mode=NOD_MODE):
    """*refuse an unbalanced (nod mode) or empty-position set of nodding frames and announce the frames to process*

    Nod mode subtracts A-B pairs, so it needs as many A frames as B frames. Stare mode stacks the A and B frames
    apart, so it accepts different numbers, with a warning, as long as each position has at least one frame.

    **Key Arguments:**

    - ``log`` -- logger
    - ``allFrameAOffsets`` -- the cumulative offsets of the A frames
    - ``allFrameBOffsets`` -- the cumulative offsets of the B frames
    - ``mode`` -- ``"nod"`` or ``"stare"``, the mode that reduces the frames. Default ``"nod"``

    **Return:**

    - ``uniqueOffsets`` -- the distinct A-frame offsets

    **Raises:**

    - ``ValueError`` -- when ``mode`` is not ``"nod"`` or ``"stare"``
    - ``Exception`` -- when the numbers of A and B frames differ in nod mode, a position has no frame in stare mode,
      or there is no A frame
    """
    if mode not in AB_MODES:
        raise ValueError(f"Unknown nodding reduction mode {mode!r}. Use one of {AB_MODES}.")

    uniqueOffsets = list(set(allFrameAOffsets))
    countA, countB = len(allFrameAOffsets), len(allFrameBOffsets)

    if countA != countB:
        counts = f"Found {countA} A frames and {countB} B frames."
        if mode == STARE_MODE and countA > 0 and countB > 0:
            log.warning(f"{counts} Stare mode stacks the A and B frames apart, so it reduces them anyway.")
        else:
            error = f"{counts} The number of A and B frames must be the same for nodding reductions."
            log.error(error)
            raise Exception(error)

    if len(uniqueOffsets) == 0:
        error = (
            "Did not find frames with a positive offset. "
            "Please check the `NOD_CUMULATIVE_OFFSETY` header keyword in the providing nodding frames."
        )
        log.error(error)
        raise Exception(error)

    s = "S" if len(uniqueOffsets) > 1 else ""
    # UNEQUAL NUMBERS (STARE MODE ONLY) MAKE NO A-B CYCLES, SO THE FRAMES OF EACH POSITION ARE COUNTED INSTEAD
    frameCount = f"{countA} AB NODDING CYCLES" if countA == countB else f"{countA} A FRAMES AND {countB} B FRAMES"
    log.print(f"# PROCESSING {frameCount} WITH {len(uniqueOffsets)} UNIQUE PAIR{s} OF OFFSET LOCATIONS")

    return uniqueOffsets


def check_ab_exposure_times(log, allFrameA, allFrameB, kw):
    """*refuse a nod-mode set with frames at one position only, or with frames of different exposure times*

    The data organiser puts the frames of a template in one SOF for each exposure time. If the A and B frames have
    different exposure times, each SOF holds one position only, and nod mode has nothing to subtract (DY-2702). A
    frame with no readable exposure time is not compared. A set with no frames is left to `check_ab_balance`.

    **Key Arguments:**

    - ``log`` -- logger
    - ``allFrameA`` -- the A frames
    - ``allFrameB`` -- the B frames
    - ``kw`` -- the keyword lookup

    **Raises:**

    - ``ValueError`` -- when only one position has frames, or the exposure times of the frames differ
    """
    if not allFrameA and not allFrameB:
        return

    labelledA, labelledB = (
        labelled_exposure_times([frame.header for frame in frames], kw) for frames in (allFrameA, allFrameB)
    )
    found = "; ".join(
        f"{position} frames: " + ", ".join(f"{label} ({_exposure_time_text(exptime)})" for label, exptime in labelled)
        for position, labelled in (("A", labelledA), ("B", labelledB))
        if labelled
    )
    exptimes = [exptime for _, exptime in (*labelledA, *labelledB) if exptime is not None]

    if not allFrameA or not allFrameB:
        held, missing = ("A", "B") if allFrameA else ("B", "A")
        error = (
            f"Nod mode subtracts pairs of A and B frames, but this SOF has {held} frames and no {missing} frames "
            f"({found}). A and B frames with different exposure times go to separate SOFs. "
            f"Reduce the frames in {STARE_MODE_HINT}."
        )
        if len(labelledA) + len(labelledB) > 1:
            # THE STACKED STARE PASS ALSO NEEDS BOTH POSITIONS, AND A STANDARD ALWAYS RUNS IT, EVEN WITH `--no-stack`
            error += (
                " Stare mode stacks a nodding SOF only when it has both positions, so for a science SOF of more than "
                "one frame also use `--no-stack`, which reduces each frame on its own."
            )
    elif exptimes and max(exptimes) - min(exptimes) > EXPOSURE_TIME_TOLERANCE_SECONDS:
        error = (
            "Nod mode subtracts pairs of A and B frames, so they must all have the same exposure time, but they "
            f"differ ({found}). Put the frames of each exposure time in their own SOF, and reduce each SOF in "
            f"{STARE_MODE_HINT}."
        )
    else:
        return

    log.error(error)
    raise ValueError(error)


def _exposure_time_text(exptime):
    """*an exposure time for a message, such as ``1886 s``*"""
    return "unknown exposure time" if exptime is None else f"{exptime:.10g} s"


def aligns_each_order(instrument, arm):
    """*decide whether each order of a frame gets its own slit shift*

    Only SOXS VIS does. SOXS NIR and every X-Shooter arm get one shift per frame.

    **Key Arguments:**

    - ``instrument`` -- the instrument identifier
    - ``arm`` -- the arm name

    **Return:**

    - ``isPerOrder`` -- True for SOXS VIS
    """
    return instrument == SOXS_INSTRUMENT and arm.upper() == "VIS"
