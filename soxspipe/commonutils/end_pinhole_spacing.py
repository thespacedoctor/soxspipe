"""Spacing test for the end-pinhole detections of multi-pinhole arc-line sets.

The pinholes of the multi-pinhole mask are evenly spaced along the slit. When an end pinhole is vignetted in an order,
its spot is missing or cut. The detection window of that pinhole then latches onto the neighbouring pinhole, or measures
a truncated spot whose centroid is pulled towards the slit centre. Either way the detection no longer sits one pinhole
spacing from its neighbour. Such detections lie several pixels off the dispersion model and inflate the residual
scatter so much that the sigma clip keeps them (DY-2713).

This module finds the vignetted ends and flags their off-spacing detections, set by set. An end detection is judged
only when its neighbour and the next pinhole are one spacing apart, so a noisy neighbour in a faint order cannot condemn
a good end pinhole. An end counts as vignetted only when most of its judged sets are off the spacing, so the odd
off-spacing detection at an unvignetted end, which the sigma clip handles, is left alone and normal solutions do not
change.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

if TYPE_CHECKING:
    # TYPING-ONLY IMPORTS. NUMPY IS IMPORTED INSIDE THE FUNCTIONS THAT USE IT, AS IN create_dispersion_map
    import numpy as np
    import numpy.typing as npt
    import pandas as pd

# AN END DETECTION IS OFF THE PATTERN WHEN ITS DISTANCE TO THE NEIGHBOURING DETECTION DIFFERS FROM THE PREDICTED SPACING
# BY MORE THAN THIS FRACTION OF IT. MEASURED ON VIS SSOL 20251023T101122 (DY-2713): THE 6 UNVIGNETTED ENDS SIT AT 0.89
# TO 1.06 SPACINGS. AT THE VIGNETTED TOP OF THE U ORDER, 16 OF 33 DETECTIONS LATCH ONTO THE NEIGHBOUR (0.00) AND THE
# REST SCATTER FROM 0.43 TO 1.83. THE PARTLY CUT TOP OF THE G ORDER RUNS DOWN TO 0.43
END_PINHOLE_SPACING_TOLERANCE = 0.25

# AN END IS VIGNETTED WHEN MORE THAN THIS FRACTION OF ITS JUDGED SETS ARE OFF THE SPACING. MEASURED OVER THE 2048 ORDER
# ENDS OF 256 VIS SSOL PRODUCTS ON /Volumes/SOXS (DY-2713): 99% OF THE ENDS HAVE 24% OR FEWER AND 2036 HAVE 39% OR
# FEWER. THE U-ORDER TOP END OF 9 ARCS OF 18 TO 27 OCTOBER 2025 HAS 58% TO 94%, AND 3 OTHER ENDS HAVE 58% TO 83%.
# HALF THE SETS SITS IN THE GAP BETWEEN 39% AND 58%
VIGNETTED_END_MIN_FRACTION = 0.5

# FEWEST JUDGED SETS AN END NEEDS BEFORE ITS FRACTION COUNTS. THE VIS ORDERS HOLD 30 TO 34 SETS
VIGNETTED_END_MIN_SETS = 10

# THE END, ITS NEIGHBOUR AND THE NEXT PINHOLE: THE FEWEST SLIT INDEXES THE TEST NEEDS
MIN_SLIT_INDEXES = 3

ORDER_SET_KEYS = ["order", "wavelength"]
PINHOLE_KEYS = [*ORDER_SET_KEYS, "slit_index"]


def flag_off_spacing_end_pinholes(
    lines: pd.DataFrame,
    axis: str = "x",
    tolerance: float = END_PINHOLE_SPACING_TOLERANCE,
    minFraction: float = VIGNETTED_END_MIN_FRACTION,
    minSets: int = VIGNETTED_END_MIN_SETS,
) -> npt.NDArray[np.bool_]:
    """*flag the detections at a vignetted end pinhole that do not sit one pinhole spacing from their neighbour*

    For each order the two end slit indexes are tested. In each set (one arc line, all its pinholes) the measured
    distance between the end detection and its neighbour's, divided by the predicted distance, should be 1. A set is
    judged when the same ratio for the neighbour and the next pinhole is within ``tolerance`` of 1, and it is off the
    spacing when the end ratio is not. When at least ``minSets`` sets are judged and more than ``minFraction`` of them
    are off, the end is vignetted and its off-spacing detections are flagged. Rows without a detection, and rows whose
    (order, wavelength, slit index) repeats, are never flagged.

    **Key Arguments:**

    - ``lines`` -- dataframe with ``order``, ``wavelength``, ``slit_index``, ``detector_<axis>_shifted`` and
      ``observed_<axis>`` columns, one row per predicted pinhole position
    - ``axis`` -- the detector axis along the slit. Default *x*
    - ``tolerance`` -- the largest allowed difference from one spacing, as a fraction of it. Default
      *END_PINHOLE_SPACING_TOLERANCE*
    - ``minFraction`` -- an end with more than this fraction of its judged sets off the spacing is vignetted. Default
      *VIGNETTED_END_MIN_FRACTION*
    - ``minSets`` -- the fewest judged sets an end needs to be tested. Default *VIGNETTED_END_MIN_SETS*

    **Return:**

    - ``flagged`` -- boolean array, parallel to the rows of ``lines``, *True* for each end detection off the spacing

    **Usage:**

    ```python
    from soxspipe.commonutils.end_pinhole_spacing import flag_off_spacing_end_pinholes
    flagged = flag_off_spacing_end_pinholes(orderPixelTable, axis="x")
    ```
    """
    import numpy as np

    if lines.empty:
        return np.zeros(0, dtype=bool)

    isDuplicate = lines.duplicated(PINHOLE_KEYS, keep=False).to_numpy()
    unique = lines.loc[~isDuplicate]
    predicted = unique.pivot(index=ORDER_SET_KEYS, columns="slit_index", values=f"detector_{axis}_shifted")
    observed = unique.pivot(index=ORDER_SET_KEYS, columns="slit_index", values=f"observed_{axis}")

    flaggedPinholes = []
    for _, orderPredicted in predicted.groupby(level="order", sort=True):
        orderObserved = observed.loc[orderPredicted.index]
        slitIndexes = sorted(orderPredicted.columns[orderPredicted.notna().any()])
        if len(slitIndexes) < MIN_SLIT_INDEXES:
            continue
        for end, neighbour, nextIndex in (slitIndexes[:MIN_SLIT_INDEXES], slitIndexes[::-1][:MIN_SLIT_INDEXES]):
            endRatio = _spacing_ratio(orderPredicted, orderObserved, end, neighbour)
            neighbourRatio = _spacing_ratio(orderPredicted, orderObserved, neighbour, nextIndex)
            # NAN RATIOS (A MISSING DETECTION) COMPARE FALSE BOTH WAYS, SO THEY ARE NEITHER JUDGED NOR FLAGGED
            isJudged = np.isfinite(endRatio) & (np.abs(neighbourRatio - 1.0) <= tolerance)
            isOff = isJudged & (np.abs(endRatio - 1.0) > tolerance)
            if isJudged.sum() < minSets or isOff.sum() <= minFraction * isJudged.sum():
                continue
            flaggedPinholes.extend((*setKey, end) for setKey in orderPredicted.index[isOff])

    isFlagged = lines.set_index(PINHOLE_KEYS).index.isin(flaggedPinholes)
    return isFlagged & ~isDuplicate


def _spacing_ratio(predicted: pd.DataFrame, observed: pd.DataFrame, first: int, second: int) -> npt.NDArray[np.float64]:
    """*return, per set, the measured distance between two pinholes in units of their predicted distance*

    **Key Arguments:**

    - ``predicted`` -- predicted positions, one row per set and one column per slit index
    - ``observed`` -- measured positions, in the same layout
    - ``first`` -- the slit index of one pinhole
    - ``second`` -- the slit index of the other

    **Return:**

    - ``ratio`` -- NaN where either detection is missing or the predicted distance is zero
    """
    import numpy as np

    predictedDistance = np.abs(predicted[first] - predicted[second]).to_numpy(dtype=float)
    observedDistance = np.abs(observed[first] - observed[second]).to_numpy(dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(predictedDistance > 0, observedDistance / predictedDistance, np.nan)
