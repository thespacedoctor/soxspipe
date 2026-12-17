"""
*drop the NIR arc lines with a saturated core before their positions are measured for the fit (DY-2722)*

The SOXS NIR up-the-ramp fit compresses a pixel above about 45000 ADU and returns a wrong value near 0 (a "hole") in a
strongly saturated core, so a saturated arc line has a poor centroid. Most such lines were removed later by the sigma
clip of the dispersion solution, which wastes them and raises the clipped fraction.

`create_dispersion_map` measures the lines in three passes. The first two find how far the static line list is from the
frame, which can be several pixels. The lines are therefore tested just before the third pass, at their shift-corrected
predicted positions. The fit uses only what the third pass measures.

:Author:
    David Young & Marco Landoni

:Date Created:
    December 17, 2026
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    import numpy.typing as npt
    import pandas as pd

# A LINE IS SATURATED WHEN A SATURATED PIXEL LIES WITHIN THIS MANY PIXELS OF ITS PREDICTED POSITION, IN X AND IN Y
SATURATED_LINE_HALF_WIDTH = 2
# THE NUMBER OF SATURATED PINHOLES DROPPED FROM THE SAME ARC LINE AND ORDER, CARRIED BY THE PINHOLES LEFT
SATURATED_PINHOLES_COLUMN = "saturated_pinholes"
SATURATED_LINES_QC = "N LINES SATURATED"
SATURATED_LINES_QC_COMMENT = "Arc lines dropped before detection: saturated core"
# THE COLUMNS THAT NAME ONE ARC LINE IN ONE ORDER
SET_COLUMNS = ["wavelength", "order"]


class AllArcLinesSaturatedError(ArithmeticError):
    """*every arc line of the frame is saturated, so none is left to fit*

    **Key Arguments:**

    - ``message`` -- the failure message
    - ``qc`` -- the QC table of the dispersion mapper, with the ``N LINES SATURATED`` row. The recipe reports it,
      because the mapper returns nothing when it raises
    """

    def __init__(self, message: str, qc: pd.DataFrame) -> None:
        super().__init__(message)
        self.qc = qc

    def __reduce__(self) -> tuple[type[AllArcLinesSaturatedError], tuple[str, pd.DataFrame]]:
        # THE DEFAULT PASSES ONLY THE MESSAGE TO __init__, SO THE ERROR COULD NOT LEAVE A WORKER PROCESS
        return type(self), (self.args[0], self.qc)


def flag_saturated_lines(saturatedMask: np.ndarray, xPositions: npt.ArrayLike, yPositions: npt.ArrayLike) -> np.ndarray:
    """*flag the positions with a saturated pixel within ``SATURATED_LINE_HALF_WIDTH`` pixels in x and y*

    **Key Arguments:**

    - ``saturatedMask`` -- boolean image of the saturated pixels and holes, from `saturated_pixel_mask`
    - ``xPositions`` -- the detector x position (column, 0-based) of each line
    - ``yPositions`` -- the detector y position (row, 0-based) of each line

    **Return:**

    - ``isSaturated`` -- one boolean per line. A missing position, or one off the frame, is not saturated
    """
    from scipy import ndimage

    boxSize = 2 * SATURATED_LINE_HALF_WIDTH + 1
    isNearSaturation = ndimage.binary_dilation(saturatedMask, structure=np.ones((boxSize, boxSize), dtype=bool))

    cols = np.round(np.asarray(xPositions, dtype=float))
    rows = np.round(np.asarray(yPositions, dtype=float))
    height, width = isNearSaturation.shape
    # A NaN COMPARES FALSE, SO A MISSING POSITION IS NEVER ON THE FRAME
    isOnFrame = (cols >= 0) & (cols < width) & (rows >= 0) & (rows < height)
    isSaturated = np.zeros(cols.shape, dtype=bool)
    isSaturated[isOnFrame] = isNearSaturation[rows[isOnFrame].astype(int), cols[isOnFrame].astype(int)]
    return isSaturated


def drop_saturated_lines(lines: pd.DataFrame, saturatedMask: np.ndarray) -> tuple[pd.DataFrame, int]:
    """*return the line table without the lines whose core is saturated, and the number dropped*

    **Key Arguments:**

    - ``lines`` -- the line table, one row per predicted pinhole position, with the shift-corrected positions
    - ``saturatedMask`` -- boolean image of the saturated pixels and holes

    **Return:**

    - ``kept`` -- a new table of the unsaturated lines. ``SATURATED_PINHOLES_COLUMN`` gives the number of pinholes
      dropped from the same arc line and order
    - ``droppedCount`` -- the number of lines dropped
    """
    isSaturated = flag_saturated_lines(saturatedMask, lines["detector_x_shifted"], lines["detector_y_shifted"])
    flagged = lines.assign(**{SATURATED_PINHOLES_COLUMN: isSaturated.astype(int)})
    flagged[SATURATED_PINHOLES_COLUMN] = flagged.groupby(SET_COLUMNS)[SATURATED_PINHOLES_COLUMN].transform("sum")
    return flagged.loc[~isSaturated].reset_index(drop=True), int(np.count_nonzero(isSaturated))


def sets_below_pinhole_minimum(lines: pd.DataFrame, pinholeCount: int, minimumCount: int) -> pd.DataFrame:
    """*the multi-pinhole sets with too few usable pinholes: the undetected and the saturated ones are both lost*

    **Key Arguments:**

    - ``lines`` -- the line table after detection. ``observed_x`` is NaN for an undetected line
    - ``pinholeCount`` -- the number of pinholes in a full set
    - ``minimumCount`` -- the fewest usable pinholes a set needs

    **Return:**

    - ``sets`` -- the ``wavelength`` and ``order`` of each set to drop
    """
    lost = lines[SET_COLUMNS].assign(lostCount=lines["observed_x"].isnull().astype(int))
    lostCounts = lost.groupby(SET_COLUMNS)["lostCount"].sum()
    if SATURATED_PINHOLES_COLUMN in lines.columns:
        lostCounts = lostCounts + lines.groupby(SET_COLUMNS)[SATURATED_PINHOLES_COLUMN].max()
    isShort = lostCounts > pinholeCount - minimumCount
    return lostCounts.index[isShort].to_frame(index=False)
