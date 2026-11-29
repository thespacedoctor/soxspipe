#!/usr/bin/env python
"""
*The subtracted sky summed over the extraction aperture, in counts, which flux calibration turns into BGFLUX*

``SKY_COUNTS`` of a merged spectrum is the sky model averaged across the extraction aperture, in electrons per pixel.
The sky under the object is that mean times the width of the aperture in pixels, which is the sky summed over the same
pixels as the extraction. It uses no Horne weights. The extraction records the width as the
``EXTRACT APERTURE WIDTH`` QC when it subtracts a sky model, and the flux calibration reads it back from the QC table
of the recipe. A spectrum with no sky column, or an extraction that recorded no width, has no background.

Author
: David Young

Date Created
: November 29, 2026
"""

from __future__ import annotations

import math
from typing import Any

APERTURE_WIDTH_QC_NAME = "EXTRACT APERTURE WIDTH"


def aperture_width_px(qcTable: Any) -> float | None:
    """*the width in pixels of the extraction aperture that the extraction recorded in the QC table*

    **Key Arguments:**

    - ``qcTable`` -- the QC table of the recipe, or *None*

    **Return:**

    - ``width`` -- the value of the last ``EXTRACT APERTURE WIDTH`` row. *None* when the table has no such row or the
      value is not a finite number above 0
    """
    import pandas as pd

    if not isinstance(qcTable, pd.DataFrame) or not {"qc_name", "qc_value"} <= set(qcTable.columns):
        return None
    rows = qcTable.loc[qcTable["qc_name"] == APERTURE_WIDTH_QC_NAME, "qc_value"]
    if rows.empty:
        return None
    width = pd.to_numeric(rows.iloc[-1:], errors="coerce").iloc[0]
    return float(width) if math.isfinite(width) and width > 0 else None


def background_counts(spectrum: Any, qcTable: Any) -> Any:
    """*the subtracted sky summed over the extraction aperture at each wavelength, in electrons*

    **Key Arguments:**

    - ``spectrum`` -- a merged spectrum (data frame or table). A stare spectrum has ``SKY_COUNTS``
    - ``qcTable`` -- the QC table of the recipe, which holds the ``EXTRACT APERTURE WIDTH`` row

    **Return:**

    - ``counts`` -- ``SKY_COUNTS`` times the aperture width, in float64. *None* when the spectrum has no
      ``SKY_COUNTS`` column or the extraction recorded no aperture width, as in a nod or offset spectrum
    """
    import numpy as np

    width = aperture_width_px(qcTable)
    if "SKY_COUNTS" not in spectrum.columns or width is None:
        return None
    return np.asarray(spectrum["SKY_COUNTS"], dtype=np.float64) * width
