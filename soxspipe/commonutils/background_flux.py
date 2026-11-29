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
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import numpy as np
    import pandas as pd
    from astropy.table import Table

APERTURE_WIDTH_QC_NAME = "EXTRACT APERTURE WIDTH"


def aperture_width_px(qcTable: pd.DataFrame | bool | None) -> float | None:
    """*the width in pixels of the extraction aperture that the extraction recorded in the QC table*

    **Key Arguments:**

    - ``qcTable`` -- the QC table of the recipe. Anything that is not a data frame (*None*, or the *False* of a recipe
      with no QC table) has no width

    **Return:**

    - ``width`` -- the value of the ``EXTRACT APERTURE WIDTH`` rows, which must all agree. *None* when the table has no
      such row or the value is not a finite number above 0

    **Raises:**

    - ``ValueError`` -- if the rows hold different finite widths, such as two extractions with different apertures

    **Usage:**

        width = aperture_width_px(self.qc)
    """
    import pandas as pd

    if not isinstance(qcTable, pd.DataFrame) or not {"qc_name", "qc_value"} <= set(qcTable.columns):
        return None
    rows = qcTable.loc[qcTable["qc_name"] == APERTURE_WIDTH_QC_NAME, "qc_value"]
    widths = pd.to_numeric(rows, errors="coerce")
    finiteWidths = sorted({float(width) for width in widths if math.isfinite(width)})
    if len(finiteWidths) > 1:
        raise ValueError(
            f"The QC table holds {len(finiteWidths)} different {APERTURE_WIDTH_QC_NAME} values "
            f"({', '.join(f'{width:g}' for width in finiteWidths)} px), so the sky cannot be summed over one aperture."
        )
    if not finiteWidths or finiteWidths[0] <= 0:
        return None
    return finiteWidths[0]


def background_counts(spectrum: pd.DataFrame | Table, qcTable: pd.DataFrame | bool | None) -> np.ndarray | None:
    """*the subtracted sky summed over the extraction aperture at each wavelength, in electrons*

    The width of the aperture is read from the QC table that ``horne_extraction`` wrote, so the recipe must pass on the
    same ``qc`` object that the extraction returned to the flux calibration. A table from another run, or one without
    the extraction's rows, gives no background.

    **Key Arguments:**

    - ``spectrum`` -- a merged spectrum (data frame or table). A stare spectrum has ``SKY_COUNTS``
    - ``qcTable`` -- the QC table of the recipe, which holds the ``EXTRACT APERTURE WIDTH`` row

    **Return:**

    - ``counts`` -- ``SKY_COUNTS`` times the aperture width, in float64. *None* when the spectrum has no
      ``SKY_COUNTS`` column or the extraction recorded no aperture width, as in a nod or offset spectrum

    **Usage:**

        counts = background_counts(mergedSpectrum, self.qc)
    """
    import numpy as np

    width = aperture_width_px(qcTable)
    if "SKY_COUNTS" not in spectrum.columns or width is None:
        return None
    return np.asarray(spectrum["SKY_COUNTS"], dtype=np.float64) * width
