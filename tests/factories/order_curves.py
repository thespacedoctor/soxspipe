"""Synthetic NIR-like extraction tables for the order-curve tests (DY-2717)."""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
import pandas as pd

# THE WAVELENGTH STEP OF THE SYNTHETIC PIXELS (NM)
PIXEL_SCALE_NM = 0.05
# THE FLAT-FIELDED COUNTS PER PIXEL OF A LEVEL OF 1.0
UNIT_COUNTS = 1e5


def order_24_tilt(wavelength: np.ndarray) -> np.ndarray:
    """*the flat-fielded level of order 24: 1.0 up to 810 nm, then falling linearly to 0.6 at 840 nm*

    **Key Arguments:**

    - ``wavelength`` -- the wavelengths (nm)

    **Return:**

    - ``level`` -- the level at each wavelength
    """
    return np.where(wavelength < 810.0, 1.0, 1.0 - 0.4 * (wavelength - 810.0) / 30.0)


def synthetic_order(
    order: int,
    low: float,
    high: float,
    level: Callable[[np.ndarray], np.ndarray] | float = 1.0,
    variance: float = 1.0,
) -> pd.DataFrame:
    """*the extraction rows of one order, one per pixel, with counts per pixel of UNIT_COUNTS times the level*

    **Key Arguments:**

    - ``order`` -- the order number
    - ``low``, ``high`` -- the wavelength range (nm)
    - ``level`` -- the level, or a function of wavelength that gives it. Default 1.0
    - ``variance`` -- the variance of every pixel. Default 1.0

    **Return:**

    - ``rows`` -- the extraction table of the order
    """
    wavelength = np.arange(low, high, PIXEL_SCALE_NM)
    values = level(wavelength) if callable(level) else np.full(wavelength.size, level)
    flux = UNIT_COUNTS * values
    return pd.DataFrame(
        {
            "order": order,
            "wavelengthMean": wavelength,
            "pixelScaleNm": PIXEL_SCALE_NM,
            "extractedFluxOptimal": flux,
            "extractedFluxBoxcar": flux,
            "extractedFluxBoxcarRobust": flux,
            "varianceSpectrum": variance,
        }
    )


def nir_like_orders(level24: Callable[[np.ndarray], np.ndarray] = order_24_tilt) -> pd.DataFrame:
    """*orders 23 (red, 810.3-890 nm) and 24 (blue, 770-840.6 nm), order 24 at ``level24``*

    **Key Arguments:**

    - ``level24`` -- the level of order 24 as a function of wavelength. Default ``order_24_tilt``

    **Return:**

    - ``orders`` -- the extraction table of both orders
    """
    return pd.concat([synthetic_order(23, 810.3, 890.0), synthetic_order(24, 770.0, 840.6, level24)], ignore_index=True)
