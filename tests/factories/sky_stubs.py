"""Stubs for the collaborators of ``subtract_sky`` that read static calibration files."""

from __future__ import annotations

from typing import Any

import numpy as np


def no_order_windows(**_: Any) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """A ``read_spectral_format`` that lists no order, so ``subtract_sky`` keeps every map pixel (DY-2661).

    Synthetic dispersion maps give their orders made-up wavelengths, which the shipped spectral format tables
    would put outside the orders' WLMIN-WLMAX windows.
    """
    return np.array([], dtype=int), np.array([], dtype=float), np.array([], dtype=float)
