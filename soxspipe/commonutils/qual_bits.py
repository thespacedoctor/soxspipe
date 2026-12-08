#!/usr/bin/env python
"""
*The bits of the ``QUAL`` column of a SOXS merged spectrum*

``QUAL`` is 0 for a good bin. Each bit gives one reason a bin is bad or dubious, and bits add up when a bin has more
than one reason. The extraction sets ``QUAL_MASKED_PIXEL``, ``QUAL_CLIP_REJECTED`` and ``QUAL_SLIT_EDGE`` on each
slice, and the order merge sets ``QUAL_NO_DATA`` on each bin that has no pixel left. A stack sets
``QUAL_STACK_REJECTED`` on each bin where a stacked spectrum has a row but cannot contribute. A bin with
``QUAL_NO_DATA`` holds flux 0 and error 0: nothing that weights by the inverse variance may read it.

Author
: David Young

Date Created
: November 29, 2026
"""

from __future__ import annotations

from typing import Any

QUAL_COLUMN = "QUAL"
# EVERY INPUT PIXEL OF THE BIN IS GONE: NO PIXEL OVERLAPS IT, OR THE VARIANCE CLIP LEFT EVERY ONE OUT
QUAL_NO_DATA = 1
# AT LEAST ONE CONTRIBUTING PIXEL WAS MASKED (BAD PIXEL OR COSMIC RAY OF THE DETECTOR MASK)
QUAL_MASKED_PIXEL = 2
# THE OBJECT IS CUT OFF BY THE SLIT EDGE IN THE SLICE
QUAL_SLIT_EDGE = 4
# A STACK REJECTED AT LEAST ONE FRAME IN THE BIN
QUAL_STACK_REJECTED = 8
# AT LEAST ONE CONTRIBUTING PIXEL WAS REJECTED BY THE RESIDUAL CLIP OF THE OPTIMAL EXTRACTION (HORNE 1986 STEP 8)
QUAL_CLIP_REJECTED = 16
# THE COLUMN OF THE EXTRACTION TABLE THAT HOLDS THE BITS OF EACH SLICE
SLICE_QUAL_COLUMN = "qual"


def no_data_mask(spectrum: Any) -> Any:
    """*flag the bins of a merged spectrum that have no data*

    **Key Arguments:**

    - ``spectrum`` -- a merged spectrum (data frame or table). One with no ``QUAL`` column has no flagged bin

    **Return:**

    - ``isNoData`` -- boolean array, *True* where ``QUAL`` has the ``QUAL_NO_DATA`` bit
    """
    import numpy as np

    if QUAL_COLUMN not in spectrum.columns:
        return np.zeros(len(spectrum), dtype=bool)
    return (np.asarray(spectrum[QUAL_COLUMN], dtype=np.int64) & QUAL_NO_DATA).astype(bool)
