#!/usr/bin/env python
"""
*The bits of the ``QUAL`` column of a SOXS merged spectrum, and of the ``QUAL`` image of a master calibration*

``QUAL`` is 0 for a good bin. Each bit gives one reason a bin is bad or dubious, and bits add up when a bin has more
than one reason. The extraction sets ``QUAL_MASKED_PIXEL``, ``QUAL_CLIP_REJECTED`` and ``QUAL_SLIT_EDGE`` on each
slice, and the order merge sets ``QUAL_NO_DATA`` on each bin that has no pixel left. A stack sets
``QUAL_STACK_REJECTED`` on each bin where a stacked spectrum has a row but cannot contribute. A bin with
``QUAL_NO_DATA`` holds flux 0 and error 0: nothing that weights by the inverse variance may read it.

The master bias, dark and flat write their ``QUAL`` image as int32 image-mask reason bits (DY-1322), from 32 up:
``QUAL_BAD_PIXEL_MAP``, ``QUAL_HOT_PIXEL``, ``QUAL_COLD_PIXEL``, ``QUAL_LOW_SENSITIVITY`` and ``QUAL_ORDER_EDGE``.
They are information only: every reader treats a pixel with any non-zero ``QUAL`` as bad (``bad_pixels``), so an older
product with a boolean ``QUAL`` reads the same. The Phase 3 ``QUAL_MASKED_PIXEL`` bit still lumps all of them.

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

# IMAGE-MASK REASON BITS OF A MASTER CALIBRATION QUAL IMAGE (DY-1322). THEY START ABOVE THE SPECTRUM BITS
# THE DETECTOR BAD-PIXEL MAP FLAGS THE PIXEL
QUAL_BAD_PIXEL_MAP = 32
# A CLIP MASKED THE PIXEL WITH A VALUE ABOVE THE CENTRE OF THE FRAME
QUAL_HOT_PIXEL = 64
# A CLIP MASKED THE PIXEL WITH A VALUE AT OR BELOW THE CENTRE OF THE FRAME, OR WITH NO FINITE VALUE
QUAL_COLD_PIXEL = 128
# THE MASTER FLAT CLIPPED THE PIXEL AS LOW SENSITIVITY
QUAL_LOW_SENSITIVITY = 256
# THE MASTER FLAT MASKED THE PIXEL AS A PARTLY ILLUMINATED ORDER-EDGE PIXEL
QUAL_ORDER_EDGE = 512
# EVERY IMAGE-MASK REASON BIT
IMAGE_REASON_BITS = QUAL_BAD_PIXEL_MAP | QUAL_HOT_PIXEL | QUAL_COLD_PIXEL | QUAL_LOW_SENSITIVITY | QUAL_ORDER_EDGE


def bad_pixels(mask: Any) -> Any:
    """*the bad pixels of a ``QUAL`` image or a frame mask: every pixel with a non-zero value*

    **Key Arguments:**

    - ``mask`` -- a boolean mask, an integer ``QUAL`` image, or *None*

    **Return:**

    - ``isBad`` -- boolean array, *True* where the value is not 0. A frame with no mask (*None*) has no bad pixel: the
      result is a scalar *False*, which broadcasts against any image
    """
    import numpy as np

    if mask is None:
        return np.False_
    return np.asarray(mask) != 0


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
