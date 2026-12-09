#!/usr/bin/env python
"""
*The bits of the ``QUAL`` image of a master calibration and the ``QUAL`` column or image of a SOXS spectrum*

``QUAL`` is 0 for a good pixel or bin. Each bit gives one reason it is bad or dubious, and bits add up when there is
more than one reason. The bit values rise along the reduction cascade (DY-1322): the lowest bits are the reasons set
first, in frame preparation and the master calibrations, and the highest are set last, in the order merge and the
stack of spectra.

1. ``QUAL_BAD_PIXEL_MAP`` (1): the detector bad-pixel map, read when each raw frame is prepared
2. ``QUAL_HOT_PIXEL`` (2) and ``QUAL_COLD_PIXEL`` (4): clipped above, or at and below, the frame centre in the master
   bias, dark or flat stack
3. ``QUAL_LOW_SENSITIVITY`` (8) and ``QUAL_ORDER_EDGE`` (16): the master flat masking
4. ``QUAL_MASKED_PIXEL`` (32), ``QUAL_CLIP_REJECTED`` (64) and ``QUAL_SLIT_EDGE`` (128): set on each slice by the
   extraction, in that order
5. ``QUAL_NO_DATA`` (256): set by the order merge on each bin that has no pixel left. A bin with it holds flux 0 and
   error 0: nothing that weights by the inverse variance may read it
6. ``QUAL_STACK_REJECTED`` (512): set on the merged grid, where a stack of spectra has a row that cannot contribute,
   or where the frame stack clip removed more than half of the frames of a 2D cell

The modes do not stack at the same step. Stare clips its frames into one stack before the extraction. Nod and offset
clip the frames of each pair before the extraction, then stack the merged spectra of the pairs after the order merge.
``QUAL_STACK_REJECTED`` has the highest value in every mode, because in every mode and product the bit is written last:
the 2D spectrum takes it from the stack counts only when it is merged to the log-wavelength grid, and the 1D stack of
spectra is the last step of nod and offset.

The master bias, dark and flat write their ``QUAL`` image as int32 reason bits 1 to 16. They are information only:
every reader treats a pixel with any non-zero ``QUAL`` as bad (``bad_pixels``), so an older product with a boolean
``QUAL`` reads the same. The ``QUAL_MASKED_PIXEL`` bit of a spectrum still lumps all of them.

Products written before DY-1322 use the old values: 1 no data, 2 masked pixel, 4 slit edge, 8 stack rejected,
16 clip rejected.

Author
: David Young

Date Created
: November 29, 2026
"""

from __future__ import annotations

from typing import Any

QUAL_COLUMN = "QUAL"
# THE COLUMN OF THE EXTRACTION TABLE THAT HOLDS THE BITS OF EACH SLICE
SLICE_QUAL_COLUMN = "qual"

# THE BITS IN CASCADE ORDER. ALWAYS USE THESE NAMES, NEVER THE VALUES
# THE DETECTOR BAD-PIXEL MAP FLAGS THE PIXEL (FRAME PREPARATION)
QUAL_BAD_PIXEL_MAP = 1
# A MASTER BIAS OR DARK CLIP MASKED THE PIXEL WITH A VALUE ABOVE THE CENTRE OF THE FRAME
QUAL_HOT_PIXEL = 2
# A MASTER CLIP MASKED THE PIXEL WITH A VALUE AT OR BELOW THE CENTRE OF THE FRAME, OR WITH NO FINITE VALUE
QUAL_COLD_PIXEL = 4
# THE MASTER FLAT CLIPPED THE PIXEL AS LOW SENSITIVITY
QUAL_LOW_SENSITIVITY = 8
# THE MASTER FLAT MASKED THE PIXEL AS A PARTLY ILLUMINATED ORDER-EDGE PIXEL
QUAL_ORDER_EDGE = 16
# AT LEAST ONE CONTRIBUTING PIXEL WAS MASKED (BAD PIXEL OR COSMIC RAY OF THE DETECTOR MASK)
QUAL_MASKED_PIXEL = 32
# AT LEAST ONE CONTRIBUTING PIXEL WAS REJECTED BY THE RESIDUAL CLIP OF THE OPTIMAL EXTRACTION (HORNE 1986 STEP 8)
QUAL_CLIP_REJECTED = 64
# THE OBJECT IS CUT OFF BY THE SLIT EDGE IN THE SLICE
QUAL_SLIT_EDGE = 128
# EVERY INPUT PIXEL OF THE BIN IS GONE: NO PIXEL OVERLAPS IT, OR THE VARIANCE CLIP LEFT EVERY ONE OUT
QUAL_NO_DATA = 256
# A STACK REJECTED AT LEAST ONE FRAME IN THE BIN
QUAL_STACK_REJECTED = 512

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
