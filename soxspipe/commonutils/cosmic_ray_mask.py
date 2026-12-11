#!/usr/bin/env python
"""
*Build the cosmic-ray mask QC product from the pixels L.A.Cosmic flagged in each raw frame*

L.A.Cosmic ORs its hits into the bad-pixel mask of the frame. This module keeps the hits on their own, so a
recipe can write them as one multi-extension FITS file per set of files (SOF).

This module imports nothing from soxspipe, so any module can import it without creating an import cycle.

Author
: David Young

Date Created
: October 22, 2026
"""

import numpy as np
from astropy.io import fits


def grow_cosmic_ray_hits(maskBefore, maskAfter, growPixels):
    """*grow the pixels cosmic-ray cleaning newly flagged into their neighbours, and return the frame mask*

    Only the new hits are grown, by ``growPixels`` in every direction (diagonals included). The pixels in the mask
    before cleaning, such as the bad pixels, are kept but not grown. At the skyline-safe L.A.Cosmic limit only the
    core of a track is flagged, so growing it masks the wings of the track too (DY-2601).

    **Key Arguments:**

    - ``maskBefore`` -- the frame mask before cleaning (the default bad-pixel mask)
    - ``maskAfter`` -- the frame mask after cleaning
    - ``growPixels`` -- the number of pixels to grow each hit by, a whole number of 0 or more. 0 grows nothing

    **Return:**

    - ``grownMask`` -- boolean image: ``maskAfter`` with the grown hits added

    **Usage:**

    ```python
    cleanedFrame.mask = grow_cosmic_ray_hits(maskBefore=frame.mask.copy(), maskAfter=cleanedFrame.mask, growPixels=1)
    ```
    """
    from scipy.ndimage import binary_dilation

    if isinstance(growPixels, bool) or not isinstance(growPixels, (int, np.integer)) or growPixels < 0:
        raise ValueError(f"lacosmic-grow-pixels must be a whole number of 0 or more, not {growPixels!r}")
    maskAfter = np.asarray(maskAfter, dtype=bool)
    hits = new_cosmic_ray_mask(maskBefore, maskAfter).astype(bool)
    if growPixels == 0 or not hits.any():
        return maskAfter.copy()
    square = np.ones((2 * growPixels + 1, 2 * growPixels + 1), dtype=bool)
    return maskAfter | binary_dilation(hits, structure=square)


def sky_line_background(data, medianPixels):
    """*return a sky-line background for L.A.Cosmic: a running median along the slit (detector y)*

    Sky lines are smooth along the slit and cosmic rays are not, so the running median keeps the sky lines and
    drops the cosmic rays. Given to L.A.Cosmic as its background (``inbkg``), it stops the edges of flat-topped sky
    lines through a wide slit being flagged as cosmic rays (DY-2617, DY-2716). The slit runs along detector y on the
    SOXS NIR arm; check the slit axis before using it on another arm.

    **Key Arguments:**

    - ``data`` -- the frame data (2D array, in the units L.A.Cosmic sees)
    - ``medianPixels`` -- the length of the running median in pixels, a whole number of 2 or more, or None for no
      background

    **Return:**

    - ``background`` -- C-contiguous float32 image of the shape of ``data``, or None when ``medianPixels`` is None

    **Usage:**

    ```python
    background = sky_line_background(data=frame.data, medianPixels=5)
    ```
    """
    from scipy.ndimage import median_filter

    if medianPixels is None:
        return None
    if isinstance(medianPixels, bool) or not isinstance(medianPixels, (int, np.integer)) or medianPixels < 2:
        raise ValueError(f"lacosmic-sky-line-median must be a whole number of 2 or more, or null, not {medianPixels!r}")
    background = median_filter(np.asarray(data), size=(medianPixels, 1), mode="nearest")
    return np.ascontiguousarray(background, dtype=np.float32)


def new_cosmic_ray_mask(maskBefore, maskAfter):
    """*return the pixels cosmic-ray cleaning newly flagged, with the earlier mask removed*

    **Key Arguments:**

    - ``maskBefore`` -- the frame mask before cleaning (the default bad-pixel mask)
    - ``maskAfter`` -- the frame mask after cleaning

    **Return:**

    - ``crMask`` -- uint8 image, 1 where cleaning newly flagged a pixel and 0 elsewhere

    **Usage:**

    ```python
    crMask = new_cosmic_ray_mask(maskBefore=frame.mask.copy(), maskAfter=cleanedFrame.mask)
    ```
    """
    return (np.asarray(maskAfter, dtype=bool) & ~np.asarray(maskBefore, dtype=bool)).astype(np.uint8)


def cosmic_ray_entry_order(entry):
    """*return the sort key that puts the cosmic-ray mask entries in observation order*

    Frames with a numeric ``mjdObs`` come first, by observation time. Frames without one come after them, by file name.

    **Key Arguments:**

    - ``entry`` -- a cosmic-ray mask entry, as in `cosmic_ray_mask_hdulist`

    **Return:**

    - ``key`` -- the tuple to sort on

    **Usage:**

    ```python
    entries = sorted(self.cosmicRayMasks, key=cosmic_ray_entry_order)
    ```
    """
    if entry["mjdObs"] is None:
        return (1, 0.0, entry["fileName"])
    return (0, entry["mjdObs"], entry["fileName"])


def cosmic_ray_mask_hdulist(entries):
    """*build the multi-extension FITS file of cosmic-ray masks, one image extension per frame*

    **Key Arguments:**

    - ``entries`` -- one dictionary per cleaned frame, in the order to write them, with the keys ``fileName``
      (the raw frame's file name), ``mjdObs`` and ``dateObs`` (the raw frame's observation time, or None) and
      ``mask`` (the uint8 cosmic-ray mask)

    **Return:**

    - ``hduList`` -- an empty primary HDU followed by one ``CRMASK`` image extension per entry, with ``EXTVER`` 1, 2,
      ... in entry order. The header of each extension names the raw frame (``ORIGFILE``), its ``MJD-OBS`` and
      ``DATE-OBS`` where known, and the number of flagged pixels (``NCRPIX``)

    **Usage:**

    ```python
    hduList = cosmic_ray_mask_hdulist(self.cosmicRayMasks)
    write_hdulist_atomically(hduList, filePath, overwrite=True)
    ```
    """
    hduList = fits.HDUList([fits.PrimaryHDU()])
    # EXTVER COUNTS THE EXTENSIONS, SO NO TWO HDUS SHARE A NAME AND VERSION, WHICH FITSVERIFY WARNS ABOUT (DY-2080)
    for extensionVersion, entry in enumerate(entries, start=1):
        hdu = fits.ImageHDU(data=entry["mask"], name="CRMASK", ver=extensionVersion)
        hdu.header["ORIGFILE"] = (entry["fileName"], "Raw frame the mask was made from")
        if entry["mjdObs"] is not None:
            hdu.header["MJD-OBS"] = (entry["mjdObs"], "Observation start of the raw frame")
        if entry["dateObs"] is not None:
            hdu.header["DATE-OBS"] = (entry["dateObs"], "Observation start of the raw frame")
        hdu.header["NCRPIX"] = (int(entry["mask"].sum()), "Pixels flagged as cosmic rays")
        hduList.append(hdu)
    return hduList
