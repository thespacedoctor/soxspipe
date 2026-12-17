#!/usr/bin/env python
"""
*The sky spectrum of an order: the mean of the rectified sky across the slit, without the bad pixels of the sky frame*

The sky frame is the sky model of a stare, and the frame of the other slit position of a nod or an offset. The mask of
this frame is used, not the mask of the object frame: a cosmic ray that hit only the object says nothing about the sky.

Author
: David Young

Date Created
: December 17, 2026
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import numpy as np
    from astropy.nddata import CCDData

    from soxspipe.commonutils.image_transformer import image_transformer

SKY_LAYER = "fluxSky"
SKY_FLAGGED_LAYER = "skyFlagged"


def cache_sky_frame(transformer: image_transformer, skyFrame: CCDData) -> None:
    """*rectify a sky frame, with its flagged pixels left out, and the area of each cell that is flagged*

    Call it before the object frame is cached. ``cache_image`` keeps the last mask it was given as ``bpMask``, which
    must be the mask of the object frame.

    **Key Arguments:**

    - ``transformer`` -- the ``image_transformer`` of the extraction. It gets the layers ``fluxSky`` and ``skyFlagged``
    - ``skyFrame`` -- the sky frame. A pixel is flagged when its mask is set or its value is not finite

    **Usage:**

    ```python
    cache_sky_frame(transformer, self.subtractedFrame)
    ```
    """
    import numpy as np

    data = np.asarray(skyFrame.data)
    isFlagged = ~np.isfinite(data)
    if skyFrame.mask is not None:
        isFlagged = isFlagged | np.asarray(skyFrame.mask).astype(bool)
    # A CELL THAT IS PARTLY FLAGGED IS SCALED UP FROM ITS GOOD PIXELS, SO NO CELL CARRIES THE VALUE OF A FLAGGED PIXEL
    transformer.cache_image(SKY_LAYER, data, associatedMask=isFlagged)
    transformer.cache_image(SKY_FLAGGED_LAYER, isFlagged.astype(float))


def slit_mean_sky(orderRectifiedImages: Mapping[str, np.ndarray]) -> np.ndarray:
    """*the mean sky across the slit at each wavelength of an order, over the cells that are not flagged*

    A cell is flagged by the same rule as a cell of the object frame (``image_transformer.flagged_cells``).

    **Key Arguments:**

    - ``orderRectifiedImages`` -- the rectified images of the order (slit rows by wavelength columns): ``fluxSky`` and,
      when the sky frame was cached with its flags, ``skyFlagged``

    **Return:**

    - ``sky`` -- one value per wavelength column, NaN where every cell across the slit is flagged

    **Usage:**

    ```python
    sky = slit_mean_sky(orderRectifiedImages)
    ```
    """
    import numpy as np

    from soxspipe.commonutils.image_transformer import image_transformer

    sky = orderRectifiedImages[SKY_LAYER].T
    if SKY_FLAGGED_LAYER not in orderRectifiedImages:
        return sky.mean(axis=1)
    isFlagged = image_transformer.flagged_cells(orderRectifiedImages[SKY_FLAGGED_LAYER]).T
    return np.ma.masked_array(sky, mask=isFlagged).mean(axis=1).astype(float).filled(np.nan)
