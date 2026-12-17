#!/usr/bin/env python
"""
*The sky spectrum of an order: the mean of the rectified sky across the slit, without the bad pixels of the sky frame*

The sky frame is the sky model of a stare, and the frame of the other slit position of a nod or an offset. The mask of
the sky frame is used. For a nod or an offset it is a different mask from the object frame's, and a cosmic ray that hit
only the object does not remove sky. For a stare the sky model starts from a copy of the object frame, mask included, so
the two masks are nearly the same. A stare order with no sky model is flagged over the whole order (DY-1285), so it has
no sky value.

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

    The ``bpMask`` layer is left as it is, because it holds the mask of the object frame.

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
    transformer.cache_image(SKY_LAYER, data, associatedMask=isFlagged, recordMask=False)
    transformer.cache_image(SKY_FLAGGED_LAYER, isFlagged.astype(float))


def slit_mean_sky(orderRectifiedImages: Mapping[str, np.ndarray]) -> np.ndarray:
    """*the mean sky across the slit at each wavelength of an order, over the cells that are not flagged*

    A cell is flagged by the same rule as a cell of the object frame (``image_transformer.flagged_cells``).

    **Key Arguments:**

    - ``orderRectifiedImages`` -- the rectified images of the order (slit rows by wavelength columns): ``fluxSky`` and,
      when the sky frame was cached with ``cache_sky_frame``, ``skyFlagged``. Without it no cell is flagged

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
