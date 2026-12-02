#!/usr/bin/env python
"""
*Draw the sky-subtracted, flux-calibrated 2D spectrum as a panel of the merged-spectrum QC plot*

The flux-calibrated QC plot of a science spectrum shows the rectified 2D spectrum (the ``<stem>_2D.fits`` file of
``rectified_spectrum_file``) under the 1D flux, on the same wavelength axis. ``read_rectified_2d_image`` reads the
file and turns its ``AWAV-LOG`` by ``SLIT`` WCS into pixel edges. ``asinh_display_limits`` picks one asinh stretch for
the whole image from its good cells, and ``draw_rectified_2d_panel`` draws it. ``usable_rectified_2d_image`` decides
whether the plot has an image to draw, and says at debug level why it has none.

Author
: David Young

Date Created
: December 2, 2026
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

import numpy as np

from soxspipe.commonutils.phase3_spectrum import CALIBRATED_FLUX_UNIT
from soxspipe.commonutils.qual_bits import QUAL_NO_DATA
from soxspipe.commonutils.rectified_spectrum_file import FLUX_EXTNAME, QUAL_EXTNAME, WAVELENGTH_CTYPE

if TYPE_CHECKING:
    import logging
    import os

    from matplotlib.axes import Axes
    from matplotlib.figure import Figure
    from matplotlib.gridspec import SubplotSpec
    from pandas import DataFrame

# THE LOWER DISPLAY LIMIT IS THE SIGMA-CLIPPED MEDIAN OF THE GOOD CELLS LESS THIS MANY SIGMA. THE UPPER LIMIT IS THIS
# PERCENTILE OF THE GOOD CELLS
LOWER_LIMIT_SIGMA = 1.0
UPPER_LIMIT_PERCENTILE = 99.5

SLIT_AXIS_LABEL = "slit (arcsec)"
WAVELENGTH_AXIS_LABEL = "wavelength (nm)"
PANEL_CAPTION = "sky-subtracted, flux calibrated (asinh)"
PANEL_COLOUR_MAP = "gray"
CAPTION_FONT_SIZE = 7
LABEL_FONT_SIZE = 10
# THE EDGES OF A PIXEL ARE HALF A PIXEL EITHER SIDE OF ITS CENTRE
PIXEL_HALF_WIDTH = 0.5
FIRST_PIXEL = 1


@dataclass(frozen=True)
class rectified_2d_image:
    """*the 2D spectrum of a 2D file, with the pixel edges of its two axes*

    **Key Arguments:**

    - ``waveEdges`` -- the ``columns + 1`` edges of the wavelength axis in nm, rising
    - ``slitEdges`` -- the ``rows + 1`` edges of the slit axis in arcsec, rising
    - ``flux`` -- the ``FLUX`` image, rows by columns
    - ``qual`` -- the ``QUAL`` image, the same shape
    - ``isCalibrated`` -- *True* when ``FLUX`` has the unit of the flux-calibrated 1D spectrum
    """

    waveEdges: np.ndarray
    slitEdges: np.ndarray
    flux: np.ndarray
    qual: np.ndarray
    isCalibrated: bool


def _pixel_edges(count: int) -> np.ndarray:
    """*the FITS pixel numbers of the ``count + 1`` edges of ``count`` pixels*"""
    return np.arange(count + 1) + (FIRST_PIXEL - PIXEL_HALF_WIDTH)


def _wavelength_edges(header: Any, columns: int) -> np.ndarray:
    """*the edges of the ``AWAV-LOG`` axis in nm: ``CRVAL1 * exp(CDELT1 / CRVAL1 * (p - CRPIX1))`` at ``p`` +- 0.5*

    **Raises:**

    - ``ValueError`` -- if the first axis is not ``AWAV-LOG``
    """
    if header["CTYPE1"] != WAVELENGTH_CTYPE:
        raise ValueError(f"the first axis is {header['CTYPE1']!r}, not {WAVELENGTH_CTYPE!r}")
    refValue, step, refPixel = header["CRVAL1"], header["CDELT1"], header["CRPIX1"]
    return refValue * np.exp(step / refValue * (_pixel_edges(columns) - refPixel))


def _slit_edges(header: Any, rows: int) -> np.ndarray:
    """*the edges of the linear ``SLIT`` axis in arcsec: ``CRVAL2 + CDELT2 * (p - CRPIX2)`` at ``p`` +- 0.5*"""
    return header["CRVAL2"] + header["CDELT2"] * (_pixel_edges(rows) - header["CRPIX2"])


def read_rectified_2d_image(path: str | os.PathLike[str]) -> rectified_2d_image:
    """*read the ``FLUX`` and ``QUAL`` images of a 2D file and decode the edges of its two axes*

    **Key Arguments:**

    - ``path`` -- the path of the ``<stem>_2D.fits`` file

    **Return:**

    - ``image`` -- the image, its axes and whether its ``BUNIT`` is the calibrated flux unit

    **Usage:**

    ```python
    image = read_rectified_2d_image(rectified2dPath)
    ```

    **Raises:**

    - ``OSError`` -- if the file is missing or is not a FITS file
    - ``KeyError`` -- if the file has no ``FLUX`` or ``QUAL`` extension or a WCS card is missing
    - ``ValueError`` -- if the first axis is not ``AWAV-LOG``
    """
    from astropy.io import fits

    with fits.open(path, memmap=False) as hdus:
        fluxHdu, qualHdu = hdus[FLUX_EXTNAME], hdus[QUAL_EXTNAME]
        flux = np.array(fluxHdu.data, dtype=float)
        qual = np.array(qualHdu.data, dtype=np.int64)
        header = fluxHdu.header
        rows, columns = flux.shape
        return rectified_2d_image(
            waveEdges=_wavelength_edges(header, columns),
            slitEdges=_slit_edges(header, rows),
            flux=flux,
            qual=qual,
            isCalibrated=header.get("BUNIT") == CALIBRATED_FLUX_UNIT,
        )


def _good_cells(flux: np.ndarray, qual: np.ndarray) -> np.ndarray:
    """*the cells with finite flux and the ``QUAL_NO_DATA`` bit clear*"""
    return np.isfinite(flux) & ((np.asarray(qual, dtype=np.int64) & QUAL_NO_DATA) == 0)


def asinh_display_limits(flux: np.ndarray, qual: np.ndarray) -> tuple[float, float] | None:
    """*the display limits of one asinh stretch for the whole image, from its good cells*

    A good cell has finite flux and the ``QUAL_NO_DATA`` bit clear. The lower limit is the sigma-clipped median of the
    good cells less ``LOWER_LIMIT_SIGMA`` sigma, and the upper limit is their ``UPPER_LIMIT_PERCENTILE`` percentile.

    **Key Arguments:**

    - ``flux`` -- the flux image
    - ``qual`` -- the quality image, the shape of ``flux``

    **Return:**

    - ``limits`` -- ``(vmin, vmax)``, or *None* when there is no good cell or the limits do not span a range
    """
    from astropy.stats import sigma_clipped_stats

    values = np.asarray(flux, dtype=float)[_good_cells(flux, qual)]
    if values.size == 0:
        return None
    _, median, std = sigma_clipped_stats(values)
    vmin = float(median - LOWER_LIMIT_SIGMA * std)
    vmax = float(np.percentile(values, UPPER_LIMIT_PERCENTILE))
    return (vmin, vmax) if vmax > vmin else None


def _read_or_explain(path: str | os.PathLike[str] | None) -> tuple[rectified_2d_image | None, str | None]:
    """*read the 2D file: the image and no reason, or no image and the reason it cannot be drawn*"""
    if path is None:
        return None, "the recipe wrote no 2D file"
    try:
        image = read_rectified_2d_image(path)
    except (OSError, KeyError, ValueError) as error:
        return None, f"the 2D file {path} cannot be read ({type(error).__name__}: {error})"
    if not image.isCalibrated:
        return None, f"the 2D file {path} is not flux calibrated"
    if asinh_display_limits(image.flux, image.qual) is None:
        return None, f"the 2D file {path} has no good cell to display"
    return image, None


def usable_rectified_2d_image(path: str | os.PathLike[str] | None, log: logging.Logger) -> rectified_2d_image | None:
    """*the image of a 2D file for the QC plot, or no image and a debug line that says why*

    **Key Arguments:**

    - ``path`` -- the path of the sky-subtracted 2D file, or *None* when the recipe wrote none
    - ``log`` -- logger

    **Return:**

    - ``image`` -- the flux-calibrated image with at least one good cell, or *None* when the path is *None*, the file
      is missing or unreadable, its ``BUNIT`` is not the calibrated unit, or no cell is good

    **Usage:**

    ```python
    image = usable_rectified_2d_image(rectified2dPath, log)
    ```
    """
    image, reason = _read_or_explain(path)
    if image is None:
        log.debug(f"The QC plot has no 2D spectrum panel: {reason}.")
    return image


def draw_rectified_2d_panel(
    fig: Figure, gridCell: SubplotSpec, image: rectified_2d_image, merged_orders: DataFrame
) -> Axes:
    """*draw the 2D spectrum on a grid cell of the QC figure, on the wavelength axis of the 1D spectrum*

    The image takes one asinh stretch (see ``asinh_display_limits``) and the bad cells are masked. It has no
    colour bar, because a colour bar would narrow the axes and break the alignment of the x axis with the panels above.

    **Key Arguments:**

    - ``fig`` -- the QC figure
    - ``gridCell`` -- the grid cell to draw in, such as ``gs[1, :]``
    - ``image`` -- the image to draw, which has at least one good cell
    - ``merged_orders`` -- the order-merged spectrum, which sets the x limits as it does for the other panels

    **Return:**

    - ``panel`` -- the axes of the image
    """
    from astropy.visualization import AsinhStretch, ImageNormalize

    from soxspipe.commonutils.toolkit import _set_wavelength_xlim

    vmin, vmax = asinh_display_limits(image.flux, image.qual)
    masked = np.ma.masked_where(~_good_cells(image.flux, image.qual), image.flux)
    panel = fig.add_subplot(gridCell)
    panel.pcolormesh(
        image.waveEdges,
        image.slitEdges,
        masked,
        norm=ImageNormalize(vmin=vmin, vmax=vmax, stretch=AsinhStretch()),
        cmap=PANEL_COLOUR_MAP,
        rasterized=True,
    )
    panel.set_ylabel(SLIT_AXIS_LABEL, fontsize=LABEL_FONT_SIZE)
    panel.set_xlabel(WAVELENGTH_AXIS_LABEL, fontsize=LABEL_FONT_SIZE)
    panel.text(
        0.005,
        0.96,
        PANEL_CAPTION,
        transform=panel.transAxes,
        verticalalignment="top",
        fontsize=CAPTION_FONT_SIZE,
        color="white",
    )
    _set_wavelength_xlim(panel, merged_orders)
    return panel
