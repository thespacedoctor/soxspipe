#!/usr/bin/env python
"""
*Draw the sky-subtracted, flux-calibrated 2D spectrum as a panel of the merged-spectrum QC plot*

The flux-calibrated QC plot of a science spectrum shows the rectified 2D spectrum (the ``<stem>_2D.fits`` file of
``rectified_spectrum_file``) under the 1D flux, on the same wavelength axis. ``read_rectified_2d_image`` reads the
file and turns its ``AWAV-LOG`` by ``SLIT`` WCS into pixel edges. ``asinh_display_limits`` picks one asinh stretch for
the whole image from its good cells, and ``draw_rectified_2d_panel`` draws it. ``usable_rectified_2d_image`` decides
whether the plot has an image to draw, and says at debug level why it has none.

The stretch comes from the columns where the object is, not from the whole image. The noise at the blue end of the
NIR arm, the telluric bands and the sky-residual stripes of a nodding frame are much larger than the trace, and would
set the limits. The 1D spectrum says where the object is: ``trace_columns`` takes the columns where its SNR, put on the
wavelengths of the image, is above its median. ``asinh_display_limits`` takes its statistics from the good cells of
those columns, leaving out the excluded cells (see below). When a level of cells has none or no range of flux, the next
level is used: the good cells of the trace columns that are not excluded, then all the good cells that are not
excluded, then all the good cells. The debug log names the level used.

A NIR 2D file has about 21000 columns and the panel is about 2500 pixels wide, so the renderer would subsample the
columns and alias a faint trace. ``usable_rectified_2d_image`` first averages the columns down to ``DISPLAY_COLUMNS`` at
most (``bin_columns``), and the trace columns, the limits and the drawn image all use the binned image. The 2D file
is not changed: the binning is for display only. A binned cell has no data only when every cell of its block is bad,
and it is excluded when more than ``EXCLUDED_BLOCK_FRACTION`` of the good cells of its block are.

The panel shows the slit from -``SLIT_DISPLAY_LIMIT`` to +``SLIT_DISPLAY_LIMIT`` arcsec, or the edges of a shorter slit,
so the image fills the axes. Cells with no data are masked: flux that is not finite, the ``QUAL_NO_DATA`` bit, or the
``QUAL_MASKED_PIXEL`` bit with flux exactly 0. Masked cells are drawn in ``MASKED_COLOUR``.

The extraction (Horne) gives a zero weight to the detector-masked pixels, the bad pixels and the cosmic rays, and to the
pixels its residual clip rejects. A good cell with the ``QUAL_MASKED_PIXEL`` or the ``QUAL_CLIP_REJECTED`` bit and some
flux is an excluded cell: the extraction left it out. Excluded cells
are drawn in a solid ``EXCLUDED_COLOUR`` over the image and are left out of the display stretch. The
``QUAL_STACK_REJECTED`` bit is not shown, because the extraction still uses a stacked pixel. The panel has no legend:
the legend of the whole QC figure names the masked cells with ``MASKED_LEGEND_LABEL`` and the excluded cells with
``EXCLUDED_LEGEND_LABEL``.

Author
: David Young

Date Created
: December 2, 2026
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, Any

import numpy as np

from soxspipe.commonutils.phase3_spectrum import CALIBRATED_FLUX_UNIT
from soxspipe.commonutils.qual_bits import QUAL_CLIP_REJECTED, QUAL_MASKED_PIXEL, QUAL_NO_DATA
from soxspipe.commonutils.rectified_spectrum_file import FLUX_EXTNAME, QUAL_EXTNAME, SLIT_CTYPE, WAVELENGTH_CTYPE

if TYPE_CHECKING:
    import logging
    import os

    import numpy.typing as npt
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure
    from matplotlib.gridspec import SubplotSpec
    from pandas import DataFrame

# THE LOWER DISPLAY LIMIT IS THE SIGMA-CLIPPED MEDIAN OF THE GOOD CELLS LESS THIS MANY SIGMA. THE UPPER LIMIT IS THIS
# PERCENTILE OF THE GOOD CELLS
LOWER_LIMIT_SIGMA = 1.0
# THE COLUMNS THE PANEL SHOWS AT MOST: THE FIGURE IS 14 IN WIDE AT 180 DPI, 2520 PX, SO MORE COLUMNS THAN THIS ARE
# SUBSAMPLED BY THE RENDERER, WHICH ALIASES A FAINT TRACE
DISPLAY_COLUMNS = 2500
UPPER_LIMIT_PERCENTILE = 99.5
# THE LIMITS OF A FLAT IMAGE DIFFER BY ROUNDING ALONE. A RANGE UNDER THIS FRACTION OF THE LARGER LIMIT IS NO RANGE
FLAT_RANGE_FRACTION = 1e-9

# THE COLUMNS OF THE TRACE ARE THOSE WHERE THE 1D SNR IS ABOVE THIS PERCENTILE OF IT (THE MEDIAN)
SNR_COLUMN_PERCENTILE = 50.0

SLIT_AXIS_LABEL = "slit (arcsec)"
WAVELENGTH_AXIS_LABEL = "wavelength (nm)"
PANEL_CAPTION = "sky-subtracted, order merged image"
PANEL_COLOUR_MAP = "gray"
# THE PANEL SHOWS THE SLIT FROM -SLIT_DISPLAY_LIMIT TO +SLIT_DISPLAY_LIMIT ARCSEC, OR THE EDGES OF A SHORTER SLIT, SO
# THE IMAGE FILLS THE AXES
SLIT_DISPLAY_LIMIT = 5.0
MASKED_COLOUR = "red"
MASKED_LEGEND_LABEL = "masked (no data)"
EXCLUDED_COLOUR = "orange"
# THE BITS OF A CELL THAT THE EXTRACTION LEFT OUT (A BAD PIXEL, A COSMIC RAY OR A RESIDUAL-CLIP REJECT, DY-2626)
EXCLUDED_QUAL_BITS = QUAL_MASKED_PIXEL | QUAL_CLIP_REJECTED
EXCLUDED_LEGEND_LABEL = "masked pixel (not extracted)"
# A BINNED CELL IS EXCLUDED WHEN MORE THAN THIS FRACTION OF THE GOOD CELLS OF ITS BLOCK ARE
EXCLUDED_BLOCK_FRACTION = 0.5
# THE 2D PANEL IS THIS FRACTION OF THE HEIGHT OF A PLAIN PANEL ROW
PANEL_HEIGHT_RATIO = 0.7
CAPTION_FONT_SIZE = 7
LABEL_FONT_SIZE = 10
# THE EDGES OF A PIXEL ARE HALF A PIXEL EITHER SIDE OF ITS CENTRE
PIXEL_HALF_WIDTH = 0.5
FIRST_PIXEL = 1


@dataclass(frozen=True, eq=False)
class rectified_2d_image:
    """*the 2D spectrum of a 2D file, with the pixel edges of its two axes*

    **Key Arguments:**

    - ``waveEdges`` -- the ``columns + 1`` edges of the wavelength axis in nm, rising
    - ``slitEdges`` -- the ``rows + 1`` edges of the slit axis in arcsec, rising
    - ``flux`` -- the ``FLUX`` image, rows by columns
    - ``qual`` -- the ``QUAL`` image, the same shape
    - ``isCalibrated`` -- *True* when ``FLUX`` has the unit of the flux-calibrated 1D spectrum
    - ``vmin`` -- the lower display limit, set by ``usable_rectified_2d_image``. Default *None*
    - ``vmax`` -- the upper display limit, set by ``usable_rectified_2d_image``. Default *None*

    The arrays are read-only, so two images compare by identity.
    """

    waveEdges: npt.NDArray[np.float64]
    slitEdges: npt.NDArray[np.float64]
    flux: npt.NDArray[np.float64]
    qual: npt.NDArray[np.int64]
    isCalibrated: bool
    vmin: float | None = None
    vmax: float | None = None


def _pixel_edges(count: int) -> npt.NDArray[np.float64]:
    """*the FITS pixel numbers of the ``count + 1`` edges of ``count`` pixels*"""
    return np.arange(count + 1) + (FIRST_PIXEL - PIXEL_HALF_WIDTH)


def _number(header: Any, keyword: str) -> float:
    """*the value of a numeric WCS card as a finite float*

    **Raises:**

    - ``KeyError`` -- if the card is missing
    - ``ValueError`` -- if the value is not a finite number
    """
    value = header[keyword]
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not np.isfinite(value):
        raise ValueError(f"{keyword} is {value!r}, not a finite number")
    return float(value)


def _wavelength_edges(header: Any, columns: int) -> npt.NDArray[np.float64]:
    """*the edges of the ``AWAV-LOG`` axis in nm: ``CRVAL1 * exp(CDELT1 / CRVAL1 * (p - CRPIX1))`` at ``p`` +- 0.5*

    **Raises:**

    - ``KeyError`` -- if a card is missing
    - ``ValueError`` -- if the first axis is not ``AWAV-LOG``, ``CRVAL1`` is not positive, ``CDELT1`` is zero, a card
      is not a finite number, or an edge is not finite
    """
    if header["CTYPE1"] != WAVELENGTH_CTYPE:
        raise ValueError(f"the first axis is {header['CTYPE1']!r}, not {WAVELENGTH_CTYPE!r}")
    refValue, step, refPixel = _number(header, "CRVAL1"), _number(header, "CDELT1"), _number(header, "CRPIX1")
    if refValue <= 0 or step == 0:
        raise ValueError(f"CRVAL1 is {refValue!r} and CDELT1 is {step!r}: CRVAL1 must be positive and CDELT1 not zero")
    with np.errstate(over="ignore"):
        edges = refValue * np.exp(step / refValue * (_pixel_edges(columns) - refPixel))
    if not np.all(np.isfinite(edges)):
        raise ValueError("the wavelength edges are not finite")
    return edges


def _slit_edges(header: Any, rows: int) -> npt.NDArray[np.float64]:
    """*the edges of the linear ``SLIT`` axis in arcsec: ``CRVAL2 + CDELT2 * (p - CRPIX2)`` at ``p`` +- 0.5*

    **Raises:**

    - ``KeyError`` -- if a card is missing
    - ``ValueError`` -- if the second axis is not ``SLIT``, ``CDELT2`` is zero, a card is not a finite number, or an
      edge is not finite
    """
    if header["CTYPE2"] != SLIT_CTYPE:
        raise ValueError(f"the second axis is {header['CTYPE2']!r}, not {SLIT_CTYPE!r}")
    refValue, step, refPixel = _number(header, "CRVAL2"), _number(header, "CDELT2"), _number(header, "CRPIX2")
    if step == 0:
        raise ValueError("CDELT2 is 0, so the slit axis has no extent")
    edges = refValue + step * (_pixel_edges(rows) - refPixel)
    if not np.all(np.isfinite(edges)):
        raise ValueError("the slit edges are not finite")
    return edges


def _read_only(array: npt.NDArray[Any]) -> npt.NDArray[Any]:
    """*the array, marked read-only*"""
    array.flags.writeable = False
    return array


def read_rectified_2d_image(path: str | os.PathLike[str]) -> rectified_2d_image:
    """*read the ``FLUX`` and ``QUAL`` images of a 2D file and decode the edges of its two axes*

    The file is checked: both images need data, ``FLUX`` needs to be 2D, ``QUAL`` needs its shape, and the WCS cards
    need to give finite, non-degenerate edges. The arrays of the image are read-only, and its display limits are not
    set (see ``usable_rectified_2d_image``).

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
    - ``ValueError`` -- if an image has no data, ``FLUX`` is not 2D, ``QUAL`` has another shape, or the WCS is not
      valid (see ``_wavelength_edges`` and ``_slit_edges``)
    """
    from astropy.io import fits

    with fits.open(path, memmap=False) as hdus:
        fluxHdu, qualHdu = hdus[FLUX_EXTNAME], hdus[QUAL_EXTNAME]
        if fluxHdu.data is None or qualHdu.data is None:
            raise ValueError(f"the {FLUX_EXTNAME} or {QUAL_EXTNAME} image has no data")
        flux = np.array(fluxHdu.data, dtype=float)
        qual = np.array(qualHdu.data, dtype=np.int64)
        if flux.ndim != 2 or qual.shape != flux.shape:
            raise ValueError(f"{FLUX_EXTNAME} has shape {flux.shape} and {QUAL_EXTNAME} has shape {qual.shape}")
        header = fluxHdu.header
        rows, columns = flux.shape
        return rectified_2d_image(
            waveEdges=_read_only(_wavelength_edges(header, columns)),
            slitEdges=_read_only(_slit_edges(header, rows)),
            flux=_read_only(flux),
            qual=_read_only(qual),
            isCalibrated=header.get("BUNIT") == CALIBRATED_FLUX_UNIT,
        )


def bin_columns(image: rectified_2d_image, factor: int) -> rectified_2d_image:
    """*average each block of ``factor`` wavelength columns into one, for display*

    Each binned cell is the mean of the good cells (see ``_good_cells``) of its block in the same slit
    row. A binned cell with no good cell has flux 0 and ``QUAL_NO_DATA``. A binned cell has ``QUAL_MASKED_PIXEL`` when
    more than ``EXCLUDED_BLOCK_FRACTION`` of the good cells of its block are excluded cells (see ``_excluded_cells``),
    whether the cells carry that bit or ``QUAL_CLIP_REJECTED``, so the panel marks a column that the extraction mostly
    leaves out. A block with half or fewer excluded cells
    averages them in as ordinary data. No other ``QUAL`` bit is kept, because only
    those two matter for display. The last block holds the remaining columns when ``factor`` does not divide
    their number. The wavelength edges are those of the first column of each block and the final edge of the image,
    so the last block keeps its true right edge. The slit edges and ``isCalibrated`` are kept.

    **Key Arguments:**

    - ``image`` -- the image, which is not changed
    - ``factor`` -- the number of consecutive columns in a block. A factor of 1 returns ``image`` itself

    **Return:**

    - ``binned`` -- a new read-only image with no display limits, or ``image`` when ``factor`` is 1

    **Raises:**

    - ``ValueError`` -- if ``factor`` is less than 1
    """
    if factor < 1:
        raise ValueError(f"The binning factor needs to be 1 or more, got {factor!r}.")
    if factor == 1:
        return image
    rows, columns = image.flux.shape
    blocks = -(-columns // factor)
    padding = blocks * factor - columns
    isGood = np.pad(_good_cells(image.flux, image.qual), ((0, 0), (0, padding)), constant_values=False)
    isExcluded = np.pad(_excluded_cells(image.flux, image.qual), ((0, 0), (0, padding)), constant_values=False)
    flux = np.pad(np.where(isGood[:, :columns], image.flux, 0.0), ((0, 0), (0, padding)), constant_values=0.0)
    counts = isGood.reshape(rows, blocks, factor).sum(axis=2)
    excludedCounts = isExcluded.reshape(rows, blocks, factor).sum(axis=2)
    sums = flux.reshape(rows, blocks, factor).sum(axis=2)
    isEmpty = counts == 0
    isMostlyExcluded = excludedCounts > EXCLUDED_BLOCK_FRACTION * counts
    qual = np.where(isEmpty, QUAL_NO_DATA, np.where(isMostlyExcluded, QUAL_MASKED_PIXEL, 0))
    edgeIndex = np.append(np.arange(0, columns, factor), columns)
    return rectified_2d_image(
        waveEdges=_read_only(image.waveEdges[edgeIndex]),
        slitEdges=_read_only(image.slitEdges.copy()),
        flux=_read_only(np.where(isEmpty, 0.0, sums / np.maximum(counts, 1))),
        qual=_read_only(qual.astype(np.int64)),
        isCalibrated=image.isCalibrated,
    )


def _display_factor(columns: int) -> int:
    """*the number of columns to average into one so the image has at most ``DISPLAY_COLUMNS`` columns*"""
    return max(1, -(-columns // DISPLAY_COLUMNS))


def _good_cells(flux: npt.NDArray[Any], qual: npt.NDArray[Any]) -> npt.NDArray[np.bool_]:
    """*the cells with finite flux, the ``QUAL_NO_DATA`` bit clear, and not a ``QUAL_MASKED_PIXEL`` cell at zero flux*

    A masked-pixel cell with flux exactly 0 is one that no unmasked pixel reached, so it has no data. A masked-pixel
    cell with any other finite flux and ``QUAL_NO_DATA`` clear is good.
    """
    qualBits = np.asarray(qual, dtype=np.int64)
    isZeroMasked = (flux == 0) & ((qualBits & QUAL_MASKED_PIXEL) != 0)
    return np.isfinite(flux) & ((qualBits & QUAL_NO_DATA) == 0) & ~isZeroMasked


def _excluded_cells(flux: npt.NDArray[Any], qual: npt.NDArray[Any]) -> npt.NDArray[np.bool_]:
    """*the good cells with the ``QUAL_MASKED_PIXEL`` or ``QUAL_CLIP_REJECTED`` bit: the cells the extraction leaves out
    but that still have flux*

    A masked-pixel cell at zero flux is not good (see ``_good_cells``), so it is no data and never excluded. The
    ``QUAL_STACK_REJECTED`` bit does not count, because the extraction still uses a stacked pixel.
    """
    qualBits = np.asarray(qual, dtype=np.int64)
    return _good_cells(flux, qualBits) & ((qualBits & EXCLUDED_QUAL_BITS) != 0)


def _column_values(column: Any) -> npt.NDArray[np.float64]:
    """*the values of a table column as floats, with a masked value as NaN and any unit left out*"""
    from astropy import units as u

    raw = column.value if isinstance(column, u.Quantity) else column
    return np.ma.filled(np.ma.asarray(raw, dtype=float), np.nan)


def _wavelength_nm(column: Any) -> npt.NDArray[np.float64]:
    """*the values of a wavelength column in nm: converted from its unit, or taken as nm when it has none*

    **Raises:**

    - ``UnitConversionError`` -- (a ``ValueError``) if the unit is not a length
    """
    from astropy import units as u

    values = _column_values(column)
    unit = getattr(column, "unit", None)
    return values if unit is None else (values * u.Unit(unit)).to(u.nm).value


def trace_columns(waveEdges: npt.NDArray[Any], merged_orders: Any) -> npt.NDArray[np.bool_] | None:
    """*the columns of the image where the SNR of the 1D spectrum is above its median*

    The rows of ``merged_orders`` with a finite, unmasked ``WAVE`` and ``SNR`` are sorted by ``WAVE`` and interpolated
    (``np.interp``) onto the centres of the columns, the geometric mean of their edges. A column outside the
    wavelength range of those rows has no SNR. A column is on the trace when its SNR is above the
    ``SNR_COLUMN_PERCENTILE`` percentile of the columns that have one. ``WAVE`` is converted from its unit to nm, and
    is taken as nm when it has none.

    **Key Arguments:**

    - ``waveEdges`` -- the ``columns + 1`` wavelength edges of the image in nm
    - ``merged_orders`` -- the 1D spectrum, with ``WAVE`` and ``SNR`` columns

    **Return:**

    - ``isTrace`` -- a boolean for each column (all *False* when no column is above the median), or *None* when the
      table has no usable SNR for the image: no ``SNR`` or ``WAVE`` column, columns of different lengths, a unit that
      is not a length, no row with both values, or no overlap with the image
    """
    try:
        wave, snr = _wavelength_nm(merged_orders["WAVE"]), _column_values(merged_orders["SNR"])
    except (KeyError, TypeError, ValueError):
        return None
    if wave.shape != snr.shape:
        return None
    isUsable = np.isfinite(wave) & np.isfinite(snr)
    if not isUsable.any():
        return None
    order = np.argsort(wave[isUsable])
    centres = np.sqrt(waveEdges[:-1] * waveEdges[1:])
    columnSnr = np.interp(centres, wave[isUsable][order], snr[isUsable][order], left=np.nan, right=np.nan)
    hasSnr = np.isfinite(columnSnr)
    if not hasSnr.any():
        return None
    return hasSnr & (columnSnr > np.nanpercentile(columnSnr, SNR_COLUMN_PERCENTILE))


def asinh_display_limits(
    flux: npt.NDArray[Any],
    qual: npt.NDArray[Any],
    columns: npt.NDArray[np.bool_] | None = None,
    *,
    includeExcluded: bool = False,
) -> tuple[float, float] | None:
    """*the display limits of one asinh stretch for the image, from its good cells, by default not the excluded ones*

    A good cell is one ``_good_cells`` keeps. An excluded cell (see ``_excluded_cells``) is left out, unless
    ``includeExcluded`` is set, because the cosmic-ray residuals in those cells would raise the upper limit. This
    function uses one level of cells and does not fall back to another: ``_stretch_limits`` chooses the level. The lower
    limit is the sigma-clipped median of the cells less ``LOWER_LIMIT_SIGMA`` sigma, and the upper limit is their
    ``UPPER_LIMIT_PERCENTILE`` percentile.

    **Key Arguments:**

    - ``flux`` -- the flux image
    - ``qual`` -- the quality image, the shape of ``flux``
    - ``columns`` -- a boolean for each column: only the good cells of the columns that are *True* count (see
      ``trace_columns``). Default *None*, for every column
    - ``includeExcluded`` -- count the excluded cells too. Default *False*

    **Return:**

    - ``limits`` -- ``(vmin, vmax)``, or *None* when there is no cell to use or the limits do not span a range. A flat
      image, whose limits are equal (to ``FLAT_RANGE_FRACTION``), has none on purpose: a stretch with no range shows
      nothing, so the plot leaves the panel out
    """
    from astropy.stats import sigma_clipped_stats

    isKept = _good_cells(flux, qual)
    if columns is not None:
        isKept = isKept & np.asarray(columns, dtype=bool)[np.newaxis, :]
    if not includeExcluded:
        isKept = isKept & ~_excluded_cells(flux, qual)
    values = np.asarray(flux, dtype=float)[isKept]
    if values.size == 0:
        return None
    _, median, std = sigma_clipped_stats(values)
    vmin = float(median - LOWER_LIMIT_SIGMA * std)
    vmax = float(np.percentile(values, UPPER_LIMIT_PERCENTILE))
    if vmax - vmin <= FLAT_RANGE_FRACTION * max(abs(vmin), abs(vmax)):
        return None
    return vmin, vmax


def _stretch_limits(image: rectified_2d_image, merged_orders: Any, log: logging.Logger) -> tuple[float, float] | None:
    """*the limits from the first level of cells that gives a range of flux, with a debug line for a fall back*

    The levels are (a) the good cells of the trace columns that are not excluded, (b) all the good cells that are not
    excluded, and (c) all the good cells. A level fails when it has no cell or its flux has no range, and the next
    level is tried (see ``asinh_display_limits``). A fall back to (b) is logged only with a ``merged_orders`` table, and
    a fall back to (c) is logged whenever it gives limits, each with its own reason.
    """
    columns = None if merged_orders is None else trace_columns(image.waveEdges, merged_orders)
    if columns is None:
        reason = "the 1D spectrum has no usable SNR over the wavelengths of the image"
    elif not columns.any():
        reason = "no column of the image has an SNR above the median"
    else:
        limits = asinh_display_limits(image.flux, image.qual, columns)
        if limits is not None:
            return limits
        reason = "the selected columns hold no good cell that is not excluded, or no range of flux"
    limits = asinh_display_limits(image.flux, image.qual)
    if limits is not None:
        if merged_orders is not None:
            log.debug(
                f"The 2D spectrum panel takes its limits from all the good cells that are not excluded: {reason}."
            )
        return limits
    limits = asinh_display_limits(image.flux, image.qual, includeExcluded=True)
    if limits is not None:
        log.debug(
            "The 2D spectrum panel takes its limits from all the good cells, excluded cells included: "
            "the good cells that are not excluded hold no cell or no range of flux."
        )
    return limits


def _read_or_explain(
    path: str | os.PathLike[str] | None, merged_orders: Any, log: logging.Logger, requireCalibrated: bool = True
) -> tuple[rectified_2d_image | None, str | None]:
    """*read the 2D file and judge it: the image with its limits and no reason, or no image and the reason*

    An image in counts is refused when ``requireCalibrated`` is set, which is the default.
    """
    if path is None:
        return None, "the recipe wrote no 2D file"
    try:
        image = read_rectified_2d_image(path)
        image = bin_columns(image, _display_factor(image.flux.shape[1]))
        limits = _stretch_limits(image, merged_orders, log)
    except (OSError, KeyError, ValueError, TypeError, ZeroDivisionError) as error:
        return None, f"the 2D file {path} cannot be read ({type(error).__name__}: {error})"
    if requireCalibrated and not image.isCalibrated:
        return None, f"the 2D file {path} is not flux calibrated"
    if limits is None:
        return None, f"the 2D file {path} has no good cell, or no range of flux, to display"
    return replace(image, vmin=limits[0], vmax=limits[1]), None


def usable_rectified_2d_image(
    path: str | os.PathLike[str] | None,
    log: logging.Logger,
    merged_orders: Any = None,
    requireCalibrated: bool = True,
) -> rectified_2d_image | None:
    """*the image of a 2D file for the QC plot, with its display limits, or no image and a debug line that says why*

    **Key Arguments:**

    - ``path`` -- the path of the sky-subtracted 2D file, or *None* when the recipe wrote none
    - ``log`` -- logger
    - ``merged_orders`` -- the 1D spectrum with ``WAVE`` and ``SNR`` columns, whose high-SNR columns set the display
      limits (see ``trace_columns``). Default *None*, for the limits of all the good cells
    - ``requireCalibrated`` -- refuse an image whose ``BUNIT`` is not the calibrated unit, as the flux-calibrated QC
      plot does. Pass *False* to accept an image in counts. Default *True*

    **Return:**

    - ``image`` -- the flux-calibrated image (an image in counts too when ``requireCalibrated`` is *False*), with
      ``vmin`` and ``vmax`` set and its columns averaged to at most ``DISPLAY_COLUMNS`` (see ``bin_columns``), or
      *None* when the path is *None*, the file is missing, unreadable or malformed (see ``read_rectified_2d_image``),
      its ``BUNIT`` is not the calibrated unit (unless ``requireCalibrated`` is *False*), no cell is good, or the good
      cells are flat. A flat image gives no stretch, so it counts as unusable on purpose

    **Usage:**

    ```python
    image = usable_rectified_2d_image(rectified2dPath, log)
    ```
    """
    image, reason = _read_or_explain(path, merged_orders, log, requireCalibrated)
    if image is None:
        log.debug(f"No 2D spectrum panel: {reason}.")
    return image


def has_masked_cells(image: rectified_2d_image) -> bool:
    """*does the image have a cell with no data, which the panel draws in ``MASKED_COLOUR``?*

    **Key Arguments:**

    - ``image`` -- the image, from ``usable_rectified_2d_image``

    **Return:**

    - ``hasMasked`` -- *True* if at least one cell is masked
    """
    return not bool(np.all(_good_cells(image.flux, image.qual)))


def has_excluded_cells(image: rectified_2d_image) -> bool:
    """*does the image have a cell the extraction leaves out, which the panel draws in ``EXCLUDED_COLOUR``?*

    **Key Arguments:**

    - ``image`` -- the image, from ``usable_rectified_2d_image``

    **Return:**

    - ``hasExcluded`` -- *True* if at least one good cell carries the ``QUAL_MASKED_PIXEL`` or ``QUAL_CLIP_REJECTED``
      bit
    """
    return bool(np.any(_excluded_cells(image.flux, image.qual)))


def draw_rectified_2d_panel(
    fig: Figure,
    gridCell: SubplotSpec,
    image: rectified_2d_image,
    merged_orders: DataFrame,
    caption: str = PANEL_CAPTION,
    waveRange: tuple[float, float] | None = None,
) -> Axes:
    """*draw the 2D spectrum on a grid cell of the QC figure, on the wavelength axis of the 1D spectrum*

    The image takes one asinh stretch (see ``asinh_display_limits``). The cells with no data are masked and drawn in
    ``MASKED_COLOUR``. A second mesh draws the excluded cells (see ``_excluded_cells``) in a solid ``EXCLUDED_COLOUR``
    over the image, and is left out when there are none. ``caption`` is the title of the panel, above the image,
    and the panel has no legend. The y axis shows the slit from -``SLIT_DISPLAY_LIMIT`` to +``SLIT_DISPLAY_LIMIT``
    arcsec, clipped to the edges of the image. It has no colour bar, because a colour bar would narrow the axes and
    break the alignment of the x axis with the panels above.

    **Key Arguments:**

    - ``fig`` -- the QC figure
    - ``gridCell`` -- the grid cell to draw in, such as ``gs[1, :]``
    - ``image`` -- the image to draw, from ``usable_rectified_2d_image``, which sets its display limits
    - ``merged_orders`` -- the order-merged spectrum, which sets the x limits as it does for the other panels
    - ``caption`` -- the title of the panel. Default ``PANEL_CAPTION``
    - ``waveRange`` -- the ``(lower, upper)`` x limits in nm, in place of the wavelength range of ``merged_orders``.
      Default *None*

    **Return:**

    - ``panel`` -- the axes of the image

    **Raises:**

    - ``ValueError`` -- if the image has no display limits
    """
    import matplotlib
    from astropy.visualization import AsinhStretch, ImageNormalize
    from matplotlib.colors import ListedColormap

    from soxspipe.commonutils.toolkit import _set_wavelength_xlim

    if image.vmin is None or image.vmax is None:
        raise ValueError("the image has no display limits: get it from usable_rectified_2d_image")
    masked = np.ma.masked_where(~_good_cells(image.flux, image.qual), image.flux)
    panel = fig.add_subplot(gridCell)
    panel.pcolormesh(
        image.waveEdges,
        image.slitEdges,
        masked,
        norm=ImageNormalize(vmin=image.vmin, vmax=image.vmax, stretch=AsinhStretch()),
        cmap=matplotlib.colormaps[PANEL_COLOUR_MAP].with_extremes(bad=MASKED_COLOUR),
        rasterized=True,
    )
    isExcluded = _excluded_cells(image.flux, image.qual)
    if isExcluded.any():
        panel.pcolormesh(
            image.waveEdges,
            image.slitEdges,
            np.ma.masked_where(~isExcluded, image.flux),
            cmap=ListedColormap([EXCLUDED_COLOUR]),
            rasterized=True,
        )
    slitLow, slitHigh = float(np.min(image.slitEdges)), float(np.max(image.slitEdges))
    panel.set_ylim(max(-SLIT_DISPLAY_LIMIT, slitLow), min(SLIT_DISPLAY_LIMIT, slitHigh))
    panel.set_ylabel(SLIT_AXIS_LABEL, fontsize=LABEL_FONT_SIZE)
    panel.set_xlabel(WAVELENGTH_AXIS_LABEL, fontsize=LABEL_FONT_SIZE)
    panel.set_title(caption, loc="left", fontsize=CAPTION_FONT_SIZE)
    if waveRange is None:
        _set_wavelength_xlim(panel, merged_orders)
    else:
        panel.set_xlim(*waveRange)
    return panel
