#!/usr/bin/env python
"""
*Merge the rectified orders of a SOXS arm into one 2D spectrum on its log grid and flux calibrate it*

The full-slit rectified orders (see ``image_transformer``) hold one image per order: slit rows by wavelength columns, a
rectified column having a single wavelength. This module joins the orders into one array of slit rows by log-wavelength
bins, for ``FLUX``, ``ERR`` and ``QUAL`` image extensions (``rectified_spectrum_file`` writes the file).

The merge is the 1D merge, row by row. Each slit row goes through ``log_grid_merge.merge_orders_on_log_grid`` with the
join wavelengths the 1D spectrum used (the ``orderJoins`` that ``horne_extraction`` returns from its merge), so every
row has the same grid, the same cuts at the same joins and the same flux-conserving resampling with normalized
overlap weights as the 1D spectrum. The variance of a cell is the sum of the squared weights times the pixel variances
(Sum w^2 sigma^2). The caller supplies the variance of each rectified cell already built from squared weights
(``image_transformer.cache_image`` with ``squaredWeights``).

``QUAL`` uses the 1D bit meanings (see ``qual_bits``), except the slit-edge bit, which 2D does not use:

- bit 1, ``QUAL_NO_DATA``: no pixel is left for the cell (off the order, in a gap between orders, outside the slit grid,
  past the response range), or none of its pixels is finite. The cell holds flux 0 and error 0
- bit 2, ``QUAL_MASKED_PIXEL``: a bad pixel contributed to the cell
- bit 8, ``QUAL_STACK_REJECTED``: the stack clip removed more than half of the contributing frames of the cell

Bit 2 reaches an output cell when any input cell that overlaps it with a weight above 0 carries it. Bit 8 comes from
the frame counts: each input cell holds the number of frames the clip removed and the number that contributed, the two
counts are resampled to the output cell like the flux, and the output cell has bit 8 when its clipped frames are more
than half of its contributing frames (see ``stack_rejected_cells``). A caller that adds the counts of several spectra
takes the same test on the sums. No array that this module returns holds NaN.

Flux calibration is applied column by column with the factors of the 1D flux calibration, through the same formula. A
run with no response stays in counts.

:Author:
    David Young

:Date Created:
    November 30, 2026
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from soxspipe.commonutils.log_grid_merge import OrderPixels

# A CELL IS STACK-REJECTED WHEN MORE THAN THIS FRACTION OF ITS CONTRIBUTING FRAMES WERE CLIPPED
CLIPPED_FRACTION_LIMIT = 0.5
# A MEAN OF EXACTLY HALF CAN COME OUT A ROUNDING ERROR ABOVE IT, SO THE LIMIT HAS THIS MARGIN
CLIPPED_FRACTION_MARGIN = 1e-6
# THE NAMES OF THE FRAME COUNTS IN THE VALUES THAT THE LOG-GRID MERGE RESAMPLES
CLIPPED_KEY = "clippedFrames"
CONTRIBUTING_KEY = "contributingFrames"


@dataclass(frozen=True)
class RectifiedOrder:
    """*the rectified full-slit image of one order*

    All the images have the shape ``(slit rows, wavelength columns)``.

    **Key Arguments:**

    - ``wavelength`` -- the wavelength at the centre of each column (nm), with the sky shift applied
    - ``flux`` -- the flat-fielded counts of each cell (electrons)
    - ``variance`` -- the variance of each cell, built from squared weights (Sum w^2 sigma^2)
    - ``pixelScale`` -- the width of each column in wavelength (nm). Default *None* takes the half difference of the
      neighbouring column wavelengths as the extraction does, which leaves the two end columns out
    - ``badPixel`` -- *True* for each cell a bad pixel contributed to. Default *None* has no bad cell
    - ``clippedFrames`` -- the number of frames the sigma clip of the stack removed in each cell, the area-weighted mean
      over its pixels. Default *None* has no clipped frame, and needs ``contributingFrames`` to be *None* too
    - ``contributingFrames`` -- the number of frames that went into the clip in each cell, the area-weighted mean over
      its pixels. A frame that an input mask left out does not count. Default *None*
    """

    wavelength: np.ndarray
    flux: np.ndarray
    variance: np.ndarray
    pixelScale: np.ndarray | None = None
    badPixel: np.ndarray | None = None
    clippedFrames: np.ndarray | None = None
    contributingFrames: np.ndarray | None = None


@dataclass(frozen=True)
class RectifiedMerged:
    """*the merged rectified orders on the log-wavelength grid, in counts*

    **Key Arguments:**

    - ``firstIndex`` -- the grid index of the first bin
    - ``wavelength`` -- the grid point of each bin (nm), one per column
    - ``flux`` -- the flux of each cell (electrons), shape ``(slit rows, bins)``, 0 where ``qual`` has bit 1
    - ``variance`` -- the variance of each cell, 0 where ``qual`` has bit 1
    - ``qual`` -- the ``QUAL`` bits of each cell, ``int32``
    - ``joinWavelengths`` -- the wavelength (nm) of each join after it was snapped to a bin edge, from red to blue
    - ``clippedFrames`` -- the frames the stack clip removed in each cell, 0 where ``qual`` has bit 1. Default *None*
      when the orders carried no counts
    - ``contributingFrames`` -- the frames that went into the clip in each cell, 0 where ``qual`` has bit 1. Default
      *None* when the orders carried no counts. A merge of several spectra holds the sum of their counts
    """

    firstIndex: int
    wavelength: np.ndarray
    flux: np.ndarray
    variance: np.ndarray
    qual: np.ndarray
    joinWavelengths: tuple[float, ...]
    clippedFrames: np.ndarray | None = None
    contributingFrames: np.ndarray | None = None


def stack_rejected_cells(clippedFrames: np.ndarray, contributingFrames: np.ndarray) -> np.ndarray:
    """*the cells where the stack clip removed more than half of the contributing frames*

    **Key Arguments:**

    - ``clippedFrames`` -- the frames the clip removed in each cell
    - ``contributingFrames`` -- the frames that went into the clip in each cell

    **Return:**

    - ``isRejected`` -- boolean image, *True* where the clipped frames are more than ``CLIPPED_FRACTION_LIMIT`` of the
      contributing frames. A cell with no contributing frame is not rejected
    """
    limit = CLIPPED_FRACTION_LIMIT + CLIPPED_FRACTION_MARGIN
    return np.asarray(clippedFrames, dtype=float) > limit * np.asarray(contributingFrames, dtype=float)


def _order_sequence(orderNumbers: set[int], orderJoins: Mapping[str, float]) -> tuple[list[int], list[tuple[int, int]]]:
    """*the orders from red to blue, and the pairs of neighbouring orders, that the 1D joins chain together*

    **Key Arguments:**

    - ``orderNumbers`` -- the orders that were rectified
    - ``orderJoins`` -- the join wavelength of each pair of neighbouring orders, keyed ``"<red>-<blue>"``

    **Return:**

    - ``sequence`` -- the order numbers from the reddest to the bluest
    - ``pairs`` -- the ``(red order, blue order)`` pairs in the same order. Empty for a single order

    **Raises:**

    - ``ValueError`` -- if the joins do not chain exactly the given orders from red to blue
    """
    from soxspipe.commonutils.toolkit import parse_order_join_key

    pairs = [parse_order_join_key(key) for key in orderJoins]
    if not pairs and len(orderNumbers) == 1:
        return list(orderNumbers), []
    blueOf = dict(pairs)
    blues = {blue for _, blue in pairs}
    starts = set(blueOf) - blues
    isChain = len(blueOf) == len(pairs) == len(blues) and len(starts) == 1
    ordered = []
    if isChain:
        red = next(iter(starts))
        while red in blueOf:
            ordered.append((red, blueOf[red]))
            red = blueOf[red]
    sequence = [ordered[0][0], *[blue for _, blue in ordered]] if ordered else []
    if len(ordered) != len(pairs) or set(sequence) != orderNumbers:
        raise ValueError(
            f"The order joins {sorted(orderJoins)} do not chain the rectified orders {sorted(orderNumbers)} from red "
            "to blue. The 2D spectrum needs the joins of the 1D merge, one for each pair of neighbouring orders."
        )
    return sequence, ordered


def _check_image_shapes(number: int, order: RectifiedOrder) -> tuple[int, int]:
    """*check that the images and the wavelengths of an order agree in shape, and return the shape*

    **Key Arguments:**

    - ``number`` -- the order number, for the error message
    - ``order`` -- the rectified order

    **Return:**

    - ``shape`` -- the number of slit rows and wavelength columns

    **Raises:**

    - ``ValueError`` -- if an image does not have one cell for each slit row and column, or the wavelength or pixel
      scale does not have one value for each column
    """
    flux = np.asarray(order.flux)
    if flux.ndim != 2:
        raise ValueError(f"Order {number}: the flux image needs 2 dimensions (slit rows, columns), got {flux.ndim}.")
    columns = len(np.asarray(order.wavelength))
    images = {
        "variance": order.variance,
        "badPixel": order.badPixel,
        "clippedFrames": order.clippedFrames,
        "contributingFrames": order.contributingFrames,
    }
    if (order.clippedFrames is None) != (order.contributingFrames is None):
        raise ValueError(f"Order {number}: clippedFrames and contributingFrames are needed together.")
    for name, image in images.items():
        if image is not None and np.shape(image) != flux.shape:
            raise ValueError(f"Order {number}: {name} has the shape {np.shape(image)}, the flux has {flux.shape}.")
    if flux.shape[1] != columns:
        raise ValueError(f"Order {number}: the flux has {flux.shape[1]} columns, but there are {columns} wavelengths.")
    if order.pixelScale is not None and len(np.asarray(order.pixelScale)) != columns:
        raise ValueError(f"Order {number}: the pixel scale needs one value for each of the {columns} columns.")
    return flux.shape


def _pixel_scale(order: RectifiedOrder) -> np.ndarray:
    """*the width of each column of an order (nm): the one given, or the central difference of the wavelengths*"""
    from soxspipe.commonutils.image_transformer import _column_pixel_scale_nm

    if order.pixelScale is not None:
        return np.asarray(order.pixelScale, dtype=float)
    return _column_pixel_scale_nm(np.asarray(order.wavelength, dtype=float))


def _row_flags(order: RectifiedOrder, row: int) -> np.ndarray | None:
    """*the ``QUAL`` bits of the cells of one slit row of an order, or *None* when no cell carries one*

    Bit 8 is not here: it comes from the merged frame counts.
    """
    from soxspipe.commonutils.qual_bits import QUAL_MASKED_PIXEL

    if order.badPixel is None:
        return None
    flags = np.zeros(len(np.asarray(order.wavelength)), dtype=np.int64)
    flags[np.asarray(order.badPixel[row], dtype=bool)] |= QUAL_MASKED_PIXEL
    return flags


def _row_pixels(order: RectifiedOrder, pixelScale: np.ndarray, row: int) -> OrderPixels:
    """*one slit row of an order as the pixels of the 1D merge, leaving out the cells that are lost*

    A cell is lost when its flux or variance is not finite, or its variance is negative.
    """
    from soxspipe.commonutils.log_grid_merge import FLUX_KEY, OrderPixels

    flux = np.asarray(order.flux[row], dtype=float)
    variance = np.asarray(order.variance[row], dtype=float)
    values = {FLUX_KEY: flux}
    if order.clippedFrames is not None:
        values[CLIPPED_KEY] = np.asarray(order.clippedFrames[row], dtype=float)
        values[CONTRIBUTING_KEY] = np.asarray(order.contributingFrames[row], dtype=float)
    return OrderPixels(
        wavelength=np.asarray(order.wavelength, dtype=float),
        pixelScale=pixelScale,
        keep=np.isfinite(flux) & np.isfinite(variance) & (variance >= 0),
        values=values,
        variance=variance,
        flags=_row_flags(order, row),
    )


def merge_rectified_orders(
    orders: Mapping[int, RectifiedOrder], orderJoins: Mapping[str, float], stepKms: float
) -> RectifiedMerged:
    """*merge the rectified orders onto the log-wavelength grid at the joins of the 1D merge*

    **Key Arguments:**

    - ``orders`` -- the rectified order of each order number. Every order has the same number of slit rows
    - ``orderJoins`` -- the join wavelength (nm) of each pair of neighbouring orders, keyed ``"<red>-<blue>"``: the
      ``orderJoins`` the 1D merge returned, so the 2D and 1D spectra are cut at the same wavelengths. Empty for a
      single order
    - ``stepKms`` -- the step of the log-wavelength grid in km/s

    **Return:**

    - ``merged`` -- the ``RectifiedMerged`` array of slit rows by bins, in counts

    **Usage:**

    ```python
    merged = merge_rectified_orders(rectifiedOrders, orderJoins, stepKms)
    ```

    **Raises:**

    - ``ValueError`` -- if there is no order, the images of an order do not agree in shape, the orders have different
      numbers of slit rows, only some of the orders carry frame counts, or the joins do not chain the orders from red
      to blue
    """
    from soxspipe.commonutils.log_grid_merge import FLUX_KEY, merge_orders_on_log_grid
    from soxspipe.commonutils.qual_bits import QUAL_NO_DATA, QUAL_STACK_REJECTED
    from soxspipe.commonutils.toolkit import order_join_key

    if not orders:
        raise ValueError("There is no rectified order to merge.")
    shapes = {number: _check_image_shapes(number, order) for number, order in orders.items()}
    if len({rows for rows, _ in shapes.values()}) != 1:
        raise ValueError(f"The rectified orders need the same number of slit rows, got {shapes}.")
    if len({order.clippedFrames is None for order in orders.values()}) != 1:
        raise ValueError("The frame counts are needed for every order or for none.")

    sequence, pairs = _order_sequence(set(orders), orderJoins)
    joinWavelengths = [orderJoins[order_join_key(red, blue)] for red, blue in pairs]
    pixelScales = {number: _pixel_scale(orders[number]) for number in sequence}

    rowMerges = [
        merge_orders_on_log_grid(
            [_row_pixels(orders[number], pixelScales[number], row) for number in sequence], joinWavelengths, stepKms
        )
        for row in range(shapes[sequence[0]][0])
    ]
    first = rowMerges[0]
    qual = np.vstack([np.where(merged.hasData, merged.flags, QUAL_NO_DATA) for merged in rowMerges])
    hasCounts = CLIPPED_KEY in first.values
    clipped = np.vstack([merged.values[CLIPPED_KEY] for merged in rowMerges]) if hasCounts else None
    contributing = np.vstack([merged.values[CONTRIBUTING_KEY] for merged in rowMerges]) if hasCounts else None
    if hasCounts:
        qual = np.where(stack_rejected_cells(clipped, contributing), qual | QUAL_STACK_REJECTED, qual)
    return RectifiedMerged(
        firstIndex=first.firstIndex,
        wavelength=first.wavelength,
        flux=np.vstack([merged.values[FLUX_KEY] for merged in rowMerges]),
        variance=np.vstack([merged.variance for merged in rowMerges]),
        qual=qual.astype(np.int32),
        joinWavelengths=first.joinWavelengths,
        clippedFrames=clipped,
        contributingFrames=contributing,
    )


@dataclass(frozen=True)
class RectifiedSpectrum:
    """*the 2D spectrum of an arm, ready to be written as ``FLUX``, ``ERR`` and ``QUAL`` images*

    **Key Arguments:**

    - ``firstIndex`` -- the grid index of the first bin
    - ``wavelength`` -- the grid point of each bin (nm), one per column, in the frame of the extraction
    - ``flux`` -- the flux of each cell, shape ``(slit rows, bins)``. Flux calibrated (erg/s/cm2/Angstrom, as in the
      1D spectrum) or, when ``isCalibrated`` is *False*, the flat-fielded counts (electrons). 0 where ``qual`` has bit 1
    - ``err`` -- the error (the standard deviation) of each cell, in the units of ``flux``, 0 where ``qual`` has bit 1
    - ``qual`` -- the ``QUAL`` bits of each cell, ``int32``
    - ``isCalibrated`` -- *True* when a response was applied
    - ``joinWavelengths`` -- the wavelength (nm) of each join after it was snapped to a bin edge, from red to blue
    """

    firstIndex: int
    wavelength: np.ndarray
    flux: np.ndarray
    err: np.ndarray
    qual: np.ndarray
    isCalibrated: bool
    joinWavelengths: tuple[float, ...]


def _spectrum_without_nan(
    merged: RectifiedMerged, flux: np.ndarray, err: np.ndarray, isCalibrated: bool
) -> RectifiedSpectrum:
    """*the spectrum with flux 0, error 0 and ``QUAL`` bit 1 in every cell that has no data or no finite value*

    **Key Arguments:**

    - ``merged`` -- the merged rectified orders, which give the grid and the bits
    - ``flux`` -- the flux of each cell
    - ``err`` -- the error of each cell
    - ``isCalibrated`` -- whether a response was applied

    **Return:**

    - ``spectrum`` -- the ``RectifiedSpectrum``, with no NaN
    """
    from soxspipe.commonutils.qual_bits import QUAL_NO_DATA

    isNoData = ((merged.qual & QUAL_NO_DATA) > 0) | ~np.isfinite(flux) | ~np.isfinite(err)
    return RectifiedSpectrum(
        firstIndex=merged.firstIndex,
        wavelength=merged.wavelength,
        flux=np.where(isNoData, 0.0, flux),
        err=np.where(isNoData, 0.0, err),
        qual=np.where(isNoData, merged.qual | QUAL_NO_DATA, merged.qual).astype(np.int32),
        isCalibrated=isCalibrated,
        joinWavelengths=merged.joinWavelengths,
    )


def counts_spectrum(merged: RectifiedMerged) -> RectifiedSpectrum:
    """*the merged 2D spectrum of a run with no response: ``FLUX`` and ``ERR`` stay in counts*

    As in the 1D spectrum of an uncalibrated run, the counts are copied into ``FLUX`` and ``ERR``.

    **Key Arguments:**

    - ``merged`` -- the merged rectified orders

    **Return:**

    - ``spectrum`` -- the ``RectifiedSpectrum`` in electrons, with ``isCalibrated`` *False*

    **Usage:**

    ```python
    spectrum = counts_spectrum(merged)
    ```
    """
    with np.errstate(invalid="ignore"):
        err = np.sqrt(merged.variance)
    return _spectrum_without_nan(merged, merged.flux, err, isCalibrated=False)


def _column_factors(name: str, factors: np.ndarray | float, columns: int, allowScalar: bool) -> np.ndarray:
    """*the factors of the columns as an array of the shape of one slit row, or as the scalar the 1D calibration uses*

    **Key Arguments:**

    - ``name`` -- the name of the factors, for the error message
    - ``factors`` -- one factor for each column, or one number for all of them
    - ``columns`` -- the number of columns
    - ``allowScalar`` -- whether one number for all the columns is accepted

    **Return:**

    - ``factors`` -- the factors as floats

    **Raises:**

    - ``ValueError`` -- if the factors are not one for each column (or a single number, when that is allowed)
    """
    array = np.asarray(factors, dtype=float)
    if array.ndim == 0 and allowScalar:
        return array
    if array.shape != (columns,):
        raise ValueError(
            f"The {name} factors need one value for each of the {columns} columns, got shape {array.shape}."
        )
    return array


def _check_calibration_numbers(exposureTime: float, binning: int) -> None:
    """*raise ``ValueError`` unless the exposure time is positive and finite and the binning is a whole number >= 1*"""
    if not (np.isfinite(exposureTime) and exposureTime > 0):
        raise ValueError(f"The exposure time needs to be a positive, finite number of seconds, got {exposureTime!r}.")
    if not (np.isfinite(binning) and float(binning).is_integer() and binning >= 1):
        raise ValueError(
            f"The binning along the dispersion axis needs to be a whole number of 1 or more, got {binning!r}."
        )


def flux_calibrate_rectified(
    merged: RectifiedMerged,
    responseFactors: np.ndarray,
    extinctionFactors: np.ndarray | float,
    exposureTime: float,
    binning: int = 1,
) -> RectifiedSpectrum:
    """*flux calibrate the merged 2D spectrum column by column with the 1D response*

    The counts of each cell (and the error, the square root of the variance) go through the formula of the 1D flux
    calibration (``flux_calibration``): they are scaled to counts per unbinned pixel, divided by the exposure time and
    multiplied by the extinction and response factors of the cell's column. A column has one wavelength, so every slit
    row of it takes the same factors. A cell with no data stays 0. A cell whose factors give a value that is not finite,
    such as a column past the response range, gets flux 0, error 0 and ``QUAL`` bit 1.

    **Key Arguments:**

    - ``merged`` -- the merged rectified orders
    - ``responseFactors`` -- the response factor of each column (see ``flux_calibration.load_response_factors`` on
      ``merged.wavelength``). NaN outside the response curve
    - ``extinctionFactors`` -- the extinction correction factor of each column, or one number for all of them (the NIR)
    - ``exposureTime`` -- the exposure time of one frame (s), as the 1D calibration uses
    - ``binning`` -- the detector binning along the dispersion axis. Default *1*

    **Return:**

    - ``spectrum`` -- the calibrated ``RectifiedSpectrum``, with ``isCalibrated`` *True*

    **Usage:**

    ```python
    spectrum = flux_calibrate_rectified(merged, responseFactors, extinctionFactors, exposureTime, binning)
    ```

    **Raises:**

    - ``ValueError`` -- if the exposure time or binning is not valid, or the factors do not match the columns
    """
    from soxspipe.commonutils.flux_calibration import _calculate_flux_calibration

    _check_calibration_numbers(exposureTime, binning)
    columns = len(merged.wavelength)
    response = _column_factors("response", responseFactors, columns, allowScalar=False)
    extinction = _column_factors("extinction", extinctionFactors, columns, allowScalar=True)

    with np.errstate(invalid="ignore"):
        flux = _calculate_flux_calibration(merged.flux / binning, exposureTime, response, extinction)
        err = _calculate_flux_calibration(np.sqrt(merged.variance) / binning, exposureTime, response, extinction)
    return _spectrum_without_nan(merged, flux, err, isCalibrated=True)
