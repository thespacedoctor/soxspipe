#!/usr/bin/env python
"""
*Merge the rectified orders of a SOXS arm into one 2D spectrum on its log grid, flux calibrate it, and write it*

The full-slit rectified orders (see ``image_transformer``) hold one image per order: slit rows by wavelength columns, a
rectified column having a single wavelength. This module joins the orders into one array of slit rows by log-wavelength
bins, for ``FLUX``, ``ERR`` and ``QUAL`` image extensions (the file is written elsewhere).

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
- bit 8, ``QUAL_STACK_REJECTED``: the stack rejected at least one frame in a cell that contributed

Bits 2 and 8 reach an output cell when any input cell that overlaps it with a weight above 0 carries them. No array
that this module returns holds NaN.

Flux calibration is applied column by column with the factors of the 1D flux calibration, through the same formula. A
run with no response stays in counts.

The file (``write_rectified_spectrum``) has an empty primary HDU and the ``FLUX``, ``ERR`` and ``QUAL`` image
extensions of the ESO ``HDUCLASS`` scheme. All three share one WCS: ``AWAV-LOG`` (air wavelength, nm, log-spaced as the
grid of the arm is) by ``SLIT`` (arcsec from the middle of the slit rows). A science spectrum scales ``CRVAL1`` and
``CDELT1`` by ``1 + v / c`` with the velocity of its 1D spectrum. ``FLUX`` and ``ERR`` have a ``BUNIT``.

:Author:
    David Young

:Date Created:
    November 30, 2026
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

import numpy as np

if TYPE_CHECKING:
    import os

    from astropy.io import fits

    from soxspipe.commonutils.barycentric_correction import barycentric_correction
    from soxspipe.commonutils.log_grid_merge import OrderPixels

# THE WORLD COORDINATES OF THE IMAGES: AIR WAVELENGTH ON A LOG GRID (WAVE-LOG WOULD MEAN VACUUM, DY-2256) BY THE
# POSITION ALONG THE SLIT, AND THE FIRST COLUMN IS FITS PIXEL 1
WAVELENGTH_CTYPE = "AWAV-LOG"
WAVELENGTH_UNIT = "nm"
SLIT_CTYPE = "SLIT"
SLIT_UNIT = "arcsec"
FIRST_COLUMN_PIXEL = 1.0

# THE IMAGE EXTENSIONS IN THE ESO HDUCLASS SCHEME (STANDARD V8, SECTION 5.10) AND THE ANCILLARY CATEGORY OF THE FILE
FLUX_EXTNAME = "FLUX"
ERR_EXTNAME = "ERR"
QUAL_EXTNAME = "QUAL"
PRODUCT_CATEGORY = "ANCILLARY.2DSPECTRUM"
HDU_CLASS_CARDS = (
    ("HDUCLASS", "ESO", "Class name (ESO format)"),
    ("HDUDOC", "SDP", "ESO Science Data Products standard"),
    ("HDUVERS", "SDP version 8", "Version number"),
    ("HDUCLAS1", "IMAGE", "Data classification"),
)
# THE UNIT OF FLUX AND ERR: THE ELECTRONS OF AN UNCALIBRATED RUN, OR THE UNIT THE 1D FLUX CALIBRATION GIVES
CALIBRATED_FLUX_UNIT = "erg/(s cm2 Angstrom)"
COUNTS_UNIT = "electron"
# HOW CLOSELY THE WAVELENGTHS OF A SPECTRUM MUST MATCH THE LOG GRID OF ITS STEP, AS A FRACTION
GRID_AGREEMENT_TOLERANCE = 1e-9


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
    - ``stackRejected`` -- *True* for each cell where the stack rejected a frame. Default *None* has no rejected cell
    """

    wavelength: np.ndarray
    flux: np.ndarray
    variance: np.ndarray
    pixelScale: np.ndarray | None = None
    badPixel: np.ndarray | None = None
    stackRejected: np.ndarray | None = None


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
    """

    firstIndex: int
    wavelength: np.ndarray
    flux: np.ndarray
    variance: np.ndarray
    qual: np.ndarray
    joinWavelengths: tuple[float, ...]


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
    images = {"variance": order.variance, "badPixel": order.badPixel, "stackRejected": order.stackRejected}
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
    """*the ``QUAL`` bits of the cells of one slit row of an order, or *None* when no cell carries one*"""
    from soxspipe.commonutils.qual_bits import QUAL_MASKED_PIXEL, QUAL_STACK_REJECTED

    if order.badPixel is None and order.stackRejected is None:
        return None
    columns = len(np.asarray(order.wavelength))
    flags = np.zeros(columns, dtype=np.int64)
    if order.badPixel is not None:
        flags[np.asarray(order.badPixel[row], dtype=bool)] |= QUAL_MASKED_PIXEL
    if order.stackRejected is not None:
        flags[np.asarray(order.stackRejected[row], dtype=bool)] |= QUAL_STACK_REJECTED
    return flags


def _row_pixels(order: RectifiedOrder, pixelScale: np.ndarray, row: int) -> OrderPixels:
    """*one slit row of an order as the pixels of the 1D merge, leaving out the cells that are lost*

    A cell is lost when its flux or variance is not finite, or its variance is negative.
    """
    from soxspipe.commonutils.log_grid_merge import FLUX_KEY, OrderPixels

    flux = np.asarray(order.flux[row], dtype=float)
    variance = np.asarray(order.variance[row], dtype=float)
    return OrderPixels(
        wavelength=np.asarray(order.wavelength, dtype=float),
        pixelScale=pixelScale,
        keep=np.isfinite(flux) & np.isfinite(variance) & (variance >= 0),
        values={FLUX_KEY: flux},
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
      numbers of slit rows, or the joins do not chain the orders from red to blue
    """
    from soxspipe.commonutils.log_grid_merge import FLUX_KEY, merge_orders_on_log_grid
    from soxspipe.commonutils.qual_bits import QUAL_NO_DATA
    from soxspipe.commonutils.toolkit import order_join_key

    if not orders:
        raise ValueError("There is no rectified order to merge.")
    shapes = {number: _check_image_shapes(number, order) for number, order in orders.items()}
    if len({rows for rows, _ in shapes.values()}) != 1:
        raise ValueError(f"The rectified orders need the same number of slit rows, got {shapes}.")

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
    return RectifiedMerged(
        firstIndex=first.firstIndex,
        wavelength=first.wavelength,
        flux=np.vstack([merged.values[FLUX_KEY] for merged in rowMerges]),
        variance=np.vstack([merged.variance for merged in rowMerges]),
        qual=np.vstack([np.where(merged.hasData, merged.flags, QUAL_NO_DATA) for merged in rowMerges]).astype(np.int32),
        joinWavelengths=first.joinWavelengths,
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


def _check_wcs_numbers(stepKms: float, slitRows: int, slitStepArcsec: float) -> None:
    """*raise ``ValueError`` unless the steps are positive finite numbers and there is at least one slit row*"""
    if not (np.isfinite(stepKms) and stepKms > 0):
        raise ValueError(f"The log-wavelength step needs to be a positive, finite number of km/s, got {stepKms!r}.")
    if slitRows < 1:
        raise ValueError(f"The 2D spectrum needs at least 1 slit row, got {slitRows!r} slit rows.")
    if not (np.isfinite(slitStepArcsec) and slitStepArcsec > 0):
        raise ValueError(f"The slit step needs to be a positive, finite number of arcsec, got {slitStepArcsec!r}.")


def rectified_wcs_cards(
    firstIndex: int,
    stepKms: float,
    slitRows: int,
    slitStepArcsec: float,
    correction: barycentric_correction | None = None,
) -> list[tuple[str, Any, str]]:
    """*the WCS cards of the images of a 2D spectrum: an ``AWAV-LOG`` wavelength axis by a ``SLIT`` axis*

    Axis 1 is the log-wavelength grid of the arm. Its first column is FITS pixel 1, at the wavelength of grid point
    ``firstIndex``. With ``CRVAL1`` the wavelength of that point, a FITS ``-LOG`` axis puts pixel ``p`` at
    ``CRVAL1 * exp(CDELT1 / CRVAL1 * (p - 1))``, so ``CDELT1 = CRVAL1 * step / c`` reproduces the grid point
    ``1000 * exp((firstIndex + p - 1) * step / c)``, the definition of ``log_wavelength_grid``.

    Axis 2 is the slit, in arcsec from the middle of the slit rows. The rows are centred on 0 as the full-slit grid of
    ``image_transformer`` is, so the centre of row ``i`` (counting from 0) is ``(i - (rows - 1) / 2) * step``.

    A barycentric correction multiplies every wavelength by ``1 + v / c``, which multiplies ``CRVAL1`` and ``CDELT1``
    by that factor and leaves their ratio, and so the log grid, as it was. Give the correction that was applied to the
    1D spectrum (``apply_barycentric_correction`` returns it). Give none for a spectrum that stays topocentric.

    **Key Arguments:**

    - ``firstIndex`` -- the grid index of the first bin
    - ``stepKms`` -- the step of the log-wavelength grid in km/s, per bin (the binning is already in it)
    - ``slitRows`` -- the number of slit rows
    - ``slitStepArcsec`` -- the width of a slit row in arcsec
    - ``correction`` -- the ``barycentric_correction`` applied to the 1D spectrum. Default *None*

    **Return:**

    - ``cards`` -- ``(keyword, value, comment)`` tuples

    **Usage:**

    ```python
    cards = rectified_wcs_cards(spectrum.firstIndex, stepKms, spectrum.flux.shape[0], slitStepArcsec, correction)
    ```

    **Raises:**

    - ``ValueError`` -- if a step is not a positive finite number or there is no slit row
    """
    from soxspipe.commonutils.barycentric_correction import BARYCENTRIC_FRAME, SPECSYS_CARD, TOPOCENTRIC_FRAME
    from soxspipe.commonutils.log_wavelength_grid import _velocity_fraction, grid_wavelength

    _check_wcs_numbers(stepKms, slitRows, slitStepArcsec)
    factor = 1.0 if correction is None else correction.wavelengthFactor
    refWavelength = float(grid_wavelength(firstIndex, stepKms)) * factor
    frame = TOPOCENTRIC_FRAME if correction is None else BARYCENTRIC_FRAME
    return [
        ("CTYPE1", WAVELENGTH_CTYPE, "Air wavelength, logarithmic"),
        ("CUNIT1", WAVELENGTH_UNIT, "Wavelength unit"),
        ("CRPIX1", FIRST_COLUMN_PIXEL, "Reference pixel: the first column"),
        ("CRVAL1", refWavelength, "[nm] Wavelength of the reference pixel"),
        ("CDELT1", refWavelength * _velocity_fraction(stepKms), "[nm] CRVAL1 * log step"),
        ("CTYPE2", SLIT_CTYPE, "Position along the slit"),
        ("CUNIT2", SLIT_UNIT, "Slit position unit"),
        ("CRPIX2", (slitRows + 1) / 2, "Reference pixel: the middle of the rows"),
        ("CRVAL2", 0.0, "[arcsec] Slit position of the reference pixel"),
        ("CDELT2", float(slitStepArcsec), "[arcsec] Width of a slit row"),
        (SPECSYS_CARD, frame, "Reference frame of the wavelengths"),
    ]


def _check_spectrum(spectrum: RectifiedSpectrum, stepKms: float) -> None:
    """*raise ``ValueError`` unless the images agree in shape, hold no NaN and sit on the log grid of the step*

    **Key Arguments:**

    - ``spectrum`` -- the 2D spectrum
    - ``stepKms`` -- the step of the log-wavelength grid in km/s, per bin

    **Raises:**

    - ``ValueError`` -- if ``flux``, ``err`` and ``qual`` are not three images of one shape, the wavelengths are not
      one for each column, a value of ``flux`` or ``err`` is not finite, or the wavelengths are not the grid points
      from ``firstIndex`` with the step
    """
    from soxspipe.commonutils.log_wavelength_grid import grid_wavelength

    shapes = {
        name: np.shape(image)
        for name, image in (("flux", spectrum.flux), ("err", spectrum.err), ("qual", spectrum.qual))
    }
    if np.ndim(spectrum.flux) != 2 or len(set(shapes.values())) != 1:
        raise ValueError(
            f"The flux, err and qual images need the same 2D shape (slit rows, bins), got shapes {shapes}."
        )
    columns = shapes["flux"][1]
    wavelength = np.asarray(spectrum.wavelength, dtype=float)
    if wavelength.shape != (columns,):
        raise ValueError(f"The spectrum has {wavelength.size} wavelengths for {columns} columns.")
    if not (np.all(np.isfinite(spectrum.flux)) and np.all(np.isfinite(spectrum.err))):
        raise ValueError("The flux or err image holds a value that is not finite. A 2D spectrum holds no NaN.")
    grid = grid_wavelength(spectrum.firstIndex + np.arange(columns), stepKms)
    if not np.allclose(wavelength, grid, rtol=GRID_AGREEMENT_TOLERANCE, atol=0):
        raise ValueError(
            f"The wavelengths of the spectrum are not the points of the log-wavelength grid that start at index "
            f"{spectrum.firstIndex} with a step of {stepKms} km/s. Give the step of the grid that made the spectrum."
        )


def _primary_header(
    header: fits.Header, fileName: str, isCalibrated: bool, correction: barycentric_correction | None
) -> fits.Header:
    """*the primary header of the 2D file: the given header on a copy, with the cards of the 2D product*

    **Key Arguments:**

    - ``header`` -- the header to start from, such as that of the Phase 3 product. It is not changed
    - ``fileName`` -- the name of the file, for ``ORIGFILE``
    - ``isCalibrated`` -- whether a response was applied
    - ``correction`` -- the correction applied to the wavelengths, or *None* when they are topocentric

    **Return:**

    - ``primary`` -- the header with ``PRODCATG``, ``ORIGFILE``, ``FLUXCAL`` and ``SPECSYS``, with the velocity cards of
      ``correction`` when there is one, and with no ``EXTNAME``
    """
    import copy

    from soxspipe.commonutils.barycentric_correction import (
        BARYCENTRIC_FRAME,
        SPECSYS_CARD,
        SPECSYS_COMMENT,
        TOPOCENTRIC_FRAME,
        velocity_cards,
    )
    from soxspipe.commonutils.fits_headers import set_header_card
    from soxspipe.commonutils.phase3 import FLUXCAL_ABSOLUTE, FLUXCAL_UNCALIBRATED

    primary = copy.deepcopy(header)
    primary.remove("EXTNAME", ignore_missing=True, remove_all=True)
    fluxCal = FLUXCAL_ABSOLUTE if isCalibrated else FLUXCAL_UNCALIBRATED
    frame = TOPOCENTRIC_FRAME if correction is None else BARYCENTRIC_FRAME
    set_header_card(primary, "PRODCATG", PRODUCT_CATEGORY, "Data product category")
    set_header_card(primary, "ORIGFILE", fileName, "File name of this product")
    set_header_card(primary, "FLUXCAL", fluxCal, "Flux calibration status")
    set_header_card(primary, SPECSYS_CARD, frame, SPECSYS_COMMENT)
    for keyword, value, comment in velocity_cards(correction) if correction is not None else []:
        set_header_card(primary, keyword, value, comment)
    return primary


def _image_hdu(
    name: str,
    data: np.ndarray,
    kind: str,
    subtype: str | None,
    links: dict[str, str],
    unit: str | None,
    wcsCards: list[tuple[str, Any, str]],
) -> fits.ImageHDU:
    """*one image extension: its data, ``HDUCLASS`` cards, links to the other images, ``BUNIT`` and WCS*

    **Key Arguments:**

    - ``name`` -- the ``EXTNAME``
    - ``data`` -- the image
    - ``kind`` -- the ``HDUCLAS2`` value (``DATA``, ``ERROR`` or ``QUALITY``)
    - ``subtype`` -- the ``HDUCLAS3`` value, the error or quality type, or *None* for none
    - ``links`` -- the pointer cards (``SCIDATA``, ``ERRDATA``, ``QUALDATA``) to the other images
    - ``unit`` -- the ``BUNIT``, or *None* for no ``BUNIT``
    - ``wcsCards`` -- the WCS cards, the same for every image

    **Return:**

    - ``hdu`` -- the image extension
    """
    from astropy.io import fits

    from soxspipe.commonutils.fits_headers import set_header_card

    hdu = fits.ImageHDU(data=data, name=name)
    for keyword, value, comment in (*HDU_CLASS_CARDS, ("HDUCLAS2", kind, "Content of this extension")):
        set_header_card(hdu.header, keyword, value, comment)
    if subtype is not None:
        set_header_card(hdu.header, "HDUCLAS3", subtype, f"{kind.capitalize()} type")
    for keyword, value in links.items():
        set_header_card(hdu.header, keyword, value, "Pointer to the extension with this content")
    if unit is not None:
        set_header_card(hdu.header, "BUNIT", unit, "Physical unit of the array values")
    for keyword, value, comment in wcsCards:
        set_header_card(hdu.header, keyword, value, comment)
    return hdu


def rectified_hdulist(
    spectrum: RectifiedSpectrum,
    header: fits.Header,
    fileName: str,
    stepKms: float,
    slitStepArcsec: float,
    correction: barycentric_correction | None = None,
) -> fits.HDUList:
    """*the FITS file of a 2D spectrum: an empty primary HDU and the ``FLUX``, ``ERR`` and ``QUAL`` images*

    The images follow the ESO ``HDUCLASS`` scheme and share one WCS (see ``rectified_wcs_cards``). ``FLUX`` and ``ERR``
    have a ``BUNIT``: the flux unit of the calibrated 1D spectrum, or electrons for a run with no response. ``QUAL`` has
    none. The primary header is ``header`` with ``PRODCATG = 'ANCILLARY.2DSPECTRUM'``, ``ORIGFILE``, ``FLUXCAL``,
    ``SPECSYS`` and, for a barycentric spectrum, the velocity cards.

    **Key Arguments:**

    - ``spectrum`` -- the ``RectifiedSpectrum``, flux calibrated or in electrons
    - ``header`` -- the header to start the primary header from, such as that of the Phase 3 product. It is not changed
    - ``fileName`` -- the name of the file, for ``ORIGFILE``
    - ``stepKms`` -- the step of the log-wavelength grid of the spectrum in km/s per bin (see ``grid_step_kms``)
    - ``slitStepArcsec`` -- the width of a slit row in arcsec, the step the rows were rectified with
    - ``correction`` -- the barycentric correction applied to the 1D spectrum of the same product, which scales the
      wavelength axis. Default *None*, for a spectrum that stays topocentric: a standard star, or a stare ``_F<n>``
      spectrum, even when it is not stacked

    **Return:**

    - ``hdus`` -- the ``HDUList``

    **Usage:**

    ```python
    hdus = rectified_hdulist(spectrum, header, fileName, stepKms, slitStepArcsec, correction)
    ```

    **Raises:**

    - ``ValueError`` -- if the spectrum is not valid (see ``_check_spectrum``) or a step is not a positive number
    """
    from astropy.io import fits

    _check_spectrum(spectrum, stepKms)
    slitRows = np.shape(spectrum.flux)[0]
    wcsCards = rectified_wcs_cards(spectrum.firstIndex, stepKms, slitRows, slitStepArcsec, correction)
    unit = CALIBRATED_FLUX_UNIT if spectrum.isCalibrated else COUNTS_UNIT
    images = [
        _image_hdu(
            FLUX_EXTNAME,
            np.asarray(spectrum.flux, dtype=np.float64),
            "DATA",
            None,
            {"ERRDATA": ERR_EXTNAME, "QUALDATA": QUAL_EXTNAME},
            unit,
            wcsCards,
        ),
        _image_hdu(
            ERR_EXTNAME,
            np.asarray(spectrum.err, dtype=np.float64),
            "ERROR",
            "RMSE",
            {"SCIDATA": FLUX_EXTNAME, "QUALDATA": QUAL_EXTNAME},
            unit,
            wcsCards,
        ),
        _image_hdu(
            QUAL_EXTNAME,
            np.asarray(spectrum.qual, dtype=np.int32),
            "QUALITY",
            "FLAG32BIT",
            {"SCIDATA": FLUX_EXTNAME, "ERRDATA": ERR_EXTNAME},
            None,
            wcsCards,
        ),
    ]
    primary = fits.PrimaryHDU(header=_primary_header(header, fileName, spectrum.isCalibrated, correction))
    return fits.HDUList([primary, *images])


def write_rectified_spectrum(
    spectrum: RectifiedSpectrum,
    header: fits.Header,
    filePath: str | os.PathLike[str],
    stepKms: float,
    slitStepArcsec: float,
    correction: barycentric_correction | None = None,
) -> None:
    """*write a 2D spectrum to a FITS file, replacing a file that is already there*

    The write is atomic: a failed write leaves no partial file, and the old file stays. See ``rectified_hdulist`` for
    the layout. The name of the file, from ``spectrum_names.rectified_2d_file_name``, is the ``ORIGFILE``.

    **Key Arguments:**

    - ``spectrum`` -- the ``RectifiedSpectrum``
    - ``header`` -- the header to start the primary header from. It is not changed
    - ``filePath`` -- the path of the file, ``<ph3 stem>_2D.fits`` or ``<ph3 stem>_2D_NOSKYSUB.fits``
    - ``stepKms`` -- the step of the log-wavelength grid of the spectrum in km/s per bin
    - ``slitStepArcsec`` -- the width of a slit row in arcsec
    - ``correction`` -- the barycentric correction applied to the 1D spectrum of the same product. Default *None*

    **Usage:**

    ```python
    write_rectified_spectrum(spectrum, header, filePath, stepKms, slitStepArcsec, correction)
    ```

    **Raises:**

    - ``ValueError`` -- if the spectrum is not valid. No file is written
    """
    import os

    from soxspipe.commonutils.atomic_fits import write_hdulist_atomically

    hdus = rectified_hdulist(spectrum, header, os.path.basename(str(filePath)), stepKms, slitStepArcsec, correction)
    write_hdulist_atomically(hdus, filePath, checksum=True, overwrite=True)
