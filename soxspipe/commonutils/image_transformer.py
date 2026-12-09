#!/usr/bin/env python
"""
*Using a 2D dispersion image map, transform a SOXS data frame from xy detector pixel space to wavelength-slit position space.*

:Author:
    David Young

:Date Created:
    June 22, 2026
"""

from __future__ import annotations

import os

os.environ["TERM"] = "vt100"

from collections.abc import Mapping
from typing import TYPE_CHECKING, Any

import numba

# NUMPY/NUMBA IMPORTED AT MODULE SCOPE (NOT METHOD-LOCAL) SO THE @numba.njit
# DECORATORS BELOW ARE EVALUATED ONCE AT IMPORT TIME
import numpy as np

from .base_util import base_util

if TYPE_CHECKING:
    import pandas as pd

    from soxspipe.commonutils.telluric_correction import telluric_correction

# DEGREE OF THE PER-ORDER POLYNOMIAL FIT OF SLIT POSITION VS WAVELENGTH USED TO
# CENTRE THE RECTIFIED SLIT GRID ON THE OBJECT TRACE (CAPPED TO nValid - 1 WHEN
# AN ORDER HAS FEWER TRACE POINTS THAN THIS DEGREE REQUIRES)
SLIT_CENTRE_POLY_DEGREE = 3
# THE ROUNDING ALLOWED WHEN A SUM OF OVERLAP AREAS IS COMPARED WITH A FRACTION OF ANOTHER SUM, IN DETECTOR PIXELS
AREA_TOLERANCE = 1e-9
# A CELL IS FLAGGED (``bpMask``) WHEN MORE THAN THIS AREA OF ITS PIXELS (IN DETECTOR PIXELS) IS FLAGGED
FLAGGED_AREA_LIMIT = 0.2
# A DETECTOR PIXEL IS FLAGGED WHEN AT LEAST THIS FRACTION OF ITS AREA LIES IN FLAGGED CELLS (``detector_mask_of_cells``)
FLAGGED_PIXEL_AREA_FRACTION = 0.5

# DENSITY OF WAVELENGTH SAMPLES (PER DETECTOR PIXEL ALONG THE ORDER) USED TO TRACE EACH ORDER'S
# PATH ACROSS THE DETECTOR WHEN BUILDING PIXEL-UNIFORM WAVELENGTH BIN EDGES
TRACE_SAMPLES_PER_PIXEL = 4

# SLIT OFFSET (ARCSEC) FROM THE TRACE CENTRE USED TO MEASURE EACH ORDER'S ARCSEC-PER-PIXEL SCALE
SLIT_SCALE_PROBE_ARCSEC = 1.0

# NUMBER OF CELL-CORNER ROWS HANDED TO THE DISPERSION-MAP CONVERTER AT ONCE. THE CONVERTER'S TEMPORARY ARRAYS
# GROW WITH THE ROW COUNT (ABOUT 250 BYTES PER ROW), SO THIS CAPS THEM AT ABOUT 0.25 GB
CORNER_CHUNK_ROWS = 1_000_000


class image_transformer(base_util):
    """*rectify frame arrays, order-by-order, into cross-dispersion slices ready for spectral extraction*

    For each order:

    1. Define the slit-position (s) and wavelength (w) bounds of the order, centred on the
       object trace: the slit centre at each wavelength is a per-order polynomial fit of
       slit position vs wavelength through that order's own trace points.

       The wavelength bin edges are spaced evenly in detector pixels along the trace (so they
       are not evenly spaced in wavelength), and the slit bin edges use that order's own
       arcsec-per-pixel scale, both measured from the dispersion map.
    2. Resamples the frame onto an oversampled (slit, wavelength) grid, with the slit axis
       sub-sampled by ``zoomFactorSlit`` and the wavelength axis by ``zoomFactorWavelength``.
    3. Rebins that grid back to detector-pixel resolution by summing each
       ``zoomFactorSlit`` x ``zoomFactorWavelength`` block, so each rectified pixel holds the
       counts of about one detector pixel.
    4. Optionally sigma-clips the rebinned raw flux to catch additional outlier pixels before extraction.

    **Key Arguments:**

    - ``log`` -- logger
    - ``settings`` -- settings dict
    - ``orderPixelTable`` -- dataframe containing per-pixel order-trace metadata (object continuum fit results)
    - ``twoDMapPath`` -- path to the 2D map FITS file (pixel wavelength and slit position values needed for rectification)
    - ``dispersionMap`` -- the FITS binary table containing dispersion map polynomial
    - ``associatedFrame`` -- an example 2D frame to be rectified. This frame is used to determine detector binning, arm etc.
    - ``slitHalfLength`` -- half-length of the slit in detector pixels (sets extraction aperture). May end in .5.
      The rectified grid has ``2 * slitHalfLength`` rows (rounded half up), centred on the trace. Not used, and so
      not needed, when ``fullSlit`` is set
    - ``edgeSamples`` -- number of boundary sample points per cell edge. Default *1*
    - ``fixedSlitCentreArcsec`` -- slit position (arcsec) on which every order is centred, ignoring the object trace
      and the 2D map lookup. Only the ``order`` column of ``orderPixelTable`` is then needed. Default *None* (centre
      each order on its own fitted object trace)
    - ``fullSlit`` -- if True, the rectified grid covers the whole slit (the detector's ``slit_length``) on a fixed
      arcsec grid: every order has the same slit-row edges, in steps of ``slitStepArcsec``, centred on
      ``fixedSlitCentreArcsec``. The grid depends on neither the frame nor the order, so every frame rectified with
      the same step shares it. Needs ``fixedSlitCentreArcsec`` and takes no ``slitHalfLength``. Default *False*
    - ``slitStepArcsec`` -- the width (arcsec) of one slit row of the full-slit grid. Default *None* takes the arm's
      ``slit-step-arcsec`` from the detector parameters (the median plate scale per unbinned pixel, the same for every
      frame), and raises ``ValueError`` if the arm has none (X-Shooter has none). Only valid with ``fullSlit``
    - ``orderSlitShiftsArcsec`` -- ``{order: shift}`` in arcsec added to ``fixedSlitCentreArcsec`` in each order, so
      the grid of an order is centred on the slit position where that order's slit image sits (DY-2647). An order
      with no shift is centred on ``fixedSlitCentreArcsec``. Needs ``fixedSlitCentreArcsec``. Default *None*

    **Return:**

    - ``orderSlices`` -- list of per-order dataframes, each row being one cross-dispersion slice
    - ``wlMinMax`` -- list of ``(wlmin, wlmax)`` tuples in the same order as ``orderSlices``

    **Usage:**

    ```python
    from soxspipe.commonutils.image_transformer import image_transformer

    transformer = image_transformer(
        log=log,
        settings=settings,
        orderPixelTable=orderPixelTable,
        twoDMapPath=twoDMapPath,
        dispersionMap=dispersionMap,
        associatedFrame=skySubtractedFrame,
        slitHalfLength=slitHalfLength
    )
    transformer.cache_image(
        imageName="fluxRaw",
        ndarray=skySubtractedFrame,
        associatedMask=badPixelMask
    )
    slices, wlMinMax = transformer.get_order_slices()
    ```
    """

    # FRAME BINNING DIVIDED BY DISPERSION-SOLUTION BINNING, PER DETECTOR AXIS (X, Y). SET IN __init__;
    # THE CLASS DEFAULT IS UNBINNED, SO THE SOLUTION'S PIXEL POSITIONS ARE USED AS THEY ARE
    dispersionBinRatio = (1.0, 1.0)

    # NO FIXED SLIT CENTRE BY DEFAULT: EACH ORDER'S CENTRE IS FITTED TO ITS OWN OBJECT-TRACE POINTS
    fixedSlitCentreArcsec = None
    # NO PER-ORDER SHIFT OF THE FIXED SLIT CENTRE BY DEFAULT (DY-2647)
    orderSlitShiftsArcsec = None

    # THE APERTURE GRID (slitHalfLength DETECTOR-PIXEL ROWS) BY DEFAULT; fullSlit SWITCHES TO THE FIXED FULL-SLIT GRID,
    # WHOSE ROW WIDTH (ARCSEC) AND ROW COUNT ARE SET IN __init__. THE APERTURE GRID HAS NEITHER
    fullSlit = False
    slitGridStepArcsec = None
    slitGridRows = None

    def __init__(
        self,
        log: Any,
        settings: dict[str, Any],
        orderPixelTable: pd.DataFrame,
        twoDMapPath: str,
        dispersionMap: str,
        associatedFrame: Any,
        slitHalfLength: float | None = None,
        edgeSamples: int = 1,
        fixedSlitCentreArcsec: float | None = None,
        fullSlit: bool = False,
        slitStepArcsec: float | None = None,
        orderSlitShiftsArcsec: Mapping[int, float] | None = None,
    ) -> None:
        self._check_slit_grid_options(slitHalfLength, fixedSlitCentreArcsec, fullSlit, slitStepArcsec)
        if orderSlitShiftsArcsec and fixedSlitCentreArcsec is None:
            raise ValueError("orderSlitShiftsArcsec needs fixedSlitCentreArcsec: a trace-centred grid is not shifted")
        super().__init__(
            log, settings, associatedFrame=associatedFrame, dispersionMap=dispersionMap, twoDMapPath=twoDMapPath
        )

        self.log.debug("Starting the image_transformer object")
        self.orderPixelTable = orderPixelTable
        self.twoDMapPath = twoDMapPath
        self.slitHalfLength = slitHalfLength
        self.fixedSlitCentreArcsec = fixedSlitCentreArcsec
        self.orderSlitShiftsArcsec = {
            int(order): float(shift) for order, shift in (orderSlitShiftsArcsec or {}).items()
        }
        self.fullSlit = fullSlit
        self.slitGridStepArcsec, self.slitGridRows = self._full_slit_grid(slitStepArcsec)

        # NUMBER OF BOUNDARY SAMPLE POINTS PER CELL EDGE — FIXED FOR THE LIFE OF THE INSTANCE SO THE
        # RESAMPLING GEOMETRY CAN BE PRECOMPUTED ONCE AND SHARED ACROSS ALL cache_image CALLS
        self.edgeSamples = edgeSamples
        # SUB-PIXEL SAMPLING FACTORS FOR THE SLIT (Y-AXIS) AND WAVELENGTH (X-AXIS) OF THE RECTIFIED IMAGE
        self.zoomFactorSlit = 5
        self.zoomFactorWavelength = 5

        # ORDERS PRESENT IN THE TRACE TABLE — USED TO SKIP ORDERS WITH NO DETECTED TRACE
        # self.orderPixelTable = self.orderPixelTable.loc[self.orderPixelTable["order"] == 16]
        self.uniqueOrders = self.orderPixelTable["order"].unique()

        # THE DISPERSION SOLUTION GIVES PIXEL POSITIONS IN ITS OWN BINNING;
        # THE FRAME (AND 2D MAP) MAY BE BINNED DIFFERENTLY
        self.dispersionBinRatio = self._read_dispersion_bin_ratio()

        # DETECTOR SHAPE — SAME FOR EVERY NDARRAY EVER PASSED TO cache_image, SO ONLY DERIVED ONCE
        self.ny, self.nx = self.twoDMap["WAVELENGTH"].data.shape

        self._prepare_rectification()

        return

    def _prepare_rectification(self) -> None:
        """*build the rectified grid, the resampling weights and the analytic coordinate layers of every order*"""
        # DETERMINE THE BOUNDS OF EACH ORDER IN WS-PIXEL SPACE
        self.orderSlitEdges, self.orderWlEdges = self._determine_rectified_image_boundaries()
        self._cache_image_names = set()

        # PRECOMPUTE THE PIXEL-BOUNDARY/POLYGON-AREA RESAMPLING WEIGHTS ONCE, SHARED BY EVERY cache_image CALL
        self._resamplingWeights = self._precompute_resampling_weights()

        # CACHE THE WAVELENGTH AND SLIT POSITION MAPS FOR LATER RECTIFICATION —
        # BUILT ANALYTICALLY FROM EACH ORDER'S OWN BIN EDGES, NOT RESAMPLED FROM self.twoDMap PIXEL DATA
        self._cache_true_wavelength_slit_images()

    @staticmethod
    def _check_slit_grid_options(
        slitHalfLength: float | None, fixedSlitCentreArcsec: float | None, fullSlit: bool, slitStepArcsec: float | None
    ) -> None:
        """*raise ``ValueError`` for a combination of slit-grid options that cannot give a grid*

        **Key Arguments:**

        - ``slitHalfLength`` -- the aperture half-length (pixels), or *None*
        - ``fixedSlitCentreArcsec`` -- the fixed slit centre (arcsec), or *None*
        - ``fullSlit`` -- whether the full-slit grid is wanted
        - ``slitStepArcsec`` -- the full-slit row width (arcsec), or *None*

        **Raises:**

        - ``ValueError`` -- if the full slit has no fixed centre or has a half-length, the aperture has no
          half-length, a step is given without the full slit, or the step is not positive
        """
        if fullSlit and fixedSlitCentreArcsec is None:
            raise ValueError("fullSlit needs fixedSlitCentreArcsec: the full-slit grid is not centred on a trace")
        if fullSlit and slitHalfLength is not None:
            raise ValueError("slitHalfLength is not used with fullSlit: the full-slit grid spans the whole slit")
        if not fullSlit and slitHalfLength is None:
            raise ValueError("slitHalfLength is needed unless fullSlit is set")
        if slitStepArcsec is not None and not fullSlit:
            raise ValueError("slitStepArcsec is only used with fullSlit")
        if slitStepArcsec is not None and not slitStepArcsec > 0:
            raise ValueError(f"slitStepArcsec must be positive, got {slitStepArcsec}")

    def _full_slit_grid(self, slitStepArcsec: float | None) -> tuple[float | None, int | None]:
        """*the row width (arcsec) and row count of the full-slit grid, or ``(None, None)`` for the aperture grid*

        The step is the one given, or the arm's ``slit-step-arcsec`` of the detector parameters, so it is the same for
        every frame. The rows are enough to cover the detector's ``slit_length``.

        **Key Arguments:**

        - ``slitStepArcsec`` -- the step asked for, or *None* for the arm's

        **Return:**

        - ``stepArcsec`` -- the width (arcsec) of one slit row
        - ``nSlitRows`` -- the number of slit rows

        **Raises:**

        - ``ValueError`` -- if no step was given and the arm's detector parameters have no positive ``slit-step-arcsec``
        """
        if not self.fullSlit:
            return None, None
        stepArcsec = slitStepArcsec if slitStepArcsec is not None else self.detectorParams.get("slit-step-arcsec")
        if stepArcsec is None or not stepArcsec > 0:
            raise ValueError(
                f"fullSlit needs a slit step: pass slitStepArcsec, or give arm {self.arm} a positive "
                f"`slit-step-arcsec` in its detector parameters, got {stepArcsec}"
            )
        # THE TOLERANCE KEEPS A SLIT THAT IS A WHOLE NUMBER OF STEPS (12 / 0.2) FROM GAINING A ROW TO ROUNDING
        return float(stepArcsec), int(np.ceil(self.detectorParams["slit_length"] / stepArcsec - 1e-9))

    def _read_dispersion_bin_ratio(self):
        """*Frame binning divided by the dispersion solution's binning, per detector axis*

        The solution's binning is read from its primary header (unbinned if the keywords are missing),
        the same way ``detect_continuum.create_pixel_arrays`` reads it.

        **Return:**

        - ``binRatio`` -- ``(ratioX, ratioY)``; divide the solution's pixel positions by these to get frame pixels
        """
        from astropy.io import fits

        try:
            header = fits.getheader(os.path.expanduser(self.dispersionMap), 0)
            dmBinx = header[self.kw("WIN_BINX")]
            dmBiny = header[self.kw("WIN_BINY")]
        except KeyError as e:
            self.log.debug(f"_read_dispersion_bin_ratio: no binning in the dispersion solution header: {e}")
            dmBinx = 1
            dmBiny = 1

        return self.binx / dmBinx, self.biny / dmBiny

    def _to_frame_binning(self, fitX, fitY):
        """*Convert dispersion-solution pixel positions to the frame's binning*

        Unbinned-to-unbinned (ratio 1) returns the inputs untouched.
        """
        ratioX, ratioY = self.dispersionBinRatio
        if ratioX != 1.0:
            fitX = fitX / ratioX
        if ratioY != 1.0:
            fitY = fitY / ratioY
        return fitX, fitY

    def cache_image(
        self,
        imageName: str,
        ndarray: np.ndarray,
        associatedMask: np.ndarray | None = None,
        returnCoverage: bool = False,
        debug: bool = False,
        squaredWeights: bool = False,
    ) -> list[np.ndarray] | None:
        """
        *Place an image in the transformer's cache. These images can be acted on later.*

        **Key Arguments:**

            - ``imageName`` -- the unique name to give to the image
            - ``ndarray`` -- the 2D frame to rectify and cache
            - ``associatedMask`` -- 2D bad-pixel mask. Flagged pixels are left out of the cell sums and each cell is
              renormalised by its good-pixel area.
              A cell whose flagged area exceeds ``FLAGGED_AREA_LIMIT`` (0.2) is masked in ``bpMask``. Default *None*
            - ``returnCoverage`` -- if True, the method will return a list (one per order) of coverage maps of the rectified image. Default *False*
            - ``debug`` -- if True, print and plot the rectified image for each order. Default *False*
            - ``squaredWeights`` -- if True, each detector pixel enters a cell with the square of its weight, so a
              variance image gives the variance of the cell's weighted sum, the sum of w^2 sigma^2 over its pixels.
              With ``associatedMask`` the renormalisation of the weights is squared too. Flux images and the Horne
              variance layer keep the linear weights. Default *False*

        **Return:**

            - ``orderCoverage`` -- list of per-order coverage maps if ``returnCoverage`` is True, else None
        """
        self.log.debug("starting the ``cache_image`` method")

        bpmArray = associatedMask
        badPixels = None if bpmArray is None else np.asarray(bpmArray).astype(bool)

        orderCoverage = [] if returnCoverage else None

        for order, sp_edges, wl_edges, orderTable in zip(
            self.uniqueOrders, self.orderSlitEdges, self.orderWlEdges, self.orderSlices
        ):
            weights = self._resamplingWeights[order]

            # FULLY VECTORIZED WEIGHTED SUM USING THE PRECOMPUTED (ALREADY REBINNED) PIXEL-OVERLAP WEIGHTS,
            # LEAVING OUT FLAGGED PIXELS AND RENORMALISING EACH CELL BY ITS GOOD-PIXEL AREA
            flux = _apply_weights(ndarray, weights, badPixels=badPixels, squareWeights=squaredWeights)

            orderTable[imageName] = list(flux.T)
            # SCALAR BROADCASTS ONCE THE TABLE'S ROW COUNT IS ESTABLISHED — READ BY get_order_rectified()
            orderTable["order"] = order
            self._cache_image_names.add(imageName)

            if returnCoverage:
                orderCoverage.append(weights["coverage"])

            if bpmArray is not None:
                bpm = self.flagged_cells(_apply_weights(badPixels, weights))
                orderTable["bpMask"] = list(bpm.T)
                self._cache_image_names.add("bpMask")

            if debug:
                self._plot_rectified_debug(imageName, order, ndarray, flux, sp_edges, wl_edges)

        self.log.debug("completed the ``cache_image`` method")
        return orderCoverage

    def uncache_image(self, imageName: str) -> None:
        """*forget a cached image, so ``get_order_rectified`` no longer returns it*

        **Key Arguments:**

        - ``imageName`` -- the name the image was cached under. A name that was never cached is ignored

        **Usage:**

        ```python
        transformer.uncache_image("clipRejects")
        ```
        """
        self._cache_image_names.discard(imageName)
        for orderTable in self.orderSlices:
            if imageName in orderTable.columns:
                orderTable.drop(columns=imageName, inplace=True)

    @staticmethod
    def flagged_cells(flaggedArea: np.ndarray) -> np.ndarray:
        """*the cells whose flagged area is large enough to flag them*

        **Key Arguments:**

        - ``flaggedArea`` -- the area-weighted fraction of the pixels of each cell that are flagged (0 to 1), as
          ``cache_image`` resamples a 0 or 1 image of flagged pixels

        **Return:**

        - ``isFlagged`` -- boolean array, *True* for each cell with more than ``FLAGGED_AREA_LIMIT`` of its area flagged

        **Usage:**

        ```python
        isFlagged = transformer.flagged_cells(image["clipRejects"])
        ```
        """
        return np.asarray(flaggedArea) > FLAGGED_AREA_LIMIT

    def detector_mask_of_cells(
        self, cellMasks: Mapping[int, np.ndarray], minimumFraction: float = FLAGGED_PIXEL_AREA_FRACTION
    ) -> np.ndarray:
        """*map flagged cells of the rectified orders back to the detector pixels they were made from*

        A detector pixel is flagged when at least ``minimumFraction`` of its overlap area with the rectified cells of
        the given orders lies in flagged cells. A cell is about one pixel in size, so a flagged cell flags the pixels
        that are mostly inside it. A pixel that lies half in a flagged cell and half in an unflagged one is flagged.

        **Key Arguments:**

        - ``cellMasks`` -- ``{order: boolean image}``: *True* for each flagged cell of the order, on the grid of the
          order (slit rows by wavelength columns), as ``get_order_rectified`` returns it. An order that is not given
          does not count towards the area of any pixel
        - ``minimumFraction`` -- the least fraction of the area of a pixel that must lie in flagged cells. Default
          ``FLAGGED_PIXEL_AREA_FRACTION`` (0.5)

        **Return:**

        - ``detectorMask`` -- boolean image of the detector, *True* for each flagged pixel

        **Raises:**

        - ``ValueError`` -- if the image of an order does not have the shape of its rectified grid

        **Usage:**

        ```python
        detectorMask = transformer.detector_mask_of_cells({order: clipRejects})
        ```
        """
        import numpy as np

        pixelCount = self.ny * self.nx
        flaggedArea = np.zeros(pixelCount)
        totalArea = np.zeros(pixelCount)
        for order, cells in cellMasks.items():
            weights = self._resamplingWeights[order]
            if np.shape(cells) != weights["shape"]:
                raise ValueError(
                    f"The cell mask of order {order} has shape {np.shape(cells)}, but the rectified grid of the order "
                    f"has shape {weights['shape']}."
                )
            pixelIndex = weights["py"].astype(np.int64) * self.nx + weights["px"]
            isFlagged = np.asarray(cells, dtype=bool).ravel()[weights["flatIdx"]]
            totalArea += np.bincount(pixelIndex, weights=weights["area"], minlength=pixelCount)
            flaggedArea += np.bincount(
                pixelIndex, weights=np.where(isFlagged, weights["area"], 0.0), minlength=pixelCount
            )
        isDetectorFlagged = (flaggedArea > 0) & (flaggedArea >= minimumFraction * totalArea - AREA_TOLERANCE)
        return isDetectorFlagged.reshape(self.ny, self.nx)

    def _plot_rectified_debug(
        self,
        imageName: str,
        order: int,
        ndarray: np.ndarray,
        flux: np.ndarray,
        sp_edges: np.ndarray,
        wl_edges: np.ndarray,
    ) -> None:
        """*print and plot one order's rectified image (the ``debug`` option of ``cache_image``)*

        **Key Arguments:**

        - ``imageName`` -- the name of the cached image
        - ``order`` -- the order
        - ``ndarray`` -- the detector frame that was rectified
        - ``flux`` -- the rectified image of the order
        - ``sp_edges`` -- the slit offset edges of the order's grid
        - ``wl_edges`` -- the wavelength edges of the order's grid
        """
        n_sp = len(sp_edges) - 1
        n_wl = len(wl_edges) - 1
        print(f"Rectifying image '{imageName}' for order {order} with shape {ndarray.shape} into ({n_sp}, {n_wl})")
        import matplotlib

        matplotlib.use("MacOSX")
        import matplotlib.pyplot as plt

        fig = plt.figure(
            num=None,
            figsize=(135, 1),
            dpi=None,
            facecolor=None,
            edgecolor=None,
            frameon=True,
        )
        fig.suptitle(f"{imageName}, order {order}", fontsize=16)
        # ROWS ARE SLIT POSITION (Y-AXIS), COLUMNS ARE WAVELENGTH (X-AXIS)
        plt.imshow(
            flux,
            interpolation="none",
            aspect="auto",
            origin="lower",
            extent=[wl_edges[0], wl_edges[-1], sp_edges[0], sp_edges[-1]],
        )
        plt.xlabel("Wavelength (Å)")
        plt.ylabel("Slit offset from trace (arcsec)")
        plt.show()

    def _unzoom(self, arr2d, operation="sum"):
        """Flux-conserving NxM binning (slit rows by zoomFactorSlit, wavelength columns by zoomFactorWavelength)."""
        zs = self.zoomFactorSlit
        zw = self.zoomFactorWavelength
        by = arr2d.shape[0] // zs
        bx = arr2d.shape[1] // zw
        if by == 0 or bx == 0:
            return arr2d
        trimmed = arr2d[: by * zs, : bx * zw]
        if operation == "sum":
            return trimmed.reshape(by, zs, bx, zw).sum(axis=(1, 3))
        if operation == "mean":
            return trimmed.reshape(by, zs, bx, zw).mean(axis=(1, 3))
        raise ValueError("Invalid operation. Use 'sum' or 'mean'.")

    def _cache_true_wavelength_slit_images(self):
        """*Cache the analytic (non-resampled) wavelength and slit-position images for each order*

        Unlike ``cache_image``, this does not resample any detector-pixel-space ndarray. Instead it
        directly computes, for every output (slit, wavelength) cell, the true centre wavelength/slit
        value implied by that order's own ``sp_edges``/``wl_edges`` bin boundaries. The wavelength
        image is constant along each row (varies only with the wavelength bin); the slit image
        varies along both axes, since it is the bin's slit offset plus that order's trace centre
        at the bin's wavelength (``offset + np.polyval(orderSlitCentreCoeffs, wavelength)``).
        """
        self.log.debug("starting the ``_cache_true_wavelength_slit_images`` method")

        import numpy as np

        cache_image_names = self._cache_image_names
        # THE ANALYTIC WAVELENGTHS, KEPT SO apply_wavelength_shifts ALWAYS SHIFTS FROM THEM AND NEVER ACCUMULATES
        self._analyticWavelength = {}

        for order, sp_edges, wl_edges, centreCoeffs, orderTable in zip(
            self.uniqueOrders,
            self.orderSlitEdges,
            self.orderWlEdges,
            self.orderSlitCentreCoeffs,
            self.orderSlices,
            strict=True,
        ):
            n_sp = len(sp_edges) - 1
            n_wl = len(wl_edges) - 1

            # BIN-CENTRE VALUES ALONG EACH AXIS, DERIVED PURELY FROM THE EDGE ARRAYS
            wl_centers = (wl_edges[:-1] + wl_edges[1:]) / 2.0
            sp_centers = (sp_edges[:-1] + sp_edges[1:]) / 2.0

            wavelengthImage = np.broadcast_to(wl_centers, (n_sp, n_wl))
            # SLIT OFFSET PLUS THE PER-WAVELENGTH TRACE CENTRE — A REAL 2D ARRAY, NOT A BROADCAST VIEW
            slitImage = sp_centers[:, None] + np.polyval(centreCoeffs, wl_centers)[None, :]

            wavelengthImage = self._unzoom(wavelengthImage, operation="mean")
            slitImage = self._unzoom(slitImage, operation="mean")

            orderTable["wavelength"] = [row for row in wavelengthImage.T]
            self._analyticWavelength[order] = orderTable["wavelength"]
            orderTable["slit"] = [row for row in slitImage.T]
            orderTable["order"] = order

        cache_image_names.add("wavelength")
        cache_image_names.add("slit")

        self.log.debug("completed the ``_cache_true_wavelength_slit_images`` method")
        return

    def _corner_pixel_positions(
        self,
        order: int,
        wavelengths: np.ndarray,
        slitPositions: np.ndarray,
        chunkRows: int = CORNER_CHUNK_ROWS,
    ) -> tuple[np.ndarray, np.ndarray]:
        """*Convert one order's cell-corner points to detector pixels, a chunk of rows at a time*

        ``dispersion_map_to_pixel_arrays`` builds temporary arrays that grow with the row count, so the
        points are converted ``chunkRows`` rows at a time and written into preallocated float32 arrays.
        The conversion works row by row, so the result equals a single call on the whole table.
        Off-detector points are kept, so the row order and count are preserved.

        **Key Arguments:**

        - ``order`` -- the echelle order number of every point
        - ``wavelengths`` -- the wavelength of each point
        - ``slitPositions`` -- the absolute slit position of each point
        - ``chunkRows`` -- the most rows converted in one call, at least 1. Default *CORNER_CHUNK_ROWS*

        **Return:**

        - ``fitX``, ``fitY`` -- the detector pixel positions in the frame's binning, one per input point

        A ``chunkRows`` below 1 raises ``ValueError``.

        **Usage:**

        ```python
        fitX, fitY = self._corner_pixel_positions(order, wavelengths, slitPositions)
        ```
        """
        import pandas as pd

        from .dispersion_map_to_pixel_arrays import dispersion_map_to_pixel_arrays

        if chunkRows < 1:
            raise ValueError(f"chunkRows must be at least 1, got {chunkRows}")

        rowCount = len(wavelengths)
        fitX = np.empty(rowCount, dtype=np.float32)
        fitY = np.empty(rowCount, dtype=np.float32)

        for start in range(0, rowCount, chunkRows):
            stop = min(start + chunkRows, rowCount)
            # THE COLUMNS ARE BUILT WITH THE DTYPES THE CONVERTER WANTS, SO IT NEEDS NO CONVERTING COPIES
            cornersDF = pd.DataFrame(
                {
                    "order": np.full(stop - start, order, dtype=int),
                    "wavelength": np.asarray(wavelengths[start:stop], dtype=float),
                    "slit_position": np.asarray(slitPositions[start:stop], dtype=float),
                }
            )
            resultDF = dispersion_map_to_pixel_arrays(
                log=self.log,
                dispersionMapPath=self.dispersionMap,
                orderPixelTable=cornersDF,
                removeOffDetectorLocation=False,
                trimColumns=True,
            )
            fitX[start:stop] = resultDF["fit_x"].to_numpy()
            fitY[start:stop] = resultDF["fit_y"].to_numpy()

        return self._to_frame_binning(fitX, fitY)

    def _precompute_resampling_weights(self):
        """*Precompute, once per instance, the detector-pixel/output-cell polygon-overlap weights used to rectify any cached image*

        For every order and every (slit, wavelength) output cell, determine which detector pixels are overlapped by
        that cell's boundary polygon (converted to detector x,y via ``dispersion_map_to_pixel_arrays``) and by how
        much (clipped polygon area). This geometry is independent of the ndarray content being cached, so it is
        computed once here and reused by every ``cache_image`` call.

        **Return:**

        - ``resamplingWeights`` -- dict keyed by order number. Each value holds the rebinned-grid weights
          (``px``, ``py``, ``area``, ``flatIdx``, ``shape``) and the zoomed-grid ``coverage`` array
        """
        self.log.debug("starting the ``_precompute_resampling_weights`` method")

        ncorners = 4 * self.edgeSamples

        # REBUILD THE PER-ORDER RESAMPLING WEIGHTS FROM EACH ORDER'S BOUNDARY CORNER POINTS.
        # THE PER-CELL PIXEL-OVERLAP CLIP/AREA WORK ITSELF RUNS IN THE NUMBA-JIT-COMPILED
        # _resample_weights_kernel (MILLIONS OF CELLS ACROSS ALL ORDERS) — EVERYTHING HERE
        # IS EITHER A ONE-OFF VECTORIZED NUMPY PRE-PASS OR O(NUMBER OF ORDERS) BOOKKEEPING
        resamplingWeights = {}

        for order, sp_edges, wl_edges, centreCoeffs in zip(
            self.uniqueOrders,
            self.orderSlitEdges,
            self.orderWlEdges,
            self.orderSlitCentreCoeffs,
            strict=True,
        ):
            n_sp = len(sp_edges) - 1
            n_wl = len(wl_edges) - 1
            spBlock, wlBlock = _pixel_boundaries_grid(sp_edges, wl_edges, self.edgeSamples)
            # CONVERT SLIT OFFSETS FROM THE TRACE TO ABSOLUTE SLIT POSITIONS BEFORE THEY ARE
            # HANDED TO THE WAVELENGTH/SLIT -> DETECTOR-PIXEL CONVERTER
            spBlock = spBlock + np.polyval(centreCoeffs, wlBlock)

            # EVERY CORNER (EVEN OFF-DETECTOR) IS KEPT TO PRESERVE POLYGON GEOMETRY AND ROW ORDER
            fitX, fitY = self._corner_pixel_positions(order, wlBlock.reshape(-1), spBlock.reshape(-1))
            xb = np.ascontiguousarray(fitX.reshape(n_sp, n_wl, ncorners))
            yb = np.ascontiguousarray(fitY.reshape(n_sp, n_wl, ncorners))

            # VECTORIZED PER-CELL CANDIDATE-PIXEL BOUNDING BOX (REPLACES THE OLD PER-CELL
            # np.isfinite()/.min()/.max() PYTHON LOOP)
            valid = np.all(np.isfinite(xb), axis=2) & np.all(np.isfinite(yb), axis=2)
            xmin = np.where(valid, np.nanmin(xb, axis=2), 0.0)
            xmax = np.where(valid, np.nanmax(xb, axis=2), -1.0)
            ymin = np.where(valid, np.nanmin(yb, axis=2), 0.0)
            ymax = np.where(valid, np.nanmax(yb, axis=2), -1.0)

            px_lo = np.clip(np.floor(xmin + 0.5).astype(np.int32), 0, self.nx - 1)
            px_hi = np.clip(np.floor(xmax + 0.5).astype(np.int32), 0, self.nx - 1)
            py_lo = np.clip(np.floor(ymin + 0.5).astype(np.int32), 0, self.ny - 1)
            py_hi = np.clip(np.floor(ymax + 0.5).astype(np.int32), 0, self.ny - 1)
            # px_hi < px_lo IS THE "SKIP THIS CELL" SENTINEL CONSUMED BY THE KERNEL
            # (MARKS NON-FINITE/OFF-BOUNDARY-DEGENERATE CELLS)
            px_hi = np.where(valid, px_hi, px_lo - 1)

            # SAFE UPPER BOUND ON KERNEL OUTPUT LENGTH: ONLY CANDIDATE PIXELS WITH
            # POSITIVE CLIPPED OVERLAP AREA ARE ACTUALLY KEPT
            candCount = np.where(valid, (px_hi - px_lo + 1) * (py_hi - py_lo + 1), 0).astype(np.int32)
            maxTotal = int(candCount.sum())

            iOut = np.empty(maxTotal, dtype=np.int32)
            jOut = np.empty(maxTotal, dtype=np.int32)
            pxOut = np.empty(maxTotal, dtype=np.int32)
            pyOut = np.empty(maxTotal, dtype=np.int32)
            areaOut = np.empty(maxTotal, dtype=np.float64)
            coverage = np.zeros((n_sp, n_wl))

            nOut = _resample_weights_kernel(
                xb,
                yb,
                px_lo,
                px_hi,
                py_lo,
                py_hi,
                iOut,
                jOut,
                pxOut,
                pyOut,
                areaOut,
                coverage,
            )

            # MERGE THE SUB-CELL OVERLAPS INTO THE REBINNED (DETECTOR-RESOLUTION) GRID, SO EACH CACHED IMAGE
            # IS A SINGLE WEIGHTED SUM OF DETECTOR PIXELS
            resamplingWeights[order] = {
                **_rebin_resampling_weights(
                    iOut[:nOut],
                    jOut[:nOut],
                    pxOut[:nOut],
                    pyOut[:nOut],
                    areaOut[:nOut],
                    nSp=n_sp,
                    nWl=n_wl,
                    zoomSlit=self.zoomFactorSlit,
                    zoomWavelength=self.zoomFactorWavelength,
                    nx=self.nx,
                    ny=self.ny,
                ),
                "coverage": coverage,
            }

        self.log.debug("completed the ``_precompute_resampling_weights`` method")
        return resamplingWeights

    def _sigma_clip_bpm(self, rawFluxArray, bpmArray, order=None):
        """Sigma-clip a rebinned raw flux array to flag additional outlier pixels.

        Uses the rebinned raw flux as the data array and clips along the spatial axis
        (axis=1, i.e. across the slit) so that column-wise outliers are caught per
        cross-dispersion slice.
        """
        import numpy as np
        from astropy.stats import sigma_clip

        bpmArray[bpmArray > 0] = 1

        # MASK THE RAW FLUX WITH THE CURRENT BAD-PIXEL MAP THEN SIGMA-CLIP ALONG THE SLIT
        rawFluxMasked = np.ma.array(rawFluxArray, mask=bpmArray)
        rawFluxMasked = sigma_clip(
            rawFluxMasked,
            sigma_lower=2,
            sigma_upper=7,
            maxiters=1,
            cenfunc="mean",
            stdfunc="std",
            axis=1,
        )
        newBpm = rawFluxMasked.mask

        self.log.print(
            f"\t\t{sum(sum(newBpm)) - sum(sum(bpmArray))} additional bad pixels found from initial sigma clipping (order:{order})",
        )

        return newBpm

    def _fit_slit_centre_polynomial(self, wavelength, slitPosition, degree, order, fallbackCentreArcsec):
        """*Fit slit position as a polynomial function of wavelength, degrading the degree on a rank-deficient fit*

        **Key Arguments:**

        - ``wavelength`` -- 1D array of finite wavelength values for this order's trace points
        - ``slitPosition`` -- 1D array of finite slit-position values, same length as ``wavelength``
        - ``degree`` -- requested polynomial degree (already capped by the number of distinct wavelengths)
        - ``order`` -- the order number, used only for logging
        - ``fallbackCentreArcsec`` -- constant centre to use if every degree down to 0 is degenerate

        **Return:**

        - ``centreCoeffs`` -- polynomial coefficients (``numpy.polyfit`` convention), highest power first
        - ``isFallback`` -- True if every degree was degenerate and ``centreCoeffs`` is the constant fallback centre
        """
        self.log.debug("starting the ``_fit_slit_centre_polynomial`` method")

        import warnings

        import numpy as np
        from numpy.exceptions import RankWarning

        # STEP THE DEGREE DOWN ON A RANK-DEFICIENT FIT (E.G. REPEATED/NEAR-IDENTICAL WAVELENGTHS)
        # RATHER THAN SILENTLY TRUSTING numpy's LEAST-SQUARES SOLUTION TO AN ILL-POSED SYSTEM
        for candidateDegree in range(degree, -1, -1):
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("error", RankWarning)
                    return np.polyfit(wavelength, slitPosition, candidateDegree), False
            except (RankWarning, np.linalg.LinAlgError):
                continue

        # EVERY DEGREE DOWN TO A CONSTANT WAS DEGENERATE — FALL BACK TO THE GLOBAL MEAN
        self.log.warning(
            f"Slit-centre trace fit for order {order} was rank-deficient at every degree down to 0 "
            f"(likely duplicate wavelengths); falling back to the global mean slit position "
            f"({fallbackCentreArcsec:.3f} arcsec) as a constant centre."
        )
        return np.array([fallbackCentreArcsec]), True

    def _global_slit_centre(self):
        """*determine the slit centre used by any order without a trace of its own*

        Looks up the slit position and wavelength of every object-trace point in the 2D map (storing them on
        ``orderPixelTable``), unless a fixed slit centre was requested.

        **Return:**

        - ``globalSlitCentreArcsec`` -- the fixed slit centre, or the mean finite slit position of all trace points
        """
        import numpy as np

        if self.fixedSlitCentreArcsec is not None:
            return self.fixedSlitCentreArcsec

        # FOR EACH CONTINUUM-FITTED DATA-POINT, RETURN THE SLIT POSITION
        aArray = self.orderPixelTable[f"{self.axisA}coord_centre"].round().astype(int)
        bArray = self.orderPixelTable[f"{self.axisB}coord"]

        if self.dispersionAxis == "x":
            mapLookup = self.mapDF.set_index([f"{self.axisA}", f"{self.axisB}"])[["slit_position", "wavelength"]]
            self.orderPixelTable[["slit_position", "wavelength"]] = mapLookup.reindex(
                list(zip(aArray, bArray))
            ).to_numpy()
        else:
            mapLookup = self.mapDF.set_index([f"{self.axisB}", f"{self.axisA}"])[["slit_position", "wavelength"]]
            self.orderPixelTable[["slit_position", "wavelength"]] = mapLookup.reindex(
                list(zip(bArray, aArray))
            ).to_numpy()

        # GLOBAL FALLBACK CENTRE — ONLY USED FOR AN ORDER WITH NO VALID TRACE POINTS OF ITS OWN.
        # ISFINITE (NOT JUST NOTNA) SO A STRAY +/-INF IN THE MAP CAN'T SNEAK THROUGH THE MEAN
        finiteSlitPosition = self.orderPixelTable["slit_position"][np.isfinite(self.orderPixelTable["slit_position"])]
        globalSlitCentreArcsec = finiteSlitPosition.mean() if len(finiteSlitPosition) else np.nan
        if not np.isfinite(globalSlitCentreArcsec):
            raise ValueError(
                "Cannot determine any slit centre: every trace point's slit_position is missing "
                "or non-finite across all orders. Check the 2D map / orderPixelTable inputs."
            )
        return globalSlitCentreArcsec

    def _order_slit_centre(self, order, globalSlitCentreArcsec):
        """*find the polynomial giving the slit centre of one order as a function of wavelength*

        **Key Arguments:**

        - ``order`` -- the order number
        - ``globalSlitCentreArcsec`` -- the constant centre used when the order has no usable trace

        **Return:**

        - ``centreCoeffs`` -- polynomial coefficients (highest power first) of slit centre against wavelength
        - ``isFallback`` -- True if the constant global centre was used because the trace could not be fitted
        """
        import numpy as np

        # A FIXED CENTRE IS A DELIBERATE CHOICE, NOT A FALLBACK. AN ORDER'S SHIFT MOVES ITS GRID TO WHERE ITS SLIT
        # IMAGE SITS
        if self.fixedSlitCentreArcsec is not None:
            shift = (self.orderSlitShiftsArcsec or {}).get(int(order), 0.0)
            return np.array([globalSlitCentreArcsec + shift]), False

        # FIT THIS ORDER'S OWN TRACE POINTS: SLIT POSITION AS A POLYNOMIAL FUNCTION OF WAVELENGTH
        orderMask = self.orderPixelTable["order"] == order
        orderTrace = self.orderPixelTable.loc[orderMask, ["slit_position", "wavelength"]]
        # "VALID" MEANS FINITE ON BOTH COLUMNS — dropna() ALONE WOULD LET +/-INF THROUGH
        finiteMask = np.isfinite(orderTrace["slit_position"]) & np.isfinite(orderTrace["wavelength"])
        validTrace = orderTrace.loc[finiteMask]

        if len(validTrace) == 0:
            self.log.warning(
                f"No valid trace points found for order {order}; falling back to the global "
                f"mean slit position ({globalSlitCentreArcsec:.3f} arcsec) as a constant centre."
            )
            return np.array([globalSlitCentreArcsec]), True

        # DEGREE IS CAPPED BY THE NUMBER OF *DISTINCT* WAVELENGTHS, NOT JUST THE POINT
        # COUNT — REPEATED WAVELENGTHS AT DIFFERENT SLIT POSITIONS MAKE THE FIT
        # RANK-DEFICIENT EVEN WHEN nValid IS LARGE
        nUniqueWl = validTrace["wavelength"].nunique()
        degree = min(SLIT_CENTRE_POLY_DEGREE, nUniqueWl - 1)
        return self._fit_slit_centre_polynomial(
            validTrace["wavelength"].to_numpy(),
            validTrace["slit_position"].to_numpy(),
            degree,
            order,
            globalSlitCentreArcsec,
        )

    def _determine_rectified_image_boundaries(self):
        """*Setup the individual order dataframes for each order in the order pixel table*"""
        self.log.debug("starting the ``_determine_rectified_image_boundaries`` method")
        import pandas as pd

        globalSlitCentreArcsec = self._global_slit_centre()
        # KEPT FOR THE SLIT-DRIFT QC PLOT (THE SINGLE CENTRE USED BEFORE PER-ORDER TRACES)
        self.globalSlitCentreArcsec = globalSlitCentreArcsec

        # from astropy.table import Table
        # t = Table.from_pandas(self.orderPixelTable)
        # t.write("/tmp/table.fits", overwrite=True)

        orderTraces = []
        fallbackFlags = []

        # ITERATE OVER EACH ORDER, CLIPPING TO THE PIXEL BOUNDS (AMIN/AMAX) DEFINED FOR THAT ORDER
        for order, amin, amax, wlmin, wlmax in zip(
            self.orderNums, self.amins, self.amaxs, self.waveLengthMin, self.waveLengthMax
        ):
            if order not in self.uniqueOrders:
                continue
            pixelRange = amax - amin

            centreCoeffs, isFallback = self._order_slit_centre(order, globalSlitCentreArcsec)

            fallbackFlags.append(isFallback)
            orderTraces.append((order, wlmin, wlmax, pixelRange, centreCoeffs))

        # WAVELENGTH EDGES EVENLY SPACED IN DETECTOR PIXELS ALONG EACH TRACE, PLUS EACH ORDER'S ARCSEC/PIXEL
        orderGeometry = self._measure_order_trace_geometry(orderTraces)

        orderSlitEdges = self._slit_edges(orderGeometry)
        orderWlEdges = [wlEdges for wlEdges, _ in orderGeometry]

        self.orderSlices = [pd.DataFrame() for _ in orderTraces]
        self.uniqueOrders = [trace[0] for trace in orderTraces]
        self.wlMinMax = [(trace[1], trace[2]) for trace in orderTraces]
        self.orderSlitCentreCoeffs = [trace[4] for trace in orderTraces]
        self.orderSlitCentreFallback = fallbackFlags

        self.log.debug("completed the ``_determine_rectified_image_boundaries`` method")
        return orderSlitEdges, orderWlEdges

    def _slit_pixel_offsets(self, nSlitRows: int) -> np.ndarray:
        """*slit-row edges, in rows, centred on zero: ``nSlitRows`` rows of ``zoomFactorSlit`` cells each*

        **Key Arguments:**

        - ``nSlitRows`` -- the number of rows

        **Return:**

        - ``slitPixelOffsets`` -- the ``nSlitRows * zoomFactorSlit + 1`` edges, from ``-nSlitRows / 2`` to
          ``nSlitRows / 2``
        """
        return np.linspace(-nSlitRows / 2, nSlitRows / 2, nSlitRows * self.zoomFactorSlit + 1)

    def _slit_edges(self, orderGeometry: list[tuple[np.ndarray, float]]) -> list[np.ndarray]:
        """*the slit offset edges (arcsec from the slit centre) of every order's rectified grid*

        The grid holds a whole number of rows centred on zero, each exactly ``zoomFactorSlit`` cells wide. The absolute
        slit position of a point is its offset plus the order's trace centre (``orderSlitCentreCoeffs``).

        - Aperture grid (the default): ``2 * slitHalfLength`` detector-pixel rows (rounded half up), each as wide as
          that order's own arcsec-per-pixel scale.
        - Full-slit grid (``fullSlit``): ``slitGridRows`` rows of ``slitGridStepArcsec``, the same edges in every order.

        **Key Arguments:**

        - ``orderGeometry`` -- ``(wlEdges, arcsecPerPixel)`` of each order

        **Return:**

        - ``orderSlitEdges`` -- one array of slit offset edges per order
        """
        if not self.fullSlit:
            # THE GRID HOLDS A WHOLE NUMBER OF DETECTOR-PIXEL ROWS (2 x HALF LENGTH, ROUNDED HALF UP), EDGES FROM -H TO
            # +H INCLUSIVE, SO THE ROWS ARE CENTRED ON THE TRACE
            slitPixelOffsets = self._slit_pixel_offsets(int(np.floor(2 * self.slitHalfLength + 0.5)))
            return [slitPixelOffsets * arcsecPerPixel for _, arcsecPerPixel in orderGeometry]

        slitEdges = self._slit_pixel_offsets(self.slitGridRows) * self.slitGridStepArcsec
        return [slitEdges.copy() for _ in orderGeometry]

    def _measure_order_trace_geometry(self, orderTraces):
        """*Measure each order's pixel-uniform wavelength edges and arcsec-per-pixel scale from the dispersion map*

        The trace centre (and a point ``SLIT_SCALE_PROBE_ARCSEC`` along the slit from it) is sampled on a dense
        wavelength grid and converted to detector pixels in a single ``dispersion_map_to_pixel_arrays`` call.

        **Key Arguments:**

        - ``orderTraces`` -- list of ``(order, wlmin, wlmax, pixelRange, centreCoeffs)`` tuples

        **Return:**

        - ``orderGeometry`` -- list of ``(wlEdges, arcsecPerPixel)`` tuples, in the same order as ``orderTraces``
        """
        self.log.debug("starting the ``_measure_order_trace_geometry`` method")

        import numpy as np
        import pandas as pd

        from .dispersion_map_to_pixel_arrays import dispersion_map_to_pixel_arrays

        # EACH ORDER CONTRIBUTES ITS DENSE TRACE SAMPLES FOLLOWED BY THE SAME WAVELENGTHS AT THE SLIT PROBE
        chunks = []
        sampleCounts = []
        for order, wlmin, wlmax, pixelRange, centreCoeffs in orderTraces:
            nSamples = max(int(np.ceil(pixelRange * TRACE_SAMPLES_PER_PIXEL)), 2)
            wavelengths = np.linspace(wlmin, wlmax, nSamples)
            centre = np.polyval(centreCoeffs, wavelengths)
            chunks.append(
                pd.DataFrame(
                    {
                        "order": order,
                        "wavelength": np.concatenate([wavelengths, wavelengths]),
                        "slit_position": np.concatenate([centre, centre + SLIT_SCALE_PROBE_ARCSEC]),
                    }
                )
            )
            sampleCounts.append(nSamples)

        samplesDF = pd.concat(chunks, ignore_index=True).astype(
            {"order": int, "wavelength": float, "slit_position": float}
        )
        resultDF = dispersion_map_to_pixel_arrays(
            log=self.log,
            dispersionMapPath=self.dispersionMap,
            orderPixelTable=samplesDF,
            removeOffDetectorLocation=False,
            trimColumns=True,
        )
        # FLOAT64 SO THE CUMULATIVE PATH LENGTH DOES NOT INHERIT THE CONVERTER'S FLOAT32 ROUNDING
        wavelength = resultDF["wavelength"].to_numpy(dtype=float)
        fitX, fitY = self._to_frame_binning(
            resultDF["fit_x"].to_numpy(dtype=float), resultDF["fit_y"].to_numpy(dtype=float)
        )
        # SAMPLES OFF THE DETECTOR MUST NOT CONTRIBUTE TO THE TRACE PATH OR THE SLIT SCALE
        offDetector = (fitX < -0.5) | (fitX >= self.nx - 0.5) | (fitY < -0.5) | (fitY >= self.ny - 0.5)
        fitX[offDetector] = np.nan
        fitY[offDetector] = np.nan

        orderGeometry = []
        start = 0
        for nSamples in sampleCounts:
            trace = slice(start, start + nSamples)
            probe = slice(start + nSamples, start + 2 * nSamples)
            start += 2 * nSamples
            wlEdges = _pixel_uniform_wavelength_edges(
                wavelength[trace], fitX[trace], fitY[trace], samplesPerPixel=self.zoomFactorWavelength
            )
            arcsecPerPixel = _arcsec_per_pixel(
                SLIT_SCALE_PROBE_ARCSEC, fitX[trace], fitY[trace], fitX[probe], fitY[probe]
            )
            orderGeometry.append((wlEdges, arcsecPerPixel))

        self.log.debug("completed the ``_measure_order_trace_geometry`` method")
        return orderGeometry

    def apply_wavelength_shifts(
        self,
        shiftsNm: Mapping[int | str, float] | None = None,
        corrections: Mapping[int, Any] | None = None,
        telluricCorrection: telluric_correction | None = None,
    ) -> None:
        """*Add skyline wavelength shifts to the cached wavelength layer of each order*

        The shifts are added to the analytic bin-centre wavelengths of each order, in every slit row, with the sign
        the extraction's skyline tuning uses. Each call starts again from the analytic wavelengths, so calling it a
        second time replaces the shifts of the first. No flux or variance layer is touched.

        **Key Arguments:**

        - ``shiftsNm`` -- ``{order: shift (nm)}``. The key ``"all"`` shifts every order, on top of the order's own
          shift. Default *None* shifts nothing
        - ``corrections`` -- ``{order: correction}`` of the NIR global sky fit (``nir_sky_refit.order_sky_correction``),
          each adding ``correction_nm(wavelengths, pixelScales)`` to its order, with the pixel scale of each column
          measured as the extraction does (a central difference of the column wavelengths, none at the two ends).
          As in the extraction, when there are corrections ``shiftsNm`` is not used, and an order with no correction
          keeps its analytic wavelengths. The correction is evaluated once, on the wavelengths of the first slit row,
          and added to every row. The layer is the same in every row (a rectified column has one wavelength), and the
          slope of the correction barely changes across the slit, so this is an approximation. Default *None*
        - ``telluricCorrection`` -- the ``telluric_correction`` the extraction applied after the sky shifts (DY-2462),
          added to every order on top of them, at the pixel scale of each column (the absolute gradient of the
          column wavelengths). Default *None* adds nothing

        **Usage:**

        ```python
        transformer.apply_wavelength_shifts(shiftsNm=skyShiftsNm, corrections=skyCorrections)
        ```
        """
        self.log.debug("starting the ``apply_wavelength_shifts`` method")

        for order, orderTable in zip(self.uniqueOrders, self.orderSlices, strict=True):
            analytic = np.vstack(self._analyticWavelength[order]).T
            shift = self._wavelength_shift(order, analytic[0], shiftsNm or {}, corrections)
            if telluricCorrection is not None:
                shift = shift + telluricCorrection.correction_nm(_column_gradient_scale_nm(analytic[0]))
            orderTable["wavelength"] = list((analytic + shift).T)

        self.log.debug("completed the ``apply_wavelength_shifts`` method")

    @staticmethod
    def _wavelength_shift(
        order: int,
        wavelengths: np.ndarray,
        shiftsNm: Mapping[int | str, float],
        corrections: Mapping[int, Any] | None,
    ) -> float | np.ndarray:
        """*the shift (nm) to add to one order's columns: a number, or one value per column*

        **Key Arguments:**

        - ``order`` -- the order
        - ``wavelengths`` -- the analytic wavelength of each column of the order
        - ``shiftsNm`` -- ``{order or "all": shift (nm)}``
        - ``corrections`` -- ``{order: correction}`` or *None*; when it holds anything, only it is used

        **Return:**

        - ``shiftNm`` -- the shift to add, 0.0 for an order with no correction
        """
        if not corrections:
            return shiftsNm.get("all", 0.0) + shiftsNm.get(order, 0.0)
        if order not in corrections:
            return 0.0
        return corrections[order].correction_nm(wavelengths, _column_pixel_scale_nm(wavelengths))

    def get_order_slices(self):
        return self.orderSlices

    def get_order_wavelength_ranges(self):
        return self.wlMinMax

    def get_order_row_arcsec(self):
        """*Return the height of a row of each order's rectified image, in arcsec (the slit scale of the order)*

        **Return:**

            - ``rowArcsec`` -- list of row heights, one per order in ``self.orderSlices``
        """
        return [float(edges[-1] - edges[0]) * self.zoomFactorSlit / (len(edges) - 1) for edges in self.orderSlitEdges]

    def get_order_rectified(self):
        """*Return the rectified wavelength and slit position images for each order*

        **Return:**

            - ``orderRectifiedImages`` -- list of tuples of the form ``(wlImage, slitImage)`` for each order in ``self.orderSlices``
        """
        import numpy as np

        self.log.debug("starting the ``get_order_rectified`` method")

        orderRectifiedImages = []
        for orderTable, sp_edges, wl_edges in zip(self.orderSlices, self.orderSlitEdges, self.orderWlEdges):
            order = orderTable["order"].iloc[0]
            rectifiedImageDict = {}
            for imageName in self._cache_image_names:
                rectifiedImageDict[imageName] = np.vstack(orderTable[imageName]).T

                if False:
                    import matplotlib

                    matplotlib.use("MacOSX")
                    import matplotlib.pyplot as plt

                    fig = plt.figure(
                        num=None,
                        figsize=(135, 1),
                        dpi=None,
                        facecolor=None,
                        edgecolor=None,
                        frameon=True,
                    )
                    fig.suptitle(f"{imageName}, order {order}", fontsize=16)
                    # ROWS ARE SLIT POSITION (Y-AXIS), COLUMNS ARE WAVELENGTH (X-AXIS)

                    # Calculate sigma-clipped mean and std
                    from astropy.stats import sigma_clip

                    clipped_data = sigma_clip(rectifiedImageDict[imageName], sigma=3, maxiters=5)
                    clipped_mean = clipped_data.mean()
                    clipped_std = clipped_data.std()

                    plt.imshow(
                        rectifiedImageDict[imageName],
                        interpolation="none",
                        aspect="auto",
                        origin="lower",
                        extent=[wl_edges[0], wl_edges[-1], sp_edges[0], sp_edges[-1]],
                        vmin=clipped_mean - clipped_std,
                        vmax=clipped_mean + 7 * clipped_std,
                    )
                    plt.xlabel("Wavelength (Å)")
                    plt.ylabel("Slit offset from trace (arcsec)")
                    plt.show()

            orderRectifiedImages.append(rectifiedImageDict)

        self.log.debug("completed the ``get_order_rectified`` method")
        return orderRectifiedImages


# ----------------------------------------------------------------------
# Geometry kernels: Sutherland-Hodgman clipping against a unit pixel,
# NUMBA-JIT-COMPILED — SEE _precompute_resampling_weights FOR THE HOT
# LOOP THESE ARE CALLED FROM (MILLIONS OF CELLS PER image_transformer
# INSTANTIATION, SO THIS MUST RUN AT COMPILED SPEED, NOT PURE PYTHON)
# ----------------------------------------------------------------------


@numba.njit(cache=True, inline="always")
def _clip_halfplane_nb(xs_in, ys_in, n_in, axis, value, keep_below, xs_out, ys_out):
    """CLIP AN n_in-VERTEX POLYGON AGAINST ONE AXIS-ALIGNED HALF-PLANE,
    WRITING THE RESULT INTO CALLER-PROVIDED xs_out/ys_out (LENGTH >= n_in + 1).
    RETURNS n_out, THE NUMBER OF OUTPUT VERTICES."""
    n_out = 0
    for k in range(n_in):
        px_ = xs_in[k]
        py_ = ys_in[k]
        kk = k + 1
        if kk == n_in:
            kk = 0
        qx = xs_in[kk]
        qy = ys_in[kk]

        if axis == 0:
            pval, qval = px_, qx
        else:
            pval, qval = py_, qy

        if keep_below:
            p_in = pval <= value
            q_in = qval <= value
        else:
            p_in = pval >= value
            q_in = qval >= value

        if p_in:
            xs_out[n_out] = px_
            ys_out[n_out] = py_
            n_out += 1
        if p_in != q_in:
            t = (value - pval) / (qval - pval)
            xs_out[n_out] = px_ + t * (qx - px_)
            ys_out[n_out] = py_ + t * (qy - py_)
            n_out += 1
    return n_out


@numba.njit(cache=True, inline="always")
def _clip_to_pixel_area_nb(xs, ys, ncorners, px, py, bufA_x, bufA_y, bufB_x, bufB_y):
    """CLIP THE ncorners-VERTEX POLYGON (xs, ys) TO THE UNIT SQUARE OF
    DETECTOR PIXEL (px, py) AND RETURN THE CLIPPED POLYGON'S UNSIGNED AREA.
    USES CALLER-PROVIDED SCRATCH BUFFERS (LENGTH >= ncorners + 4) PING-PONG
    STYLE ACROSS THE 4 HALF-PLANE CLIPS — NO PER-CALL ALLOCATION."""
    n = _clip_halfplane_nb(xs, ys, ncorners, 0, px - 0.5, False, bufA_x, bufA_y)
    if n < 3:
        return 0.0
    n = _clip_halfplane_nb(bufA_x, bufA_y, n, 0, px + 0.5, True, bufB_x, bufB_y)
    if n < 3:
        return 0.0
    n = _clip_halfplane_nb(bufB_x, bufB_y, n, 1, py - 0.5, False, bufA_x, bufA_y)
    if n < 3:
        return 0.0
    n = _clip_halfplane_nb(bufA_x, bufA_y, n, 1, py + 0.5, True, bufB_x, bufB_y)
    if n < 3:
        return 0.0

    # SHOELACE AREA ON THE FINAL CLIPPED POLYGON
    a = 0.0
    for k in range(n):
        kk = k + 1
        if kk == n:
            kk = 0
        a += bufB_x[k] * bufB_y[kk] - bufB_x[kk] * bufB_y[k]
    return 0.5 * abs(a)


@numba.njit(cache=True)
def _resample_weights_kernel(
    xb,
    yb,
    px_lo,
    px_hi,
    py_lo,
    py_hi,
    iOut,
    jOut,
    pxOut,
    pyOut,
    areaOut,
    coverage,
):
    """FOR EVERY (i, j) OUTPUT CELL, CLIP ITS BOUNDARY POLYGON AGAINST EVERY
    CANDIDATE DETECTOR PIXEL IN ITS [px_lo, px_hi] x [py_lo, py_hi] BOUNDING
    BOX AND RECORD THE OVERLAP AREA. CELLS WITH px_hi < px_lo ARE SKIPPED
    (OFF-DETECTOR/NON-FINITE SENTINEL, SET BY THE CALLER).

    RETURNS nOut, THE NUMBER OF (i, j, px, py, area) ENTRIES WRITTEN INTO
    THE PREALLOCATED iOut/jOut/pxOut/pyOut/areaOut[:nOut]. coverage IS
    ACCUMULATED IN PLACE."""
    n_sp, n_wl, ncorners = xb.shape
    MAXV = ncorners + 4
    bufA_x = np.empty(MAXV, dtype=np.float64)
    bufA_y = np.empty(MAXV, dtype=np.float64)
    bufB_x = np.empty(MAXV, dtype=np.float64)
    bufB_y = np.empty(MAXV, dtype=np.float64)

    nOut = 0
    for i in range(n_sp):
        for j in range(n_wl):
            plo = px_lo[i, j]
            phi = px_hi[i, j]
            if phi < plo:
                continue
            qlo = py_lo[i, j]
            qhi = py_hi[i, j]
            xs = xb[i, j]
            ys = yb[i, j]

            for py in range(qlo, qhi + 1):
                for px in range(plo, phi + 1):
                    a = _clip_to_pixel_area_nb(xs, ys, ncorners, px, py, bufA_x, bufA_y, bufB_x, bufB_y)
                    if a > 0.0:
                        iOut[nOut] = i
                        jOut[nOut] = j
                        pxOut[nOut] = px
                        pyOut[nOut] = py
                        areaOut[nOut] = a
                        nOut += 1
                        coverage[i, j] += a
    return nOut


def _pixel_boundaries_grid(sp_edges, wl_edges, edge_samples):
    """
    Boundary of every output-pixel cell in (SP, WL) space for a full
    ``sp_edges``/``wl_edges`` grid, traversed counter-clockwise, with
    `edge_samples` points per edge (>=1). Extra points let a curved
    mapping be followed accurately.

    VECTORIZED OVER THE WHOLE (n_sp, n_wl) GRID IN ONE SHOT — REPLACES A
    PER-CELL PYTHON LOOP CALLING THIS ONCE PER CELL, WHICH DOMINATED THE
    COST OF _precompute_resampling_weights AT REALISTIC GRID SIZES
    (n_sp * n_wl IN THE MILLIONS ACROSS ALL ORDERS).

    Returns ``spBlock, wlBlock`` of shape ``(n_sp, n_wl, 4 * edge_samples)``.
    """
    import numpy as np

    sp0, sp1 = sp_edges[:-1, None], sp_edges[1:, None]  # (n_sp, 1)
    wl0, wl1 = wl_edges[None, :-1], wl_edges[None, 1:]  # (1, n_wl)

    t = np.linspace(0.0, 1.0, edge_samples + 1)[:-1]  # exclude endpoint, (edge_samples,)

    n_sp = sp_edges.shape[0] - 1
    n_wl = wl_edges.shape[0] - 1

    shape = (n_sp, n_wl, edge_samples)

    # BROADCAST EACH EDGE OF THE CELL BOUNDARY TO SHAPE (n_sp, n_wl, edge_samples)
    bottom_sp = np.broadcast_to(sp0[:, :, None] + t * (sp1 - sp0)[:, :, None], shape)  # wl = wl0
    bottom_wl = np.broadcast_to(wl0[:, :, None], shape)

    right_sp = np.broadcast_to(sp1[:, :, None], shape)  # sp = sp1
    right_wl = np.broadcast_to(wl0[:, :, None] + t * (wl1 - wl0)[:, :, None], shape)

    top_sp = np.broadcast_to(sp1[:, :, None] + t * (sp0 - sp1)[:, :, None], shape)  # wl = wl1
    top_wl = np.broadcast_to(wl1[:, :, None], shape)

    left_sp = np.broadcast_to(sp0[:, :, None], shape)  # sp = sp0
    left_wl = np.broadcast_to(wl1[:, :, None] + t * (wl0 - wl1)[:, :, None], shape)

    spBlock = np.concatenate([bottom_sp, right_sp, top_sp, left_sp], axis=2)
    wlBlock = np.concatenate([bottom_wl, right_wl, top_wl, left_wl], axis=2)
    return spBlock, wlBlock


def _pixel_uniform_wavelength_edges(wavelengths, pixelX, pixelY, samplesPerPixel):
    """*Wavelength bin edges spaced evenly in detector pixels along an order's trace*

    **Key Arguments:**

    - ``wavelengths`` -- 1D wavelengths sampled densely along the trace, in increasing order
    - ``pixelX``, ``pixelY`` -- detector position of the trace at each wavelength
    - ``samplesPerPixel`` -- number of bins per detector pixel of path length

    **Return:**

    - ``wlEdges`` -- 1D array of wavelength edges, starting at the first usable wavelength
    """
    import numpy as np

    # KEEP THE LONGEST CONTIGUOUS RUN OF FINITE SAMPLES, SO THE PATH NEVER JUMPS ACROSS A GAP
    finite = np.isfinite(wavelengths) & np.isfinite(pixelX) & np.isfinite(pixelY)
    bounds = np.flatnonzero(np.diff(np.concatenate([[0], finite.astype(np.int8), [0]])))
    runStarts, runEnds = bounds[::2], bounds[1::2]
    if len(runStarts) == 0:
        raise ValueError("Cannot build wavelength edges: no finite trace samples on the detector.")
    longest = np.argmax(runEnds - runStarts)
    run = slice(runStarts[longest], runEnds[longest])
    wavelengths, pixelX, pixelY = wavelengths[run], pixelX[run], pixelY[run]
    if len(wavelengths) < 2:
        raise ValueError("Cannot build wavelength edges: fewer than 2 finite trace samples on the detector.")

    pathLength = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(pixelX), np.diff(pixelY)))])
    # np.interp NEEDS A STRICTLY INCREASING PATH — DROP REPEATED DETECTOR POSITIONS
    keep = np.concatenate([[True], np.diff(pathLength) > 0])
    if keep.sum() < 2:
        raise ValueError("Cannot build wavelength edges: the trace has zero length on the detector.")

    targets = np.arange(0.0, pathLength[keep][-1], 1.0 / samplesPerPixel)
    return np.interp(targets, pathLength[keep], wavelengths[keep])


def _column_gradient_scale_nm(wavelengths: np.ndarray) -> np.ndarray:
    """*Pixel scale (nm) of each column from the absolute gradient of the wavelengths, one-sided at the two ends*

    An order of one column has no scale, so it gets 0 and is not moved.

    **Key Arguments:**

    - ``wavelengths`` -- 1D wavelengths of consecutive columns

    **Return:**

    - ``pixelScaleNm`` -- the absolute gradient of the wavelengths
    """
    if len(wavelengths) < 2:
        return np.zeros(len(wavelengths))
    return np.abs(np.gradient(np.asarray(wavelengths, dtype=float)))


def _column_pixel_scale_nm(wavelengths: np.ndarray) -> np.ndarray:
    """*Pixel scale (nm) of each column as the extraction measures it: half the difference of its neighbours*

    The first and last columns have no two neighbours, so they get NaN.

    **Key Arguments:**

    - ``wavelengths`` -- 1D wavelengths of consecutive columns

    **Return:**

    - ``pixelScaleNm`` -- the absolute central difference of the wavelengths, with NaN at both ends
    """
    pixelScaleNm = np.full(len(wavelengths), np.nan)
    pixelScaleNm[1:-1] = np.abs(wavelengths[2:] - wavelengths[:-2]) / 2
    return pixelScaleNm


def _arcsec_per_pixel(slitProbeArcsec, centreX, centreY, offsetX, offsetY):
    """*Median slit scale (arcsec per detector pixel) from trace points and points offset along the slit*

    **Key Arguments:**

    - ``slitProbeArcsec`` -- slit offset (arcsec) between each centre point and its offset point
    - ``centreX``, ``centreY`` -- detector positions of the trace centre
    - ``offsetX``, ``offsetY`` -- detector positions of the same wavelengths offset along the slit

    **Return:**

    - ``arcsecPerPixel`` -- median arcsec per detector pixel along the slit
    """
    import numpy as np

    distance = np.hypot(offsetX - centreX, offsetY - centreY)
    usable = np.isfinite(distance) & (distance > 0)
    if not usable.any():
        raise ValueError("Cannot measure the slit scale (arcsec per pixel): no slit probe landed on the detector.")
    return slitProbeArcsec / np.median(distance[usable])


def _rebin_resampling_weights(i, j, px, py, area, nSp, nWl, zoomSlit, zoomWavelength, nx, ny):
    """*Merge zoomed-grid pixel-overlap weights into the rebinned (detector-resolution) output grid*

    Matches ``image_transformer._unzoom``: sub-cells beyond the last whole zoom block are dropped, and a grid
    smaller than one zoom block is not rebinned. Overlaps of the same detector pixel within one output cell
    are summed into a single weight.

    **Key Arguments:**

    - ``i``, ``j`` -- zoomed-grid slit and wavelength indices of each overlap
    - ``px``, ``py`` -- detector pixel of each overlap
    - ``area`` -- overlap area of each entry (in detector pixels)
    - ``nSp``, ``nWl`` -- zoomed-grid shape
    - ``zoomSlit``, ``zoomWavelength`` -- zoom factors along the slit and wavelength axes
    - ``nx``, ``ny`` -- detector shape

    **Return:**

    - ``rebinned`` -- dict of ``flatIdx``, ``px``, ``py``, ``area`` arrays and the output grid ``shape``
    """
    import numpy as np

    nSpOut, nWlOut = nSp // zoomSlit, nWl // zoomWavelength
    if nSpOut == 0 or nWlOut == 0:
        zoomSlit, zoomWavelength, nSpOut, nWlOut = 1, 1, nSp, nWl

    iOut, jOut = i // zoomSlit, j // zoomWavelength
    keep = (iOut < nSpOut) & (jOut < nWlOut)
    cellIdx = iOut[keep].astype(np.int64) * nWlOut + jOut[keep]
    pixelIdx = py[keep].astype(np.int64) * nx + px[keep]

    uniqueKeys, inverse = np.unique(cellIdx * (nx * ny) + pixelIdx, return_inverse=True)
    summedArea = np.bincount(inverse, weights=area[keep], minlength=len(uniqueKeys))
    uniquePixels = uniqueKeys % (nx * ny)

    return {
        "flatIdx": uniqueKeys // (nx * ny),
        "px": uniquePixels % nx,
        "py": uniquePixels // nx,
        "area": summedArea,
        "shape": (nSpOut, nWlOut),
    }


def _apply_weights(
    ndarray: np.ndarray, weights: dict[str, Any], badPixels: np.ndarray | None = None, squareWeights: bool = False
) -> np.ndarray:
    """*Weighted sum of detector pixels into the rebinned output grid, leaving out flagged pixels*

    Without ``badPixels`` every pixel is summed with its overlap area. With it, flagged pixels are left out of the
    sum and the cell is scaled by (all overlap area) / (good overlap area), so a cell keeps the flux of one full
    cell and does not carry a flagged pixel's value. A cell with no good pixel keeps its all-pixel sum (it is
    masked by the caller). A cell with no flagged pixel is exactly the plain weighted sum.

    With ``squareWeights`` each pixel enters with the squared weight w^2 (w the overlap area, times the cell's
    renormalisation scale), so a variance image gives the variance of the weighted sum.

    **Key Arguments:**

    - ``ndarray`` -- 2D detector-space image
    - ``weights`` -- rebinned weights dict from ``_rebin_resampling_weights``
    - ``badPixels`` -- optional 2D boolean detector-space array, True where a pixel is flagged. Default *None*
    - ``squareWeights`` -- if True, weight each pixel by the square of its weight. Default *False*

    **Return:**

    - ``rectified`` -- 2D array of shape ``weights["shape"]``
    """
    import numpy as np

    nSpOut, nWlOut = weights["shape"]
    nCells = nSpOut * nWlOut
    flatIdx, area = weights["flatIdx"], weights["area"]
    pixelWeight = area * area if squareWeights else area
    weighted = ndarray[weights["py"], weights["px"]] * pixelWeight
    total = np.bincount(flatIdx, weights=weighted, minlength=nCells)
    if badPixels is None:
        return total.reshape(nSpOut, nWlOut)

    isBad = badPixels[weights["py"], weights["px"]]
    goodAreaEach = np.where(isBad, 0.0, area)
    goodArea = np.bincount(flatIdx, weights=goodAreaEach, minlength=nCells)
    allArea = np.bincount(flatIdx, weights=area, minlength=nCells)
    # CELLS WITH NO FLAGGED PIXEL, OR NO GOOD PIXEL, KEEP THE PLAIN SUM
    canRenormalise = (goodArea > 0) & (goodArea < allArea)
    if not canRenormalise.any():
        return total.reshape(nSpOut, nWlOut)

    # WHERE, NOT MULTIPLICATION, SO A NON-FINITE VALUE UNDER THE MASK CANNOT POISON THE CELL
    goodSum = np.bincount(flatIdx, weights=np.where(isBad, 0.0, weighted), minlength=nCells)
    scale = np.divide(allArea, goodArea, out=np.ones_like(allArea), where=canRenormalise)
    cellScale = scale * scale if squareWeights else scale
    return np.where(canRenormalise, goodSum * cellScale, total).reshape(nSpOut, nWlOut)
