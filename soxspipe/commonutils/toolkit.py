#!/usr/bin/env python
"""
*small reusable functions used throughout soxspipe*

Author
: David Young

Date Created
: September 18, 2020
"""

import logging
import os
import re
import sys
from collections.abc import Iterator, Sequence
from contextlib import contextmanager
from datetime import UTC, datetime
from os.path import expanduser
from typing import TYPE_CHECKING, Literal, NamedTuple

from soxspipe.commonutils import detector_lookup, keyword_lookup
from soxspipe.commonutils.dispersion_map_to_pixel_arrays import (
    dispersion_map_to_pixel_arrays,
)
from soxspipe.commonutils.figure_guard import closes_its_figures
from soxspipe.commonutils.instrument_identifier import (
    SOXS_INSTRUMENT,
    XSH_INSTRUMENT,
    instrument_identifier,
    settings_instrument,
)
from soxspipe.commonutils.log_levels import RECIPE_LOG_LEVEL
from soxspipe.commonutils.polynomials import (
    chebyshev_order_xy_polynomials,
)
from soxspipe.commonutils.qual_bits import bad_pixels
from soxspipe.commonutils.spectrum_names import SPECTRUM_SUFFIX
from soxspipe.commonutils.workspace_paths import CURRENT_DIRECTORY_ROOTS, expand_workspace_root, path_under_root

if TYPE_CHECKING:
    from collections.abc import Iterable, Mapping

    import numpy as np
    import pandas as pd
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure

    from soxspipe.commonutils.merged_spectrum_qc_overlays import skyline_style

os.environ["TERM"] = "vt100"

# SOXS VIS ORDER NUMBER (AS IN THE STATIC TABLES, PRODUCTS, QCS AND PLOTS) TO ITS BAND
SOXS_VIS_ORDER_BANDS = {1: "r", 2: "u", 3: "g", 4: "i"}
# THE SOXS VIS ORDER NUMBERS FROM THE SHORTEST TO THE LONGEST WAVELENGTHS (u, g, r, i)
SOXS_VIS_ORDERS_BLUE_TO_RED = (2, 3, 1, 4)

# QC PLOT LAYOUT (INCHES)
QC_PLOT_PANEL_WIDTH_INCHES = 5.2
QC_TABLE_ROW_HEIGHT_INCHES = 0.25
QC_PLOT_DECORATION_HEIGHT_INCHES = 2.0
QC_RESIDUAL_ROW_HEIGHT_INCHES = 2.5
QC_STRIP_ROW_HEIGHT_INCHES = 2.0
# DROP THE LEGENDS BELOW THE TICK LABELS, BESIDE THE AXIS LABEL
QC_LEGEND_OFFSET_POINTS = 14
# THE FONT SIZE OF THE ONE-ROW LEGEND UNDER THE MERGED-SPECTRUM QC PLOT
MERGED_LEGEND_FONT_SIZE = 6
# THE ONE-ROW LEGEND IS WIDE, SO IT SITS BELOW THE X-AXIS LABEL AND NOT BESIDE IT
MERGED_LEGEND_OFFSET_POINTS = 32
# THE Y LIMITS OF THE SNR PANEL WHEN NO SNR VALUE IS FINITE
EMPTY_SNR_YLIM = (0.0, 1.0)

# THE QC TABLE COLUMN THAT HOLDS COUNTS (INTEGERS) AND MEASURES (FLOATS) SIDE BY SIDE
QC_VALUE_COLUMN = "qc_value"

# THE LOGGER THAT `logging.captureWarnings` SENDS PYTHON WARNINGS TO
WARNINGS_LOGGER_NAME = "py.warnings"

# LIBRARY WARNINGS THAT ARE EXPECTED AND CHANGE NOTHING IN THE PRODUCTS. EACH FILTER MATCHES THE FULL MESSAGE (ANCHORED
# AT BOTH ENDS) AND THE CATEGORY. THE FIRST TWO HAVE TOO MANY CALL SITES TO WRAP (ABOUT 150 `sigma_clip` CALLS, EVERY
# ESO HEADER CARD), SO THEY ARE ALSO TIED TO THE ASTROPY 7.2.2 MODULE THAT RAISES THEM
CARD_TOO_LONG_MESSAGE = "Card is too long, comment will be truncated."
CARD_TOO_LONG_MODULE = "astropy.io.fits.card"
SIGMA_CLIP_INVALID_MESSAGE = "Input data contains invalid values (NaNs or infs), which were automatically clipped."
SIGMA_CLIP_INVALID_MODULE = "astropy.stats.sigma_clipping"
# ASTROPY'S NOTE THAT A LEVMAR FIT MAY NOT HAVE CONVERGED. THIS ONE IS A DELIBERATE PREFIX MATCH: THE TEXT AFTER
# "; check" VARIES BETWEEN THE ASTROPY CODE PATHS. IT IS A REAL SIGNAL ELSEWHERE, SO IT IS HIDDEN AT THE FIT SITES ONLY
FIT_UNSUCCESSFUL_PREFIX = "The fit may be unsuccessful"
# THE NUMPY WARNINGS THAT SCIPY'S `leastsq` RAISES IN `scipy.optimize._minpack_py` WHEN IT INVERTS A SINGULAR JACOBIAN
# FOR A COVARIANCE NO CALLER READS
MINPACK_MODULE = "scipy.optimize._minpack_py"
MINPACK_COVARIANCE_MESSAGES = ("invalid value encountered in matmul", "overflow encountered in matmul")
# THE `ier` CODES OF SCIPY'S `leastsq` THAT MEAN A SOLUTION WAS FOUND. ASTROPY'S LEVMAR FITTER STORES IT AS
# `fit_info['ierr']` AND WARNS "THE FIT MAY BE UNSUCCESSFUL" FOR ANY OTHER CODE
LEAST_SQUARES_CONVERGED_CODES = frozenset({1, 2, 3, 4})
# THE NUMPY WARNING ASTROPY'S NON-LINEAR FITTERS RAISE WHEN THEY SCALE THAT SAME UNREAD COVARIANCE BY THE RESIDUAL SUM
ASTROPY_FITTING_MODULE = "astropy.modeling.fitting"
ASTROPY_COVARIANCE_SCALING_MESSAGE = "overflow encountered in multiply"
# MATPLOTLIB 3.9'S NOTE THAT IT KEPT THE UNCONSTRAINED LAYOUT BECAUSE A PANEL COLLAPSED. IT IS RAISED WITH A STACK LEVEL
# THAT POINTS AT THE CALLER, SO IT IS NOT TIED TO A MODULE
CONSTRAINED_LAYOUT_MESSAGE = (
    "constrained_layout not applied because axes sizes collapsed to zero.  "
    "Try making figure larger or Axes decorations smaller."
)

# EXTRACTION NOTES PRINTED UNDER A QC PLOT
# THE MOST NOTES DRAWN ON A PLOT. THE REST ARE SUMMARISED AS A COUNT
MAX_PLOT_NOTES = 20
# CHARACTERS PER LINE BEFORE A LONG NOTE IS WRAPPED (MONOSPACE, NOTE_FONT_SIZE_POINTS, ON A 14 INCH WIDE FIGURE)
NOTE_WRAP_WIDTH = 160
NOTE_FONT_SIZE_POINTS = 7
# LINE PITCH AS A MULTIPLE OF THE FONT SIZE
NOTE_LINE_SPACING = 1.4
# GAP IN POINTS BETWEEN THE FIGURE EDGE AND THE FIRST NOTE
NOTE_TOP_GAP_POINTS = 6
NOTE_LEFT_MARGIN = 0.01
NOTE_ERROR_COLOUR = "#dc322f"
NOTE_WARNING_COLOUR = "darkorange"
NOTE_SUMMARY_COLOUR = "dimgrey"

# THE QC ROW OF AN ORDER JOIN IS NAMED "ORDER JOIN WAVE <RED ORDER>-<BLUE ORDER>" (DY-2744), LIKE "ORDER JOIN RATIO ..."
ORDER_JOIN_QC_PREFIX = "ORDER JOIN WAVE"
ORDER_JOIN_CARD_PATTERN = re.compile(rf"(?:HIERARCH )?ESO QC {ORDER_JOIN_QC_PREFIX} \d+-\d+")
# SHORT ENOUGH FOR THE 80-CHARACTER CARD OF "ESO QC ORDER JOIN WAVE <N>-<N>" WITH ITS VALUE, SO THE COMMENT IS NOT CUT
ORDER_JOIN_QC_COMMENT = "Order join wavelength (nm)"
# THE JOIN WAVELENGTH IN THE HEADER KEEPS THIS MANY DECIMALS (nm)
ORDER_JOIN_DECIMALS = 3

# SKY-LINE BLEND MERGE (DY-1645): FAINTEST CATALOGUE LINE THAT TAKES PART, IN THE CATALOGUE'S FLUX UNITS
SKYLINE_MIN_LINE_FLUX = 0.5
# CONSECUTIVE LINES CLOSER THAN THIS (nm) ARE ONE UNRESOLVED BLEND
SKYLINE_MERGE_GAP_NM = 0.1
# A MERGED LINE MUST HAVE MORE THAN THIS SUMMED FLUX TO BE USED FOR CALIBRATION
SKYLINE_MIN_GROUP_FLUX = 5.0
# A NEIGHBOUR WITHIN THIS DISTANCE (nm) ...
SKYLINE_ISOLATION_NM = 0.35
# ... WITH MORE THAN THIS FRACTION OF A LINE'S FLUX MEANS THE LINE IS NOT ISOLATED
SKYLINE_NEIGHBOUR_FLUX_RATIO = 0.2
# THE RESOLVING POWER THE SKY-LINE WIDTHS SCALE WITH. SOXS: MEASURED, SLIT1.0 (soxs_detector_parameters.yaml spec-res,
# DY-2378). X-SHOOTER: NOMINAL, 0.9 ARCSEC SLIT (ESO X-SHOOTER USER MANUAL). THE ISOLATED FLAG OF xsh/skylines.fits IS
# BUILT WITH THESE VALUES, SO REBUILD IT WITH tools/build_xsh_skyline_isolated_flag.py WHEN ONE CHANGES
SKYLINE_RESOLVING_POWER = {
    SOXS_INSTRUMENT: {"VIS": 4770, "NIR": 6147},
    XSH_INSTRUMENT: {"VIS": 8900, "NIR": 5600},
}


def order_label(order: int | float, arm: str) -> str:
    """*the label for an echelle order: its number, plus its band letter for SOXS VIS*

    **Key Arguments:**

    - ``order`` -- the order number
    - ``arm`` -- the arm the order belongs to (e.g. ``VIS``). Case is ignored

    **Return:**

    - ``label`` -- e.g. ``"1 (r)"`` for SOXS VIS order 1 and ``"11"`` for order 11 of any other arm

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import order_label
    label = order_label(1, "VIS")
    ```
    """
    order = int(order)
    if str(arm).upper() == "VIS" and order in SOXS_VIS_ORDER_BANDS:
        return f"{order} ({SOXS_VIS_ORDER_BANDS[order]})"
    return f"{order}"


def cut_image_slice(log, frame, width, length, x, y, sliceAxis="x", median=False, debug=False):
    """*cut and return an N-pixel wide and M-pixels long slice, centred on a given coordinate from an image frame*

    **Key Arguments:**

    - ``log`` -- logger
    - ``frame`` -- the data array to cut the slice from (masked array)
    - ``width`` -- width of the slice (odd number)
    - ``length`` -- length of the slice
    - ``x`` -- x-coordinate
    - ``y`` -- y-coordinate
    - ``sliceAxis`` -- the axis along which slice is to be taken. Default *x*
    - ``median`` -- collapse the slice to a median value across its width
    - ``debug`` -- generate a plot of slice. Useful for debugging.

    **Return:**

    - ``sliceOut`` -- the median-collapsed slice when ``median`` is True, otherwise the full uncollapsed cut
    - ``slice_length_offset`` -- the pixel offset of the slice start along its length
    - ``slice_width_centre`` -- the pixel coordinate of the centre of the collapsed rows

    All three are *None* when the slice would fall outside the frame.

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import cut_image_slice
    sliceOut, slice_length_offset, slice_width_centre = cut_image_slice(
        log=self.log, frame=self.pinholeFlat.data, width=1, length=sliceLength, x=x_fit, y=y_fit, median=True
    )
    if sliceOut is None:
        return None
    ```
    """
    log.debug("starting the ``cut_image_slice`` function")

    import random

    import numpy as np
    import numpy.ma as ma

    halfSlice = length / 2
    # NEED AN EVEN PIXEL SIZE
    halfwidth = (width - 1) / 2 if width % 2 != 0 else width / 2

    if sliceAxis == "x":
        axisA = x
        axisB = y
        axisALen = frame.shape[1]
        axisBLen = frame.shape[0]
    elif sliceAxis == "y":
        axisB = x
        axisA = y
        axisALen = frame.shape[0]
        axisBLen = frame.shape[1]
    else:
        raise ValueError("sliceAxis needs to be either 'x' or 'y'")

    # CHECK WE ARE NOT GOING BEYOND BOUNDS OF FRAME
    if (axisA > axisALen - halfSlice) or (axisB > axisBLen - halfwidth) or (axisA < halfSlice) or (axisB < halfwidth):
        return None, None, None

    slice_length_offset = int(axisA - halfSlice)
    widthStart = int(axisB - halfwidth)
    widthStop = int(axisB + halfwidth + 1)
    if sliceAxis == "x":
        sliceFull = frame[widthStart:widthStop, slice_length_offset : int(axisA + halfSlice)]
    else:
        sliceFull = frame[slice_length_offset : int(axisA + halfSlice), widthStart:widthStop]
    # PIXEL CENTRES SIT AT INTEGER INDICES AND THE STOP INDEX IS EXCLUSIVE, SO THE LAST ROW COLLAPSED IS `widthStop - 1`
    slice_width_centre = (widthStart + widthStop - 1) / 2

    # # FORCE CONVERSION OF CCDData OBJECT TO NUMPY ARRAY
    # maskedDataArray = np.ma.array(sliceFull.data, mask=sliceFull.mask)
    # try:
    #     sliceFull.data=sliceFull.data - np.percentile(maskedDataArray, 30)
    # except:
    #     pass

    if median:
        sliceOut = ma.median(sliceFull, axis=1) if sliceAxis == "y" else ma.median(sliceFull, axis=0)
    else:
        sliceOut = sliceFull

    # DELIBERATELY DISABLED DEBUG PLOT: THE LEADING `False` SHORT-CIRCUITS, SO `random` NEVER RUNS
    if False and debug and random.randint(1, 101) < 5:  # noqa: SIM223, S311
        import matplotlib.pyplot as plt

        # CHECK THE SLICE POINTS IF NEEDED
        sliceImg = np.rot90(sliceFull, 1) if sliceAxis == "y" else sliceFull
        plt.imshow(sliceImg)
        plt.show()
        xx = np.arange(0, len(sliceOut))
        plt.figure(figsize=(8, 5))
        if sliceAxis == "y":
            plt.plot(xx, sliceOut, "ko", label=f"x={axisB}, y={axisA}, sliceAxis={sliceAxis}")
        if sliceAxis == "x":
            plt.plot(xx, sliceOut, "ko", label=f"x={axisA}, y={axisB}, sliceAxis={sliceAxis}")
        plt.xlabel("Position")
        plt.ylabel("Flux")
        plt.legend()
        plt.show()

    log.debug("completed the ``cut_image_slice`` function")
    return sliceOut, slice_length_offset, slice_width_centre


@closes_its_figures
def quicklook_image(
    log,
    CCDObject,
    show=True,
    ext="data",
    stdWindow=3,
    title=False,
    surfacePlot=False,
    dispMap=False,
    dispMapImage=False,
    inst=False,
    settings=False,
    skylines=False,
    saveToPath=False,
):
    """*generate a quicklook image of a CCDObject - useful for development/debugging*

    **Key Arguments:**

    - ``log`` -- logger
    - ``CCDObject`` -- the CCDObject to plot
    - ``show`` -- show the image. Set to False to skip
    - ``ext`` -- the name of the the extension to show. Can be "data", "mask" or "err". Default "data".
    - ``stdWindow`` -- the width of the colour scale in standard deviations, centred on the median. Default *3*
    - ``title`` -- give a title for the plot
    - ``surfacePlot`` -- plot as a 3D surface plot
    - ``dispMap`` -- path to dispersion map. Default *False*
    - ``dispMapImage`` -- the 2D dispersion map image. Needs ``settings``. Without it the overlay is skipped with a
      warning and no error is raised
    - ``inst`` -- provide instrument name if no header exists
    - ``settings`` -- the soxspipe settings dictionary, used to look up the arm and skylines. Default *False*
    - ``skylines`` -- mark skylines on image. Needs ``settings``. Without it the overlay is skipped with a warning
      and no error is raised
    - ``saveToPath`` -- path to save the plot to. Default *False*

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import quicklook_image
    quicklook_image(
        log=self.log, CCDObject=myframe, show=True)
    ```
    """
    log.debug("starting the ``quicklook_image`` function")

    if not show and not saveToPath:
        return

    from copy import copy

    import matplotlib as mpl

    originalRC = dict(mpl.rcParams)
    import matplotlib.pyplot as plt

    if settings:
        kw, arm = _quicklook_header_lookups(log, CCDObject, settings)

    frame = _quicklook_frame_array(CCDObject, ext)

    inst = _quicklook_instrument(log, CCDObject) if inst is False else instrument_identifier(inst)

    # THE OVERLAYS NEED THE KEYWORD LOOKUP AND ARM, WHICH ONLY `settings` PROVIDES. A COSMETIC OVERLAY MUST NOT ABORT A
    # REDUCTION, SO SKIP IT AND WARN INSTEAD OF RAISING
    drawDispMap = not isinstance(dispMapImage, bool)
    if (drawDispMap or skylines) and not settings:
        log.warning(
            "quicklook_image: the dispersion map overlay and skylines need the `settings` argument, "
            "so they are not drawn"
        )
        drawDispMap = False
        skylines = False

    skylinesDF = get_skylines_dataframe(log, settings, arm) if skylines else False

    # MASK THE INTER-ORDER PIXELS, KEEPING ANY MASK THE FRAME ALREADY CARRIES
    if drawDispMap:
        gridLinePixelTable, frame = _apply_inter_order_mask(
            log=log,
            frame=frame,
            CCDObject=CCDObject,
            dispMap=dispMap,
            dispMapImage=dispMapImage,
            kw=kw,
            skylinesDF=skylinesDF,
        )

    rotatedImg = _rotate_for_display(frame, inst)

    from astropy.stats import sigma_clipped_stats

    mean, median, std = sigma_clipped_stats(frame, sigma=50.0, stdfunc="mad_std", cenfunc="median", maxiters=3)

    # std = np.nanstd(frame)
    # mean = np.nanmean(frame)
    # median = np.nanmean(frame)
    palette = copy(plt.cm.viridis)
    palette.set_bad("#dc322f", 1.0)
    vmax = median + stdWindow * 0.5 * std
    vmin = median - stdWindow * 0.5 * std

    if surfacePlot:
        fig, ax2 = _draw_surface_plot(rotatedImg, frame, inst, vmin, vmax)
    else:
        if rotatedImg.shape[0] - rotatedImg.shape[1] > 1000:
            fig = plt.figure(figsize=(5, 12))
        else:
            fig = plt.figure(figsize=(12, 5))
        # palette.set_over('r', 1.0)
        # palette.set_under('g', 1.0)
        ax2 = fig.add_subplot(111)

    if drawDispMap:
        _draw_dispersion_grid_lines(ax2, gridLinePixelTable, inst)

    _draw_detector_image(
        fig=fig,
        ax2=ax2,
        rotatedImg=rotatedImg,
        vmin=vmin,
        vmax=vmax,
        palette=palette,
        mean=mean,
        surfacePlot=surfacePlot,
        title=title,
        inst=inst,
    )

    if show:
        # plt.pause(0.1)
        plt.show()

    if saveToPath:
        save_qc_plot(saveToPath)
        plt.clf()  # CLEAR FIGURE
    mpl.rcParams.update(originalRC)
    plt.close("all")

    log.debug("completed the ``quicklook_image`` function")
    return


def _quicklook_header_lookups(log, CCDObject, settings):
    """*build the keyword lookup for a quicklook frame and read its arm, validating the lookups on the way*

    **Key Arguments:**

    - ``log`` -- logger
    - ``CCDObject`` -- the CCDObject to plot
    - ``settings`` -- the soxspipe settings dictionary

    **Return:**

    - ``kw`` -- the fits keyword lookup function
    - ``arm`` -- the spectrograph arm the frame was taken with
    """
    # RESOLVED PER CALL, AS `quicklook_image` DID: THE MODULE-LEVEL NAMES ARE BOUND AT IMPORT AND WOULD NOT
    # SEE A LOOKUP PATCHED ON THE PACKAGE
    from soxspipe.commonutils import detector_lookup, keyword_lookup

    # KEYWORD LOOKUP OBJECT - LOOKUP KEYWORD FROM DICTIONARY IN RESOURCES
    # FOLDER
    kw = keyword_lookup(log=log, settings=settings).get
    arm = CCDObject.header[kw("SEQ_ARM")]
    # UNUSED, BUT THE LOOKUP RAISES KeyError FOR A MISSING KEYWORD; DELETING IT REMOVES THAT FAILURE
    dateObs = CCDObject.header[kw("DATE_OBS")]  # noqa: F841

    # DETECTOR PARAMETERS LOOKUP OBJECT
    detectorParams = detector_lookup(log=log, settings=settings).get(arm)

    # USE THIS ELSEWHERE IN THE OBJECT METHODS
    dp = detectorParams
    # UNUSED, BUT THE LOOKUP RAISES KeyError FOR A MISSING PARAMETER; DELETING IT REMOVES THAT FAILURE
    science_pixels = dp["science-pixels"]  # noqa: F841

    return kw, arm


def _apply_inter_order_mask(log, frame, CCDObject, dispMap, dispMapImage, kw, skylinesDF):
    """*mask a quicklook frame's inter-order pixels and return the dispersion grid lines to draw*

    **Key Arguments:**

    - ``log`` -- logger
    - ``frame`` -- the array being plotted. It is not modified
    - ``CCDObject`` -- the CCDObject the frame came from
    - ``dispMap`` -- path to dispersion map
    - ``dispMapImage`` -- the 2D dispersion map image
    - ``kw`` -- the fits keyword lookup function
    - ``skylinesDF`` -- the skylines dataframe, or *False* for none

    **Return:**

    - ``gridLinePixelTable`` -- the pixel coordinates of the dispersion solution grid lines
    - ``maskedFrame`` -- a masked array of the frame, with the inter-order pixels added to any existing mask

    The inter-order mask must have the same shape as the frame. If it does not, a warning is logged, the
    inter-order pixels are not masked, and ``maskedFrame`` carries only the frame's existing mask. The grid lines are
    still returned, so a cosmetic overlay never aborts a reduction.
    """
    import numpy as np

    gridLinePixelTable, interOrderMask = create_dispersion_solution_grid_lines_for_plot(
        log=log,
        dispMap=dispMap,
        dispMapImage=dispMapImage,
        associatedFrame=CCDObject,
        kw=kw,
        skylines=skylinesDF,
    )

    if np.shape(interOrderMask) != np.shape(frame):
        log.warning(
            f"quicklook_image: inter-order mask shape {np.shape(interOrderMask)} does not match "
            f"frame shape {np.shape(frame)}, so the inter-order pixels are not masked"
        )
        return gridLinePixelTable, np.ma.masked_array(frame, mask=np.ma.getmaskarray(frame))

    maskedFrame = np.ma.masked_array(frame, mask=np.ma.getmaskarray(frame) | (interOrderMask == 1))

    return gridLinePixelTable, maskedFrame


def _draw_detector_image(fig, ax2, rotatedImg, vmin, vmax, palette, mean, surfacePlot, title, inst):
    """*draw the detector image, its colour bar and its title onto the quicklook figure*

    **Key Arguments:**

    - ``fig`` -- the quicklook figure
    - ``ax2`` -- the axes to draw the image on
    - ``rotatedImg`` -- the image array, rotated for display
    - ``vmin`` -- the lower limit of the colour scale
    - ``vmax`` -- the upper limit of the colour scale
    - ``palette`` -- the colour map
    - ``mean`` -- the frame's sigma-clipped mean, which sets the colour-bar number format
    - ``surfacePlot`` -- is the figure a 3D surface plot?
    - ``title`` -- the figure title, or *False* for none
    - ``inst`` -- the instrument name
    """
    import matplotlib.pyplot as plt

    if rotatedImg.shape[0] - rotatedImg.shape[1] > 1000:
        ax2.set_box_aspect(2.0)
    else:
        ax2.set_box_aspect(0.5)
    detectorPlot = plt.imshow(rotatedImg, vmin=vmin, vmax=vmax, cmap=palette, alpha=1, aspect="auto")

    shrink = 0.5 if surfacePlot else 1.0

    if mean > 10:
        fmt = "%1.0f"
        fig.colorbar(detectorPlot, shrink=shrink, format=fmt)
    else:
        fig.colorbar(detectorPlot, shrink=shrink)
        # plt.colorbar()
    if title:
        fig.suptitle(title, fontsize=20)
    if inst == XSH_INSTRUMENT:
        ax2.invert_yaxis()
    # cbar.ticklabel_format(useOffset=False)
    _label_detector_axes(inst)


def _quicklook_frame_array(CCDObject, ext):
    """*return the array ``quicklook_image`` plots for the requested extension*

    **Key Arguments:**

    - ``CCDObject`` -- the CCDObject (or plain array) to plot
    - ``ext`` -- the extension name: "data", "mask" or "uncertainty". Anything else plots the whole
      ``CCDObject``: a CCDData becomes a masked view of its data with a copy of its mask, and a plain array
      is returned unchanged

    **Return:**

    - ``frame`` -- the array to plot
    """
    import numpy as np
    from astropy.nddata import NDData

    if ext == "data":
        frame = CCDObject.data
    elif ext == "mask":
        frame = CCDObject.mask
    elif ext == "uncertainty":
        frame = CCDObject.uncertainty.array
    elif isinstance(CCDObject, NDData):
        # A CCDDATA IS NOT AN NDARRAY. WRAPPED IN np.ma.masked_array, IT RECURSES FOREVER ON INDEXING
        mask = np.ma.nomask if CCDObject.mask is None else np.array(CCDObject.mask, dtype=bool)
        frame = np.ma.masked_array(CCDObject.data, mask=mask)
    else:
        frame = CCDObject
    return frame


def _quicklook_instrument(log, CCDObject):
    """*read the instrument identifier from the frame header, falling back to X-Shooter*

    **Key Arguments:**

    - ``log`` -- logger
    - ``CCDObject`` -- the CCDObject (or plain array) being plotted

    **Return:**

    - ``inst`` -- the instrument identifier
    """
    try:
        inst = instrument_identifier(CCDObject.header["INSTRUME"])
    except (KeyError, AttributeError) as e:
        log.debug(f"quicklook_image: `inst = CCDObject.header['INSTRUME']` failed, continuing: {e}")
        inst = XSH_INSTRUMENT
    return inst


def _rotate_for_display(frame, inst):
    """*orient a detector frame so it displays with the instrument's axis convention*

    **Key Arguments:**

    - ``frame`` -- the array to orient
    - ``inst`` -- the instrument name

    **Return:**

    - ``rotatedImg`` -- the oriented array
    """
    import numpy as np

    rotatedImg = np.flipud(frame) if inst == SOXS_INSTRUMENT else np.rot90(frame, 1)
    return np.flipud(rotatedImg)


def _label_detector_axes(inst):
    """*label the current axes with the detector axis names for the instrument*

    **Key Arguments:**

    - ``inst`` -- the instrument name
    """
    import matplotlib.pyplot as plt

    if inst == SOXS_INSTRUMENT:
        plt.xlabel("x-axis", fontsize=16)
        plt.ylabel("y-axis", fontsize=16)
    else:
        plt.xlabel("y-axis", fontsize=16)
        plt.ylabel("x-axis", fontsize=16)


def _draw_surface_plot(rotatedImg, frame, inst, vmin, vmax):
    """*draw the 3D surface panel of a ``quicklook_image`` surface plot*

    **Key Arguments:**

    - ``rotatedImg`` -- the oriented array to draw
    - ``frame`` -- the unrotated array, used for the z-axis limit
    - ``inst`` -- the instrument name
    - ``vmin`` -- the lower colour and z-axis limit
    - ``vmax`` -- the upper colour limit

    **Return:**

    - ``fig`` -- the new figure
    - ``ax2`` -- the empty 2D axes beside the surface, for the detector image
    """
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib import rc

    axisColour = "#002b36"
    rc("axes", edgecolor=axisColour, labelcolor=axisColour, linewidth=0.6)
    rc("xtick", color=axisColour)
    rc("ytick", color=axisColour)
    rc("grid", color=axisColour)
    rc("text", color=axisColour)

    fig = plt.figure(figsize=(20, 8))
    ax = fig.add_subplot(121, projection="3d")
    if inst == XSH_INSTRUMENT:
        plt.gca().invert_yaxis()
    ax.set_box_aspect(aspect=(2, 1, 1))
    # REMOVE GRAY PANES AND AXIS GRID
    ax.xaxis.pane.fill = False
    ax.zaxis.pane.set_facecolor("#dc322f")
    ax.zaxis.pane.set_alpha(1.0)
    ax.yaxis.pane.fill = False

    ax.grid(False)
    # REMOVE Z-AXIS
    # ax.w_zaxis.line.set_lw(0.)
    # ax.set_zticks([])

    X, Y = np.meshgrid(
        np.arange(rotatedImg.shape[1]),
        np.arange(rotatedImg.shape[0]),
    )
    ax.plot_surface(
        X=X,
        Y=Y,
        Z=rotatedImg,
        cmap="viridis",
        antialiased=True,
        vmin=vmin,
        vmax=vmax,
    )

    if inst == SOXS_INSTRUMENT:
        ax.azim = 70
    else:
        ax.azim = -120
    ax.elev = 30

    ax.set_xlim(0, rotatedImg.shape[1])
    ax.set_ylim(0, rotatedImg.shape[0])
    ax.set_zlim(vmin, min(np.nanmax(frame), vmax * 1.2))

    if inst == SOXS_INSTRUMENT:
        ax.invert_yaxis()
    backgroundColour = "white"
    fig.set_facecolor(backgroundColour)
    ax.set_facecolor(backgroundColour)
    ax.xaxis.pane.set_edgecolor(backgroundColour)
    ax.yaxis.pane.set_edgecolor(backgroundColour)
    ax.zaxis.pane.set_edgecolor(backgroundColour)

    _label_detector_axes(inst)

    ax2 = fig.add_subplot(122)
    return fig, ax2


def _draw_dispersion_grid_lines(ax2, gridLinePixelTable, inst):
    """*draw the dispersion-solution grid lines over a ``quicklook_image`` detector image*

    **Key Arguments:**

    - ``ax2`` -- the axes holding the detector image
    - ``gridLinePixelTable`` -- the grid-line pixel table from
      ``create_dispersion_solution_grid_lines_for_plot``
    - ``inst`` -- the instrument name
    """
    for lineIndex in range(int(gridLinePixelTable["line"].max())):
        mask = gridLinePixelTable["line"] == lineIndex
        if inst == SOXS_INSTRUMENT:
            ax2.plot(
                gridLinePixelTable.loc[mask]["fit_x"],
                gridLinePixelTable.loc[mask]["fit_y"],
                linewidth=0.5,
                alpha=0.8,
                color="black",
            )
        else:
            ax2.plot(
                gridLinePixelTable.loc[mask]["fit_y"],
                gridLinePixelTable.loc[mask]["fit_x"],
                linewidth=0.5,
                alpha=0.8,
                color="black",
            )


ORDER_CENTRES_MUST_BE_UNBINNED = (
    "Order-centre frames must be unbinned (1x1): make the order-centre table from an unbinned order-centre frame."
)


def require_unbinned_order_centres(binx: float, biny: float, name: str, kind: Literal["frame", "table"]) -> None:
    """*raise an error when an order-centre frame or table is binned*

    Order-centre tables are fitted in unbinned pixels, and the consumers of the table scale it by the binning of
    their own frame. A binned order-centre frame or table would be scaled by the wrong factor.

    **Key Arguments:**

    - ``binx`` -- the x binning of the order-centre frame, or of the frame the order-centre table was made from
    - ``biny`` -- the y binning of the order-centre frame, or of the frame the order-centre table was made from
    - ``name`` -- the name of the frame or the path of the table, used in the error message
    - ``kind`` -- ``frame`` or ``table``, used in the error message

    **Raise:**

    - ``ValueError`` -- if either binning is not 1

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import require_unbinned_order_centres
    require_unbinned_order_centres(binx=1, biny=1, name="orders.fits", kind="table")
    ```
    """
    if binx != 1 or biny != 1:
        raise ValueError(
            f"The order-centre {kind} {name} is binned {int(binx)}x{int(biny)}. {ORDER_CENTRES_MUST_BE_UNBINNED}"
        )


def unpack_order_table(
    log,
    orderTablePath,
    extend=0.0,
    pixelDelta=1,
    binx=1,
    biny=1,
    prebinned=False,
    order=False,
    limitToDetectorFormat=False,
):
    """*Unpack an order location table into polynomial, pixel and metadata dataframes.*

    Return an ``orderPolyTable`` dataframe containing the polynomial coefficients for the order centres and edges, an
    ``orderPixelTable`` dataframe containing the pixel-coordinates for each order centre and edges, and finally, an
    ``orderMetaTable`` dataframe giving metadata about the frame binning and format.

    **Key Arguments:**

    - ``log`` -- logger
    - ``orderTablePath`` -- path to the order table
    - ``extend`` -- fractional increase to the order area in the y-axis (needed for masking)
    - ``pixelDelta`` -- space between returned data points. Default *1* (sampled at every pixel)
    - ``binx`` -- binning in the x-axis (from FITS header). Default *1*
    - ``biny`` -- binning in the y-axis (from FITS header). Default *1*
    - ``prebinned`` -- was the order-table measured on a pre-binned frame (typically only for mflats). Default *False*
    - ``order`` -- unpack only a single order
    - ``limitToDetectorFormat`` -- limit the pixels return to those limited by the detector format static
      calibration table

    **Return:**

    - ``orderPolyTable`` -- the polynomial coefficients for the order centres and edges
    - ``orderPixelTable`` -- the pixel-coordinates for each order centre and edges
    - ``orderMetaTable`` -- metadata about the frame binning and format

    **Usage:**

    ```python
    # UNPACK THE ORDER TABLE
    from soxspipe.commonutils.toolkit import unpack_order_table
    orderPolyTable, orderPixelTable, orderMetaTable = unpack_order_table(
        log=self.log, orderTablePath=orderTablePath, extend=0.)
    ```
    """
    log.debug("starting the ``functionName`` function")
    from astropy.table import Table

    # PIXEL DELTA NEEDS TO BE ODD .. ELSE MASKING ON BINNED DATA GETS MESSED UP
    if pixelDelta % 2 == 0:
        pixelDelta += 1  # RETURN THE NEAREST ODD NUMBER ABOVE IF IT'S EVEN

    # MAKE RELATIVE HOME PATH ABSOLUTE
    orderTablePath = expanduser(orderTablePath)

    dat = Table.read(orderTablePath, format="fits", hdu=1)
    orderPolyTable = dat.to_pandas()

    dat = Table.read(orderTablePath, format="fits", hdu=2)
    orderMetaTable = dat.to_pandas()

    if order:
        mask = orderMetaTable["order"] == order
        orderMetaTable = orderMetaTable.loc[mask].copy()

    axisA, axisB, axisAbin, axisBbin = _order_table_axes(orderPolyTable, binx, biny)

    orderPixelTable = _order_table_pixel_grid(
        orderMetaTable=orderMetaTable,
        axisB=axisB,
        ratio=axisBbin if prebinned else 1,
        extend=extend,
        pixelDelta=pixelDelta,
    )
    orderPixelTable = _evaluate_order_pixel_table(
        log=log,
        orderPolyTable=orderPolyTable,
        orderPixelTable=orderPixelTable,
        axisA=axisA,
        axisB=axisB,
    )

    orderPixelTable, orderMetaTable = _rescale_order_tables_for_binning(
        orderPixelTable=orderPixelTable,
        orderMetaTable=orderMetaTable,
        axisA=axisA,
        axisB=axisB,
        axisAbin=axisAbin,
        axisBbin=axisBbin,
    )

    log.debug("completed the ``functionName`` function")
    return orderPolyTable, orderPixelTable, orderMetaTable


def order_traces_table(log, orderPolyTable, orderMetaTable, tableBinx=1, tableBiny=1, limitsBinx=1, limitsBiny=1):
    """*sample every order's centre trace, and its edge traces where fitted, at each unbinned pixel*

    This is the table written to the ``ORDER_TRACES`` extension of an order location table. It holds the rows
    ``unpack_order_table`` returns with ``pixelDelta=1``, in unbinned detector pixels. The sampled range runs from
    each order's lower limit up to, but not including, its upper limit.

    **Key Arguments:**

    - ``log`` -- logger
    - ``orderPolyTable`` -- the order table's polynomial coefficient dataframe
    - ``orderMetaTable`` -- the order table's metadata dataframe
    - ``tableBinx`` -- x binning of the pixel scale the polynomial coefficients are in. Default *1*
    - ``tableBiny`` -- y binning of the pixel scale the polynomial coefficients are in. Default *1*
    - ``limitsBinx`` -- x binning of the frame the metadata limits were measured on. Default *1*
    - ``limitsBiny`` -- y binning of the frame the metadata limits were measured on. Default *1*

    **Return:**

    - ``orderTraces`` -- a dataframe with the sampled axis-B coordinate, the order number and the axis-A coordinate
      of the centre (and of the upper and lower edges, when fitted), all in unbinned pixels

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import order_traces_table
    orderTraces = order_traces_table(log=log, orderPolyTable=orderPolyTable, orderMetaTable=orderMetaTable)
    ```
    """
    log.debug("starting the ``order_traces_table`` function")

    axisA, axisB, tableAbin, tableBbin = _order_table_axes(orderPolyTable, tableBinx, tableBiny)
    limitsBbin = _order_table_axes(orderPolyTable, limitsBinx, limitsBiny)[3]

    # SAMPLE EVERY UNBINNED PIXEL, THEN EVALUATE THE POLYNOMIALS ON THE PIXEL SCALE THEY WERE FITTED ON
    orderTraces = _order_table_pixel_grid(
        orderMetaTable=orderMetaTable, axisB=axisB, ratio=limitsBbin, extend=0.0, pixelDelta=1
    )
    unbinnedCoords = orderTraces[f"{axisB}coord"].copy()
    orderTraces[f"{axisB}coord"] = unbinnedCoords / tableBbin
    orderTraces = _evaluate_order_pixel_table(
        log=log,
        orderPolyTable=orderPolyTable,
        orderPixelTable=orderTraces,
        axisA=axisA,
        axisB=axisB,
        includeStd=False,
    )

    orderTraces[f"{axisB}coord"] = unbinnedCoords
    for column in orderTraces.columns[orderTraces.columns.str.startswith(f"{axisA}coord_")]:
        orderTraces[column] *= tableAbin

    log.debug("completed the ``order_traces_table`` function")
    return orderTraces


def _evaluate_order_pixel_table(log, orderPolyTable, orderPixelTable, axisA, axisB, includeStd=True):
    """*evaluate the order table's polynomials at each sampled coordinate of the order-pixel dataframe*

    **Key Arguments:**

    - ``log`` -- logger
    - ``orderPolyTable`` -- the order table's polynomial coefficient dataframe
    - ``orderPixelTable`` -- the axis-B coordinate and order of each sample; the evaluated columns are added to it
    - ``axisA`` -- the axis the order traces are solved for
    - ``axisB`` -- the axis the order traces are sampled along
    - ``includeStd`` -- also evaluate the trace-width polynomial, when the table carries one. Default *True*

    **Return:**

    - ``orderPixelTable`` -- the input with the centre, width and edge columns added
    """
    _evaluate_centre_columns(log, orderPolyTable, orderPixelTable, axisA, axisB, includeStd)
    _evaluate_edge_columns(log, orderPolyTable, orderPixelTable, axisA, axisB)
    return orderPixelTable


def _evaluate_centre_columns(log, orderPolyTable, orderPixelTable, axisA, axisB, includeStd):
    """*add the centre-trace column, and the trace-width column when wanted and fitted, to the order-pixel dataframe*

    **Key Arguments:**

    - ``log`` -- logger
    - ``orderPolyTable`` -- the order table's polynomial coefficient dataframe
    - ``orderPixelTable`` -- the order-pixel dataframe, extended in place
    - ``axisA`` -- the axis the order traces are solved for
    - ``axisB`` -- the axis the order traces are sampled along
    - ``includeStd`` -- also evaluate the trace-width polynomial, when the table carries one
    """
    orderPixelTable[f"{axisA}coord_centre"] = _evaluate_order_polynomial(
        log=log,
        orderPolyTable=orderPolyTable,
        orderPixelTable=orderPixelTable,
        axisB=axisB,
        degreeSuffix="cent",
        coefficients=_order_polynomial_coefficients(orderPolyTable, "cent_"),
    )

    std_coeff = _order_polynomial_coefficients(orderPolyTable, "std_")
    if includeStd and len(std_coeff):
        # THE STANDARD-DEVIATION POLYNOMIAL DELIBERATELY REUSES THE CENTRE-TRACE DEGREES
        orderPixelTable["std"] = _evaluate_order_polynomial(
            log=log,
            orderPolyTable=orderPolyTable,
            orderPixelTable=orderPixelTable,
            axisB=axisB,
            degreeSuffix="cent",
            coefficients=std_coeff,
        )


def _evaluate_edge_columns(log, orderPolyTable, orderPixelTable, axisA, axisB):
    """*add the upper and lower edge-trace columns that the order table carries to the order-pixel dataframe*

    **Key Arguments:**

    - ``log`` -- logger
    - ``orderPolyTable`` -- the order table's polynomial coefficient dataframe
    - ``orderPixelTable`` -- the order-pixel dataframe, extended in place
    - ``axisA`` -- the axis the order traces are solved for
    - ``axisB`` -- the axis the order traces are sampled along
    """
    for edge in ["edgeup", "edgelow"]:
        if f"deg{axisB}_{edge}" in orderPolyTable.columns:
            orderPixelTable[f"{axisA}coord_{edge}"] = _evaluate_order_polynomial(
                log=log,
                orderPolyTable=orderPolyTable,
                orderPixelTable=orderPixelTable,
                axisB=axisB,
                degreeSuffix=edge,
                coefficients=_order_polynomial_coefficients(orderPolyTable, f"{edge}_"),
            )


def _order_table_axes(orderPolyTable, binx, biny):
    """*name the order table's dispersion and cross-dispersion axes, with the binning that applies to each*

    **Key Arguments:**

    - ``orderPolyTable`` -- the order table's polynomial coefficient dataframe
    - ``binx`` -- binning in the x-axis (from FITS header)
    - ``biny`` -- binning in the y-axis (from FITS header)

    **Return:**

    - ``axisA`` -- the axis the order traces are solved for
    - ``axisB`` -- the axis the order traces are sampled along
    - ``axisAbin`` -- the binning of ``axisA``
    - ``axisBbin`` -- the binning of ``axisB``
    """
    if "degy_cent" in orderPolyTable.columns:
        return "x", "y", binx, biny
    return "y", "x", biny, binx


def _order_table_pixel_grid(orderMetaTable, axisB, ratio, extend, pixelDelta):
    """*build the order-pixel dataframe holding one sampled axis-B coordinate per row*

    **Key Arguments:**

    - ``orderMetaTable`` -- the order table's metadata dataframe
    - ``axisB`` -- the axis the order traces are sampled along
    - ``ratio`` -- the factor the metadata limits are scaled by before sampling
    - ``extend`` -- fractional increase to the order area along axis B
    - ``pixelDelta`` -- space between sampled coordinates

    **Return:**

    - ``orderPixelTable`` -- a dataframe of axis-B coordinates and their order numbers
    """
    import math

    import numpy as np
    import pandas as pd

    blower = orderMetaTable[f"{axisB}min"].values * ratio
    bupper = orderMetaTable[f"{axisB}max"].values * ratio
    brange = orderMetaTable[f"{axisB}max"].values * ratio - orderMetaTable[f"{axisB}min"].values * ratio

    axisBcoords = [
        np.arange(
            (0 if (math.floor(lower) - int(r * extend)) < 0 else (math.floor(lower) - int(r * extend))),
            (4200 if (math.ceil(u) + int(r * extend)) > 4200 else (math.ceil(u) + int(r * extend))),
            pixelDelta,
        )
        for lower, u, r in zip(blower, bupper, brange, strict=False)
    ]

    orders = [np.full_like(a, o) for a, o in zip(axisBcoords, orderMetaTable["order"].values, strict=False)]

    # CREATE DATA FRAME FROM A DICTIONARY OF LISTS
    myDict = {
        f"{axisB}coord": np.concatenate(axisBcoords),
        "order": np.concatenate(orders),
    }
    return pd.DataFrame(myDict)


def _order_polynomial_coefficients(orderPolyTable, coefficientPrefix):
    """*collect one order-table polynomial's coefficients, in column order*

    **Key Arguments:**

    - ``orderPolyTable`` -- the order table's polynomial coefficient dataframe
    - ``coefficientPrefix`` -- the column-name prefix of the wanted coefficients, such as ``cent_``

    **Return:**

    - ``coefficients`` -- the matching coefficients as floats, empty when the table carries none
    """
    return [float(v) for k, v in orderPolyTable.iloc[0].items() if coefficientPrefix in k]


def _evaluate_order_polynomial(log, orderPolyTable, orderPixelTable, axisB, degreeSuffix, coefficients):
    """*evaluate one of the order table's Chebyshev polynomials over the order-pixel grid*

    **Key Arguments:**

    - ``log`` -- logger
    - ``orderPolyTable`` -- the order table's polynomial coefficient dataframe
    - ``orderPixelTable`` -- the order-pixel dataframe to evaluate the polynomial over
    - ``axisB`` -- the axis the order traces are sampled along
    - ``degreeSuffix`` -- the column-name suffix giving the polynomial degrees, such as ``cent``
    - ``coefficients`` -- the polynomial coefficients

    **Return:**

    - ``values`` -- the evaluated axis-A coordinate for each row of ``orderPixelTable``
    """
    poly = chebyshev_order_xy_polynomials(
        log=log,
        axisBCol=f"{axisB}coord",
        orderCol="order",
        orderDeg=int(orderPolyTable.iloc[0][f"degorder_{degreeSuffix}"]),
        axisBDeg=int(orderPolyTable.iloc[0][f"deg{axisB}_{degreeSuffix}"]),
    ).poly
    return poly(orderPixelTable, *coefficients)


def _rescale_order_tables_for_binning(orderPixelTable, orderMetaTable, axisA, axisB, axisAbin, axisBbin):
    """*scale the unpacked order tables from unbinned pixels to the frame's binning*

    **Key Arguments:**

    - ``orderPixelTable`` -- the order-pixel dataframe
    - ``orderMetaTable`` -- the order table's metadata dataframe
    - ``axisA`` -- the axis the order traces are solved for
    - ``axisB`` -- the axis the order traces are sampled along
    - ``axisAbin`` -- the binning of ``axisA``
    - ``axisBbin`` -- the binning of ``axisB``

    **Return:**

    - ``orderPixelTable`` -- the order-pixel dataframe in binned pixels
    - ``orderMetaTable`` -- the metadata dataframe in binned pixels
    """
    if axisAbin != 1:
        for c in ["coord_centre", "coord_edgeup", "coord_edgelow"]:
            if f"{axisA}{c}" in orderPixelTable.columns:
                orderPixelTable[f"{axisA}{c}"] /= axisAbin
    if axisBbin != 1:
        orderMetaTable[f"{axisB}min"] /= axisBbin
        orderMetaTable[f"{axisB}max"] /= axisBbin
        orderPixelTable[f"{axisB}coord"] /= axisBbin
        orderPixelTable["std"] /= axisBbin
        mask = orderPixelTable[f"{axisB}coord"].mod(1) > 0
        # THE BINNED TABLE IS A NEW LOCAL TABLE, NOT A VIEW OF THE UNBINNED ONE
        orderPixelTable = orderPixelTable.loc[~mask].copy()
        orderPixelTable[f"{axisB}coord"] = orderPixelTable[f"{axisB}coord"].round().astype("int")

    return orderPixelTable, orderMetaTable


def generic_quality_checks(log, frame, settings, recipeName, qcTable, excludeMask=None):
    """*measure very basic quality checks on a frame and return the QC table with results appended*

    **Key Arguments:**

    - ``log`` -- logger
    - ``frame`` -- CCDData object
    - ``settings`` -- soxspipe settings
    - ``recipeName`` -- the name of the recipe
    - ``qcTable`` -- the QC pandas data-frame to save the QC measurements
    - ``excludeMask`` -- boolean array, the same shape as the frame mask. The pixels flagged in it are not counted
      as bad pixels, even when they are masked in the frame. A ``ValueError`` is raised if its shape differs
      from the frame mask. Default *None* (count every masked pixel)

    **Return:**

    - ``qcTable`` -- the QC table with the new measurements appended

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import generic_quality_checks
    qcTable = generic_quality_checks(log=log, frame=myFrame, settings=settings, recipeName="my recipe", qcTable=qcTable)
    ```
    """
    log.debug("starting the ``functionName`` function")

    import numpy as np
    import pandas as pd

    # KEYWORD LOOKUP OBJECT - LOOKUP KEYWORD FROM DICTIONARY IN RESOURCES
    # FOLDER
    kw = keyword_lookup(log=log, settings=settings).get
    kw = kw
    # UNUSED, BUT THE LOOKUP RAISES KeyError FOR A MISSING KEYWORD; DELETING IT REMOVES THAT FAILURE
    arm = frame.header[kw("SEQ_ARM")]  # noqa: F841
    dateObs = frame.header[kw("DATE_OBS")]

    # nanCount = np.count_nonzero(np.isnan(frame.data))

    utcnow = utcnow_string()

    # COUNT BAD-PIXELS
    countedMask = bad_pixels(frame.mask)
    if excludeMask is not None:
        if np.shape(excludeMask) != np.shape(frame.mask):
            raise ValueError(
                f"excludeMask has shape {np.shape(excludeMask)} but the frame mask has shape {np.shape(frame.mask)}"
            )
        countedMask = countedMask & ~np.asarray(excludeMask, dtype=bool)
    badCount = countedMask.sum()
    totalPixels = np.size(frame.mask)
    percent = float(badCount) / float(totalPixels)
    percent = float(f"{percent:.6f}")

    if "dark" in recipeName.lower():
        qcComment = "Number of hot pixels"
        qcName = "HOTPIX NUM"
    elif "flat" in recipeName.lower():
        qcComment = "Number of cold pixels"
        qcName = "COLDPIX NUM"
    else:
        qcComment = "Number of bad pixels"
        qcName = "BADPIX NUM"

    qcTable = concat_tables(
        [
            qcTable,
            pd.DataFrame(
                [
                    {
                        "soxspipe_recipe": recipeName,
                        "qc_name": qcName,
                        "qc_value": int(badCount),
                        "qc_comment": qcComment,
                        "qc_unit": "",
                        "obs_date_utc": dateObs,
                        "reduction_date_utc": utcnow,
                        "to_header": True,
                    }
                ]
            ),
        ],
        ignore_index=True,
    )

    if "dark" in recipeName.lower():
        qcComment = "Fraction of hot pixels"
        qcName = "HOTPIX FRAC"
    elif "flat" in recipeName.lower():
        qcComment = "Fraction of cold pixels"
        qcName = "COLDPIX FRAC"
    else:
        qcComment = "Fraction of bad pixels"
        qcName = "BADPIX FRAC"

    qcTable = concat_tables(
        [
            qcTable,
            pd.DataFrame(
                [
                    {
                        "soxspipe_recipe": recipeName,
                        "qc_name": qcName,
                        "qc_value": percent,
                        "qc_comment": qcComment,
                        "qc_unit": "",
                        "obs_date_utc": dateObs,
                        "reduction_date_utc": utcnow,
                        "to_header": True,
                    }
                ]
            ),
        ],
        ignore_index=True,
    )

    log.debug("completed the ``functionName`` function")
    return qcTable


def spectroscopic_image_quality_checks(log, frame, orderTablePath, settings, recipeName, qcTable):
    """*measure and record spectroscopic image quailty checks*

    **Key Arguments:**

    - ``log`` -- logger
    - ``frame`` -- CCDData object
    - ``orderTablePath`` -- path to the order table
    - ``settings`` -- soxspipe settings
    - ``recipeName`` -- the name of the recipe
    - ``qcTable`` -- the QC pandas data-frame to save the QC measurements

    **Return:**

    - ``qcTable`` -- the QC table with the new measurements appended

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import spectroscopic_image_quality_checks
    qcTable = spectroscopic_image_quality_checks(
        log=log,
        frame=myFrame,
        orderTablePath=orderTablePath,
        settings=settings,
        recipeName="this recipe",
        qcTable=qcTable,
    )
    ```
    """
    log.debug("starting the ``functionName`` function")

    import numpy as np
    import numpy.ma as ma
    import pandas as pd

    from soxspipe.commonutils import detector_lookup

    # KEYWORD LOOKUP OBJECT - LOOKUP KEYWORD FROM DICTIONARY IN RESOURCES
    # FOLDER
    kw = keyword_lookup(log=log, settings=settings).get

    arm = frame.header[kw("SEQ_ARM")]
    dateObs = frame.header[kw("DATE_OBS")]

    binx = 1
    biny = 1
    if arm.lower() != "nir":
        if kw("WIN_BINX") in frame.header:
            binx = int(frame.header[kw("WIN_BINX")])
        if kw("WIN_BINY") in frame.header:
            biny = int(frame.header[kw("WIN_BINY")])

    # UNUSED, BUT THE LOOKUP RAISES KeyError FOR A MISSING KEYWORD; DELETING IT REMOVES THAT FAILURE
    inst = frame.header[kw("INSTRUME")]  # noqa: F841

    # DETECTOR PARAMETERS LOOKUP OBJECT
    detectorParams = detector_lookup(log=log, settings=settings).get(arm)

    if detectorParams["dispersion-axis"] == "x":
        axisA = "x"
        axisB = "y"
    else:
        axisA = "y"
        axisB = "x"

    # UNPACK THE ORDER TABLE
    orderTableMeta, orderTablePixels, orderMetaTable = unpack_order_table(
        log=log, orderTablePath=orderTablePath, binx=binx, biny=biny, prebinned=True
    )

    mask = _inner_order_mask(frame, orderTablePixels, axisA, axisB)

    # COMBINE MASK WITH THE BAD PIXEL MASK
    mask = (mask == 1) | bad_pixels(frame.mask)

    # PLOT ONE OF THE MASKED FRAMES TO CHECK
    maskedFrame = ma.array(frame.data, mask=mask)
    quicklook_image(log=log, CCDObject=maskedFrame, show=False, ext=None)

    mean = np.ma.mean(maskedFrame)
    flux = np.ma.sum(maskedFrame)

    utcnow = utcnow_string()

    # A FULLY MASKED FRAME GIVES np.ma.masked; STORE IT AS NAN
    mean = round(float(np.ma.filled(mean, np.nan)), 3)
    flux = round(float(np.ma.filled(flux, np.nan)), 3)

    qcTable = concat_tables(
        [
            qcTable,
            pd.DataFrame(
                [
                    {
                        "soxspipe_recipe": recipeName,
                        "qc_name": "INNER ORDER PIX MEAN",
                        "qc_value": mean,
                        "qc_comment": "[e-] Mean inner-order pixel value",
                        "qc_unit": "electrons",
                        "obs_date_utc": dateObs,
                        "reduction_date_utc": utcnow,
                        "to_header": True,
                    }
                ]
            ),
        ],
        ignore_index=True,
    )

    qcTable = concat_tables(
        [
            qcTable,
            pd.DataFrame(
                [
                    {
                        "soxspipe_recipe": recipeName,
                        "qc_name": "INNER ORDER PIX SUM",
                        "qc_value": flux,
                        "qc_comment": "[e-] Sum of all inner-order pixel values",
                        "qc_unit": "electrons",
                        "obs_date_utc": dateObs,
                        "reduction_date_utc": utcnow,
                        "to_header": True,
                    }
                ]
            ),
        ],
        ignore_index=True,
    )

    log.debug("completed the ``functionName`` function")
    return qcTable


def _inner_order_mask(frame, orderTablePixels, axisA, axisB):
    """*build a mask that keeps only the pixels lying between the order edges*

    **Key Arguments:**

    - ``frame`` -- CCDData object
    - ``orderTablePixels`` -- the unpacked order-pixel dataframe carrying the order edge coordinates
    - ``axisA`` -- the axis the order edges are given on
    - ``axisB`` -- the axis the order edges are sampled along

    **Return:**

    - ``mask`` -- an array of ones, zeroed at every inner-order pixel
    """
    import numpy as np

    mask = np.ones_like(frame.data)

    axisACoords_up = orderTablePixels[f"{axisA}coord_edgeup"].values
    axisACoords_low = orderTablePixels[f"{axisA}coord_edgelow"].values
    axisBCoords = orderTablePixels[f"{axisB}coord"].values
    axisACoords_up = axisACoords_up.astype(int)
    axisACoords_low = axisACoords_low.astype(int)

    if axisA == "x":
        for u, lower, y in zip(axisACoords_up, axisACoords_low, axisBCoords, strict=False):
            y = int(y)
            lower = int(max(0, lower))
            u = int(min(mask.shape[1], u))
            if 0 <= y < mask.shape[0] and lower < u:
                mask[y, lower:u] = 0
    else:
        for u, lower, x in zip(axisACoords_up, axisACoords_low, axisBCoords, strict=False):
            x = int(x)
            lower = int(max(0, lower))
            u = int(min(mask.shape[0], u))
            if 0 <= x < mask.shape[1] and lower < u:
                mask[lower:u, x] = 0

    return mask


def read_spectral_format(log, settings, arm, dispersionMap=False, extended=True, binx=1, biny=1):
    """*read the spectral format table to get some key parameters*

    **Key Arguments:**

    - ``log`` -- logger
    - ``settings`` -- soxspipe settings
    - ``arm`` -- arm to retrieve format for
    - ``dispersionMap`` -- if a dispersion map is given, the minimum and maximum dispersion axis pixel limits are
      computed
    - ``extended`` -- the spectral format table can provide WLMIN/WLMAX (extended=False) or WLMINFUL/WLMAXFUL
      (extended=True)
    - ``binx`` -- binning in the x-axis (from FITS header). Default *1*
    - ``biny`` -- binning in the y-axis (from FITS header). Default *1*

    **Return:**

    - ``orderNums`` -- an array of the order numbers
    - ``waveLengthMin`` -- an array of the minimum wavelengths reached by each order
    - ``waveLengthMax`` -- an array of the maximum wavelengths reached by each order
    - ``amins`` -- the minimum dispersion-axis pixel limit of each order (only when ``dispersionMap`` is given)
    - ``amaxs`` -- the maximum dispersion-axis pixel limit of each order (only when ``dispersionMap`` is given)

    Three values are returned without a ``dispersionMap``, and five with one.

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import read_spectral_format
    # READ THE SPECTRAL FORMAT TABLE TO DETERMINE THE LIMITS OF THE TRACES
    orderNums, waveLengthMin, waveLengthMax = read_spectral_format(
            log=self.log, settings=self.settings, arm=arm)
    ```
    """
    log.debug("starting the ``read_spectral_format`` function")

    # DETECTOR PARAMETERS LOOKUP OBJECT
    dp = detector_lookup(log=log, settings=settings).get(arm)

    # KEYWORD LOOKUP OBJECT - LOOKUP KEYWORD FROM DICTIONARY IN RESOURCES
    # FOLDER
    # UNUSED, BUT BUILDING THE LOOKUP READS AND VALIDATES THE KEYWORD MAP; DELETING IT REMOVES THAT FAILURE
    kw = keyword_lookup(log=log, settings=settings).get  # noqa: F841

    # UNUSED, BUT THE LOOKUP RAISES KeyError FOR A MISSING PARAMETER; DELETING IT REMOVES THAT FAILURE
    science_pixels = dp["science-pixels"]  # noqa: F841

    # READ THE SPECTRAL FORMAT TABLE FILE
    calibrationRootPath = get_calibrations_path(log=log, settings=settings)
    spectralFormatFile = calibrationRootPath + "/" + dp["spectral format table"]

    # SPEC FORMAT TO PANDAS DATAFRAME
    from astropy.table import Table

    dat = Table.read(spectralFormatFile, format="fits")
    specFormatTable = dat.to_pandas()

    # EXTRACT REQUIRED PARAMETERS
    orderNums = specFormatTable["ORDER"].values

    if extended or "WLMIN" not in specFormatTable.columns:
        waveLengthMin = specFormatTable["WLMINFUL"].values
        waveLengthMax = specFormatTable["WLMAXFUL"].values
    else:
        waveLengthMin = specFormatTable["WLMIN"].values
        waveLengthMax = specFormatTable["WLMAX"].values

    # USE DISPERSION MAP TO FIND X-Y LIMITS OF THE SPECTRAL FORMAT FOR EACH ORDER
    # WE WANT TO LIMIT THE EXTRACTION TO THESE REGIONS
    if not isinstance(dispersionMap, bool):
        amins, amaxs = _dispersion_axis_pixel_limits(
            log=log,
            dp=dp,
            dispersionMap=dispersionMap,
            orderNums=orderNums,
            waveLengthMin=waveLengthMin,
            waveLengthMax=waveLengthMax,
            binx=binx,
            biny=biny,
        )

        log.debug("completed the ``read_spectral_format`` function")
        return orderNums, waveLengthMin, waveLengthMax, amins, amaxs

    log.debug("completed the ``read_spectral_format`` function")
    return orderNums, waveLengthMin, waveLengthMax


def _dispersion_axis_pixel_limits(log, dp, dispersionMap, orderNums, waveLengthMin, waveLengthMax, binx, biny):
    """*find each order's dispersion-axis pixel limits, clipped to the detector and scaled to the binning*

    **Key Arguments:**

    - ``log`` -- logger
    - ``dp`` -- the detector parameters dictionary
    - ``dispersionMap`` -- path to the dispersion map
    - ``orderNums`` -- an array of the order numbers
    - ``waveLengthMin`` -- an array of the minimum wavelengths reached by each order
    - ``waveLengthMax`` -- an array of the maximum wavelengths reached by each order
    - ``binx`` -- binning in the x-axis (from FITS header)
    - ``biny`` -- binning in the y-axis (from FITS header)

    **Return:**

    - ``amins`` -- the minimum dispersion-axis pixel limit of each order
    - ``amaxs`` -- the maximum dispersion-axis pixel limit of each order
    """
    import numpy as np
    import pandas as pd

    myDict = {
        "order": np.asarray([]),
        "wavelength": np.asarray([]),
        "slit_position": np.asarray([]),
    }
    for o, wmin, wmax in zip(orderNums, waveLengthMin, waveLengthMax, strict=False):
        wlArray = np.array([wmin, wmax])
        myDict["wavelength"] = np.append(myDict["wavelength"], wlArray)
        myDict["order"] = np.append(myDict["order"], np.ones(len(wlArray)) * o)
        myDict["slit_position"] = np.append(myDict["slit_position"], np.zeros(len(wlArray)))
    orderPixelTable = pd.DataFrame(myDict)
    orderPixelTable = dispersion_map_to_pixel_arrays(
        log=log,
        dispersionMapPath=dispersionMap,
        orderPixelTable=orderPixelTable,
        removeOffDetectorLocation=False,
    )

    if dp["dispersion-axis"] == "x":
        axis = "y"
        rowCol = "rows"
        abinFactor = biny
    else:
        axis = "x"
        rowCol = "columns"
        abinFactor = binx

    amins = []
    amaxs = []
    for o in orderNums:
        amin = orderPixelTable.loc[orderPixelTable["order"] == o, f"fit_{axis}"].min()
        amax = orderPixelTable.loc[orderPixelTable["order"] == o, f"fit_{axis}"].max()
        if amin < 0:
            amin = 0
        if amax > dp["science-pixels"][rowCol]["end"]:
            amax = dp["science-pixels"][rowCol]["end"]
        amins.append(amin / abinFactor)
        amaxs.append(amax / abinFactor)

    return amins, amaxs


def get_calibrations_path(log, settings):
    """*return the root path to the static calibrations*

    **Key Arguments:**

    - ``log`` -- logger
    - ``settings`` -- the settings dictionary

    **Return:**

    - ``calibrationRootPath`` -- the root path to the instrument's static calibrations

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import get_calibrations_path
    calibrationRootPath = get_calibrations_path(log=log, settings=settings)
    ```
    """
    log.debug("starting the ``get_calibrations_path`` function")

    # GENERATE PATH TO STATIC CALIBRATION DATA
    # KEPT AS `in` PLUS INDEXING: FOR A NON-DICT `settings` (E.G. THE `False` DEFAULT ELSEWHERE IN THIS
    # MODULE), `.get` WOULD RAISE AttributeError WHERE THIS RAISES TypeError
    instrument = settings_instrument(settings)
    calibrationRootPath = os.path.dirname(os.path.dirname(__file__)) + "/resources/static_calibrations/" + instrument

    log.debug("completed the ``get_calibrations_path`` function")
    return calibrationRootPath


# THE NAME IS PUBLIC AND IMPORTED ACROSS THE PACKAGE, SO RENAMING IT WOULD CHANGE THE PUBLIC SURFACE.
def twoD_disp_map_image_to_dataframe(  # noqa: N802
    log,
    slit_length,
    twoDMapPath,
    kw=False,
    associatedFrame=False,
    removeMaskedPixels=False,
    dispAxis="y",
):
    """*convert the 2D dispersion image map to a pandas dataframe*

    **Key Arguments:**

    - ``log`` -- logger
    - ``slit_length`` -- length of the slit; pixels with a slit position beyond half this length either side of
      the centre are removed
    - ``twoDMapPath`` -- 2D dispersion map image path
    - ``kw`` -- fits keyword lookup dictionary
    - ``associatedFrame`` -- include a flux column in returned dataframe from a frame associated with the
      dispersion map. Default *False*
    - ``removeMaskedPixels`` -- remove the masked pixels from the associated image? Default *False*
    - ``dispAxis`` -- x or y. Needed for pixel scale calculation

    **Return:**

    - ``mapDF`` -- the dispersion map as a dataframe, one row per pixel
    - ``interOrderMask`` -- mask array flagging the inter-order pixels

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import twoD_disp_map_image_to_dataframe
    mapDF, interOrderMask = twoD_disp_map_image_to_dataframe(
        log=log, slit_length=11, twoDMapPath=twoDMap, associatedFrame=objectFrame, kw=kw
    )
    ```
    """
    log.debug("starting the ``twoD_disp_map_image_to_dataframe`` function")

    # MAKE RELATIVE HOME PATH ABSOLUTE
    import numpy as np
    import pandas as pd

    twoDMapPath = expanduser(twoDMapPath)

    binx, biny = _associated_frame_binning(associatedFrame, kw)

    # WITHOUT AN ASSOCIATED FRAME THE MAP IS KEPT AT ITS OWN BINNING
    mapKw = kw if associatedFrame else None
    hdul, minimumBinnedPixelValue, binned = _open_disp_map_hdus(twoDMapPath, binx, biny, kw=mapKw)

    # THE MAP FILE IS CLOSED ONCE THE PIXEL COLUMNS AND THE INTER-ORDER MASK ARE COPIED OUT OF IT
    try:
        mapDF = pd.DataFrame.from_dict(_disp_map_pixel_columns(hdul, minimumBinnedPixelValue, binned, associatedFrame))
        interOrderMask = hdul["ORDER"].data.copy()
    finally:
        hdul.close()

    if removeMaskedPixels:
        mask = mapDF["mask"].eq(False)
        mapDF = mapDF.loc[mask]

    # REMOVE ZEROS
    mask = mapDF["wavelength"] == 0
    mapDF = mapDF.loc[~mask]

    interOrderMask = np.where(interOrderMask > 0, 0, interOrderMask)
    interOrderMask = np.where(np.isnan(interOrderMask), 1, interOrderMask)

    mapDF.dropna(how="all", subset=["wavelength", "slit_position", "order"], inplace=True)

    # REMOVE FILTERED ROWS FROM DATA FRAME
    mask = (mapDF["slit_position"] < -slit_length / 2) | (mapDF["slit_position"] > slit_length / 2)
    mapDF = mapDF.loc[~mask]
    mask = mapDF["min"] == 0
    mapDF = mapDF.loc[~mask]

    # SORT BY COLUMN NAME
    if not mapDF.empty:
        _add_pixel_scale_column(mapDF, dispAxis)

    log.debug("completed the ``twoD_disp_map_image_to_dataframe`` function")
    return mapDF, interOrderMask


def _associated_frame_binning(associatedFrame, kw):
    """*read the x and y binning of the frame associated with a 2D dispersion map*

    **Key Arguments:**

    - ``associatedFrame`` -- the frame associated with the dispersion map, or *False* for none
    - ``kw`` -- fits keyword lookup dictionary

    **Return:**

    - ``binx`` -- binning in the x-axis, *1* when the frame does not report one
    - ``biny`` -- binning in the y-axis, *1* when the frame does not report one
    """
    # FIND THE APPROPRIATE PREDICTED LINE-LIST
    if associatedFrame:
        arm = associatedFrame.header[kw("SEQ_ARM")]
        if arm != "NIR" and kw("WIN_BINX") in associatedFrame.header:
            return int(associatedFrame.header[kw("WIN_BINX")]), int(associatedFrame.header[kw("WIN_BINY")])
    return 1, 1


def _map_reduction_factors(header, binx, biny, kw):
    """*the block-reduce factors that take a 2D dispersion map from its own binning to the frame's binning*

    **Key Arguments:**

    - ``header`` -- the primary header of the 2D dispersion map
    - ``binx`` -- the frame's binning in the x-axis
    - ``biny`` -- the frame's binning in the y-axis
    - ``kw`` -- fits keyword lookup dictionary, or *None* to treat the map as unbinned. A NIR map, or one with
      no binning keywords, is also treated as unbinned

    **Return:**

    - ``factorX`` -- the frame's x-binning divided by the map's x-binning
    - ``factorY`` -- the frame's y-binning divided by the map's y-binning
    """
    mapBinx, mapBiny = 1, 1
    hasBinning = kw is not None and kw("WIN_BINX") in header and kw("WIN_BINY") in header
    if hasBinning and header.get(kw("SEQ_ARM")) != "NIR":
        mapBinx, mapBiny = int(header[kw("WIN_BINX")]), int(header[kw("WIN_BINY")])

    if binx % mapBinx or biny % mapBiny:
        raise ValueError(
            f"the 2D dispersion map binning ({mapBinx}x{mapBiny}) cannot be block-reduced to the frame binning "
            f"({binx}x{biny})"
        )
    return binx // mapBinx, biny // mapBiny


def _open_disp_map_hdus(twoDMapPath, binx, biny, *, kw):
    """*open a 2D dispersion map and block-reduce its extensions to the frame's binning*

    The map is reduced by the ratio of the frame's binning to the map's own binning, so a map already at the
    frame's binning is left as it is.

    **Key Arguments:**

    - ``twoDMapPath`` -- 2D dispersion map image path
    - ``binx`` -- the frame's binning in the x-axis
    - ``biny`` -- the frame's binning in the y-axis
    - ``kw`` -- fits keyword lookup dictionary, used to read the map's own binning, or *None* to keep the map at
      its own binning by treating it as unbinned

    **Return:**

    - ``hdul`` -- the open dispersion-map HDU list, block-reduced when the frame is more binned than the map
    - ``minimumBinnedPixelValue`` -- the minimum map wavelength within each block-reduced pixel, or *None* when
      the map was not block-reduced
    - ``binned`` -- was the map block-reduced?
    """
    import numpy as np
    from astropy.io import fits

    hdul = fits.open(twoDMapPath)
    # THE HDUList MUST NOT LEAK ITS FILE HANDLE WHEN A MISSING OR EMPTY EXTENSION RAISES BEFORE IT IS RETURNED
    try:
        hdul["WAVELENGTH"].data = hdul["WAVELENGTH"].data.astype("float32")
        hdul["SLIT"].data = hdul["SLIT"].data.astype("float32")
        hdul["ORDER"].data = hdul["ORDER"].data.astype("float32")

        factorX, factorY = _map_reduction_factors(hdul[0].header, binx, biny, kw)

        binned = False
        minimumBinnedPixelValue = None
        if factorX > 1 or factorY > 1:
            binned = True
            from astropy.nddata import block_reduce

            minimumBinnedPixelValue = hdul["WAVELENGTH"].data.copy()
            hdul["WAVELENGTH"].data = block_reduce(hdul["WAVELENGTH"].data, (factorY, factorX), func=np.mean)
            hdul["SLIT"].data = block_reduce(hdul["SLIT"].data, (factorY, factorX), func=np.mean)
            hdul["ORDER"].data = block_reduce(hdul["ORDER"].data, (factorY, factorX), func=np.mean)
            minimumBinnedPixelValue = block_reduce(minimumBinnedPixelValue, (factorY, factorX), func=np.min)
            minimumBinnedPixelValue = minimumBinnedPixelValue.flatten()
    except BaseException:
        hdul.close()
        raise

    return hdul, minimumBinnedPixelValue, binned


def _disp_map_pixel_columns(hdul, minimumBinnedPixelValue, binned, associatedFrame):
    """*build the one-row-per-pixel columns of the dispersion-map dataframe*

    **Key Arguments:**

    - ``hdul`` -- the open dispersion-map HDU list
    - ``minimumBinnedPixelValue`` -- the minimum unbinned wavelength within each binned pixel
    - ``binned`` -- was the map block-reduced?
    - ``associatedFrame`` -- the frame associated with the dispersion map, or *False* for none

    **Return:**

    - ``thisDict`` -- a dictionary of equal-length pixel columns
    """
    import numpy as np

    # MAKE X, Y ARRAYS TO THEN ASSOCIATE WITH WL, SLIT AND ORDER
    xdim = hdul[0].data.shape[1]
    ydim = hdul[0].data.shape[0]
    xarray = np.tile(np.arange(0, xdim), ydim)
    yarray = np.repeat(np.arange(0, ydim), xdim)

    if not binned:
        minimumBinnedPixelValue = np.ones_like(yarray)

    thisDict = {
        "x": xarray,
        "y": yarray,
        "wavelength": hdul["WAVELENGTH"].data.flatten().astype("float32"),
        "slit_position": hdul["SLIT"].data.flatten().astype("float32"),
        "order": hdul["ORDER"].data.flatten().astype("float32"),
        "min": minimumBinnedPixelValue.astype("float32"),
    }

    if associatedFrame:
        thisDict["flux"] = associatedFrame.data.flatten().astype("float32")
        thisDict["mask"] = associatedFrame.mask.flatten().astype(bool)
        thisDict["error"] = associatedFrame.uncertainty.array.flatten().astype("float32")

    # REMOVE IF ABOVE .astype(float) IS WORKING
    # try:
    #     if associatedFrame:
    #         thisDict["flux"] = associatedFrame.data.flatten()
    #         thisDict["mask"] = associatedFrame.mask.flatten()
    #         thisDict["error"] = associatedFrame.uncertainty.array.flatten()

    # except Exception as e:

    #     if binned:
    #         minimumBinnedPixelValue = minimumBinnedPixelValue.byteswap().newbyteorder()

    #     thisDict = {
    #         "x": xarray,
    #         "y": yarray,
    #         "wavelength": hdul["WAVELENGTH"].data.flatten().byteswap().newbyteorder(),
    #         "slit_position": hdul["SLIT"].data.flatten().byteswap().newbyteorder(),
    #         "order": hdul["ORDER"].data.flatten().byteswap().newbyteorder(),
    #         "min": minimumBinnedPixelValue
    #     }
    #     if associatedFrame:
    #         thisDict["flux"] = associatedFrame.data.flatten().byteswap().newbyteorder()
    #         thisDict["mask"] = associatedFrame.mask.flatten().byteswap().newbyteorder()
    #         thisDict["error"] = associatedFrame.uncertainty.array.flatten().byteswap().newbyteorder()

    return thisDict


def _add_pixel_scale_column(mapDF, dispAxis):
    """*add the per-pixel wavelength step to the dispersion-map dataframe, in place*

    The dataframe is left sorted by wavelength.

    **Key Arguments:**

    - ``mapDF`` -- the dispersion-map dataframe, modified in place
    - ``dispAxis`` -- x or y. Sets the order the pixels are stepped through in
    """
    import numpy as np

    mapDF.sort_values(["wavelength"], inplace=True, kind="stable")

    # CALCULATE PIXEL SCALE
    if dispAxis == "y":
        mapDF.sort_values(["x", "y"], inplace=True, kind="stable")
    else:
        mapDF.sort_values(["y", "x"], inplace=True, kind="stable")
    shiftedWlArray = list(mapDF["wavelength"].values)[1:]
    shiftedWlArray.append(np.nan)
    mapDF["pixelScale"] = mapDF["wavelength"] - shiftedWlArray
    mask = (mapDF["pixelScale"] > 2) | (mapDF["pixelScale"] < -2)
    mapDF.loc[mask, "pixelScale"] = 0.0
    mapDF["pixelScale"] = mapDF["pixelScale"].abs()

    # SORT BY COLUMN NAME
    mapDF.sort_values(["wavelength"], inplace=True, kind="stable")


# THE HEADER CARD `_write_prepared_frame` STAMPS ON EVERY PREPARED FRAME. SUCH A FRAME IS NEVER A RAW FRAME
PREPARED_FRAME_KEYWORD = "SXSPRE"

# AN OBSERVING NIGHT IS DATED BY THE UTC DAY THAT BEGAN 15 HOURS BEFORE THE OBSERVATION
NIGHT_START_OFFSET_SECONDS = 15.0 * 60 * 60


def start_night_date(obsTime):
    """*convert an observation time to the date of the observing night it belongs to*

    The date is that of the instant 15 hours before the observation, formatted ``YYYY-MM-DD``. The SOF route
    (``predict_product_path``) and the frame-list route (``start_night_date_from_frames``) both use it.

    **Key Arguments:**

    - ``obsTime`` -- the observation time. An ``astropy.time.Time`` in UTC.

    **Return:**

    - ``startNightDate`` -- the start-of-night date as ``YYYY-MM-DD``

    **Usage:**

    ```python
    from astropy.time import Time
    from soxspipe.commonutils.toolkit import start_night_date
    startNightDate = start_night_date(Time("2024-01-02T10:00:00", scale="utc"))
    ```
    """
    from astropy.time import TimeDelta

    nightStartOffset = TimeDelta(NIGHT_START_OFFSET_SECONDS, format="sec")
    return (obsTime - nightStartOffset).strftime("%Y-%m-%d")


def _frame_paths(log, inputFrames):
    """*list the FITS frames in a directory or a list of frame paths*

    **Key Arguments:**

    - ``log`` -- logger. Entries of a list that are not FITS frames are reported to it as warnings
    - ``inputFrames`` -- a directory path or a list of FITS frame paths (``str`` or ``os.PathLike``).
      Anything falsy gives no frames

    **Return:**

    - ``framePaths`` -- the FITS frame paths as strings. A directory is listed in name order
    - ``rejected`` -- the entries of a list that are not FITS frames

    Raises ``TypeError`` for a string that is not a directory.
    """
    from soxspipe.commonutils.fits_frame_names import is_fits_frame

    if not inputFrames:
        return [], []
    if isinstance(inputFrames, list):
        framePaths, rejected = [], []
        for entry in inputFrames:
            try:
                path = os.fspath(entry)
            except TypeError:
                rejected.append(repr(entry))
                continue
            if isinstance(path, str) and is_fits_frame(path):
                framePaths.append(path)
            else:
                rejected.append(str(path))
        for entry in rejected:
            log.warning(f"start_night_date_from_frames: `{entry}` is not a FITS frame and is ignored")
        return framePaths, rejected
    directory = os.path.expanduser(inputFrames) if isinstance(inputFrames, str) else None
    if directory is None or not os.path.isdir(directory):
        raise TypeError(f"`{inputFrames}` is not a SOF file, a directory of frames or a list of FITS frame paths")
    framePaths = [os.path.join(directory, name) for name in sorted(os.listdir(directory)) if is_fits_frame(name)]
    return framePaths, []


def _frame_keyword(log, path, keyword, extensions):
    """*read one header keyword from a FITS frame, trying each extension in turn*

    **Key Arguments:**

    - ``log`` -- logger. An unreadable frame is a warning; a missing keyword is a debug message
    - ``path`` -- the FITS frame path
    - ``keyword`` -- the header keyword
    - ``extensions`` -- the extensions to try, in order

    **Return:**

    - ``value`` -- the keyword value, or *None* if the frame is unreadable or does not carry the keyword
    """
    from astropy.io import fits

    for extension in extensions:
        try:
            header = fits.getheader(path, extension)
        except (OSError, IndexError, KeyError, ValueError) as e:
            log.warning(f"_frame_keyword: could not read extension {extension} of `{path}`, skipping it: {e}")
            continue
        if keyword in header:
            return header[keyword]
        log.debug(f"_frame_keyword: `{path}` has no {keyword} keyword in extension {extension}")
    return None


def start_night_date_from_frames(log, settings, inputFrames):
    """*find the start-of-night date and arm of a list or directory of frames*

    The date comes from the frame with the earliest ``MJD-OBS``, converted by ``start_night_date``.
    Frames with no readable ``MJD-OBS`` are ignored.

    **Key Arguments:**

    - ``log`` -- logger
    - ``settings`` -- the settings dictionary
    - ``inputFrames`` -- a directory path or a list of FITS frame paths

    **Return:**

    - ``startNightDate`` -- the start-of-night date as ``YYYY-MM-DD``
    - ``arm`` -- the arm of the earliest frame

    Raises ``ValueError`` if there are no frames, if no frame has a readable ``MJD-OBS``, or if the earliest
    frame does not name its arm.

    **Usage:**

    ```python
    startNightDate, arm = start_night_date_from_frames(log=log, settings=settings, inputFrames=["a.fits", "b.fits"])
    ```
    """
    import math

    from astropy.time import Time

    framePaths, rejected = _frame_paths(log, inputFrames)
    if not framePaths:
        if rejected:
            raise ValueError(
                "Cannot determine the start-of-night date: there are no input frames, "
                f"and these entries are not FITS frames: {', '.join(rejected)}"
            )
        raise ValueError("Cannot determine the start-of-night date: there are no input frames")

    kw = keyword_lookup(log=log, settings=settings).get
    extensions = sorted({0, settings.get("data-extension", 0)})

    dated = []
    for path in framePaths:
        value = _frame_keyword(log, path, kw("MJDOBS"), extensions)
        if value is None:
            continue
        try:
            mjd = float(value)
        except (TypeError, ValueError):
            log.warning(
                f"start_night_date_from_frames: {kw('MJDOBS')} of `{path}` is not a number ({value!r}), skipping it"
            )
            continue
        if math.isfinite(mjd):
            dated.append((mjd, path))
        else:
            log.warning(
                f"start_night_date_from_frames: {kw('MJDOBS')} of `{path}` is not finite ({value!r}), skipping it"
            )
    if not dated:
        raise ValueError(
            f"Cannot determine the start-of-night date: none of the {len(framePaths)} input frames has a "
            f"readable {kw('MJDOBS')} keyword"
        )

    earliestMjd, earliestPath = min(dated)
    arm = _frame_keyword(log, earliestPath, kw("SEQ_ARM"), extensions)
    if not arm:
        raise ValueError(f"Cannot name the recipe run: `{earliestPath}` has no {kw('SEQ_ARM')} keyword")

    return start_night_date(Time(earliestMjd, format="mjd", scale="utc")), str(arm).strip()


def predict_product_path(sofName, recipeName=False, productMarker="", rootDir=".", outputDir=None):
    """*predict the path of the recipe product from a given SOF name*

    **Key Arguments:**

    - ``sofName`` -- name or full path to the sof file
    - ``recipeName`` -- name of the recipe being considered. Default *False*.
    - ``productMarker`` -- a marker added to the SOF name in the product name, before the product suffix (the stare-mode
      reduction of a nodding SOF uses ``_STAREMODE``). Default ""
    - ``rootDir`` -- the workspace root. The session is read from it, and a root other than *"."* is prefixed to the
      product path. Default *"."*, the current working directory
    - ``outputDir`` -- the ``workspace-root-dir`` the recipe runs with (the ``-o`` option sets it). The recipe writes
      its product to ``<outputDir>/reduced/<night>/<recipe>/``, so the path is predicted there, and ``rootDir`` and the
      session are not read. *None* and the current working directory (``"."``, ``"./"`` and ``""``) predict the
      session path under ``rootDir``, which ``<outputDir>/reduced`` is a link to in a prepared workspace. Default
      *None*

    **Return:**

    - ``productPath`` -- the predicted path of the recipe product
    - ``startNightDate`` -- the start-of-night date of the observations

    **Usage:**

    ```python
    from soxspipe.commonutils import toolkit
    productPath, startNightDate = toolkit.predict_product_path(sofFilePath)
    ```
    """

    from astropy.time import Time

    startNightDate = False

    # TRY AND READ startNightDate FROM RAW FRAME DIRECTORY
    # with codecs.open(sofName, encoding="utf-8", mode="r") as readFile:
    #     thisData = readFile.read()
    #     for l in thisData.split("\n"):
    #         if "raw/" in l:
    #             startNightDate = l.split("raw/")[1].split("/")[0]
    #             break

    try:
        sofName = os.path.basename(sofName)
    except (TypeError, AttributeError) as e:
        # NO LOGGER EXISTS YET AT THIS POINT IN THE FUNCTION, SO REPORT THE SAME WAY THE OBSDATE HANDLER BELOW DOES
        print(f"predict_product_path: no sof filename in {sofName!r}, the product path will not resolve: {e}")

    if not recipeName:
        recipeName = sys.argv[1]
        if recipeName[0] == "-":
            recipeName = sys.argv[2]
        recipeName = "soxs-" + recipeName

    sofName = sofName.replace(".sof", "")

    if not startNightDate:
        obsDate = sofName.split("_")[0]

        startNightDate = ""

        try:
            obsDate = Time.strptime(obsDate, "%Y%m%dT%H%M%S", scale="utc")
            startNightDate = start_night_date(obsDate)
        except (ValueError, TypeError):
            print("Could not determine OBSDATE from sof filename")
            pass

    if "_STARE_STD" in sofName or "_NOD_STD" in sofName:
        sofName += productMarker + "_RESP"
    elif "_STARE" in sofName or "_NOD" in sofName or "_OFFSET" in sofName:
        sofName += productMarker + SPECTRUM_SUFFIX
    # WITH NO NIGHT THE FILE PART MUST NOT START WITH `/`, OR `os.path.join` WOULD DROP THE ROOT
    productFile = os.path.join(startNightDate, recipeName.replace("_", "-"), f"{sofName}.fits")

    if outputDir and outputDir not in CURRENT_DIRECTORY_ROOTS:
        productPath = os.path.join(expand_workspace_root(outputDir), "reduced", productFile)
    else:
        from fundamentals.logs import emptyLogger

        from soxspipe.commonutils import data_organiser

        log = emptyLogger()
        do = data_organiser(log=log, rootDir=rootDir, dbConnect=False)
        currentSession, allSessions = do.session_list(silent=True)
        do.close()

        productPath = path_under_root(f"./sessions/{currentSession}/reduced/{productFile}", rootDir)
    productPath = productPath.replace("//", "/")

    return productPath, startNightDate


def route_warnings_to_console(log):
    """*print Python warnings on the terminal as well as in the log files*

    `logging.captureWarnings` sends each warning to the ``py.warnings`` logger, which reaches the root logger's file
    handler and no further. The terminal handler (named ``consoleLog``) sits on ``log``, so this attaches it to
    ``py.warnings`` as well. A handler that is already attached is not attached twice, so a warning prints once.

    **Key Arguments:**

    - ``log`` -- the logger that holds the ``consoleLog`` handler

    **Return:**

    - ``log`` -- the same logger

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import route_warnings_to_console
    log = route_warnings_to_console(log)
    ```
    """
    import logging

    warningsLog = logging.getLogger(WARNINGS_LOGGER_NAME)
    for handler in log.handlers:
        if handler.get_name() == "consoleLog" and handler not in warningsLog.handlers:
            warningsLog.addHandler(handler)
    return log


def add_recipe_logger(log, productPath):
    """*add a recipe-specific handler to the default logger that writes the recipe's logs beside the product*

    One blank line comes before each WARNING, ERROR and CRITICAL message in both log files.

    **Key Arguments:**

    - ``log`` -- original logger
    - ``productPath`` -- path to the recipe product

    **Return:**

    - ``log`` -- the logger with the recipe-specific handlers attached

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import add_recipe_logger
    log = add_recipe_logger(log, productPath="/path/to/product")
    ```

    """
    import logging
    import os

    from soxspipe.commonutils.log_spacing import spaced_formatter

    remove_recipe_logger(log)

    # GET THE EXTENSION (WITH DOT PREFIX)
    loggingPath = os.path.splitext(productPath)[0] + ".log"
    loggingErrorPath = os.path.splitext(productPath)[0] + "_ERROR.log"
    try:
        os.remove(loggingPath)
        os.remove(loggingErrorPath)
    except OSError as e:
        log.debug(f"add_recipe_logger: `os.remove(loggingPath)` failed, continuing: {e}")

    # PARENT DIRECTORY PATH NEEDS TO EXIST FOR LOGGER TO WRITE
    parentDirectory = os.path.dirname(loggingPath)
    if not os.path.exists(parentDirectory):
        try:
            os.makedirs(parentDirectory)
        except OSError as e:
            log.debug(f"add_recipe_logger: `os.makedirs(parentDirectory)` failed, continuing: {e}")

    recipeLog = logging.FileHandler(loggingPath, mode="a", encoding=None, delay=False)
    recipeLogFormatter = logging.Formatter("%(message)s")
    recipeLog.set_name("recipeLog")
    recipeLog.setLevel(RECIPE_LOG_LEVEL)
    recipeLog.setFormatter(spaced_formatter(recipeLogFormatter))
    recipeLog.addFilter(MaxFilter(logging.ERROR, alsoAdmit=WARNINGS_LOGGER_NAME))
    log.addHandler(recipeLog)

    # `logging.captureWarnings` LOGS TO `py.warnings`, A SIBLING OF `log`, SO THE HANDLER MUST SIT THERE TOO
    logging.getLogger(WARNINGS_LOGGER_NAME).addHandler(recipeLog)

    recipeErr = logging.FileHandler(loggingErrorPath, mode="a", encoding=None, delay=True)
    recipeErrFormatter = logging.Formatter(
        '%(asctime)s %(levelname)s: "%(pathname)s", line %(lineno)d, in %(funcName)s > %(message)s',
        "%Y-%m-%d %H:%M:%S",
    )
    recipeErr.set_name("recipeErr")
    recipeErr.setLevel(logging.ERROR)
    recipeErr.setFormatter(spaced_formatter(recipeErrFormatter))
    log.addHandler(recipeErr)

    return log


def remove_recipe_logger(log):
    """*detach and close the recipe-specific handlers that ``add_recipe_logger`` attached*

    Call this once the recipe has logged its last message, so a later message on the shared logger cannot reach the
    recipe's log files. A logger with no recipe handlers is left as it is.

    **Key Arguments:**

    - ``log`` -- the logger the recipe handlers were attached to

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import remove_recipe_logger
    remove_recipe_logger(log)
    ```
    """
    import logging

    for logger in (log, logging.getLogger(WARNINGS_LOGGER_NAME)):
        recipeHandlers = [handler for handler in logger.handlers if handler.get_name() in ("recipeLog", "recipeErr")]
        for handler in recipeHandlers:
            logger.removeHandler(handler)
            handler.close()


class MaxFilter:
    """*admit records below a level, and every record from a named logger*

    The recipe log holds the recipe's progress messages and warnings (below ERROR). The recipe's own ERROR messages
    go to the console and the ``_ERROR.log``. A Python warning arrives from the ``py.warnings`` logger, so
    ``alsoAdmit`` lets it through at any level.

    **Key Arguments:**

    - ``max_level`` -- admit records with a level below this
    - ``alsoAdmit`` -- name of a logger whose records are admitted at any level. Default *None*
    """

    def __init__(self, max_level, alsoAdmit=None):
        self.max_level = max_level
        self.alsoAdmit = alsoAdmit

    def filter(self, record):
        if record.levelno < self.max_level or record.name == self.alsoAdmit:
            return True
        return None


def create_dispersion_solution_grid_lines_for_plot(
    log,
    dispMap,
    dispMapImage,
    associatedFrame,
    kw,
    skylines=False,
    slitPositions=False,
    slit_length=11,
):
    """*generate the grid lines to add to QC plots from a dispersion solution and its 2D dispersion map image*

    **Key Arguments:**

    - ``log`` -- logger
    - ``dispMap`` -- path to dispersion map. Default *False*
    - ``dispMapImage`` -- the 2D dispersion map image
    - ``associatedFrame`` -- a frame associated with the reduction (to read arm and binning info).
    - ``kw`` -- fits header kw dictionary
    - ``skylines`` -- a list of skylines to use as the grid. Default *False*
    - ``slitPositions`` -- slit positions to plot (else plot min and max)
    - ``slit_length`` -- length of the slit to use for the dispersion map dataframe (default 11)

    **Return:**

    - ``orderPixelTable`` -- DataFrame containing the pixel coordinates for grid lines to plot.
    - ``interOrderMask`` -- Mask array indicating inter-order regions.

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import create_dispersion_solution_grid_lines_for_plot
    gridLinePixelTable, interOrderMask = create_dispersion_solution_grid_lines_for_plot(
        log=log,
        dispMap=dispMap,
        dispMapImage=dispMapImage,
        associatedFrame=CCDObject,
        kw=kw,
        skylines=skylines
    )

    for l in range(int(gridLinePixelTable['line'].max())):
        mask = (gridLinePixelTable['line'] == l)
        ax.plot(
            gridLinePixelTable.loc[mask]["fit_y"],
            gridLinePixelTable.loc[mask]["fit_x"],
            linewidth=0.5,
            alpha=0.8,
            color="black",
        )
    ```
    """
    log.debug("starting the ``create_dispersion_solution_grid_lines_for_plot`` function")

    import numpy as np
    import pandas as pd

    dispMapDF, interOrderMask = twoD_disp_map_image_to_dataframe(
        log=log,
        slit_length=slit_length,
        twoDMapPath=dispMapImage,
        associatedFrame=associatedFrame,
        kw=kw,
    )

    uniqueOrders = dispMapDF["order"].unique()
    wlLims = []
    sPos = []

    for o in uniqueOrders:
        filDF = dispMapDF.loc[dispMapDF["order"] == o]
        wlRange = filDF["wavelength"].max() - filDF["wavelength"].min()
        wlLims.append((filDF["wavelength"].min(), filDF["wavelength"].max()))
        if isinstance(slitPositions, bool):
            sPos.append((filDF["slit_position"].min(), filDF["slit_position"].max()))
        else:
            sPos.append(slitPositions)

    lineNumber = 0
    orderPixelTable_list = []
    for o, wlLim, spLim in zip(uniqueOrders, wlLims, sPos, strict=False):
        wlRange = np.arange(wlLim[0], wlLim[1], 1)
        wlRange = np.append(wlRange, [wlLim[1]])
        for e in spLim:
            myDict = {
                "line": np.full_like(wlRange, lineNumber),
                "order": np.full_like(wlRange, o),
                "wavelength": wlRange,
                "slit_position": np.full_like(wlRange, e),
            }
            orderPixelTable_list.append(pd.DataFrame(myDict))
            lineNumber += 1

        spRange = np.arange(min(spLim), max(spLim), 1)
        spRange = np.append(spRange, [max(spLim)])
        if not isinstance(skylines, bool):
            mask = skylines["WAVELENGTH"].between(wlLim[0], wlLim[1])
            wlRange = skylines.loc[mask]["WAVELENGTH"].values
        else:
            step = max(1, int((wlLim[1] - wlLim[0]) // 400))
            wlRange = np.arange(wlLim[0], wlLim[1], step)
        wlRange = np.append(wlRange, [wlLim[1]])

        for wl in wlRange:
            myDict = {
                "line": np.full_like(spRange, lineNumber),
                "order": np.full_like(spRange, o),
                "wavelength": np.full_like(spRange, wl),
                "slit_position": spRange,
            }
            orderPixelTable_list.append(pd.DataFrame(myDict))
            lineNumber += 1

    orderPixelTable = pd.concat(orderPixelTable_list, ignore_index=True)

    orderPixelTable = dispersion_map_to_pixel_arrays(
        log=log, dispersionMapPath=dispMap, orderPixelTable=orderPixelTable
    )

    log.debug("completed the ``create_dispersion_solution_grid_lines_for_plot`` function")
    return orderPixelTable, interOrderMask


def get_calibration_lamp(log, frame, kw):
    """*given a frame, determine which calibration lamp is being used*

    **Key Arguments:**

    - ``log`` -- logger
    - ``frame`` -- the frame to determine the calibration lamp for
    - ``kw`` -- the FITS header keyword dictionary

    **Return:**

    - ``lamp`` -- the calibration lamp names found in the header, or *None* if there are none

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import get_calibration_lamp
    lamp = get_calibration_lamp(log=log, frame=frame, kw=kw)
    ```
    """
    log.debug("starting the ``read_calibration_lamp`` function")

    # UNUSED, BUT THE LOOKUP RAISES KeyError FOR A MISSING KEYWORD; DELETING IT REMOVES THAT FAILURE
    inst = frame.header["INSTRUME"]  # noqa: F841
    lamp = None

    for lampKeyword in [
        kw("LAMP1"),
        kw("LAMP2"),
        kw("LAMP3"),
        kw("LAMP4"),
        kw("LAMP5"),
        kw("LAMP6"),
        kw("LAMP7"),
    ]:
        if lampKeyword in frame.header:
            newLamp = frame.header[lampKeyword]
            newLamp = (
                newLamp.replace("UVB_High", "QTH")
                .replace("UVB_Low_", "")
                .replace("NIR_", "")
                .replace("VIS_", "")
                .replace("UVB_", "")
                .replace("_lamp", "")
                .replace("_Lamp", "")
                .replace("Argo", "Ar")
                .replace("Neon", "Ne")
                .replace("Merc", "Hg")
                .replace("Xeno", "Xe")
            )
            if lamp:
                lamp += newLamp
            else:
                lamp = newLamp

    log.debug("completed the ``read_calibration_lamp`` function")
    return lamp


def qc_image_panel_height(image):
    """*return the height in inches of a QC plot image panel sized to the image aspect ratio*

    **Key Arguments:**

    - ``image`` -- the 2D array (or frame) shown in the panel. Only its shape is used

    **Return:**

    - ``height`` -- panel height in inches, with the height-to-width ratio capped at 1.5

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import qc_image_panel_height
    imagePanelHeight = qc_image_panel_height(rotatedImg)
    ```
    """
    return QC_PLOT_PANEL_WIDTH_INCHES * min(image.shape[0] / image.shape[1], 1.5)


def qc_table_heights(qc, settings):
    """*return the heights in inches of the QC table and settings table rows of a QC plot*

    **Key Arguments:**

    - ``qc`` -- data frame of collected QCs (at most 10 rows are tabulated)
    - ``settings`` -- settings reported in the settings table

    **Return:**

    - ``qcHeight`` -- height of the QC table row in inches
    - ``settingsHeight`` -- height of the settings table row in inches

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import qc_table_heights
    qcHeight, settingsHeight = qc_table_heights(qc=self.qc, settings=settings)
    ```
    """
    qcHeight = QC_TABLE_ROW_HEIGHT_INCHES * (min(len(qc.index), 10) + 1)
    settingsHeight = QC_TABLE_ROW_HEIGHT_INCHES * (len(settings) + 2)
    return qcHeight, settingsHeight


def legend_below_axis(ax, fig, fontsize=4, handles=None, ncol=1, offsetPoints=QC_LEGEND_OFFSET_POINTS):
    """*place the legend of an axis below its tick labels, beside the x-axis label*

    **Key Arguments:**

    - ``ax`` -- the axis to add the legend to
    - ``fig`` -- the figure the axis belongs to
    - ``fontsize`` -- legend font size. Default *4*
    - ``handles`` -- the artists to list, in place of the labelled artists of the axis. Default *None*
    - ``ncol`` -- the number of legend columns. Default *1*
    - ``offsetPoints`` -- the distance in points from the axis to the top of the legend. Default
      *QC_LEGEND_OFFSET_POINTS*, which puts the legend beside the x-axis label

    **Return:**

    - ``legend`` -- the legend, anchored at the right edge of the axis

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import legend_below_axis
    legend_below_axis(ax=toprow, fig=fig)
    ```
    """
    from matplotlib.transforms import offset_copy

    return ax.legend(
        loc="upper right",
        bbox_to_anchor=(1.0, 0.0),
        bbox_transform=offset_copy(ax.transAxes, fig=fig, y=-offsetPoints, units="points"),
        fontsize=fontsize,
        handles=handles,
        ncol=ncol,
    )


def qc_settings_plot_tables(log, qc, qcAx, settings, settingsAx):
    """*generate QC and settings table to be placed at the bottom of the QC plots*

    **Key Arguments:**

    - ``log`` -- logger
    - ``qc`` -- date frame of collected QCs
    - ``qcAx`` -- the axis to add the QC table to
    - ``settings`` -- settings to report in settings table
    - ``settingsAx`` -- the axis to add the settings table to

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import qc_settings_plot_tables
    qc_settings_plot_tables(log=log,qc=self.qc,qcAx=qcAx, settings=settings,settingsAx=settingsAx)
    ```
    """
    log.debug("starting the ``qc_settings_plot_tables`` function")

    import matplotlib as plt
    import numpy as np
    import pandas as pd

    tables = []
    cols = []

    qcCopy = qc.copy()
    if "qc_order" in qcCopy.columns:
        qcCopy = qcCopy.loc[((qcCopy["qc_order"] == "-1") | (qcCopy["qc_order"].isna()) | (qcCopy["qc_order"] == -1))]
    qcCopy["value"] = qcCopy["qc_value"].astype(str) + " " + qcCopy["qc_unit"]
    qcCopy.loc[qcCopy["value"].isnull(), "value"] = qcCopy.loc[qcCopy["value"].isnull(), "qc_value"]

    if len(qcCopy.index) > 10:
        qcCopy = qcCopy.head(10)

    columns1 = ["value", "qc_comment"]
    colColours = plt.cm.Greys(np.full(len(columns1), 0.1))
    rowColours = plt.cm.Greys(np.full(len(qcCopy.index), 0.1))
    rowLabels = qcCopy["qc_name"].values

    if len(qcCopy[columns1].values):
        qcTable = qcAx.table(
            cellText=qcCopy[columns1].values,
            colLabels=columns1,
            loc="center",
            cellLoc="left",
            rowColours=rowColours,
            colColours=colColours,
            rowLabels=rowLabels,
            rowLoc="right",
            fontsize=14,
        )
        tables.append(qcTable)
        cols.append(columns1)
    # qcAx.set_title(
    #     "QC Table", fontsize=9)

    settingsCopy = {k: v for k, v in settings.items() if k not in ["nir", "vis", "uvb", "qc-acceptable-ranges"]}

    settingsCopy = {"setting": settingsCopy.keys(), "value": settingsCopy.values()}

    settingsDF = pd.DataFrame(settingsCopy)

    columns2 = ["value"]
    colColours = plt.cm.Greys(np.full(len(columns2), 0.1))
    rowColours = plt.cm.Greys(np.full(len(settingsDF.index), 0.1))
    rowLabels = settingsDF["setting"].values
    settingsTable = settingsAx.table(
        cellText=settingsDF[columns2].values,
        colLabels=columns2,
        loc="center",
        cellLoc="left",
        rowColours=rowColours,
        colColours=colColours,
        rowLabels=rowLabels,
        rowLoc="right",
        fontsize=14,
    )
    tables.append(settingsTable)
    cols.append(columns2)
    # settingsAx.set_title(
    #     "Parameters", fontsize=9, loc='left')
    settingsAx.margins(x=0, y=0)

    for t, c in zip(tables, cols, strict=False):
        t.scale(1, 1.5)
        t.auto_set_font_size(False)
        t.set_fontsize(4)
        table_cells = t.properties()["children"]
        for cell in table_cells:
            cell.set_linewidth(0.3)
        t.auto_set_column_width(list(range(len(c))))

    for a in [qcAx, settingsAx]:
        # HIDE AXES
        a.get_xaxis().set_visible(False)
        a.get_yaxis().set_visible(False)
        a.axis("off")

    log.debug("completed the ``qc_settings_plot_tables`` function")
    return


def recipe_directory_name(recipeName: str) -> str:
    """*return the name of the folder a recipe writes its QC and products to*

    A science recipe is named ``soxs-<mode>-obj`` in the data organiser, and writes to the folder of the mode, so the
    ``-obj`` ending is dropped. The recipe directories (``utility_setup``) and the product paths the data organiser
    predicts both take their folder name from here.

    **Key Arguments:**

    - ``recipeName`` -- the name of the recipe, as given in the settings dictionary

    **Return:**

    - ``directoryName`` -- the recipe name without ``-obj``

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import recipe_directory_name
    directoryName = recipe_directory_name("soxs-stare-obj")  # soxs-stare
    ```
    """
    return recipeName.replace("-obj", "")


def utility_setup(log, settings, recipeName, startNightDate):
    """*setup some tools needed by most soxspipe utils*

    **Key Arguments:**

    - ``log`` -- logger
    - ``settings`` -- the settings dictionary
    - ``recipeName`` -- name of the recipe as it appears in the settings dictionary
    - ``startNightDate`` -- YYYY-MM-DD date of the observation night

    **Return:**

    - ``qcDir`` -- the QC directory (created if missing)
    - ``productDir`` -- the product directory (created if missing)

    **Usage:**

    ```python
    # Example usage with timezone-aware UTC datetime
    from datetime import datetime, UTC
    startNightDate = datetime.now(UTC).strftime("%Y-%m-%d")
    qcDir, productDir = utility_setup(log=log, settings=settings, recipeName="my_recipe", startNightDate=startNightDate)
    ```
    """
    log.debug("starting the ``utility_setup`` function")

    recipeName = recipe_directory_name(recipeName)
    # QC DIR
    qcDir = expand_workspace_root(settings["workspace-root-dir"]) + f"/qc/{startNightDate}/{recipeName}/"
    qcDir = qcDir.replace("//", "/")
    # RECURSIVELY CREATE MISSING DIRECTORIES. A CONCURRENT RUN MAY WIN THE RACE,
    # SO exist_ok ABSORBS THAT; ANY OTHER FAILURE PROPAGATES.
    os.makedirs(qcDir, exist_ok=True)

    # PRODUCT DIR
    productDir = expand_workspace_root(settings["workspace-root-dir"]) + f"/reduced/{startNightDate}/{recipeName}/"
    productDir = productDir.replace("//", "/")
    # RECURSIVELY CREATE MISSING DIRECTORIES. A CONCURRENT RUN MAY WIN THE RACE,
    # SO exist_ok ABSORBS THAT; ANY OTHER FAILURE PROPAGATES.
    os.makedirs(productDir, exist_ok=True)

    log.debug("completed the ``utility_setup`` function")
    return qcDir, productDir


def _is_offset_recipe(recipeName):
    """*return True if the recipe name is an offset recipe*"""
    return "offset" in recipeName.lower()


def has_sequence_suffixed_traces(recipeName):
    """*return True for the recipes whose trace products carry a per-sequence suffix (soxs-nod and soxs-offset)*

    **Key Arguments:**

    - ``recipeName`` -- the name of the recipe, as given in the settings dictionary

    **Return:**

    - ``hasSuffix`` -- *True* if the recipe name contains ``nod`` or ``offset``

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import has_sequence_suffixed_traces
    hasSuffix = has_sequence_suffixed_traces("soxs-offset")
    ```
    """
    return "nod" in recipeName.lower() or _is_offset_recipe(recipeName)


def nodding_sequence_suffix(header, locationSetIndex: int | str | bool, recipeName):
    """*return the suffix that separates the products of one nodding or offset sequence from the next*

    The suffix is ``_A`` or ``_B`` (the sign of ``HIERARCH ESO SEQ CUMOFF Y``) followed by the
    ``locationSetIndex``. Real offset frames carry no ``CUMOFF Y``, so an offset recipe falls back
    to ``_`` followed by the ``locationSetIndex`` (e.g. ``_1``, ``_2``, ``_STACK``). Any other recipe
    without ``CUMOFF Y`` gets no suffix.

    **Key Arguments:**

    - ``header`` -- the header of the frame the sequence was taken from
    - ``locationSetIndex`` -- the cycle index, the offset stack's label, or *False* for none
    - ``recipeName`` -- the name of the recipe, as given in the settings dictionary

    **Return:**

    - ``noddingSequence`` -- the suffix, or an empty string

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import nodding_sequence_suffix
    noddingSequence = nodding_sequence_suffix(header=frame.header, locationSetIndex=2, recipeName="soxs-nod")
    ```
    """
    if "HIERARCH ESO SEQ CUMOFF Y" not in header:
        if locationSetIndex and _is_offset_recipe(recipeName):
            return f"_{locationSetIndex}"
        return ""
    noddingSequence = "_A" if header["HIERARCH ESO SEQ CUMOFF Y"] > 0 else "_B"
    if locationSetIndex:
        noddingSequence += str(locationSetIndex)
    return noddingSequence


def add_notes_below_figure(fig: "Figure", notes: Sequence[str] | None, maxNotes: int = MAX_PLOT_NOTES) -> None:
    """*print notes in small type under a figure, one text per note, errors in red and warnings in orange*

    The notes are ``fig.text`` artists placed just below the lowest axes, tick labels and axis labels included,
    so no axes are added and a figure with no notes is left untouched. Saving with ``bbox_inches="tight"``
    extends the page to include them.

    **Key Arguments:**

    - ``fig`` -- the figure to add the notes to
    - ``notes`` -- the display strings to draw, e.g. from ``format_extraction_notes``.
      Nothing is drawn if this is empty or *None*
    - ``maxNotes`` -- the most notes to draw. The rest are summarised as a count on one last line.
      Default *MAX_PLOT_NOTES*

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import add_notes_below_figure
    add_notes_below_figure(fig, ["WARNING: Order skipped: 12"])
    ```
    """
    import textwrap

    from matplotlib.transforms import offset_copy

    if not notes:
        return

    shownNotes = [(note, _note_colour(note)) for note in notes[:maxNotes]]
    hiddenCount = len(notes) - len(shownNotes)
    if hiddenCount > 0:
        shownNotes.append((f"… and {hiddenCount} more (see the recipe log)", NOTE_SUMMARY_COLOUR))

    anchorY = _lowest_axes_bottom_in_figure_fraction(fig)
    linePitch = NOTE_FONT_SIZE_POINTS * NOTE_LINE_SPACING
    offsetPoints = NOTE_TOP_GAP_POINTS
    for note, colour in shownNotes:
        wrapped = textwrap.fill(note, width=NOTE_WRAP_WIDTH, subsequent_indent="    ")
        fig.text(
            NOTE_LEFT_MARGIN,
            anchorY,
            wrapped,
            transform=offset_copy(fig.transFigure, fig=fig, y=-offsetPoints, units="points"),
            va="top",
            ha="left",
            family="monospace",
            fontsize=NOTE_FONT_SIZE_POINTS,
            color=colour,
        )
        offsetPoints += linePitch * (wrapped.count("\n") + 1)


def _lowest_axes_bottom_in_figure_fraction(fig: "Figure") -> float:
    """*the bottom edge of the lowest visible axes, tick labels and axis labels included, as a figure fraction*

    **Key Arguments:**

    - ``fig`` -- the figure to measure. It is laid out without being rendered

    **Return:**

    - ``bottom`` -- the figure-fraction y of the lowest tight-bbox edge, or 0 if the figure has no visible axes
    """
    visibleAxes = [ax for ax in fig.axes if ax.get_visible()]
    if not visibleAxes:
        return 0.0

    # NO RENDERER ARGUMENT: MATPLOTLIB PICKS THE FIGURE'S OWN, SO NON-AGG CANVASES (PDF, SVG, PS) WORK TOO
    with quiet_constrained_layout():
        fig.draw_without_rendering()
    lowestPixel = min(ax.get_tightbbox().y0 for ax in visibleAxes)
    return float(lowestPixel / fig.bbox.height)


def _note_colour(note: str) -> str:
    """*the colour a note is drawn in: red for an error, orange otherwise*

    **Key Arguments:**

    - ``note`` -- the display string, with an optional ``[tag] `` prefix

    **Return:**

    - ``colour`` -- the matplotlib colour
    """
    import re

    if re.match(r"^(\[[^\]]*\] )?ERROR: ", note):
        return NOTE_ERROR_COLOUR
    return NOTE_WARNING_COLOUR


@closes_its_figures
def plot_merged_spectrum_qc(
    merged_orders,
    products,
    log,
    qcDir,
    filenameTemplate,
    noddingSequence,
    dateObs,
    arm,
    recipeName,
    orderJoins=False,
    debug=False,
    fluxCalibrated=False,
    qcTable=False,
    settings=False,
    extractionNotes=None,
    boxcarExtraction=False,
    rectified2dPath=None,
):
    """*plot the order-merged spectrum QC plot, save it to the QC directory and record it in the products table*

    A flux-calibrated plot shows the sky-subtracted 2D spectrum (``rectified2dPath``) in the second row, in place of
    the log-scale flux panel of an uncalibrated plot. With no usable 2D image the second row does not exist: the grid
    has three rows (flux, SNR and sky) and the log panel is not drawn.

    **Key Arguments:**

    - ``merged_orders`` -- the order-merged spectrum, with ``WAVE`` and ``FLUX_COUNTS`` columns
    - ``products`` -- the products table. Nothing is plotted if this is *False*
    - ``log`` -- logger
    - ``qcDir`` -- the directory to save the QC plot in
    - ``filenameTemplate`` -- the product filename the QC plot filename is built from
    - ``noddingSequence`` -- suffix for the QC plot filename and product label. *False* for none
    - ``dateObs`` -- the observation date recorded in the products table
    - ``arm`` -- the spectrograph arm
    - ``recipeName`` -- the name of the recipe
    - ``orderJoins`` -- a dictionary of order-join wavelengths to mark on the plot. Default *False*
    - ``debug`` -- show the plot before saving it. Default *False*
    - ``fluxCalibrated`` -- is the spectrum flux calibrated? Default *False*
    - ``qcTable`` -- the QC table holding the SNR values to plot. Default *False*
    - ``settings`` -- the soxspipe settings dictionary, used to look up the skylines. Default *False*
    - ``extractionNotes`` -- display strings (see ``format_extraction_notes``) to print under the plot.
      Default *None* (no notes)
    - ``boxcarExtraction`` -- title the plot as a robust boxcar extraction instead of an optimal one. Default *False*
    - ``rectified2dPath`` -- the path of the sky-subtracted ``_2D.fits`` file of the spectrum, drawn only when
      ``fluxCalibrated`` is *True*. Default *None*, for no 2D panel

    **Return:**

    - ``products`` -- the products table with the QC plot appended
    - ``filePath`` -- the path to the saved QC plot PDF, or *None* if nothing was plotted

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import plot_merged_spectrum_qc
    products, filePath = plot_merged_spectrum_qc(
        merged_orders=mergedSpectrum,
        products=products,
        log=log,
        qcDir=qcDir,
        filenameTemplate=filenameTemplate,
        noddingSequence=False,
        dateObs=dateObs,
        arm=arm,
        recipeName=recipeName,
        qcTable=qcTable,
        settings=settings,
    )
    ```
    """
    log.debug("starting the ``plot_merged_spectrum_qc`` function")

    # DETECTOR PARAMETERS LOOKUP OBJECT

    # DO NOT PLOT IF PRODUCT TABLE HAS NOT BEEN PASSED
    if isinstance(products, bool) and not products:
        return products, None

    import matplotlib.pyplot as plt
    import pandas as pd

    from soxspipe.commonutils.merged_spectrum_qc_overlays import (
        SPECTRUM_COLOUR_CALIBRATED,
        SPECTRUM_COLOUR_UNCALIBRATED,
        merged_qc_legend_handles,
        shade_telluric_bands,
    )
    from soxspipe.commonutils.rectified_2d_qc_panel import (
        PANEL_HEIGHT_RATIO,
        draw_rectified_2d_panel,
        has_excluded_cells,
        has_masked_cells,
        usable_rectified_2d_image,
    )

    if not noddingSequence:
        noddingSequence = ""

    skylinesDF = get_skylines_dataframe(log, settings, arm)

    # A CALIBRATED PLOT SHOWS THE 2D SPECTRUM IN ROW 1 IN PLACE OF THE LOG PANEL. WITHOUT ONE IT HAS NO ROW 1 AT ALL
    image = usable_rectified_2d_image(rectified2dPath, log, merged_orders) if fluxCalibrated else None
    hasRow1 = not fluxCalibrated or image is not None

    fig = plt.figure(figsize=(14, 10), constrained_layout=True, dpi=180)
    # NO EMPTY LAST ROW: A ROW OF ZERO HEIGHT STOPS CONSTRAINED LAYOUT FROM APPLYING
    # THE 2D PANEL IS SHORTER THAN THE LOG PANEL IT REPLACES
    row1Ratio = PANEL_HEIGHT_RATIO if image is not None else 1
    ratios = [3, row1Ratio, 1, 1] if hasRow1 else [3, 1, 1]
    gs = fig.add_gridspec(len(ratios), 1, height_ratios=ratios)
    snrRow, skyRow = (2, 3) if hasRow1 else (1, 2)

    spectrumColour = SPECTRUM_COLOUR_CALIBRATED if fluxCalibrated else SPECTRUM_COLOUR_UNCALIBRATED
    top_panel, log_panel = _draw_merged_flux_panels(
        fig=fig,
        gs=gs,
        merged_orders=merged_orders,
        arm=arm,
        filenameTemplate=filenameTemplate,
        fluxCalibrated=fluxCalibrated,
        boxcarExtraction=boxcarExtraction,
        drawLogPanel=not fluxCalibrated,
    )
    if image is not None:
        draw_rectified_2d_panel(fig, gs[1, :], image, merged_orders)
    hasSmoothed = _draw_smoothed_flux(top_panel, merged_orders)

    bottom_panel = _draw_merged_snr_panel(
        fig=fig,
        gs=gs,
        merged_orders=merged_orders,
        qcTable=qcTable,
        arm=arm,
        row=snrRow,
    )

    # SKY PANEL WITH SKY FLUX
    sky_panel = _draw_sky_panel(fig, gs, merged_orders, fluxCalibrated, row=skyRow)

    # TELLURIC BANDS AND ORDER JOINS GO ON THE TOP PANEL ONLY
    hasTellurics = shade_telluric_bands(top_panel, *top_panel.get_xlim())
    if orderJoins:
        mark_order_joins(orderJoins.values(), [top_panel])

    # PLOT SKY LINES AS VERTICAL LINES ON SKY PANEL, BUT NOT ON THE 2D IMAGE
    hasCalibrationSkylines, hasOtherSkylines = mark_skylines(
        skylinesDF, _drawn([top_panel, log_panel, bottom_panel, sky_panel])
    )

    handles = merged_qc_legend_handles(
        hasSmoothed=hasSmoothed,
        hasTellurics=hasTellurics,
        hasJoins=bool(orderJoins),
        hasCalibrationSkylines=hasCalibrationSkylines,
        hasOtherSkylines=hasOtherSkylines,
        hasMasked=image is not None and has_masked_cells(image),
        hasExcluded=image is not None and has_excluded_cells(image),
        spectrumColour=spectrumColour,
    )
    legend_below_axis(
        sky_panel,
        fig,
        fontsize=MERGED_LEGEND_FONT_SIZE,
        handles=handles,
        ncol=len(handles),
        offsetPoints=MERGED_LEGEND_OFFSET_POINTS,
    )

    if fluxCalibrated:
        filename = filenameTemplate.replace(".fits", f"_EXTRACTED_MERGED_FLUXCALIBRATED_QC_PLOT{noddingSequence}.pdf")
    else:
        filename = filenameTemplate.replace(".fits", f"_EXTRACTED_MERGED_QC_PLOT{noddingSequence}.pdf")
    filePath = f"{qcDir}/{filename}"
    add_notes_below_figure(fig, extractionNotes)
    if debug:
        plt.show()
    save_qc_plot(filePath)
    plt.close("all")

    utcnow = utcnow_string()
    products = pd.concat(
        [
            products,
            pd.DataFrame(
                [
                    {
                        "soxspipe_recipe": recipeName,
                        "product_label": (
                            f"EXTRACTED_MERGED_FLUXCALIBRATED_QC_PLOT{noddingSequence}"
                            if fluxCalibrated
                            else f"EXTRACTED_MERGED_QC_PLOT{noddingSequence}"
                        ),
                        "file_name": filename,
                        "file_type": "PDF",
                        "obs_date_utc": dateObs,
                        "reduction_date_utc": utcnow,
                        "product_desc": "QC plot of extracted order-merged source",
                        "file_path": filePath,
                        "label": "QC",
                    }
                ]
            ),
        ],
        ignore_index=True,
    )

    log.debug("completed the ``plot_merged_spectrum_qc`` function")
    return products, filePath


def _drawn(panels):
    """*the panels that were drawn: the list without its ``None`` entries*"""
    return [panel for panel in panels if panel is not None]


def _draw_merged_flux_panels(
    fig, gs, merged_orders, arm, filenameTemplate, fluxCalibrated, boxcarExtraction=False, drawLogPanel=True
):
    """*draw the linear-scale and log-scale flux panels of the merged-spectrum QC plot*

    **Key Arguments:**

    - ``fig`` -- the QC figure
    - ``gs`` -- the figure's gridspec
    - ``merged_orders`` -- the order-merged spectrum
    - ``arm`` -- the spectrograph arm
    - ``filenameTemplate`` -- the product filename the plot title is built from
    - ``fluxCalibrated`` -- is the spectrum flux calibrated?
    - ``boxcarExtraction`` -- title the plot as a robust boxcar extraction instead of an optimal one. Default *False*
    - ``drawLogPanel`` -- draw the log-scale flux panel in row 1? Default *True*. With *False* nothing is drawn in
      row 1

    **Return:**

    - ``top_panel`` -- the linear-scale flux panel
    - ``middle_panel`` -- the log-scale flux panel, or *None* when ``drawLogPanel`` is *False*
    """
    from astropy.stats import sigma_clip, sigma_clipped_stats

    from soxspipe.commonutils.merged_spectrum_qc_overlays import (
        SPECTRUM_COLOUR_CALIBRATED,
        SPECTRUM_COLOUR_UNCALIBRATED,
    )

    # TOP PANEL WITH LINEAR SCALE
    top_panel = fig.add_subplot(gs[0, :])
    if fluxCalibrated:
        top_panel.set_ylabel("flux (erg s$^{-1}$ cm$^{-2}$ $\\AA^{-1}$)", fontsize=10)
    else:
        top_panel.set_ylabel("flux ($e^{-}$)", fontsize=10)

    extractionTitle = "Robust Boxcar Extracted" if boxcarExtraction else "Optimally Extracted"
    top_panel.set_title(
        f"{extractionTitle} Order-Merged Object Spectrum ({arm.upper()})\n{filenameTemplate.replace('.fits', '')}",
        fontsize=11,
        linespacing=2.0,
    )

    top_panel.plot(
        merged_orders["WAVE"],
        merged_orders["FLUX_COUNTS"],
        linewidth=0.3,
        color=SPECTRUM_COLOUR_CALIBRATED if fluxCalibrated else SPECTRUM_COLOUR_UNCALIBRATED,
        zorder=1,
    )

    _set_wavelength_xlim(top_panel, merged_orders)

    # SIGMA-CLIP THE DATA
    arrayMask = sigma_clip(
        merged_orders["FLUX_COUNTS"],
        sigma_lower=3,
        sigma_upper=15.0,
        maxiters=1,
        cenfunc="mean",
        stdfunc="std",
    )
    mean, median, std = sigma_clipped_stats(
        merged_orders["FLUX_COUNTS"],
        sigma=5.0,
        stdfunc="std",
        cenfunc="mean",
        maxiters=3,
    )
    maxFlux = arrayMask.max() + 3 * std
    minFlux = arrayMask.min() - 3 * std

    top_panel.set_ylim(minFlux, maxFlux)

    if not drawLogPanel:
        return top_panel, None
    return top_panel, _draw_log_flux_panel(fig, gs, merged_orders, fluxCalibrated, arrayMask)


def _draw_smoothed_flux(top_panel, merged_orders):
    """*overplot the Savitzky-Golay smoothed flux on the raw flux of the top panel*

    **Key Arguments:**

    - ``top_panel`` -- the linear-scale flux panel
    - ``merged_orders`` -- the order-merged spectrum, with ``WAVE`` in nm and ascending

    **Return:**

    - ``hasSmoothed`` -- *True* if the smoothed flux has at least one finite value. A spectrum with no run of finite
      bins as long as the smoothing window has none
    """
    import numpy as np

    from soxspipe.commonutils.merged_spectrum_qc_overlays import SMOOTHED_COLOUR, SMOOTHED_LINEWIDTH, savgol_smooth

    smoothed = savgol_smooth(merged_orders["FLUX_COUNTS"])
    top_panel.plot(merged_orders["WAVE"], smoothed, linewidth=SMOOTHED_LINEWIDTH, color=SMOOTHED_COLOUR, zorder=2)
    return bool(np.isfinite(smoothed).any())


def _draw_log_flux_panel(fig, gs, merged_orders, fluxCalibrated, arrayMask):
    """*draw the log-scale flux panel of the merged-spectrum QC plot in row 1*

    **Key Arguments:**

    - ``fig`` -- the QC figure
    - ``gs`` -- the figure's gridspec
    - ``merged_orders`` -- the order-merged spectrum
    - ``fluxCalibrated`` -- is the spectrum flux calibrated?
    - ``arrayMask`` -- the sigma-clipped flux, which sets the y limits

    **Return:**

    - ``middle_panel`` -- the log-scale flux panel
    """
    from soxspipe.commonutils.merged_spectrum_qc_overlays import (
        SPECTRUM_COLOUR_CALIBRATED,
        SPECTRUM_COLOUR_UNCALIBRATED,
    )

    middle_panel = fig.add_subplot(gs[1, :])
    if not fluxCalibrated:
        middle_panel.set_ylabel("flux ($e^{-}$)", fontsize=10)
    else:
        middle_panel.set_ylabel("flux (erg s$^{-1}$ cm$^{-2}$ $\\AA^{-1}$)", fontsize=10)
    middle_panel.set_xlabel("wavelength (nm)", fontsize=10)
    middle_panel.set_yscale("log")

    middle_panel.plot(
        merged_orders["WAVE"],
        merged_orders["FLUX_COUNTS"],
        linewidth=0.3,
        color=SPECTRUM_COLOUR_CALIBRATED if fluxCalibrated else SPECTRUM_COLOUR_UNCALIBRATED,
        zorder=1,
    )

    # A LOG AXIS NEEDS A POSITIVE LOWER LIMIT: USE HALF THE SMALLEST POSITIVE FLUX THE SIGMA CLIP KEPT, AND LEAVE THE
    # AXIS TO AUTOSCALE WHEN THERE IS NONE
    positiveFlux = arrayMask.compressed()
    positiveFlux = positiveFlux[positiveFlux > 0]
    if positiveFlux.size:
        middle_panel.set_ylim(positiveFlux.min() * 0.5, arrayMask.max() * 2)
    _set_wavelength_xlim(middle_panel, merged_orders)
    return middle_panel


def _draw_merged_snr_panel(fig, gs, merged_orders, qcTable, arm, row=2):
    """*draw the SNR panel of the merged-spectrum QC plot, annotated with the per-order SNR values*

    **Key Arguments:**

    - ``fig`` -- the QC figure
    - ``gs`` -- the figure's gridspec
    - ``merged_orders`` -- the order-merged spectrum
    - ``qcTable`` -- the QC table holding the SNR values to annotate, or *False* for none
    - ``arm`` -- the spectrograph arm, which decides how the orders are labelled and sorted
    - ``row`` -- the row of ``gs`` to draw in. Default 2

    **Return:**

    - ``bottom_panel`` -- the SNR panel
    """
    import numpy as np
    from astropy.stats import sigma_clipped_stats

    from soxspipe.commonutils.merged_spectrum_qc_overlays import savgol_smooth, to_float_array

    # BOTTOM PANEL WITH LINEAR SCALE FOR SNR
    bottom_panel = fig.add_subplot(gs[row, :])
    bottom_panel.set_ylabel("SNR", fontsize=10)
    bottom_panel.set_xlabel("wavelength (nm)", fontsize=10)

    if not isinstance(qcTable, bool):
        orderValue, snrValue = _snr_orders_and_values(qcTable)

    # THE SMOOTHED SNR REPLACES THE RAW LINE, AND SETS THE Y LIMIT. A SPECTRUM TOO SHORT TO SMOOTH KEEPS ITS RAW SNR
    snr = savgol_smooth(merged_orders["SNR"])
    if not np.isfinite(snr).any():
        snr = to_float_array(merged_orders["SNR"])
    bottom_panel.plot(
        merged_orders["WAVE"],
        snr,
        linewidth=0.4,
        color="black",
        zorder=1,
    )
    _set_wavelength_xlim(bottom_panel, merged_orders)

    # WITH NO FINITE SNR THE CLIPPED STATISTICS ARE NAN, WHICH set_ylim REFUSES
    if np.isfinite(snr).any():
        mean, median, std = sigma_clipped_stats(snr, sigma=5.0, stdfunc="std", cenfunc="mean", maxiters=3)
        bottom_panel.set_ylim(0, mean + 4 * std)
    else:
        bottom_panel.set_ylim(*EMPTY_SNR_YLIM)

    # ADD SNR VALUES TO BOTTOM PANEL
    if not isinstance(qcTable, bool) and len(orderValue):
        _annotate_snr_values(bottom_panel, orderValue, snrValue, arm)

    return bottom_panel


def _set_wavelength_xlim(panel, merged_orders):
    """*set a merged-spectrum QC panel's x-axis limits to the spectrum's wavelength range*

    **Key Arguments:**

    - ``panel`` -- the axes to set the limits on
    - ``merged_orders`` -- the merged spectrum, with a ``WAVE`` column
    """
    try:
        panel.set_xlim(merged_orders["WAVE"].min().value, merged_orders["WAVE"].max().value)
    except Exception:
        panel.set_xlim(merged_orders["WAVE"].min(), merged_orders["WAVE"].max())


def _snr_orders_and_values(qcTable: "pd.DataFrame") -> "tuple[np.ndarray, np.ndarray]":
    """*pull the per-order median SNR values out of a QC table for the merged-spectrum QC plot*

    **Key Arguments:**

    - ``qcTable`` -- the QC table holding the ``SNR MEDIAN`` and ``SNR MEDIAN O<N>`` rows

    **Return:**

    - ``orderValue`` -- the order number of each SNR value, with ``GLOBAL`` for the whole-spectrum value
    - ``snrValue`` -- the SNR values
    """
    import numpy as np

    qcTable = qcTable.drop_duplicates(subset=["qc_name", "qc_order"], keep="last")
    names = qcTable["qc_name"].astype(str)
    snrValue = qcTable.loc[(names == "SNR MEDIAN") | names.str.fullmatch(r"SNR MEDIAN O\d+")]
    orderValue = np.array(
        [
            "GLOBAL" if name == "SNR MEDIAN" else int(name.rsplit(" O", 1)[1])
            for name in snrValue["qc_name"].astype(str)
        ],
        dtype=object,
    )
    return orderValue, snrValue["qc_value"].values


def _annotate_snr_values(bottom_panel: "Axes", orderValue: "np.ndarray", snrValue: "np.ndarray", arm: str) -> None:
    """*write the per-order median SNR values in the corner of the merged-spectrum SNR panel*

    The whole-spectrum value comes first. The SOXS VIS orders follow by wavelength and are labelled with their
    band. The orders of any other arm follow by number.

    **Key Arguments:**

    - ``bottom_panel`` -- the SNR panel
    - ``orderValue`` -- the order of each SNR value
    - ``snrValue`` -- the SNR values
    - ``arm`` -- the spectrograph arm
    """
    isVis = str(arm).upper() == "VIS"

    def _order_key(pair):
        o = pair[0]
        if o == "GLOBAL":
            return (0, 0)
        if isVis and o in SOXS_VIS_ORDERS_BLUE_TO_RED:
            return (1, SOXS_VIS_ORDERS_BLUE_TO_RED.index(o))
        return (2, o)

    pairs = sorted(zip(orderValue, snrValue, strict=False), key=_order_key)
    snr_text = "\n".join(f"{o if o == 'GLOBAL' else order_label(o, arm)}: {v:.0f}" for o, v in pairs)
    bottom_panel.text(
        0.99,
        0.98,
        snr_text,
        transform=bottom_panel.transAxes,
        ha="right",
        va="top",
        fontsize=5,
        family="monospace",
        color="black",
        zorder=1,
    )


def _draw_sky_panel(fig, gs, merged_orders, fluxCalibrated, row=3):
    """*add the sky-flux panel to the merged-spectrum QC plot*

    **Key Arguments:**

    - ``fig`` -- the QC figure
    - ``gs`` -- the figure's grid spec
    - ``merged_orders`` -- the merged spectrum
    - ``fluxCalibrated`` -- whether the spectrum is flux calibrated
    - ``row`` -- the row of ``gs`` to draw in. Default 3

    **Return:**

    - ``sky_panel`` -- the new sky panel
    """
    sky_panel = fig.add_subplot(gs[row, :])
    sky_panel.set_xlabel("wavelength (nm)", fontsize=10)

    sky_panel.set_ylabel("sky flux ($e^{-}$)", fontsize=10)

    sky_panel.set_yscale("log")

    if "SKY_COUNTS" in merged_orders.columns and merged_orders["SKY_COUNTS"].max() > 0:
        sky_panel.plot(
            merged_orders["WAVE"],
            merged_orders["SKY_COUNTS"],
            linewidth=0.3,
            color="#859900" if not fluxCalibrated else "#2aa198",
            zorder=1,
        )

        sky_panel.set_ylim(10, merged_orders["SKY_COUNTS"].max() * 1.1)

    _set_wavelength_xlim(sky_panel, merged_orders)
    return sky_panel


def mark_order_joins(joinWavelengths: "Iterable[float]", panels: "Sequence[Axes]") -> None:
    """*mark each order join on the merged-spectrum QC panels*

    **Key Arguments:**

    - ``joinWavelengths`` -- the wavelength of each order join in nm
    - ``panels`` -- the panels to mark

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import mark_order_joins
    mark_order_joins([550.0, 650.0], [top_panel])
    ```
    """
    for v in joinWavelengths:
        for panel in panels:
            panel.axvline(v, color="black", linestyle="--", linewidth=0.5, alpha=0.5)
            panel.text(
                v + 5,
                0.9 * panel.get_ylim()[1],
                "ORDER JOIN",
                rotation=90,
                verticalalignment="top",
                fontsize=6,
                color="black",
                alpha=0.5,
            )


def mark_skylines(
    skylinesDF: "pd.DataFrame", panels: "Sequence[Axes]", otherStyle: "skyline_style | None" = None
) -> tuple[bool, bool]:
    """*mark the sky lines as faint vertical lines on the merged-spectrum QC panels*

    The lines carry no label: the figure legend names them with proxy handles.

    **Key Arguments:**

    - ``skylinesDF`` -- the sky-line table, with ``WAVELENGTH`` and ``ISOLATED`` columns
    - ``panels`` -- the panels to mark
    - ``otherStyle`` -- the style to draw the other (not isolated) skylines in. Default *None*, the faint style of the
      QC plot

    **Return:**

    - ``hasCalibrationSkylines`` -- was any calibration (isolated) skyline marked?
    - ``hasOtherSkylines`` -- was any other skyline marked?

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import mark_skylines
    hasCalibrationSkylines, hasOtherSkylines = mark_skylines(skylinesDF, [fluxPanel, snrPanel])
    ```
    """
    import pandas as pd

    from soxspipe.commonutils.merged_spectrum_qc_overlays import (
        CALIBRATION_SKYLINE_ALPHA,
        CALIBRATION_SKYLINE_COLOUR,
        OTHER_SKYLINE_COLOUR,
        SKYLINE_ALPHA,
        SKYLINE_LINEWIDTH,
    )

    # `== True` IS KEPT: A BARE TRUTH MASK WOULD TREAT A NON-BOOLEAN ISOLATED COLUMN DIFFERENTLY
    mask = skylinesDF["ISOLATED"] == True  # noqa: E712
    calibrationSkylines = pd.to_numeric(skylinesDF.loc[mask, "WAVELENGTH"], errors="coerce").dropna().to_numpy()
    otherSkylines = pd.to_numeric(skylinesDF.loc[~mask, "WAVELENGTH"], errors="coerce").dropna().to_numpy()

    for ww in calibrationSkylines:
        for panel in panels:
            panel.axvline(
                ww,
                color=CALIBRATION_SKYLINE_COLOUR,
                linestyle="-",
                linewidth=SKYLINE_LINEWIDTH,
                alpha=CALIBRATION_SKYLINE_ALPHA,
                zorder=0,
            )
    if otherStyle is None:
        otherColour, otherAlpha, otherLinewidth = OTHER_SKYLINE_COLOUR, SKYLINE_ALPHA, SKYLINE_LINEWIDTH
    else:
        otherColour, otherAlpha, otherLinewidth = otherStyle.colour, otherStyle.alpha, otherStyle.linewidth
    for ww in otherSkylines:
        for panel in panels:
            panel.axvline(ww, color=otherColour, linestyle="-", linewidth=otherLinewidth, alpha=otherAlpha, zorder=0)
    return len(calibrationSkylines) > 0, len(otherSkylines) > 0


def calculate_rolling_snr(dataframe, flux_column, window_size):
    """*calculate the rolling signal-to-noise ratio (SNR) for a given column in a pandas dataframe*

    The SNR is calculated as the ratio of the median signal to the noise, where the noise is estimated using a robust
    statistical method.

    **Key Arguments:**

    - ``dataframe`` -- the input pandas dataframe containing the data
    - ``flux_column`` -- the name of the column in the dataframe for which the rolling SNR will be calculated
    - ``window_size`` -- the size of the rolling window to use for the calculation

    **Return:**

    - ``dataframe`` -- the input dataframe with an additional column 'SNR' containing the calculated rolling SNR
      values

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import calculate_rolling_snr
    df_with_snr = calculate_rolling_snr(dataframe=df, flux_column='flux', window_size=5)
    ```
    """
    import numpy as np
    from numpy.lib.stride_tricks import sliding_window_view

    values = dataframe[flux_column].to_numpy(dtype=np.float64, copy=False)
    n = values.size
    snr_full = np.full(n, np.nan, dtype=np.float64)

    # NEED AT LEAST 5 POINTS FOR THE NOISE ESTIMATOR AND ENOUGH DATA FOR ONE WINDOW
    if window_size >= 5 and n >= window_size:
        windows = sliding_window_view(values, window_shape=window_size)

        # SIGNAL: ROLLING MEDIAN
        signal = np.median(windows, axis=1)

        # NOISE: ROBUST ESTIMATOR BASED ON 5-POINT SECOND-DIFFERENCE PATTERN
        diff = np.abs(2.0 * windows[:, 2:-2] - windows[:, :-4] - windows[:, 4:])
        noise = 0.6052697 * np.median(diff, axis=1)

        snr = np.divide(signal, noise, out=np.full_like(signal, np.nan), where=noise > 0)

        # MATCH `center=True` PLACEMENT
        left = (window_size - 1) // 2
        snr_full[left : left + snr.size] = snr

    dataframe["SNR"] = snr_full
    dataframe["SNR"] = dataframe["SNR"].replace([np.inf, -np.inf], np.nan).bfill().ffill()
    return dataframe


def extinction_correction_factor(wave, extinctionTablePath, airmass):
    """*calculate the atmospheric extinction correction factor at each wavelength*

    **Key Arguments:**

    - ``wave`` -- the wavelengths to calculate the factor at, in nm
    - ``extinctionTablePath`` -- path to the observatory extinction curve FITS table (wavelength in Angstrom)
    - ``airmass`` -- the airmass of the observation

    The curve is linearly interpolated between the table wavelengths. Outside the table the end values
    are held: the first value below the first wavelength, the last value above the last wavelength. A NaN
    wavelength gives NaN.

    **Return:**

    - ``extCorrectionFactor`` -- the multiplicative correction factor at each wavelength

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import extinction_correction_factor
    extCorrectionFactor = extinction_correction_factor(wave=wave, extinctionTablePath=extinctionTablePath, airmass=1.2)
    ```
    """
    import numpy as np
    from astropy.table import Table

    # READ THE EXTINCTION CURVE FOR THE OBSERVATORY
    # DATA IS ORGANIZED AS FOLLOWS:
    # FIRST COLUMN, WAVELENGTH (IN ANGSTROM), SECOND COLUMN MAG/AIRMASS
    extinctionData = Table.read(extinctionTablePath, format="fits")
    extinctionData = extinctionData.to_pandas()

    # CONVERT ANG TO NM
    tableWaveNm = np.asarray(extinctionData["WAVE"], dtype=float) / 10
    magPerAirmass = np.asarray(extinctionData["MAG_AIRMASS"], dtype=float)

    # PIECEWISE-LINEAR INTERPOLATION BETWEEN THE TABLE WAVELENGTHS (DY-1684). A STEP INTERPOLATOR
    # PUT A ~5% SAW-TOOTH INTO EVERY RESPONSE AND FLUX-CALIBRATED SPECTRUM. OUTSIDE THE TABLE HOLD
    # THE END VALUES: THE FIRST BELOW THE FIRST WAVELENGTH, THE LAST ABOVE THE LAST (900 NM, ~0.01
    # MAG/AIRMASS). RETURNING NAN ABOVE 900 NM BLANKED X-SHOOTER VIS ABOVE 900 NM (DY-1688)
    interpolatedMagPerAirmass = np.interp(
        np.asarray(wave, dtype=float),
        tableWaveNm,
        magPerAirmass,
        left=magPerAirmass[0],
        right=magPerAirmass[-1],
    )

    return 10 ** (0.4 * interpolatedMagPerAirmass * airmass)


def frame_to_32(frame):
    """*convert a given frame to 32-bit float format*

    **Key Arguments:**

    - ``frame`` -- the input frame

    **Return:**

    - ``frame`` -- the converted frame

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import frame_to_32
    frame = frame_to_32(frame)
    ```
    """
    import numpy as np

    try:
        if frame.data.dtype != np.float32:
            frame.data = frame.data.astype(np.float32, copy=False)
    except AttributeError as e:
        # NO SOXSPIPE LOGGER IS IN SCOPE IN THIS MODULE-LEVEL HELPER
        logging.getLogger(__name__).debug(f"frame_to_32: could not cast the frame data to float32, continuing: {e}")

    try:
        frame.uncertainty.array = frame.uncertainty.array.astype(np.float32, copy=False)
    except AttributeError as e:
        # NO SOXSPIPE LOGGER IS IN SCOPE IN THIS MODULE-LEVEL HELPER
        logging.getLogger(__name__).debug(
            f"frame_to_32: could not cast the frame uncertainty array to float32, continuing: {e}"
        )

    return frame


def order_join_key(redOrder: int, blueOrder: int) -> str:
    """*build the key of the join between two neighbouring orders*

    **Key Arguments:**

    - ``redOrder`` -- the order on the red side of the join
    - ``blueOrder`` -- the order on the blue side of the join

    **Return:**

    - ``key`` -- the join key, ``"<red order>-<blue order>"``, which ``parse_order_join_key`` reads back

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import order_join_key
    key = order_join_key(4, 1)
    ```
    """
    return f"{redOrder}-{blueOrder}"


def parse_order_join_key(key: str) -> tuple[int, int]:
    """*split an order-join key into the two orders it joins*

    **Key Arguments:**

    - ``key`` -- the join key, ``"<red order>-<blue order>"``, e.g. ``"11-12"`` or, for SOXS VIS, ``"4-1"``

    **Return:**

    - ``redOrder`` -- the order on the red side of the join
    - ``blueOrder`` -- the order on the blue side of the join

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import parse_order_join_key
    redOrder, blueOrder = parse_order_join_key("4-1")
    ```
    """
    parts = str(key).split("-")
    if len(parts) != 2 or not all(part.isascii() and part.isdigit() for part in parts):
        raise ValueError(f"The order join key {key!r} is not of the form '<red order>-<blue order>'.")
    return int(parts[0]), int(parts[1])


def order_join_qc_name(redOrder: int, blueOrder: int) -> str:
    """*build the QC name of the row that holds the wavelength of the join between two neighbouring orders*

    **Key Arguments:**

    - ``redOrder`` -- the order on the red side of the join
    - ``blueOrder`` -- the order on the blue side of the join

    **Return:**

    - ``name`` -- the QC name, ``"ORDER JOIN WAVE <red order>-<blue order>"``, which makes the header card
      ``ESO QC ORDER JOIN WAVE <red order>-<blue order>``

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import order_join_qc_name
    name = order_join_qc_name(4, 1)
    ```
    """
    return f"{ORDER_JOIN_QC_PREFIX} {order_join_key(redOrder, blueOrder)}"


def order_joins_from_header(header: "Mapping[str, object]") -> tuple[float, ...]:
    """*read the order-join wavelengths from the* ``ESO QC ORDER JOIN`` *cards of a spectrum header*

    **Key Arguments:**

    - ``header`` -- the header of a merged spectrum. An arm reduced before DY-2744 has no such cards

    **Return:**

    - ``joins`` -- the wavelength of each join in nm, from the blue end to the red end. A card whose value is not a
      finite number is left out. The tuple is empty when the header has no join card

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import order_joins_from_header
    joins = order_joins_from_header(header)
    ```
    """
    import math

    joins = [
        float(value)
        for key, value in header.items()
        if ORDER_JOIN_CARD_PATTERN.fullmatch(str(key))
        and isinstance(value, int | float)
        and not isinstance(value, bool)
        and math.isfinite(value)
    ]
    return tuple(sorted(joins))


def _order_join_qc_rows(
    orderJoins: "Mapping[str, object]", recipeName: str, dateObs: str, utcnow: str
) -> "pd.DataFrame":
    """*one QC row for each order join with a finite wavelength, holding it in nm, from the blue end to the red end*

    A FITS header cannot hold a wavelength that is not finite, so such a join, and one that is not a number, has no row.
    """
    import math

    import pandas as pd

    joins = []
    for key, value in orderJoins.items():
        try:
            wavelength = float(value)
        except (TypeError, ValueError):
            continue
        if math.isfinite(wavelength):
            joins.append((wavelength, key))
    rows = []
    for wavelength, key in sorted(joins):
        redOrder, blueOrder = parse_order_join_key(key)
        rows.append(
            {
                "soxspipe_recipe": recipeName,
                "qc_name": order_join_qc_name(redOrder, blueOrder),
                "qc_value": round(wavelength, ORDER_JOIN_DECIMALS),
                "qc_comment": ORDER_JOIN_QC_COMMENT,
                "qc_unit": "nm",
                "obs_date_utc": dateObs,
                "reduction_date_utc": utcnow,
                "to_header": True,
            }
        )
    return pd.DataFrame(rows)


def add_snr_efficiency_qcs(log, spectrumDF, qcTable, orderJoins, recipeName, dateObs, arm):
    """*add quality checks to the qc table*

    **Key Arguments:**

    - ``log`` -- logger
    - ``spectrumDF`` -- the dataframe containing the extracted spectrum with a column named 'SNR' or 'EFFICIENCY'
      to calculate the checks from.
    - ``qcTable`` -- the qc table to which the SNR checks will be added
    - ``orderJoins`` -- a dictionary of order-join wavelengths, keyed ``"<red order>-<blue order>"`` (if any).
      *None* means no order joins were supplied, as when an extraction finds no object trace; the checks are then
      skipped with a warning
    - ``recipeName`` -- name of the recipe to add to the QC entries
    - ``dateObs`` -- the observation date to add to the QC entries (in ISO format, e.g., "2024-06-01T00:00:00")
    - ``arm`` -- the spectrograph arm, which decides whether SOXS VIS band letters are added to the comments

    **Return:**

    - ``qcTable`` -- the updated qc table with SNR checks added. The all-order medians are named ``SNR MEDIAN``
      and ``EFF MEDIAN``. Each order gets its own ``SNR MEDIAN O<N>`` and ``EFF MEDIAN O<N>`` row, where ``N`` is
      the order number (for SOXS VIS, 1=r, 2=u, 3=g and 4=i), so the header keeps one card per order. Each order join
      gets an ``ORDER JOIN WAVE <red>-<blue>`` row with the join wavelength in nm (``order_joins_from_header`` reads it
      back from the header). The table is returned unchanged when ``orderJoins`` is *None*.

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import add_snr_efficiency_qcs
    qcTable = add_snr_efficiency_qcs(log, spectrumDF, qcTable, orderJoins, recipeName, dateObs, arm)
    ```
    """
    import numpy as np
    import pandas as pd

    # NONE (NOT AN EMPTY DICTIONARY) MEANS NO ORDER JOINS WERE SUPPLIED, AS WHEN AN EXTRACTION FINDS NO OBJECT TRACE
    if orderJoins is None:
        log.warning("The SNR and efficiency QCs were skipped: no order joins were supplied (no object trace found).")
        return qcTable

    spectrumDF = spectrumDF.copy(deep=False)
    spectrumDF["ORDER"] = np.nan
    try:
        spectrumDF["WAVE"] = spectrumDF["WAVE"].values.value
    except AttributeError as e:
        log.debug(f"add_snr_efficiency_qcs: `spectrumDF['WAVE'] = spectrumDF['WAVE'].value...` failed, continuing: {e}")

    ## REVERSE DICTIONARY KEYS SO FIRST KEY IS LAST
    orderJoins = dict(reversed(list(orderJoins.items())))

    for i, (key, wl) in enumerate(orderJoins.items()):
        redOrder, blueOrder = parse_order_join_key(key)
        if i == 0:
            spectrumDF.loc[(spectrumDF["WAVE"] <= wl), "ORDER"] = blueOrder
        spectrumDF.loc[
            spectrumDF["WAVE"] >= wl,
            "ORDER",
        ] = redOrder

    utcnow = utcnow_string()

    # CALCULATE THE MEDIAN EFFICIENCY ACROSS ALL ORDERS
    if "EFFICIENCY" in spectrumDF.columns:
        medianEfficiency = spectrumDF["EFFICIENCY"].median()
        qcTable = concat_tables(
            [
                qcTable,
                pd.DataFrame(
                    [
                        {
                            "soxspipe_recipe": recipeName,
                            "qc_name": "EFF MEDIAN",
                            "qc_value": float(f"{medianEfficiency:0.4f}"),
                            "qc_comment": "Median efficiency across all orders",
                            "qc_unit": None,
                            "obs_date_utc": dateObs,
                            "reduction_date_utc": utcnow,
                            "to_header": True,
                        }
                    ]
                ),
            ],
            ignore_index=True,
        )
        # CALCULATE THE MEDIAN EFFICIENCY IN EACH ORDER
        orderEfficiency = spectrumDF.groupby("ORDER")["EFFICIENCY"].median().reset_index()
        orderEfficiency.columns = ["ORDER", "MEDIAN_EFFICIENCY"]

        for _, row in orderEfficiency.iterrows():
            qcTable = concat_tables(
                [
                    qcTable,
                    pd.DataFrame(
                        [
                            {
                                "soxspipe_recipe": recipeName,
                                "qc_name": f"EFF MEDIAN O{int(row['ORDER'])}",
                                "qc_value": float(f"{row['MEDIAN_EFFICIENCY']:0.4f}"),
                                "qc_comment": f"Median efficiency in order {order_label(row['ORDER'], arm)}",
                                "qc_order": int(row["ORDER"]),
                                "qc_unit": None,
                                "obs_date_utc": dateObs,
                                "reduction_date_utc": utcnow,
                                "to_header": True,
                            }
                        ]
                    ),
                ],
                ignore_index=True,
            )

    if "SNR" in spectrumDF.columns:
        medianSNR = spectrumDF["SNR"].median()
        qcTable = concat_tables(
            [
                qcTable,
                pd.DataFrame(
                    [
                        {
                            "soxspipe_recipe": recipeName,
                            "qc_name": "SNR MEDIAN",
                            "qc_value": float(f"{medianSNR:0.3f}"),
                            "qc_comment": "Median SNR across all orders",
                            "qc_unit": None,
                            "obs_date_utc": dateObs,
                            "reduction_date_utc": utcnow,
                            "to_header": True,
                        }
                    ]
                ),
            ],
            ignore_index=True,
        )
        orderSNR = spectrumDF.groupby("ORDER")["SNR"].median().reset_index()
        orderSNR.columns = ["ORDER", "MEDIAN_SNR"]

        for _, row in orderSNR.iterrows():
            qcTable = concat_tables(
                [
                    qcTable,
                    pd.DataFrame(
                        [
                            {
                                "soxspipe_recipe": recipeName,
                                "qc_name": f"SNR MEDIAN O{int(row['ORDER'])}",
                                "qc_value": float(f"{row['MEDIAN_SNR']:0.3f}"),
                                "qc_comment": f"Median SNR in order {order_label(row['ORDER'], arm)}",
                                "qc_order": int(row["ORDER"]),
                                "qc_unit": None,
                                "obs_date_utc": dateObs,
                                "reduction_date_utc": utcnow,
                                "to_header": True,
                            }
                        ]
                    ),
                ],
                ignore_index=True,
            )

    joinRows = _order_join_qc_rows(orderJoins, recipeName, dateObs, utcnow)
    if not joinRows.empty:
        # THE JOINS GO IN THE HEADER SO THE JOIN RECIPE CAN MARK THEM ON THE PHASE 3 PREVIEW (DY-2744)
        qcTable = concat_tables([qcTable, joinRows], ignore_index=True)

    return qcTable


################# SHARED QC / PRODUCT / PLOT HELPERS ####################
# THESE HELPERS FACTOR OUT THE ROW-BUILDING BOILERPLATE CURRENTLY DUPLICATED
# AT DOZENS OF CALL SITES ACROSS THE RECIPES. THEY ADD CODE ONLY -- NO
# EXISTING CALL SITE IS CONVERTED TO USE THEM HERE.


def utcnow_string(microseconds=False):
    """*return the current UTC timestamp formatted the way the codebase's
    40 existing ``datetime.utcnow().strftime(...)`` call sites already do*

    The rendered string is byte-identical to those call sites because the
    format string contains no `%z`/`%Z` offset marker -- swapping the naive
    ``datetime.utcnow()`` for the timezone-aware ``datetime.now(UTC)`` (this
    module already imports ``UTC`` at the top) changes nothing about the
    rendered text, only about whether the underlying `datetime` object
    carries timezone info.

    **Key Arguments:**

    - ``microseconds`` -- also render the `%f` fractional-second component. Default *False*

    **Return:**

    - ``timestamp`` -- the formatted UTC timestamp string

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import utcnow_string
    utcnow = utcnow_string()
    ```
    """
    timestampFormat = "%Y-%m-%dT%H:%M:%S"
    if microseconds:
        timestampFormat += ".%f"
    return datetime.now(UTC).strftime(timestampFormat)


class _omitted:
    def __repr__(self):
        return "<omitted>"


# SENTINEL USED TO DISTINGUISH "CALLER DID NOT PASS THIS KEYWORD" FROM
# "CALLER PASSED None" -- None IS A REAL VALUE IN THESE QC/PRODUCT COLUMNS
# (E.G. `soxs_mflat.py:1225` BUILDS A QC ROW WITH NO `to_header` KEY AT ALL;
# A HELPER THAT DEFAULTED `toHeader=True` WOULD FLIP THAT ROW FROM NaN TO
# True, WHICH IS A REAL BEHAVIOUR CHANGE), SO "NOT PASSED" AND "PASSED AS
# None" MUST STAY DISTINGUISHABLE.
#
# THE HELPERS BELOW TEST FOR IT BY IDENTITY (`value is not OMITTED`), NOT BY
# `isinstance(value, _omitted)`: THIS ONE OBJECT IS THE SENTINEL, AND A SECOND
# `_omitted()` ARRIVING FROM ANYWHERE -- A deepcopy, A pickle ROUND TRIP, A
# FUTURE REFACTOR -- MUST NOT READ AS "OMITTED".
OMITTED = _omitted()


def _is_all_na_column(table, column):
    """*whether a column of a table holds no value at all*"""
    return bool(table[column].isna().all())


def _align_all_na_columns(tables):
    """*give every all-NA column the dtype the other tables hold in that column*

    pandas 2 leaves an all-NA column out when it picks the result dtype, and pandas 3 will not. Casting the column
    first gives the result the same dtype on both versions and raises no warning. The dtype comes from every table
    that holds values in the column, so the order of the tables does not matter: float if any of them is float, else
    object if any is object. If all of them are NumPy int or bool columns, which cannot hold a missing value, they and
    the all-NA column become object, as pandas 2 returns for that mix. The helper is written for float, object, int
    and bool columns. A nullable ``Float64`` donor counts as float; other nullable, string, datetime and categorical
    columns are not handled and become object.

    **Key Arguments:**

    - ``tables`` -- the non-empty tables about to be concatenated

    **Return:**

    - ``aligned`` -- new tables, with the all-NA columns cast
    """
    import pandas as pd

    aligned = [table.copy() for table in tables]
    columns = list(dict.fromkeys(column for table in tables for column in table.columns))
    for column in columns:
        holders = [table for table in aligned if column in table.columns]
        donors = [table for table in holders if not _is_all_na_column(table, column)]
        naTables = [table for table in holders if _is_all_na_column(table, column)]
        if not donors or not naTables:
            continue
        donorDtypes = [table[column].dtype for table in donors]
        floatDtypes = [dtype for dtype in donorDtypes if pd.api.types.is_float_dtype(dtype)]
        if floatDtypes:
            targetDtype = floatDtypes[0]
        elif any(pd.api.types.is_object_dtype(dtype) for dtype in donorDtypes):
            targetDtype = object
        else:
            targetDtype = object
            for table in donors:
                table[column] = table[column].astype(object)
        for table in naTables:
            table[column] = table[column].astype(targetDtype)
    return aligned


def _keep_qc_counts_as_integers(tables: list["pd.DataFrame"]) -> list["pd.DataFrame"]:
    """*give a ``qc_value`` column of mixed integer and float tables the ``object`` dtype, so a count stays an integer*

    ``pd.concat`` turns an integer column and a float column into one float column, and a count such as a bad-pixel
    number would then show as ``1234.0``. An ``object`` column keeps each value as the type it was recorded with. A
    table whose ``qc_value`` column is all float, or all integer, is left alone.

    **Key Arguments:**

    - ``tables`` -- the non-empty tables about to be concatenated

    **Return:**

    - ``tables`` -- new tables with the ``qc_value`` columns cast, or the same tables when there is nothing to cast
    """
    import pandas as pd

    qcTables = [table for table in tables if QC_VALUE_COLUMN in table.columns]
    dtypes = [table[QC_VALUE_COLUMN].dtype for table in qcTables]
    hasInteger = any(pd.api.types.is_integer_dtype(dtype) for dtype in dtypes)
    hasFloat = any(pd.api.types.is_float_dtype(dtype) for dtype in dtypes)
    if not (hasInteger and hasFloat):
        return tables
    castTables = []
    for table in tables:
        if QC_VALUE_COLUMN in table.columns:
            table = table.assign(**{QC_VALUE_COLUMN: table[QC_VALUE_COLUMN].astype(object)})
        castTables.append(table)
    return castTables


def concat_tables(tables, **concatKwargs):
    """*concatenate tables without the pandas FutureWarning for empty and all-NA entries*

    ``pd.concat`` warns when an empty or all-NA entry would change the result dtype under pandas 3. The result of
    this function has the dtypes pandas 2 gave, which the QC and product tables depend on. The empty tables are left
    out of the concatenation. Their columns are kept, in their order, and an empty ``object`` column keeps a
    non-float result column as ``object``.

    **Key Arguments:**

    - ``tables`` -- the list of tables to concatenate, in order
    - ``concatKwargs`` -- keyword arguments for ``pd.concat``, such as ``ignore_index``

    **Return:**

    - ``combined`` -- the concatenated table

    **Raises:**

    - ``ValueError`` -- a table has duplicate column labels

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import concat_tables
    self.qc = concat_tables([self.qc, qcTable])
    ```
    """
    import numpy as np
    import pandas as pd

    duplicates = [column for table in tables for column in table.columns[table.columns.duplicated()].unique()]
    if duplicates:
        raise ValueError(f"cannot concatenate tables with duplicate column labels: {list(dict.fromkeys(duplicates))}")

    nonEmpty = [table for table in tables if not table.empty]
    if not nonEmpty:
        return pd.concat(tables, **concatKwargs)

    columns = list(dict.fromkeys(column for table in tables for column in table.columns))
    combined = pd.concat(_align_all_na_columns(_keep_qc_counts_as_integers(nonEmpty)), **concatKwargs)
    for table in tables:
        if not table.empty:
            continue
        for column in table.columns:
            if column not in combined.columns:
                combined[column] = pd.Series(np.nan, index=combined.index, dtype=table[column].dtype)
            elif pd.api.types.is_object_dtype(table[column]) and not pd.api.types.is_float_dtype(combined[column]):
                combined[column] = combined[column].astype(object)
    return combined[columns]


def append_qc(
    qcTable,
    recipeName,
    qcName,
    qcValue,
    qcComment,
    obsDateUtc,
    reductionDateUtc,
    qcUnit=OMITTED,
    toHeader=OMITTED,
    qcOrder=OMITTED,
):
    """*append a single QC row to a QC table without mutating the input table*

    ``reductionDateUtc`` is a required argument and this helper never mints
    its own timestamp: call sites deliberately share one timestamp across
    several rows (e.g. `soxs_mbias.py:329` covers two QC rows,
    `soxs_stare.py:510` covers three product rows), and a per-call
    timestamp would split those apart.

    The optional keyword arguments (``qcUnit``, ``toHeader``, ``qcOrder``)
    only appear in the built row when the caller actually passes them --
    passing ``None`` explicitly still adds the column (with a `None`/NaN
    value); not passing it at all omits the column entirely.

    **Key Arguments:**

    - ``qcTable`` -- the QC table to append to (not mutated)
    - ``recipeName`` -- the recipe name to record against the QC row
    - ``qcName`` -- the QC metric name
    - ``qcValue`` -- the QC metric value
    - ``qcComment`` -- the QC metric comment
    - ``obsDateUtc`` -- the observation date (UTC) to record against the QC row
    - ``reductionDateUtc`` -- the reduction date (UTC) to record against the QC row. Shared
      across several rows by the caller, never generated here
    - ``qcUnit`` -- the QC metric unit. Omit to leave the column absent for this row
    - ``toHeader`` -- whether the QC metric should be written to the FITS header. Omit to
      leave the column absent for this row
    - ``qcOrder`` -- the echelle order the QC metric applies to. Omit to leave the column absent for this row

    **Return:**

    - ``qcTable`` -- a new QC table with the row appended

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import append_qc
    self.qc = append_qc(
        self.qc,
        recipeName=self.recipeName,
        qcName="RON",
        qcValue=1.2,
        qcComment="[e-] RON in single BIAS",
        obsDateUtc=self.dateObs,
        reductionDateUtc=utcnow,
        qcUnit="electron",
        toHeader=True,
    )
    ```
    """
    import pandas as pd

    row = {
        "soxspipe_recipe": recipeName,
        "qc_name": qcName,
        "qc_value": qcValue,
    }
    if qcUnit is not OMITTED:
        row["qc_unit"] = qcUnit
    if qcOrder is not OMITTED:
        row["qc_order"] = qcOrder
    row["qc_comment"] = qcComment
    row["obs_date_utc"] = obsDateUtc
    row["reduction_date_utc"] = reductionDateUtc
    if toHeader is not OMITTED:
        row["to_header"] = toHeader

    return concat_tables([qcTable, pd.DataFrame([row])], ignore_index=True)


def append_product(
    productsTable,
    recipeName,
    productLabel,
    fileName,
    filePath,
    productDesc,
    obsDateUtc,
    reductionDateUtc,
    fileType=OMITTED,
    label=OMITTED,
):
    """*append a single product row to a products table without mutating the input table*

    ``recipeName`` is required and deliberately NOT read from `self`: eight
    rows across the codebase hardcode the literal `"soxs-stare"` regardless
    of the running recipe (`soxs_stare.py:516`, `:547`, `:579`,
    `subtract_sky.py:307`, `:339`, `horne_extraction.py:444`, `:532`,
    `:1366`), and `base_recipe.py` rewrites `self.recipeName` to a `-std`
    variant for standard-star input.

    As with `append_qc`, ``reductionDateUtc`` is required and never minted
    here, and the optional keyword arguments (``fileType``, ``label``) only
    appear in the built row when the caller actually passes them.

    **Key Arguments:**

    - ``productsTable`` -- the products table to append to (not mutated)
    - ``recipeName`` -- the recipe name to record against the product row
    - ``productLabel`` -- the product label
    - ``fileName`` -- the product file name
    - ``filePath`` -- the product file path
    - ``productDesc`` -- the product description
    - ``obsDateUtc`` -- the observation date (UTC) to record against the product row
    - ``reductionDateUtc`` -- the reduction date (UTC) to record against the product row. Shared
      across several rows by the caller, never generated here
    - ``fileType`` -- the product file type. Omit to leave the column absent for this row
    - ``label`` -- the product label category (e.g. `PROD`). Omit to leave the column absent for this row

    **Return:**

    - ``productsTable`` -- a new products table with the row appended

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import append_product
    self.products = append_product(
        self.products,
        recipeName=self.recipeName,
        productLabel="MBIAS",
        fileName=filename,
        filePath=productPath,
        productDesc=f"{self.arm} Master bias frame",
        obsDateUtc=self.dateObs,
        reductionDateUtc=utcnow,
        fileType="FITS",
        label="PROD",
    )
    ```
    """
    import pandas as pd

    row = {
        "soxspipe_recipe": recipeName,
        "product_label": productLabel,
        "file_name": fileName,
    }
    if fileType is not OMITTED:
        row["file_type"] = fileType
    row["obs_date_utc"] = obsDateUtc
    row["reduction_date_utc"] = reductionDateUtc
    row["product_desc"] = productDesc
    row["file_path"] = filePath
    if label is not OMITTED:
        row["label"] = label

    return pd.concat([productsTable, pd.DataFrame([row])], ignore_index=True)


def _anchored(message: str) -> str:
    """*the regular expression that matches the whole of ``message`` and nothing else*

    **Key Arguments:**

    - ``message`` -- the literal warning text

    **Return:**

    - ``pattern`` -- the escaped text, anchored at both ends
    """
    return "^" + re.escape(message) + r"\Z"


def ignore_expected_library_warnings() -> None:
    """*hide the library warnings that are expected and change nothing in the products*

    Two warnings have too many call sites to wrap: astropy's ``VerifyWarning`` for a header card whose comment is
    cut to fit, and ``sigma_clip``'s note that NaN pixels, which are masked pixels by design, were clipped. Each
    filter matches the full message, the category and the astropy module that raises it, so any other warning of the
    same class, and the same message from another module, still reaches the log.

    This changes the process-wide warning filters. The filters are appended after the ones that are already set, so
    ``-W error`` and a user's own filters keep precedence. A filter that is already installed is not added again, so
    calling this for every recipe leaves the filter list as it is.

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import ignore_expected_library_warnings
    ignore_expected_library_warnings()
    ```
    """
    import warnings

    from astropy.io.fits.verify import VerifyWarning
    from astropy.utils.exceptions import AstropyUserWarning

    expected = (
        (CARD_TOO_LONG_MESSAGE, VerifyWarning, CARD_TOO_LONG_MODULE),
        (SIGMA_CLIP_INVALID_MESSAGE, AstropyUserWarning, SIGMA_CLIP_INVALID_MODULE),
    )
    for message, category, module in expected:
        messagePattern = _anchored(message)
        modulePattern = re.escape(module) + r"\Z"
        # THE ENTRY `warnings.filterwarnings` WOULD STORE (THE CPYTHON 3.12 TUPLE SHAPE). ADDING AN IDENTICAL ONE STILL
        # INVALIDATES EVERY WARNING REGISTRY, SO IT IS SKIPPED
        entry = ("ignore", re.compile(messagePattern, re.IGNORECASE), category, re.compile(modulePattern), 0)
        if entry in warnings.filters:
            continue
        warnings.filterwarnings("ignore", message=messagePattern, category=category, module=modulePattern, append=True)


@contextmanager
def quiet_least_squares_fit() -> Iterator[None]:
    """*hide the warnings of a least-squares fit that is allowed to fail, inside a ``with`` block*

    A fit that does not converge is routine here: the callers test the fitted values and drop a bad fit. The block
    hides astropy's "The fit may be unsuccessful" warning (a prefix match, because its tail varies) and the two numpy
    ``RuntimeWarning`` messages that SciPy's ``leastsq`` raises in ``scipy.optimize._minpack_py`` while it inverts a
    singular Jacobian for a covariance that no caller reads, plus the overflow that ``astropy.modeling.fitting`` raises
    when it scales that covariance by the residual sum. Any other warning, including a numpy warning from the model
    itself, still shows. The filters apply inside the block only, and the previous filters return on exit.
    Put the block around a loop of fits, not around each fit: entering it invalidates the warning registries. Not
    thread-safe: do not enter it from worker threads.

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import quiet_least_squares_fit
    with quiet_least_squares_fit():
        g = fit_g(g_init, x, y)
    ```
    """
    import warnings

    from astropy.utils.exceptions import AstropyUserWarning

    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=re.escape(FIT_UNSUCCESSFUL_PREFIX), category=AstropyUserWarning)
        for message in MINPACK_COVARIANCE_MESSAGES:
            warnings.filterwarnings(
                "ignore",
                message=_anchored(message),
                category=RuntimeWarning,
                module=re.escape(MINPACK_MODULE) + r"\Z",
            )
        ignore_astropy_covariance_scaling_overflow()
        yield


def least_squares_fit_converged(fitter: object) -> bool:
    """*report whether the last fit of an astropy least-squares fitter converged*

    Astropy's ``LevMarLSQFitter`` stores SciPy's ``leastsq`` exit code as ``fit_info['ierr']``. Codes 1 to 4 mean a
    solution was found; any other code, or a missing code, means the fit did not converge (for example, the
    evaluation limit was hit). Call this right after the fit, because the next fit overwrites ``fit_info``.

    **Key Arguments:**

    - ``fitter`` -- the fitter that ran the fit

    **Return:**

    - ``converged`` -- True when the fit converged

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import least_squares_fit_converged
    g = fit_g(g_init, x, y)
    if not least_squares_fit_converged(fit_g):
        ...
    ```
    """
    fitInfo = getattr(fitter, "fit_info", None) or {}
    return fitInfo.get("ierr") in LEAST_SQUARES_CONVERGED_CODES


class least_squares_fit_tally:
    """*count the least-squares fits a loop ran, and those it rejected because they did not converge*

    Make one tally per loop, call ``record`` right after each fit that returned, and log ``summary`` once after the
    loop. A fit that raised never reaches ``record``, so it is not counted.

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import least_squares_fit_tally
    tally = least_squares_fit_tally()
    for x, y in data:
        g = fit_g(g_init, x, y)
        if not tally.record(fit_g):
            continue
    log.debug(tally.summary("my_loop"))
    ```
    """

    def __init__(self) -> None:
        self.fits = 0
        self.nonConverged = 0

    def record(self, fitter: object) -> bool:
        """*count one fit that ran and return True when it converged*

        **Key Arguments:**

        - ``fitter`` -- the fitter that ran the fit

        **Return:**

        - ``converged`` -- True when the fit converged; a False fit is counted as rejected
        """
        self.fits += 1
        converged = least_squares_fit_converged(fitter)
        if not converged:
            self.nonConverged += 1
        return converged

    def summary(self, site: str) -> str:
        """*return the one-line debug summary of the tally for the loop named ``site``*"""
        return f"{site}: {self.nonConverged} of {self.fits} Gaussian fits did not converge and were rejected"


def ignore_astropy_covariance_scaling_overflow() -> None:
    """*add a filter for the overflow astropy's non-linear fitters raise while they scale a covariance no caller reads*

    The filter matches the full message, ``RuntimeWarning`` and the ``astropy.modeling.fitting`` module only, so an
    overflow anywhere else still shows. Call it inside a ``warnings.catch_warnings()`` block: it changes the current
    filters and does not restore them.

    **Usage:**

    ```python
    import warnings
    from soxspipe.commonutils.toolkit import ignore_astropy_covariance_scaling_overflow
    with warnings.catch_warnings():
        ignore_astropy_covariance_scaling_overflow()
        model = fitter(model, x, y)
    ```
    """
    import warnings

    warnings.filterwarnings(
        "ignore",
        message=_anchored(ASTROPY_COVARIANCE_SCALING_MESSAGE),
        category=RuntimeWarning,
        module=re.escape(ASTROPY_FITTING_MODULE) + r"\Z",
    )


@contextmanager
def quiet_constrained_layout() -> Iterator[None]:
    """*hide matplotlib's collapsed-axes layout notice, inside a ``with`` block*

    Matplotlib keeps the unconstrained layout and still writes the figure, so the notice changes nothing in the
    product. It repeats for every QC figure that has a collapsed panel. The filter matches the full message of
    matplotlib 3.9 and applies inside the block only. Not thread-safe: do not enter it from worker threads.

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import quiet_constrained_layout
    with quiet_constrained_layout():
        fig.draw_without_rendering()
    ```
    """
    import warnings

    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=_anchored(CONSTRAINED_LAYOUT_MESSAGE), category=UserWarning)
        yield


def save_qc_plot(
    filePath: str, dpi: int | None = 120, bboxInches: str | None = "tight", figure: "Figure | None" = None
) -> str:
    """*save a matplotlib figure as a QC PDF plot, and show it when `--showplots` is in use*

    Every recorded QC plot is saved through this function, so it is the one place that decides whether a QC plot
    is shown (DY-1343). The PDF is the same whether or not the plot is shown. When `--noplots` or the `qc-plots`
    setting turned QC plots off, nothing is saved or shown (DY-1327).

    ``bboxInches=None`` means OMIT the `bbox_inches` keyword from the
    `plt.savefig` call entirely, not pass `bbox_inches=None` -- that is what
    reproduces the existing `subtract_sky.py` and `create_dispersion_map.py`
    call sites exactly, where `bbox_inches` is never passed at all.

    **Key Arguments:**

    - ``filePath`` -- the path to save the plot to
    - ``dpi`` -- the plot resolution in dots per inch, or `None` to omit the keyword. Default *120*
    - ``bboxInches`` -- the `bbox_inches` value to forward to `plt.savefig`, or `None` to omit
      the keyword entirely. Default *"tight"*
    - ``figure`` -- the figure to save. Default: the current figure, saved with `plt.savefig`.

    **Return:**

    - ``filePath`` -- the path the plot was saved to (returned also when QC plots are off and no file is written)

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import save_qc_plot
    save_qc_plot(filePath)
    ```
    """
    import matplotlib.pyplot as plt

    from soxspipe.commonutils.qc_plot_display import show_qc_plot
    from soxspipe.commonutils.qc_plot_switch import are_qc_plots_on

    if not are_qc_plots_on():
        return filePath
    kwargs = {"format": "pdf"}
    if dpi is not None:
        kwargs["dpi"] = dpi
    if bboxInches is not None:
        kwargs["bbox_inches"] = bboxInches
    with quiet_constrained_layout():
        if figure is None:
            plt.savefig(filePath, **kwargs)
        else:
            figure.savefig(filePath, **kwargs)
    show_qc_plot(figure if figure is not None else plt.gcf())
    return filePath


def get_skylines_dataframe(log, settings, arm, minBrightnessVIS=5, minBrightnessNIR=100):
    """*load the static skyline table for an arm and keep only the strong skylines, for QC plotting*

    **Key Arguments:**

    - ``log`` -- logger
    - ``settings`` -- the soxspipe settings dictionary
    - ``arm`` -- the spectrograph arm
    - ``minBrightnessVIS`` -- in the VIS arm, keep only skylines with flux above this. Default *5*
    - ``minBrightnessNIR`` -- in every other arm, keep only skylines with flux above this. Default *100*

    **Return:**

    - ``skylinesDF`` -- the strong skylines as a dataframe

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import get_skylines_dataframe
    skylinesDF = get_skylines_dataframe(log, settings, arm)
    ```
    """
    from astropy.table import Table

    from soxspipe.commonutils import detector_lookup
    from soxspipe.commonutils.toolkit import get_calibrations_path

    dp = detector_lookup(log=log, settings=settings).get(arm)
    calibrationRootPath = get_calibrations_path(log=log, settings=settings)
    skylines = calibrationRootPath + "/" + dp["skylines"]

    dat = Table.read(skylines, format="fits")
    skylinesDF = dat.to_pandas()
    # THE X-SHOOTER TABLE NAMES THE FLAG `isolated`
    if "isolated" in skylinesDF.columns:
        if "ISOLATED" in skylinesDF.columns:
            raise ValueError(f"the sky-line table `{skylines}` has both an `isolated` and an `ISOLATED` column")
        skylinesDF = skylinesDF.rename(columns={"isolated": "ISOLATED"})
    skylinesDF["WAVELENGTH"] = skylinesDF["WAVELENGTH"].astype(float)
    skylinesDF["FLUX"] = skylinesDF["FLUX"].astype(float)
    if "ISOLATED" in skylinesDF.columns:
        skylinesDF["ISOLATED"] = skylinesDF["ISOLATED"].astype(bool)

    mask = skylinesDF["FLUX"] > minBrightnessVIS if arm == "VIS" else skylinesDF["FLUX"] > minBrightnessNIR

    return skylinesDF.loc[mask]


def skyline_blend_widths(inst: str, arm: str) -> tuple[float, float]:
    """*the merge gap and the isolation radius (nm) of the sky-line blend rule for an instrument arm*

    The SOXS widths are scaled by the ratio of the SOXS to the instrument's resolving power in that arm, so the SOXS
    arms get them unchanged.

    **Key Arguments:**

    - ``inst`` -- the instrument identifier, ``soxs`` or ``xsh``
    - ``arm`` -- ``VIS`` or ``NIR``. Case is ignored

    **Return:**

    - ``mergeNm`` -- the largest gap (nm) between two lines of one blend
    - ``isolationNm`` -- the neighbour search distance (nm)

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import merge_blended_skylines, skyline_blend_widths
    mergeNm, isolationNm = skyline_blend_widths("xsh", "VIS")
    calibrationLinesDF = merge_blended_skylines(skylinesDF, mergeNm=mergeNm, isolationNm=isolationNm)
    ```
    """
    arm = arm.upper()
    scale = SKYLINE_RESOLVING_POWER[SOXS_INSTRUMENT][arm] / SKYLINE_RESOLVING_POWER[inst][arm]
    return SKYLINE_MERGE_GAP_NM * scale, SKYLINE_ISOLATION_NM * scale


def merge_blended_skylines(
    skylinesDF,
    mergeNm=SKYLINE_MERGE_GAP_NM,
    isolationNm=SKYLINE_ISOLATION_NM,
    neighbourFluxRatio=SKYLINE_NEIGHBOUR_FLUX_RATIO,
    minFlux=SKYLINE_MIN_LINE_FLUX,
    minGroupFlux=SKYLINE_MIN_GROUP_FLUX,
):
    """*merge unresolved sky-line blends into flux-weighted centroids and keep the isolated, bright ones*

    The catalogue lists OH lambda-doublets (for example 785.326 and 785.352 nm) as separate lines. Each component
    matches one observed centre and is biased by 0.3-0.5 px, so the components are merged first. Rows with a
    non-numeric, missing or non-finite wavelength or flux are dropped. Lines above ``minFlux`` are sorted by
    wavelength and chained into a group while each gap is below ``mergeNm``. A group sits at the flux-weighted mean
    wavelength and carries the summed flux. It is kept when its flux is above ``minGroupFlux``
    and no other group with more than ``neighbourFluxRatio`` of its flux lies within ``isolationNm``.

    **Key Arguments:**

    - ``skylinesDF`` -- the sky-line table, with ``WAVELENGTH`` and ``FLUX`` columns. It must hold the faint lines too
    - ``mergeNm`` -- the largest gap (nm) between two lines of one blend. Default *SKYLINE_MERGE_GAP_NM*
    - ``isolationNm`` -- the neighbour search distance (nm). Default *SKYLINE_ISOLATION_NM*
    - ``neighbourFluxRatio`` -- the neighbour to line flux ratio that rejects a line. Default
      *SKYLINE_NEIGHBOUR_FLUX_RATIO*
    - ``minFlux`` -- the faintest line that takes part. Default *SKYLINE_MIN_LINE_FLUX*
    - ``minGroupFlux`` -- a merged line must be brighter than this. Default *SKYLINE_MIN_GROUP_FLUX*

    **Return:**

    - ``mergedDF`` -- a new dataframe with ``WAVELENGTH`` and ``FLUX`` columns, one row per kept merged line

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import merge_blended_skylines
    calibrationLinesDF = merge_blended_skylines(skylinesDF)
    ```
    """
    import pandas as pd

    groups = _skyline_blend_groups(skylinesDF, mergeNm, isolationNm, neighbourFluxRatio, minFlux, minGroupFlux)
    if groups is None:
        return pd.DataFrame({"WAVELENGTH": [], "FLUX": []})
    isKept = groups.isKept
    return pd.DataFrame({"WAVELENGTH": groups.centre[isKept], "FLUX": groups.flux[isKept]})


def flag_isolated_skylines(
    skylinesDF,
    mergeNm=SKYLINE_MERGE_GAP_NM,
    isolationNm=SKYLINE_ISOLATION_NM,
    neighbourFluxRatio=SKYLINE_NEIGHBOUR_FLUX_RATIO,
    minFlux=SKYLINE_MIN_LINE_FLUX,
    minGroupFlux=SKYLINE_MIN_GROUP_FLUX,
):
    """*flag each catalogue row that belongs to a blend group ``merge_blended_skylines`` keeps*

    The rule is the one of ``merge_blended_skylines``: every row of a kept group is flagged, and every other row is not.
    A row that does not take part (missing, non-numeric or non-finite values, or flux not above ``minFlux``) is not
    flagged. The rows keep their input order, so the result can fill an ``ISOLATED`` column of the same table (DY-2725).

    **Key Arguments:**

    - ``skylinesDF`` -- the sky-line table, with ``WAVELENGTH`` and ``FLUX`` columns, in any row order
    - ``mergeNm`` -- the largest gap (nm) between two lines of one blend. Default *SKYLINE_MERGE_GAP_NM*
    - ``isolationNm`` -- the neighbour search distance (nm). Default *SKYLINE_ISOLATION_NM*
    - ``neighbourFluxRatio`` -- the neighbour to line flux ratio that rejects a line. Default
      *SKYLINE_NEIGHBOUR_FLUX_RATIO*
    - ``minFlux`` -- the faintest line that takes part. Default *SKYLINE_MIN_LINE_FLUX*
    - ``minGroupFlux`` -- a merged line must be brighter than this. Default *SKYLINE_MIN_GROUP_FLUX*

    **Return:**

    - ``isIsolated`` -- a boolean numpy array, one value per row of ``skylinesDF``

    **Usage:**

    ```python
    from soxspipe.commonutils.toolkit import flag_isolated_skylines
    isIsolated = flag_isolated_skylines(skylinesDF, mergeNm=0.05, isolationNm=0.19)
    ```
    """
    import numpy as np

    isIsolated = np.zeros(len(skylinesDF), dtype=bool)
    groups = _skyline_blend_groups(skylinesDF, mergeNm, isolationNm, neighbourFluxRatio, minFlux, minGroupFlux)
    if groups is None:
        return isIsolated
    isIsolated[groups.rowPositions] = groups.isKept[groups.groupIds]
    return isIsolated


class SkylineBlendGroups(NamedTuple):
    """*the blend groups of the usable catalogue lines (``_skyline_blend_groups``)*"""

    # PER USABLE LINE, IN WAVELENGTH ORDER: ITS POSITIONAL ROW INDEX IN THE INPUT TABLE AND ITS GROUP ID
    rowPositions: "np.ndarray"
    groupIds: "np.ndarray"
    # PER GROUP: THE FLUX-WEIGHTED CENTRE, THE SUMMED FLUX AND WHETHER IT IS ISOLATED AND BRIGHT ENOUGH
    centre: "np.ndarray"
    flux: "np.ndarray"
    isKept: "np.ndarray"


def _skyline_blend_groups(skylinesDF, mergeNm, isolationNm, neighbourFluxRatio, minFlux, minGroupFlux):
    """*group the usable catalogue lines into blends and decide which blends are isolated and bright*

    **Key Arguments:**

    - ``skylinesDF`` -- the sky-line table, with ``WAVELENGTH`` and ``FLUX`` columns
    - ``mergeNm`` -- the largest gap (nm) between two lines of one blend
    - ``isolationNm`` -- the neighbour search distance (nm)
    - ``neighbourFluxRatio`` -- the neighbour to line flux ratio that rejects a line
    - ``minFlux`` -- the faintest line that takes part
    - ``minGroupFlux`` -- a merged line must be brighter than this

    **Return:**

    - ``groups`` -- *None* when no line is usable, else a ``SkylineBlendGroups``
    """
    import numpy as np
    import pandas as pd

    table = skylinesDF[["WAVELENGTH", "FLUX"]].apply(pd.to_numeric, errors="coerce").reset_index(drop=True)
    isUsable = np.isfinite(table["WAVELENGTH"]) & np.isfinite(table["FLUX"]) & (table["FLUX"] > minFlux)
    lines = table.loc[isUsable].sort_values("WAVELENGTH")
    if lines.empty:
        return None

    wavelengths = lines["WAVELENGTH"].to_numpy(dtype=float)
    fluxes = lines["FLUX"].to_numpy(dtype=float)
    groupIds = np.concatenate([[0], np.cumsum(np.diff(wavelengths) >= mergeNm)])
    groupFlux = np.bincount(groupIds, weights=fluxes)
    groupCentre = np.bincount(groupIds, weights=fluxes * wavelengths) / groupFlux

    separation = np.abs(groupCentre[:, None] - groupCentre[None, :])
    isNeighbour = (separation < isolationNm) & ~np.eye(len(groupCentre), dtype=bool)
    isRejecting = isNeighbour & (groupFlux[None, :] > neighbourFluxRatio * groupFlux[:, None])
    isKept = (groupFlux > minGroupFlux) & ~isRejecting.any(axis=1)

    return SkylineBlendGroups(lines.index.to_numpy(), groupIds, groupCentre, groupFlux, isKept)
