#!/usr/bin/env python
"""
*Subtract the sky background using the Kelson Method*

Author
: David Young

Date Created
: April 14, 2022
"""

from __future__ import annotations

import contextlib
import math
import numbers
import os
from collections.abc import Mapping
from datetime import datetime
from types import MappingProxyType
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils import detector_lookup, keyword_lookup
from soxspipe.commonutils.figure_guard import closes_its_figures
from soxspipe.commonutils.filenamer import filenamer
from soxspipe.commonutils.instrument_identifier import SOXS_INSTRUMENT
from soxspipe.commonutils.terminal_lines import erase_previous_line
from soxspipe.commonutils.toolkit import quicklook_image, read_spectral_format, twoD_disp_map_image_to_dataframe
from soxspipe.commonutils.wavelength_keywords import slit_width_arcsec

if TYPE_CHECKING:
    import numpy as np
    import pandas as pd
    from astropy.nddata import CCDData

os.environ["TERM"] = "vt100"

# FITPACK RETURNS ier >= 10 (10, 30, 50 ...) WHEN THE FIT FAILED OR THE KNOT VECTOR IS INVALID
POOR_FITPACK_IER = 10

# THE VALUE OF THE flagged_sky_line COLUMN FOR A PIXEL NO SKY LINE OR PEAK FLAG HAS REACHED. THE COLUMN HOLDS ONLY
# STRINGS: THIS, "line", "peak", "rise", "fall" AND "node" (DY-2280)
SKY_LINE_NOT_FLAGGED = "none"

# THE SIGMA LIMIT AND THE MAXIMUM NUMBER OF CLIP-AND-REFIT PASSES OF THE ORDER-END ANCHOR LINE FITS (DY-593)
ANCHOR_CLIP_SIGMA = 3
ANCHOR_CLIP_MAX_PASSES = 5
# A CLIP PASS THAT WOULD LEAVE FEWER SAMPLES THAN THIS, OR FEWER THAN TWO DISTINCT WAVELENGTHS, IS NOT APPLIED
ANCHOR_MIN_FIT_SAMPLES = 3
# THE FIT WEIGHT OF THE FIRST AND LAST SAMPLES, WHICH CARRY THE ORDER-END ANCHOR VALUES
ANCHOR_WEIGHT = 1e5

# THE MAXIMUM NUMBER OF CLIP-AND-REFIT PASSES OF THE SKY B-SPLINE AGAINST ITS RESIDUALS (DY-1281)
BSPLINE_CLIP_MAX_PASSES = 5
# THE NUMBER OF WAVELENGTH-SORTED PIXELS OVER WHICH THE LOCAL MEDIAN RESIDUAL IS TAKEN BEFORE CLIPPING (DY-1281)
RESIDUAL_MEDIAN_WINDOW = 25
# CONVERTS A MEDIAN ABSOLUTE DEVIATION TO A GAUSSIAN STANDARD DEVIATION
MAD_TO_SIGMA = 1.4826

# A RUN OF POSITIVE SLIT-POSITION BINS IS AN OBJECT ONLY WITH MORE THAN OBJECT_MIN_RUN_BINS BINS
# AND A COUNT ABOVE OBJECT_PEAK_COUNT (DY-596)
OBJECT_MIN_RUN_BINS = 4
OBJECT_PEAK_COUNT = 0.05
# THE SLIT-POSITION BIN WIDTH (ARCSEC) OF THE OBJECT SEARCH. BIN EDGES ARE WHOLE MULTIPLES OF IT FROM SLIT POSITION 0,
# SO THE FLAGGED SLIT EXTENT CANNOT MOVE THEM (DY-1982)
OBJECT_BIN_WIDTH = 0.1
# THE NUMBER OF BINS AT EACH END OF THE FLAGGED SLIT EXTENT THAT THE OBJECT SEARCH SKIPS. 6 x 0.1" IS THE OLD 5 BINS OF
# AN 11"/99 WIDTH (0.55") ROUNDED UP (DY-1982)
OBJECT_EDGE_MARGIN_BINS = 6

# A VIS ORDER WITH A MEAN PERCENTILE-SMOOTHED FLUX ABOVE THIS (E-) IS TOO BRIGHT TO FIT A SKY MODEL TO (DY-1285)
BRIGHT_ORDER_SKY_LIMIT = 2500
# EACH VIS OBJECT-CLIPPING RETRY LOWERS THE SIGMA LIMIT BY RETRY_SIGMA_STEP, BUT NEVER BELOW MIN_CLIP_SIGMA (DY-1285)
RETRY_SIGMA_STEP = 0.1
MIN_CLIP_SIGMA = 1.5
# ROUND EACH RETRY SIGMA SO REPEATED 0.1 STEPS DO NOT DRIFT PAST THE FLOOR
RETRY_SIGMA_DECIMALS = 6
# A RETRY RUNS ONLY WHEN THE CLIP REMOVED FEWER PIXELS THAN THIS FRACTION OF WHAT GAUSSIAN SKY NOISE ALONE LOSES AT THE
# SAME SIGMA LIMIT AND PERCENTILE. AT OR ABOVE IT THE CLIP ALREADY REMOVES NOISE, AND A LOWER LIMIT WOULD ONLY CUT THE
# UPPER TAIL OF THE SKY AND LOWER THE SKY MODEL (DY-2081)
RETRY_NOISE_SHARE_FRACTION = 0.5

# A PIXEL WHOSE MASTER FLAT IS BELOW THIS FRACTION OF THE 95TH PERCENTILE OF ITS ORDER'S FLAT IS OUT OF BAND (DY-1517)
LOW_FLAT_FRACTION = 0.02
# THE PERCENTILE OF AN ORDER'S FLAT THAT LOW_FLAT_FRACTION IS TAKEN OF
LOW_FLAT_REFERENCE_PERCENTILE = 95

# THE OBJECT-WING CORRECTION SETTINGS USED WHEN A WORKSPACE'S SETTINGS PREDATE THEM (DY-1279)
DEFAULT_OBJECT_WING_CORRECTION = True
DEFAULT_OBJECT_WING_MIN_LEAK_SIGMA = 0.03
# THE SMALLEST SKY LEVEL (E-) THE OBJECT-WING LOG LINE REPORTS THE LEAK AS A SHARE OF
MIN_LOGGED_SKY_LEVEL = 1e-9

# THE SKY-SUBTRACTION SETTINGS OF THE HOST-LINE MASK (DY-2242). A WORKSPACE KEEPS ITS OWN COPY OF THE YAML, SO A MISSING
# KEY TAKES THE DEFAULT IN host_line_mask AND DEFAULT_HOST_LINE_MASK
HOST_LINE_MASK_KEY = "host-line-mask"
HOST_LINE_SIGMA_KEY = "host-line-sigma"
HOST_LINE_CONTRAST_KEY = "host-line-min-slit-contrast"
HOST_LINE_PADDING_KEY = "host-line-padding-pixels"
DEFAULT_HOST_LINE_MASK = True
# THE QC THAT COUNTS THE HOST-LINE WINDOWS LEFT OUT OF THE SKY FIT
HOST_LINE_QC_NAME = "SKY HOST LINES MASKED"
HOST_REDSHIFT_QC_NAME = "SKY HOST REDSHIFT"
HOST_INFERRED_QC_NAME = "SKY HOST LINES INFERRED"

# THE ARMS THAT RESTORE SKYLINE CORES OUTSIDE THE OBJECT WHEN A WORKSPACE'S SETTINGS PREDATE THE
# restore_skyline_cores_outside_object KEY (DY-1972). THE DEFAULT LIVES HERE BECAUSE A WORKSPACE KEEPS ITS OWN COPY
# OF THE YAML
RESTORE_SKYLINE_CORES_ARMS = frozenset({"NIR"})
# THE SOXS ARMS THAT ALSO RESTORE THEM BY DEFAULT, BUT ONLY FOR A SLIT OF AT MOST RESTORE_SKYLINE_CORES_MAX_SLIT_ARCSEC.
# IN A NARROW VIS SLIT THE PRE-FIT CLIP PEELS THE [O I] LINE FLANKS, SO THE SKY SITS LOW THERE (DY-2445); IN A 5 ARCSEC
# SLIT THE RESTORE OVER-SUBTRACTS THE LINES INSTEAD (DY-2445 PHASE 2, DY-2478). DY-2582 SETS THIS DEFAULT
RESTORE_SKYLINE_CORES_NARROW_SLIT_SOXS_ARMS = frozenset({"VIS"})
RESTORE_SKYLINE_CORES_MAX_SLIT_ARCSEC = 1.5
RESTORE_SETTING_KEY = "restore_skyline_cores_outside_object"
# THE SKYLINE RULE OF THE RESTORE (DY-1972): A PIXEL IS ON A SKYLINE WHEN THE LOCAL SKY LEVEL IS WELL ABOVE ITS
# CONTINUUM
# THE NUMBER OF WAVELENGTH-SORTED SAMPLES OF THE CENTRED ROLLING MEDIAN THAT GIVES THE LOCAL SKY LEVEL
SKYLINE_LOCAL_WINDOW = 25
# THE FEWEST FINITE SAMPLES THAT WINDOW NEEDS TO GIVE A MEDIAN
SKYLINE_LOCAL_MIN_SAMPLES = 5
# THE NUMBER OF SAMPLES OF THE CENTRED ROLLING QUANTILE OF THE LOCAL SKY LEVEL THAT GIVES ITS SLOW CONTINUUM
SKYLINE_CONTINUUM_WINDOW = 1001
# THE FEWEST FINITE SAMPLES THAT WINDOW NEEDS TO GIVE A QUANTILE
SKYLINE_CONTINUUM_MIN_SAMPLES = 50
# THE QUANTILE OF THE LOCAL SKY LEVEL TAKEN AS THE CONTINUUM, LOW SO THAT LINES DO NOT LIFT IT
SKYLINE_CONTINUUM_QUANTILE = 0.2
# THE LOCAL SKY LEVEL ABOVE THE CONTINUUM, IN MEDIAN PIXEL ERRORS, FROM WHICH A SAMPLE IS ON A LINE
SKYLINE_SIGMA = 3.0
# THE NUMBER OF SAMPLES EITHER SIDE OF A LINE SAMPLE THAT THE LINE MASK IS GROWN BY, TO TAKE IN THE LINE WINGS
SKYLINE_DILATE_SAMPLES = 50

# THE SKY-SUBTRACTION SETTING THAT TAKES THE ALONG-SLIT ILLUMINATION OF THE SKY FROM THE MASTER FLAT (DY-2147). A
# MISSING KEY MEANS FALSE, SO A WORKSPACE WHOSE SETTINGS PREDATE IT IS UNCHANGED
FLAT_SLIT_GRADIENT_KEY = "flat-slit-gradient"

# THE ARMS THAT INFLATE THE SKY-SUBTRACTED ERRORS BY THE SKY-RESIDUAL SCATTER WHEN A WORKSPACE'S SETTINGS PREDATE THE
# sky_error_inflation KEY (DY-1973). THE DEFAULT LIVES HERE BECAUSE A WORKSPACE KEEPS ITS OWN COPY OF THE YAML. THE
# SOXS-ONLY ARMS ARE ON FOR SOXS ALONE: SOXS VIS IS ON AS A STOPGAP FOR THE LOW VIS ERRS PLANE (DY-2436), WHICH IS
# MEASURED ON SOXS ONLY, SO X-SHOOTER VIS STAYS OFF. REVISIT IT WHEN THE DY-2437 PRESCAN READ-NOISE FIX LANDS
ERROR_INFLATION_ARMS = frozenset({"NIR"})
ERROR_INFLATION_SOXS_ONLY_ARMS = frozenset({"VIS"})
ERROR_INFLATION_KEY = "sky_error_inflation"
# THE SAMPLES OF THE ROLLING WINDOW (SORTED BY WAVELENGTH) THAT MEASURES THE SCATTER OF THE SKY-FIT RESIDUALS (DY-1973).
# A NIR ORDER HAS ABOUT 35 SLIT PIXELS PER COLUMN, SO 100 SAMPLES SPAN ABOUT 3 COLUMNS, THE WIDTH OF A SKYLINE. A WIDER
# WINDOW IS DOMINATED BY THE QUIET PIXELS AROUND A LINE, AND THE MAD IGNORES THE LINE
ERROR_INFLATION_WINDOW = 100
# THE WINDOW IS EVALUATED EVERY ERROR_INFLATION_WINDOW // ERROR_INFLATION_STEPS SAMPLES, AND THE SCATTER BETWEEN THOSE
# CENTRES IS INTERPOLATED
ERROR_INFLATION_STEPS = 4
# THE FEWEST FINITE RESIDUALS THAT GIVE A SCATTER; WITH FEWER THE ERRORS ARE NOT INFLATED
ERROR_INFLATION_MIN_SAMPLES = 30

# NOISE-GATED KNOT SPLIT (DY-2505). A KNOT INTERVAL IS CUT INTO STRUCTURE_SUB_BINS EQUAL-COUNT SUB-BINS; IT IS SPLIT
# WHEN THE CHI-SQUARED OF THEIR MEAN RESIDUALS IS ABOVE WHAT PURE NOISE GIVES WITH STRUCTURE_FALSE_SPLIT_PROBABILITY
STRUCTURE_SUB_BINS = 4
STRUCTURE_FALSE_SPLIT_PROBABILITY = 1e-3
# THE SPLIT STARTS ONCE THE SKYLINE KNOT RULE HAS HAD THE STARTER ITERATIONS TO PLACE ITS KNOTS
STRUCTURE_START_ITERATION = 5
# AN INTERVAL NARROWER THAN THIS MANY DISPERSION-AXIS PIXELS IS NEVER SPLIT, WHICH CAPS THE KNOTS OF AN ORDER
STRUCTURE_MIN_INTERVAL_DISPERSION_PIXELS = 6
# AN INTERVAL IS SPLIT ONLY WHEN EACH HALF CAN STILL HOLD min_points_per_knot SAMPLES
STRUCTURE_MIN_HALVES_PER_INTERVAL = 2
# A RESIDUAL BEYOND THIS MANY TIMES THE NOISE SCALE (A COSMIC RAY OR A HOT PIXEL) IS LEFT TO THE RESIDUAL CLIP
STRUCTURE_OUTLIER_SIGMA = 5


def _structure_chi2_limit():
    """*the chi-squared above which a knot interval's sub-bin mean residuals are not pure noise*"""
    from scipy.stats import chi2

    return float(chi2.isf(STRUCTURE_FALSE_SPLIT_PROBABILITY, STRUCTURE_SUB_BINS))


def _structure_split_knots(wavelength, z, knots, minPointsPerInterval, noiseScale):
    """*the new knots that split each knot interval whose residuals show structure the spline does not follow (DY-2505)*

    Each interval between knots (and the two end intervals outside them) is cut into ``STRUCTURE_SUB_BINS`` sub-bins
    of equal pixel count. With ``z`` in units of the noise model, the mean of ``n`` pure-noise residuals has a
    variance of ``noiseScale**2 / n``, so ``sum(n_m * mean_m**2) / noiseScale**2`` follows a chi-squared distribution
    with ``STRUCTURE_SUB_BINS`` degrees of freedom. An interval is split when it is above ``_structure_chi2_limit()``.
    The test is against the noise, so a misfit that covers the whole order still splits every interval it is in.

    A misfit too weak to fail any one interval can still fail the order as a whole. The intervals that pass on their
    own are pooled: when their summed chi-squared is above what pure noise gives with
    ``STRUCTURE_FALSE_SPLIT_PROBABILITY``, each of them above its noise expectation (``STRUCTURE_SUB_BINS``) is split
    too. The intervals that already fail are left out of the pool, so a few strong misfits, such as unresolved
    skylines, do not split the intervals that hold only noise.

    **Key Arguments:**

    - ``wavelength`` -- 1D array of the wavelengths of the fitted pixels, in any order
    - ``z`` -- 1D array of their residuals (data minus spline) in units of the noise model. Non-finite values, and
      values beyond ``STRUCTURE_OUTLIER_SIGMA * noiseScale``, are left out
    - ``knots`` -- the current interior knots, sorted
    - ``minPointsPerInterval`` -- an interval with fewer finite residuals is never split
    - ``noiseScale`` -- the measured scatter of ``z``; a noise model that underestimates the noise raises the gate

    **Return:**

    - ``newKnots`` -- sorted array of the median wavelength of each interval to split
    """
    import numpy as np
    from scipy.stats import chi2

    wavelength = np.asarray(wavelength, dtype=float)
    z = np.asarray(z, dtype=float)
    isFinite = np.isfinite(wavelength) & np.isfinite(z)
    isFinite[isFinite] = np.abs(z[isFinite]) <= STRUCTURE_OUTLIER_SIGMA * noiseScale
    byWavelength = np.argsort(wavelength[isFinite], kind="stable")
    wavelength = wavelength[isFinite][byWavelength]
    z = z[isFinite][byWavelength]

    bounds = np.searchsorted(wavelength, np.asarray(knots, dtype=float), side="left")
    starts = np.concatenate(([0], bounds)).astype(int)
    ends = np.concatenate((bounds, [wavelength.size])).astype(int)
    medians = []
    intervalChi2 = []
    for start, end in zip(starts, ends, strict=True):
        if end - start < max(minPointsPerInterval, STRUCTURE_SUB_BINS):
            continue
        parts = np.array_split(z[start:end], STRUCTURE_SUB_BINS)
        intervalChi2.append(sum(part.sum() ** 2 / part.size for part in parts) / noiseScale**2)
        medians.append(np.median(wavelength[start:end]))
    intervalChi2 = np.array(intervalChi2)
    medians = np.array(medians)

    isSplit = intervalChi2 > _structure_chi2_limit()
    isPooled = ~isSplit
    pooledLimit = chi2.isf(STRUCTURE_FALSE_SPLIT_PROBABILITY, STRUCTURE_SUB_BINS * max(int(isPooled.sum()), 1))
    if isPooled.any() and intervalChi2[isPooled].sum() > pooledLimit:
        isSplit |= isPooled & (intervalChi2 > STRUCTURE_SUB_BINS)
    return np.sort(medians[isSplit]).astype(float)


def _is_number(value):
    """*True for a real number that is not a boolean, Python or NumPy*"""
    import numpy as np

    return isinstance(value, numbers.Real) and not isinstance(value, bool | np.bool_)


def _gaussian_clip_share(sigmaLimit, quantile):
    """*the share of Gaussian noise that the rolling-percentile clip removes*

    **Key Arguments:**

    - ``sigmaLimit`` -- the sigma limit of the clip, in standard deviations above the smoothed percentile
    - ``quantile`` -- the percentile (0 to 1) the rolling window smooths the flux to

    **Return:**

    - ``share`` -- the fraction of pure Gaussian noise above the percentile plus the sigma limit
    """
    from statistics import NormalDist

    normal = NormalDist()
    return 1.0 - normal.cdf(normal.inv_cdf(quantile) + sigmaLimit)


def _sliding_mean(values, window):
    """*running mean of a 1D array, padded at each end so there is one value per input element*

    **Key Arguments:**

    - ``values`` -- 1D array of values
    - ``window`` -- the window size; an even size is widened by one so the window is centred

    **Return:**

    - ``means`` -- array the same length as ``values``. The first and last ``window // 2`` elements repeat the first
      and last full-window means. An array shorter than the window is averaged with the largest odd window it holds.
    """
    import numpy as np

    values = np.asarray(values, dtype=float)
    if values.size == 0:
        return values.copy()

    if window % 2 == 0:
        window += 1
    if values.size < window:
        window = values.size if values.size % 2 else values.size - 1

    means = np.mean(np.lib.stride_tricks.sliding_window_view(values, (window,)), axis=1)
    halfWindow = window // 2
    return np.concatenate((np.full(halfWindow, means[0]), means, np.full(halfWindow, means[-1])))


def _local_residual_and_scatter(residual, isUsed):
    """*the rolling median of the sky-fit residual and its robust scatter, over the used pixels in row order*

    A misfit shared by neighbouring wavelengths (an unresolved skyline) is for the knots to fix, not the clip, so the
    residual clip measures each residual from this local median (DY-1281).

    **Key Arguments:**

    - ``residual`` -- the residual of every pixel of the order, sorted by wavelength
    - ``isUsed`` -- boolean array, True for the pixels the window runs over

    **Return:**

    - ``localResidual`` -- the median of the ``RESIDUAL_MEDIAN_WINDOW`` used residuals around each used pixel; NaN
      at the other pixels
    - ``localScatter`` -- the MAD of those residuals about it, scaled to a gaussian sigma; NaN at the other pixels
    """
    import numpy as np
    import pandas as pd

    usedResidual = pd.Series(residual[isUsed])
    localMedian = usedResidual.rolling(RESIDUAL_MEDIAN_WINDOW, center=True, min_periods=1).median()
    localMad = (usedResidual - localMedian).abs().rolling(RESIDUAL_MEDIAN_WINDOW, center=True, min_periods=1).median()
    localResidual = np.full(residual.shape, np.nan)
    localResidual[isUsed] = localMedian.to_numpy()
    localScatter = np.full(residual.shape, np.nan)
    localScatter[isUsed] = MAD_TO_SIGMA * localMad.to_numpy()
    return localResidual, localScatter


def _sky_residual_scatter_factor(wavelength, residual):
    """*the local scatter of the sky-fit residuals along wavelength, as a factor of at least 1 for each pixel*

    The scatter is ``1.4826 * MAD`` of the residuals in a rolling window of ``ERROR_INFLATION_WINDOW`` samples sorted
    by wavelength. The MAD is robust, so a few outliers do not set it, but a skyline wider than half the window does.

    **Key Arguments:**

    - ``wavelength`` -- 1D array of the wavelength of every pixel of an order
    - ``residual`` -- 1D array, the same length, of the sky-fit residual of each pixel in units of its stated error.
      NaN or infinite for a pixel that must not set the scatter (clipped, or with no error)

    **Return:**

    - ``factor`` -- array the same length as ``wavelength``, never below 1
        - it is 1 everywhere when fewer than ``ERROR_INFLATION_MIN_SAMPLES`` residuals are finite
        - an order shorter than the window is measured as one window
        - a pixel with a non-finite wavelength gets 1
    """
    import numpy as np
    from numpy.lib.stride_tricks import sliding_window_view

    wavelength = np.asarray(wavelength, dtype=float)
    residual = np.asarray(residual, dtype=float)
    factor = np.ones(wavelength.size)
    isMeasured = np.isfinite(wavelength) & np.isfinite(residual)
    if np.count_nonzero(isMeasured) < ERROR_INFLATION_MIN_SAMPLES:
        return factor

    byWavelength = np.argsort(wavelength[isMeasured], kind="stable")
    sortedWavelength = wavelength[isMeasured][byWavelength]
    sortedResidual = residual[isMeasured][byWavelength]
    window = min(ERROR_INFLATION_WINDOW, sortedResidual.size)
    starts = np.arange(0, sortedResidual.size - window + 1, max(window // ERROR_INFLATION_STEPS, 1))
    starts = np.unique(np.append(starts, sortedResidual.size - window))
    windows = sliding_window_view(sortedResidual, window)[starts]
    medians = np.median(windows, axis=1, keepdims=True)
    scatter = np.maximum(1.0, MAD_TO_SIGMA * np.median(np.abs(windows - medians), axis=1))

    isFiniteWavelength = np.isfinite(wavelength)
    factor[isFiniteWavelength] = np.interp(
        wavelength[isFiniteWavelength], sortedWavelength[starts + window // 2], scatter
    )
    return factor


def _evaluate_sky_spline(wavelength, tck, derivative=False):
    """*evaluate the sky spline, holding it flat past the range it was fitted over*

    ``splev`` extrapolates the last cubic piece by default, which can run to huge values at an order end where the
    clipped pixels reach past the last fitted sample (DY-1972).

    **Key Arguments:**

    - ``wavelength`` -- the wavelengths to evaluate at
    - ``tck`` -- the fitted spline components. t for knots, c for coefficients, k for order
    - ``derivative`` -- return the first derivative instead of the value. Default *False*

    **Return:**

    - ``values`` -- the model, equal to its boundary value beyond the fitted range
        - the derivative is zero beyond the fitted range, matching the held value (``splev`` with ``ext=3`` would
          return the extrapolated slope there)
    """
    import scipy.interpolate as ip

    if derivative:
        return ip.splev(wavelength, tck, der=1, ext=1)
    return ip.splev(wavelength, tck, ext=3)


def _skyline_pixel_mask(wavelength, flux, error):
    """*mark the samples of an order that lie on a skyline*

    A sample is on a skyline when the rolling median of the flux, taken in wavelength order, is more than
    ``SKYLINE_SIGMA`` median errors above the slow continuum of that median. The marked samples are then grown by
    ``SKYLINE_DILATE_SAMPLES`` each way along the wavelength order, to take in the line wings (DY-1972).

    **Key Arguments:**

    - ``wavelength`` -- the wavelength of each sample
    - ``flux`` -- the flux of each sample
    - ``error`` -- the flux error of each sample

    **Return:**

    - ``isOnLine`` -- a boolean array in the row order of the inputs
        - a sample whose flux or error is not finite is never marked, even inside a line, and the threshold uses the
          finite errors only; an order with no finite error has no lines
        - an order shorter than the dilation kernel gets a mask of its own length
    """
    import numpy as np
    import pandas as pd

    flux = np.asarray(flux, dtype=float)
    isOnLine = np.zeros(len(flux), dtype=bool)
    noise = np.asarray(error, dtype=float)
    isFinite = np.isfinite(flux) & np.isfinite(noise)
    if not np.isfinite(noise).any():
        return isOnLine

    wavelengthOrder = np.argsort(np.asarray(wavelength, dtype=float), kind="stable")
    localMedian = (
        pd.Series(flux[wavelengthOrder])
        .rolling(SKYLINE_LOCAL_WINDOW, center=True, min_periods=SKYLINE_LOCAL_MIN_SAMPLES)
        .median()
    )
    continuum = localMedian.rolling(
        SKYLINE_CONTINUUM_WINDOW, center=True, min_periods=SKYLINE_CONTINUUM_MIN_SAMPLES
    ).quantile(SKYLINE_CONTINUUM_QUANTILE)
    excess = (localMedian - continuum).to_numpy()
    isLineSample = (excess > SKYLINE_SIGMA * np.median(noise[np.isfinite(noise)])).astype(float)
    # THE FULL CONVOLUTION SLICED TO THE ORDER LENGTH, BECAUSE mode="same" RETURNS max(kernel, order) VALUES
    kernel = np.ones(2 * SKYLINE_DILATE_SAMPLES + 1)
    fullDilation = np.convolve(isLineSample, kernel, mode="full")
    dilated = fullDilation[SKYLINE_DILATE_SAMPLES : SKYLINE_DILATE_SAMPLES + len(flux)] > 0
    isOnLine[wavelengthOrder] = dilated
    return isOnLine & isFinite


def _object_wing_log_line(order, estimate):
    """*the log line that reports an order's object-wing correction (DY-1279)*

    **Key Arguments:**

    - ``order`` -- the order number
    - ``estimate`` -- the ``object_wing_estimate`` the correction used. A count of its wavelength chunks that took the
      whole-order profile is added when it is not 0, and a thermal order says it used the single profile (DY-2079).
      The line gives the sky-to-core ratio S/G, scales the removed share of the object flux by the wing weight, and
      says when the order is only partly corrected inside the sky-to-core taper (DY-2453)

    **Return:**

    - ``line`` -- the message, framed by newlines because the fit's progress line erases the line above it
    """
    from soxspipe.commonutils.object_wing_model import (
        SINGLE_PROFILE_MIN_WAVELENGTH_NM,
        SKY_TO_CORE_TAPER_END,
        SKY_TO_CORE_TAPER_START,
    )

    skyText = ""
    # A SKY AT OR BELOW ZERO HAS NO SHARE TO REPORT (DY-1975)
    if estimate.skyLevel > MIN_LOGGED_SKY_LEVEL:
        skyText = f" ({estimate.biasLevel / estimate.skyLevel * 100:0.0f}% OF THE SKY)"
    loss = estimate.slitLossFraction * estimate.wingWeight
    lossText = f"ABOUT {loss * 100:0.2f}%" if math.isfinite(loss) else "AN UNKNOWN SHARE"
    nFallback = sum(chunk.isFallback for chunk in estimate.chunks)
    chunkText = (
        f" ({nFallback} OF {len(estimate.chunks)} WAVELENGTH CHUNKS USE THE WHOLE-ORDER PROFILE)" if nFallback else ""
    )
    if estimate.isThermalSingleProfile:
        chunkText = (
            f" (THERMAL ORDER ABOVE {SINGLE_PROFILE_MIN_WAVELENGTH_NM:g} nm, SO IT USED THE SINGLE WHOLE-ORDER PROFILE)"
        )
    ratio = estimate.skyToCoreRatio
    ratioText = f"S/G {ratio:0.3g}" if math.isfinite(ratio) else "S/G UNMEASURED"
    if estimate.wingWeight < 1:
        ratioText = (
            f"PARTIAL CORRECTION: {ratioText} IS INSIDE THE TAPER {SKY_TO_CORE_TAPER_START:g} TO "
            f"{SKY_TO_CORE_TAPER_END:g}, SO THE WING MODEL HAS WEIGHT {estimate.wingWeight:0.3f}"
        )
    return (
        f"\n\tORDER {order}: OBJECT-WING CORRECTION - THE FIRST SKY MODEL CARRIED {estimate.biasLevel:0.1f} e- OF "
        f"OBJECT LIGHT{skyText}, REMOVING {lossText} OF THE OBJECT FLUX ({ratioText}){chunkText}\n"
    )


class subtract_sky:
    """
    *Subtract the sky background from a science image using the Kelson Method*

    A model of the sky-background is created using a method similar to that described in Kelson, D. (2003), *Optimal Techniques in Two-dimensional Spectroscopy: Background Subtraction for the 21st Century* (http://dx.doi.org/10.1086/375502). This model-background is then subtracted from the original science image to leave only non-sky flux.

    **Key Arguments:**

    - ``log`` -- logger
    - ``settings`` -- the soxspipe settings dictionary
    - ``recipeSettings`` -- the recipe specific settings
    - ``objectFrame`` -- the image frame in need of sky subtraction
    - ``twoDMap`` -- 2D dispersion map image path
    - ``qcTable`` -- the data frame to collect measured QC metrics
    - ``productsTable`` -- the data frame to collect output products
    - ``dispMap`` -- path to dispersion map. Default *False*
    - ``sofName`` -- name of the originating SOF file. Default *False*
    - ``recipeName`` -- name of the recipe as it appears in the settings dictionary. Default *soxs-stare*
    - ``startNightDate`` -- YYYY-MM-DD date of the observation night. Default ""
    - ``debug`` -- whether to show debug plots. Default *False*
    - ``debugInfo`` -- info to add to debug plots. Default *False*
    - ``excludeMask`` -- boolean image, the shape of ``objectFrame``, True for a pixel to leave out of the sky model.
      An excluded pixel comes out with its sky model and sky-subtracted data set to 0 and flagged in the mask.
      Default *None*, which excludes nothing
    - ``masterFlat`` -- the master flat the object frame was divided by, a CCDData object with the shape of
      ``objectFrame``.
      The sky fit then weights each pixel by its flat-fielded noise and leaves out the pixels where the flat is low
      (not finite, not positive, or below ``LOW_FLAT_FRACTION`` of the 95th percentile of the flat of their order),
      as for ``excludeMask``. Default *None*, which applies no flat
    - ``flatFitRanges`` -- ``{order: (lower, upper)}``, the slit range in arcsec of each order over which the
      ``flat-slit-gradient`` setting fits the master flat's slit profile, and outside which the fitted ratio is held
      at its value at the nearest limit (``slit_illumination_mask.flat_fit_ranges_from_result``). Default *None*,
      which gives no order a range, so the ratio is 1
    - ``ron`` -- the read noise (e-) of the sky-fit noise model, a plain float. Pass it when the frame's own header
      value is not the noise left in the frame, e.g. the single-frame read noise scaled by ``sqrt(1 + 1/N)`` for the
      master bias subtracted from it. A value that is not a finite, positive number falls back to the detector default.
      Default *None*, which uses the frame's read-noise header value, else the detector default
      The noise model also divides by the NDIT of the frame (``ESO DET NDIT``, 1 when the card is missing), because
      the frame is the mean of NDIT integrations (DY-2323)
    - ``uncoveredMask`` -- boolean image, the shape of ``objectFrame``, True for a pixel that not every frame of the
      stack covers (DY-2290). It is left out of the sky model and comes out flagged, like an ``excludeMask`` pixel,
      but it does not switch off the slit-edge clip of its order, as it trims one end of the slit only. Default *None*

    **Usage:**

    To setup your logger and settings, please use the ``fundamentals`` package (see tutorial here https://fundamentals.readthedocs.io/en/main/initialisation.html).

    To initiate a `subtract_sky` object, use the following:

    ```python
    from soxspipe.commonutils import subtract_sky
    skymodel = subtract_sky(
        log=log,
        settings=settings,
        recipeSettings=recipeSettings,
        objectFrame=objectFrame,
        twoDMap=twoDMap,
        qcTable=qc,
        productsTable=products,
        dispMap=dispMap,
        debug=debug,
        debugInfo=debugInfo
    )
    skymodelCCDData, skySubtractedCCDData, qcTable, productsTable = skymodel.subtract()
    ```

    """

    # ORDERS THE EXCLUDE MASK COVERS; SET BY __init__ WHEN A MASK IS GIVEN
    maskedOrders = frozenset()
    # THE FULL SLIT RANGE AND THE TRIMMED ENDS OF EACH ORDER THE UNCOVERED MASK TRIMS; SET BY __init__ (DY-2290)
    coverageEdges = MappingProxyType({})
    # THE SLIT RANGE OF EACH ORDER TO FIT THE MASTER FLAT'S SLIT PROFILE OVER; SET BY __init__ WHEN RANGES ARE GIVEN
    flatFitRanges = None
    # THE NUMBER OF INTEGRATIONS THE OBJECT FRAME AVERAGES; SET BY __init__ (DY-2323)
    ndit = 1
    # THE MERGED WINDOWS OF THE HOST EMISSION LINES LEFT OUT OF THE SKY FIT; SET BY _fit_sky_to_orders (DY-2242)
    hostLineWindows = ()
    # THE REDSHIFT INFERRED FROM THE DETECTED WINDOWS, AND THE COMPANION WINDOWS IT ADDED, SET WITH hostLineWindows
    hostRedshift = None
    hostInferredWindows = ()
    # THE OBJECT SLIT RANGES OF THE AGGRESSIVE OBJECT MASK; SET BY clip_object_slit_positions (DY-2622)
    objectSlitRanges = ()

    def __init__(
        self,
        log: Any,
        settings: dict[str, Any],
        recipeSettings: dict[str, Any],
        objectFrame: CCDData,
        twoDMap: str,
        qcTable: pd.DataFrame,
        productsTable: pd.DataFrame,
        dispMap: str | bool = False,
        sofName: str | bool = False,
        recipeName: str = "soxs-stare",
        startNightDate: str = "",
        debug: bool = False,
        debugInfo: str | bool = False,
        excludeMask: np.ndarray | None = None,
        masterFlat: CCDData | None = None,
        ron: float | None = None,
        flatFitRanges: Mapping[int, tuple[float, float]] | None = None,
        uncoveredMask: np.ndarray | None = None,
    ) -> None:
        from soxspipe.commonutils.ndit import read_ndit

        self.log = log
        log.debug("instantiating a new 'subtract_sky' object")
        self.settings = settings
        self.objectFrame = objectFrame
        self.twoDMap = twoDMap
        self.dispMap = dispMap
        self.qc = qcTable
        self.products = productsTable
        self.sofName = sofName
        self.recipeName = recipeName
        self.recipeSettings = recipeSettings
        self.startNightDate = startNightDate
        self.debug = debug
        self.debugInfo = debugInfo
        self.flatFitRanges = dict(flatFitRanges) if flatFitRanges else {}

        # KEYWORD LOOKUP OBJECT - LOOKUP KEYWORD FROM DICTIONARY IN RESOURCES
        # FOLDER
        self.kw = keyword_lookup(log=self.log, settings=self.settings).get
        kw = self.kw
        self.arm = objectFrame.header[kw("SEQ_ARM")]

        # DETECTOR PARAMETERS LOOKUP OBJECT
        self.detectorParams = detector_lookup(log=log, settings=settings).get(self.arm)
        dp = self.detectorParams
        # CHECK THE FLAT-GRADIENT k TABLE ONCE, SO A BAD ENTRY FAILS BEFORE ANY ORDER IS FITTED (DY-2150)
        from soxspipe.commonutils.flat_slit_gradient import load_gradient_scales

        self.gradientScales = load_gradient_scales(self.detectorParams)

        # UNPACK THE 2D DISP IMAGE MAP AND THE OBJECT IMAGE TO GIVE A
        # DATA FRAME CONTAINING ONE ROW FOR EACH PIXEL WITH COLUMNS X, Y, FLUX, WAVELENGTH, SLIT-POSITION, ORDER
        self.mapDF, self.interOrderMaskNDArray = twoD_disp_map_image_to_dataframe(
            log=self.log,
            slit_length=dp["slit_length"],
            twoDMapPath=twoDMap,
            associatedFrame=self.objectFrame,
            kw=kw,
            dispAxis=self.detectorParams["dispersion-axis"],
        )

        # DETERMINE SLIT
        self.slit = objectFrame.header[kw(f"SLIT_{self.arm}".upper())]
        # ACCOUNT FOR BLOCKING FILTER
        if "JH" in self.slit:
            self.mapDF = self.mapDF.loc[(self.mapDF["order"] > 12)]

        # PIXELS LEFT OUT OF THE SKY MODEL (DY-1280, DY-1517); subtract FLAGS AND ZERO-FILLS THEM AS NO-MODEL PIXELS
        self.mapDF, self.maskedOrders, self.coverageEdges = self._leave_out_excluded_pixels(
            self.mapDF, excludeMask, masterFlat, uncoveredMask
        )
        # PIXELS OUTSIDE THEIR ORDER'S EXTRACTION WINDOW ARE NOT MODELLED EITHER, E.G. A GHOST BELOW WLMIN (DY-2661)
        self.mapDF = self._leave_out_pixels_outside_order_windows(self.mapDF)

        quicklook_image(
            log=self.log,
            CCDObject=self.objectFrame,
            show=self.debug,
            ext=False,
            stdWindow=0.1,
            title="science frame awaiting sky-subtraction",
            surfacePlot=False,
            dispMap=dispMap,
            dispMapImage=twoDMap,
            settings=self.settings,
            skylines=True,
        )

        # SET IMAGE ORIENTATION
        if self.detectorParams["dispersion-axis"] == "x":
            self.axisA = "x"
            self.axisB = "y"
        else:
            self.axisA = "y"
            self.axisB = "x"

        self.dateObs = objectFrame.header[kw("DATE_OBS")]

        # GET A TEMPLATE FILENAME USED TO NAME PRODUCTS
        if self.sofName:
            self.filenameTemplate = self.sofName + ".fits"
        else:
            self.filenameTemplate = filenamer(log=self.log, frame=self.objectFrame, settings=self.settings)

        from soxspipe.commonutils.toolkit import utility_setup

        self.qcDir, self.productDir = utility_setup(
            log=self.log,
            settings=settings,
            recipeName=recipeName,
            startNightDate=startNightDate,
        )

        if self.arm != "NIR" and kw("WIN_BINX") in self.objectFrame.header:
            self.binx = int(self.objectFrame.header[kw("WIN_BINX")])
            self.biny = int(self.objectFrame.header[kw("WIN_BINY")])
        else:
            self.binx = 1
            self.biny = 1

        # READ NOISE (E-) OF THE SKY-FIT NOISE MODEL: THE GIVEN VALUE, ELSE THE FRAME'S OWN, ELSE THE DETECTOR DEFAULT
        # (DY-1282, DY-1458)
        ronValue = ron if ron is not None else self.objectFrame.header.get(kw("RON"))
        self.ron = self._read_noise(ronValue, dp["ron"], self.log)

        # THE FRAME IS THE MEAN OF NDIT INTEGRATIONS, SO THE NOISE MODEL OF THE FIT DIVIDES BY NDIT (DY-2323)
        self.ndit = read_ndit(self.objectFrame.header, kw, self.log)
        return

    def _coverage_edges(
        self, mapDF: pd.DataFrame, excludeImage: np.ndarray | None, uncoveredImage: np.ndarray
    ) -> Mapping[int, tuple[float, float, bool, bool]]:
        """*the slit range of each order the uncovered mask trims, and which of its ends the mask trimmed*

        The edge clip of such an order is sized from this range and applies at the ends the mask did not trim, the true
        slit ends. The range is that of the rows the other exclusions leave, as the edge clip of an untrimmed order
        measures it. An end is trimmed when the row at that end of the range is uncovered.

        **Key Arguments:**

        - ``mapDF`` -- the dispersion map dataframe, with integer ``x`` and ``y`` pixel columns
        - ``excludeImage`` -- boolean image of the pixels the exclude mask and the low-flat test leave out, or None
        - ``uncoveredImage`` -- boolean image, True for a pixel that not every stacked frame covers

        **Return:**

        - ``edges`` -- a read-only ``{order: (lowest slit position, highest slit position, is the low end trimmed, is
          the high end trimmed)}`` for each order with an uncovered pixel among the rows that stay
        """
        import numpy as np

        rows, columns = mapDF["y"].to_numpy(dtype=int), mapDF["x"].to_numpy(dtype=int)
        isKept = np.ones(len(mapDF), dtype=bool) if excludeImage is None else ~excludeImage[rows, columns]
        isUncovered = uncoveredImage[rows, columns]
        edges = {}
        for order in mapDF.loc[isKept & isUncovered, "order"].unique().tolist():
            isOrderRow = (mapDF["order"] == order).to_numpy() & isKept
            slit = mapDF.loc[isOrderRow, "slit_position"].to_numpy(dtype=float)
            lowest, highest = float(slit.min()), float(slit.max())
            isOrderUncovered = isUncovered[isOrderRow]
            edges[order] = (
                lowest,
                highest,
                bool(isOrderUncovered[slit == lowest].any()),
                bool(isOrderUncovered[slit == highest].any()),
            )
        return MappingProxyType(edges)

    def _leave_out_excluded_pixels(
        self,
        mapDF: pd.DataFrame,
        excludeMask: np.ndarray | None,
        masterFlat: Any,
        uncoveredMask: np.ndarray | None = None,
    ) -> tuple[pd.DataFrame, frozenset[int], Mapping[int, tuple[float, float, bool, bool]]]:
        """*the map without the pixels left out of the sky model, and with the master flat of each pixel*

        **Key Arguments:**

        - ``mapDF`` -- the dispersion map dataframe, with integer ``x`` and ``y`` pixel columns
        - ``excludeMask`` -- boolean image, True for a pixel to leave out of the sky model, or None
        - ``masterFlat`` -- CCDData object, the master flat, or None. The map then gets a ``flat`` column and the
          low-flat pixels are left out with those of ``excludeMask``
        - ``uncoveredMask`` -- boolean image, True for a pixel that not every stacked frame covers, or None. These
          pixels are left out too, but they do not put their order in ``maskedOrders``, as they trim one end of the
          slit only. Default *None*

        **Return:**

        - ``keptMapDF`` -- a new dataframe holding the rows of ``mapDF`` that stay in the sky model
        - ``maskedOrders`` -- the orders ``excludeMask`` covers
        - ``coverageEdges`` -- the orders ``uncoveredMask`` trims, with their slit range and trimmed ends (see
          `_coverage_edges`). Empty when ``uncoveredMask`` is None
        """
        maskedOrders = frozenset()
        if excludeMask is not None:
            excludeMask = self._exclude_image(excludeMask)
            isRowExcluded = excludeMask[mapDF["y"].to_numpy(dtype=int), mapDF["x"].to_numpy(dtype=int)]
            maskedOrders = frozenset(mapDF.loc[isRowExcluded, "order"].unique().tolist())
        if masterFlat is not None:
            mapDF = self._add_flat_column(mapDF, masterFlat)
            lowFlatImage = self._low_flat_pixels(mapDF)
            excludeMask = lowFlatImage if excludeMask is None else lowFlatImage | excludeMask
        coverageEdges = MappingProxyType({})
        if uncoveredMask is not None:
            uncoveredImage = self._exclude_image(uncoveredMask)
            coverageEdges = self._coverage_edges(mapDF, excludeMask, uncoveredImage)
            excludeMask = uncoveredImage if excludeMask is None else excludeMask | uncoveredImage
        if excludeMask is None:
            return mapDF, maskedOrders, coverageEdges
        return self._drop_excluded_pixels(mapDF, excludeMask), maskedOrders, coverageEdges

    def _order_wavelength_windows(self) -> dict[int, tuple[float, float]]:
        """*the wavelength window (nm) of each order that extraction keeps, from the spectral format table*

        **Return:**

        - ``windows`` -- ``{order: (WLMIN, WLMAX)}``. Where the table has no ``WLMIN`` column (SOXS NIR) the window is
          the full order range, ``WLMINFUL``-``WLMAXFUL``, as it is for extraction
        """
        orderNums, waveLengthMin, waveLengthMax = read_spectral_format(
            log=self.log, settings=self.settings, arm=self.arm, extended=False
        )
        return {
            int(order): (float(wlMin), float(wlMax))
            for order, wlMin, wlMax in zip(orderNums, waveLengthMin, waveLengthMax, strict=True)
        }

    def _leave_out_pixels_outside_order_windows(self, mapDF: pd.DataFrame) -> pd.DataFrame:
        """*the map without the pixels whose wavelength is outside their order's WLMIN-WLMAX window*

        Light outside the window is never extracted, so it is not modelled either. Such a pixel comes out of
        ``subtract`` with its sky model and sky-subtracted data set to 0 and flagged, like an ``excludeMask`` pixel.
        An order that the spectral format table does not list keeps all its pixels.

        **Key Arguments:**

        - ``mapDF`` -- the dispersion map dataframe, with ``order`` and ``wavelength`` columns

        **Return:**

        - ``keptMapDF`` -- a new dataframe holding the rows of ``mapDF`` inside their order's window

        A window that leaves out every map pixel raises ``ValueError``.
        """
        import numpy as np
        import pandas as pd

        windows = pd.DataFrame.from_dict(
            self._order_wavelength_windows(), orient="index", columns=["lower", "upper"], dtype=float
        )
        limits = windows.reindex(mapDF["order"].to_numpy(dtype=int))
        lower, upper = limits["lower"].to_numpy(dtype=float), limits["upper"].to_numpy(dtype=float)
        wavelength = mapDF["wavelength"].to_numpy(dtype=float)
        # AN ORDER MISSING FROM THE TABLE HAS NaN LIMITS, AND A COMPARISON WITH NaN IS FALSE, SO ITS PIXELS STAY
        isOutside = (wavelength < lower) | (wavelength > upper)
        if len(mapDF) and isOutside.all():
            raise ValueError(
                "every pixel of the dispersion map is outside its order's WLMIN-WLMAX window, so no sky can be modelled"
            )
        self.log.print(
            f"\n  Excluding {np.count_nonzero(isOutside)} pixels outside their order's WLMIN-WLMAX window "
            "from the sky model\n"
        )
        return mapDF.loc[~isOutside]

    def _exclude_image(self, excludeMask):
        """*the exclude mask as a boolean image, checked against the shape of the object frame*

        **Key Arguments:**

        - ``excludeMask`` -- boolean image, the shape of the object frame, True for a pixel to leave out

        **Return:**

        - ``excludeImage`` -- the mask as a boolean numpy array

        A mask of the wrong shape raises ``ValueError``.
        """
        import numpy as np

        excludeImage = np.asarray(excludeMask, dtype=bool)
        if excludeImage.shape != self.objectFrame.data.shape:
            raise ValueError(
                f"the exclude mask shape {excludeImage.shape} differs from the object frame shape "
                f"{self.objectFrame.data.shape}"
            )
        return excludeImage

    def _add_flat_column(self, mapDF, masterFlat):
        """*a copy of the map with the master flat value of each pixel in a ``flat`` column*

        **Key Arguments:**

        - ``mapDF`` -- the dispersion map dataframe, with integer ``x`` (column) and ``y`` (row) pixel columns. They
          index the object frame directly, as the map is unpacked at the frame's binning and shape
        - ``masterFlat`` -- CCDData object, the master flat, with the shape of the object frame

        **Return:**

        - ``flatMapDF`` -- a new dataframe holding the rows of ``mapDF`` and the ``flat`` column

        A master flat of the wrong shape raises ``ValueError``.
        """
        import numpy as np

        flatImage = np.asarray(masterFlat.data, dtype=float)
        if flatImage.shape != self.objectFrame.data.shape:
            raise ValueError(
                f"the master flat shape {flatImage.shape} differs from the object frame shape "
                f"{self.objectFrame.data.shape}"
            )
        return mapDF.assign(flat=flatImage[mapDF["y"].to_numpy(dtype=int), mapDF["x"].to_numpy(dtype=int)])

    def _low_flat_pixels(self, mapDF):
        """*the detector pixels where the master flat is too low to give a usable flat-fielded value*

        Where the flat falls to about 0.001 at the end of a VIS order, flat division leaves a huge, biased value
        with an uncertainty to match. A pixel is low-flat when its flat is not finite, not positive, or below
        ``LOW_FLAT_FRACTION`` times the 95th percentile of the positive, finite flat values of its order.

        **Key Arguments:**

        - ``mapDF`` -- the dispersion map dataframe, with ``order``, ``flat`` and integer ``x`` and ``y`` columns

        **Return:**

        - ``lowFlatImage`` -- boolean image, the shape of the object frame, True for a low-flat map pixel. It is
          False where the map has no pixel
        """
        import numpy as np
        import pandas as pd

        flat = mapDF["flat"].to_numpy(dtype=float)
        isUsable = np.isfinite(flat) & (flat > 0)
        usableFlat = pd.Series(np.where(isUsable, flat, np.nan), index=mapDF.index)
        referenceFlat = usableFlat.groupby(mapDF["order"].to_numpy()).quantile(LOW_FLAT_REFERENCE_PERCENTILE / 100.0)
        threshold = mapDF["order"].map(referenceFlat).to_numpy(dtype=float) * LOW_FLAT_FRACTION
        isLow = ~isUsable | (flat < threshold)

        lowFlatImage = np.zeros(self.objectFrame.data.shape, dtype=bool)
        lowFlatImage[mapDF["y"].to_numpy(dtype=int)[isLow], mapDF["x"].to_numpy(dtype=int)[isLow]] = True
        self.log.print(
            f"\n  Excluding {np.count_nonzero(isLow)} low-flat pixels (flat below "
            f"{LOW_FLAT_FRACTION:.0%} of the order's {LOW_FLAT_REFERENCE_PERCENTILE}th percentile) "
            "from the sky model\n"
        )
        return lowFlatImage

    def _drop_excluded_pixels(self, mapDF, excludeMask):
        """*the map rows whose detector pixel is not excluded*

        **Key Arguments:**

        - ``mapDF`` -- the dispersion map dataframe, with integer ``x`` (column) and ``y`` (row) pixel columns. They
          index the object frame directly, as the map is unpacked at the frame's binning and shape
        - ``excludeMask`` -- boolean image, the shape of the object frame, True for a pixel to drop

        **Return:**

        - ``keptMapDF`` -- a new dataframe holding the rows of ``mapDF`` whose pixel is not excluded

        A mask of the wrong shape, or one that excludes every map pixel, raises ``ValueError``.
        """
        import numpy as np

        isExcluded = self._exclude_image(excludeMask)
        isRowExcluded = isExcluded[mapDF["y"].to_numpy(dtype=int), mapDF["x"].to_numpy(dtype=int)]
        if len(mapDF) and isRowExcluded.all():
            raise ValueError(
                "every pixel of the dispersion map is left out of the sky model (by the exclude mask or a low master "
                "flat), so no sky can be modelled"
            )
        self.log.print(f"\n  Excluding {np.count_nonzero(isRowExcluded)} pixels from the sky model\n")
        return mapDF.loc[~isRowExcluded]

    def subtract(self):
        """
        *generate and subtract a sky-model from the input frame*

        **Return:**

        - ``skymodelCCDData`` -- CCDData object containing the model sky frame
        - ``skySubtractedCCDData`` -- CCDData object containing the sky-subtracted frame
        - ``qcTable`` -- the data frame containing measured QC metrics
        - ``productsTable`` -- the data frame containing collected output products
        """
        self.log.debug("starting the ``get`` method")

        import numpy as np
        import pandas as pd

        self.log.print("\n# MODELLING SKY BACKGROUND AND REMOVING FROM SCIENCE FRAME")

        # THESE PLACEHOLDERS ARE INITIALLY BLANK AND AWAITING PIXEL VALUES TO BE ADDED
        skymodelCCDData, skySubtractedCCDData, skySubtractedResidualsCCDData = self.create_placeholder_images()

        uniqueOrders = self.mapDF["order"].unique()
        utcnow = datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%S")

        # THE BSPLINE ORDER TO FIT SKY WITH
        self.bspline_order = self.recipeSettings["sky-subtraction"]["bspline_order"]

        # A SETTING THAT IS NOT TRUE OR FALSE STOPS THE RUN BEFORE ANY ORDER IS FITTED
        self._flat_slit_gradient_enabled()

        # SELECT A SINGLE ORDER TO GENERATE QC PLOTS FOR
        self.qcPlotOrder = int(np.median(uniqueOrders)) - 1
        # uniqueOrders = [qcPlotOrder]

        allimageMapOrder = []
        allimageMapOrderWithObject = []
        # ORDERS TOO BRIGHT TO MODEL (DY-1285) AND THE IDS OF THE ORDERS THAT ARE MODELLED
        skippedOrders = []
        modelledOrderIds = []

        # GET OVER SAMPLED SKY & SKY+OBJECT AS LISTS OF DATAFRAMES
        self.log.print("\n  ## CLIPPING DEVIANT PIXELS AND PIXELS WITH OBJECT FLUX\n")

        # NOTE MULTIPROCESSING THIS BLOCK RESULTS IN SLOWER PERFORMANCE
        for o in uniqueOrders:
            # COPY THE ORDER OUT OF THE MAP: THE STEPS BELOW ADD AND WRITE COLUMNS ON IT
            imageMapOrder = self.mapDF[self.mapDF["order"] == o].copy()

            # THE EXCLUDE MASK HAS ALREADY TRIMMED THE SLIT ENDS OF A MASKED ORDER, SO IT IS NOT EDGE CLIPPED AGAIN
            if o in self.maskedOrders:
                clipSlitEdge = False
                self.log.debug(f"order {o} is covered by the slit-illumination mask so its slit edges are not clipped")
            else:
                clipSlitEdge = self.recipeSettings["sky-subtraction"]["clip-slit-edge-fraction"]

            # AN ORDER THE UNCOVERED MASK TRIMS IS EDGE CLIPPED AT ITS TRUE SLIT ENDS ONLY (DY-2290)
            coverageKwargs = {"coverageEdges": self.coverageEdges[o]} if o in self.coverageEdges else {}

            # MASK OUTLYING PIXELS (imageMapOrderWithObject) AND ALSO THEN THE OBJECT PIXELS (imageMapOrderSkyOnly)
            clippedOrder = self.get_over_sampled_sky_from_order(
                imageMapOrder,
                clipBPs=True,
                clipSlitEdge=clipSlitEdge,
                **coverageKwargs,
            )
            if clippedOrder is None:
                skippedOrders.append(imageMapOrder)
                continue
            modelledOrderIds.append(o)
            allimageMapOrder.append(clippedOrder)

        # NO ORDER LEFT TO MODEL: THERE IS NO SKY MODEL, SO THE CALLER TURNS SKY SUBTRACTION OFF
        if not allimageMapOrder:
            return None, None, None, self.qc, self.products

        # MASK OUT OBJECT PIXELS
        allimageMapOrder = self.clip_object_slit_positions(
            allimageMapOrder,
            aggressive=self.recipeSettings["sky-subtraction"]["aggressive_object_masking"],
        )

        self.log.print("\n  ## FITTING SKY-FLUX WITH A BSPLINE (WAVELENGTH)\n")

        allimageMapOrder, alltck, allKnots = self._fit_sky_to_orders(allimageMapOrder)
        self._record_host_line_windows()

        # READ THE SETTING BEFORE ANY ORDER IS WRITTEN, SO A BAD VALUE RAISES WHETHER OR NOT ANY ORDER IS INFLATED
        isInflatingErrors = self._error_inflation_enabled()

        # self.log.print(f'\t{allFluxErrorRatios.mean():0.3f},  {allFluxErrorRatios.std():0.3f},  {np.median(allFluxErrorRatios):0.3f},  {allFluxErrorRatios.max():0.3f},  {allFluxErrorRatios.min():0.3f}, {allFluxErrorRatios.max()-allFluxErrorRatios.min():0.3f},{np.mean(allResidualFloor):0.3f},{totalKnots}')

        for o, imageMapOrder, tck, knots in zip(modelledOrderIds, allimageMapOrder, alltck, allKnots, strict=True):
            if isinstance(imageMapOrder, pd.core.frame.DataFrame):
                # INJECT THE PIXEL VALUES BACK INTO THE PLACEHOLDER IMAGES
                skymodelCCDData, skySubtractedCCDData, skySubtractedResidualsCCDData = (
                    self.add_data_to_placeholder_images(
                        imageMapOrder,
                        skymodelCCDData,
                        skySubtractedCCDData,
                        skySubtractedResidualsCCDData,
                    )
                )
                if isInflatingErrors:
                    self._inflate_order_errors(imageMapOrder, skySubtractedCCDData)
                if self.debug or (
                    o == self.qcPlotOrder and self.recipeSettings["sky-subtraction"]["sky_model_qc_plot"]
                ):
                    qc_plot_path = self.plot_sky_sampling(
                        order=o,
                        imageMapOrderDF=imageMapOrder,
                        tck=tck,
                        knotLocations=knots,
                    )
                    basename = os.path.basename(qc_plot_path)
                    self.products = pd.concat(
                        [
                            self.products,
                            pd.DataFrame(
                                [
                                    {
                                        "soxspipe_recipe": "soxs-stare",
                                        "product_label": "SKY_MODEL_QC_PLOTS",
                                        "file_name": basename,
                                        "file_type": "PDF",
                                        "obs_date_utc": self.dateObs,
                                        "reduction_date_utc": utcnow,
                                        "product_desc": "QC plots for the sky-background modelling",
                                        "file_path": qc_plot_path,
                                        "label": "QC",
                                    }
                                ]
                            ),
                        ],
                        ignore_index=True,
                    )

        for imageMapOrder in skippedOrders:
            skymodelCCDData, skySubtractedCCDData, skySubtractedResidualsCCDData = self._pass_through_unmodelled_order(
                imageMapOrder,
                skymodelCCDData,
                skySubtractedCCDData,
                skySubtractedResidualsCCDData,
            )

        # FLAG EVERY PIXEL WITH NO VALUE, THEN SET THE NaN DATA TO 0. A NaN UNCERTAINTY STAYS NaN UNDER THE FLAG
        self._flag_and_zero_fill_missing_pixels(skymodelCCDData, skySubtractedCCDData)

        if self.recipeSettings["sky-subtraction"]["sky_model_qc_plot"]:
            comparisonPdf = self.plot_image_comparison(self.objectFrame, skymodelCCDData, skySubtractedCCDData)

            filename = os.path.basename(comparisonPdf)
            self.products = pd.concat(
                [
                    self.products,
                    pd.DataFrame(
                        [
                            {
                                "soxspipe_recipe": "soxs-stare",
                                "product_label": "SKY SUBTRACTION QUICKLOOK",
                                "file_name": filename,
                                "file_type": "PDF",
                                "obs_date_utc": self.dateObs,
                                "reduction_date_utc": utcnow,
                                "product_desc": "Sky-subtraction quicklook",
                                "file_path": comparisonPdf,
                                "label": "QC",
                            }
                        ]
                    ),
                ],
                ignore_index=True,
            )

        self.log.debug("completed the ``get`` method")
        return (
            skymodelCCDData,
            skySubtractedCCDData,
            skySubtractedResidualsCCDData,
            self.qc,
            self.products,
        )

    def _fit_sky_to_orders(self, allimageMapOrder):
        """*fit the b-spline sky model to each order and print the full-frame fit metrics*

        **Key Arguments:**

        - ``allimageMapOrder`` -- list of clipped order dataframes, one per modelled order

        **Return:**

        - ``fittedOrders`` -- the order dataframes with the sky-model columns added, in the input order
        - ``alltck`` -- the fitted spline of each order
        - ``allKnots`` -- the interior knots of each order's spline
        """
        import numpy as np

        isWingCorrectionOn, minLeakSigma, minSkySigma = self._object_wing_settings()

        # THE HOST LINES ARE FLAGGED BEFORE THE FIRST FIT, SO THE OBJECT-WING REFIT'S COPY CARRIES THE FLAGS
        self._mask_host_lines(allimageMapOrder)

        # NOTE MULTIPROCESSING THIS BLOCK RESULTS IN SLOWER PERFORMANCE
        fittedOrders = []
        allFluxErrorRatios = []
        allResidualFloor = []
        alltck = []
        allKnots = []
        totalKnots = 0
        for imageMapOrder in allimageMapOrder:
            # THE FIT SORTS AND WRITES COLUMNS IN PLACE, SO THE REFIT STARTS FROM A COPY OF THE CLIPPED ORDER
            preFitOrder = imageMapOrder.copy() if isWingCorrectionOn else None
            fitResult = self.fit_bspline_curve_to_sky(imageMapOrder)
            if isWingCorrectionOn:
                fitResult = self._refit_without_object_wings(preFitOrder, fitResult, minLeakSigma, minSkySigma)
            imageMapOrder, tck, knots, flux_error_ratio, residualFloor = fitResult
            # AFTER THE FINAL FIT, SO THE FLAGS SURVIVE THE OBJECT-WING REFIT AND THE MODEL IS UNCHANGED (DY-2622)
            self._flag_prefit_clipped_outliers(imageMapOrder, tck)
            totalKnots += len(knots)
            fittedOrders.append(imageMapOrder)
            allFluxErrorRatios.append(flux_error_ratio)
            allResidualFloor.append(residualFloor)
            alltck.append(tck)
            allKnots.append(knots)

        allFluxErrorRatios = np.concatenate(allFluxErrorRatios)
        # AN ORDER WITH NO MEASURED FLOOR (E.G. EVERY PIXEL CLIPPED) IS LEFT OUT OF THE FRAME MEAN
        measuredFloors = np.array(allResidualFloor, dtype=float)
        measuredFloors = measuredFloors[np.isfinite(measuredFloors)]
        meanResidualFloor = measuredFloors.mean() if measuredFloors.size else np.nan
        self.log.print(
            f"\n\tFULL FRAME SKY-MODEL FLUX TO ERROR METRICS: MEAN {allFluxErrorRatios.mean():0.3f}, "
            f"STD {allFluxErrorRatios.std():0.3f}, MEDIAN {np.median(allFluxErrorRatios):0.3f}, "
            f"MEAN RES FLOOR: {meanResidualFloor:0.3f}, KNOT COUNT: {totalKnots}"
        )
        return fittedOrders, alltck, allKnots

    def _host_line_settings(self):
        """*the host-line mask switch, limits and padding, with defaults for older workspace settings (DY-2242)*

        **Return:**

        - ``isOn`` -- True when host emission lines are left out of the sky fit
        - ``sigmaLimit`` -- the significance a seed bin of a line needs
        - ``minSlitContrast`` -- the share of the peak excess that must vary along the slit, between 0 and 1
        - ``paddingLines`` -- detector lines added to each end of a window, a whole number of 0 or more

        **Raises:**

        - ``ValueError`` -- if the switch is not True or False, or a limit is out of range, naming the key
        """
        from soxspipe.commonutils.host_line_mask import (
            DEFAULT_MIN_SLIT_CONTRAST,
            DEFAULT_PADDING_LINES,
            DEFAULT_SIGMA_LIMIT,
        )

        skySettings = self.recipeSettings["sky-subtraction"]
        isOn = skySettings.get(HOST_LINE_MASK_KEY, DEFAULT_HOST_LINE_MASK)
        if not isinstance(isOn, bool):
            raise ValueError(f"the sky-subtraction setting {HOST_LINE_MASK_KEY} must be True or False, got {isOn!r}")
        sigmaLimit = skySettings.get(HOST_LINE_SIGMA_KEY, DEFAULT_SIGMA_LIMIT)
        if not (_is_number(sigmaLimit) and math.isfinite(sigmaLimit) and sigmaLimit > 0):
            raise ValueError(
                f"the sky-subtraction setting {HOST_LINE_SIGMA_KEY} must be a number > 0, got {sigmaLimit!r}"
            )
        minSlitContrast = skySettings.get(HOST_LINE_CONTRAST_KEY, DEFAULT_MIN_SLIT_CONTRAST)
        if not (_is_number(minSlitContrast) and 0 <= minSlitContrast <= 1):
            raise ValueError(
                f"the sky-subtraction setting {HOST_LINE_CONTRAST_KEY} must be a number from 0 to 1, "
                f"got {minSlitContrast!r}"
            )
        paddingLines = skySettings.get(HOST_LINE_PADDING_KEY, DEFAULT_PADDING_LINES)
        if not (isinstance(paddingLines, int) and not isinstance(paddingLines, bool) and paddingLines >= 0):
            raise ValueError(
                f"the sky-subtraction setting {HOST_LINE_PADDING_KEY} must be a whole number >= 0, got {paddingLines!r}"
            )
        return isOn, float(sigmaLimit), float(minSlitContrast), paddingLines

    def _mask_host_lines(self, allimageMapOrder):
        """*flag the pixels of host emission lines that fill the slit, so the sky fit leaves them out (DY-2242)*

        The stare sky model is constant along the slit, so a host line that fills the slit is taken into it and then
        subtracted from the object. The windows of the lines are found without a redshift (``host_line_mask``) and
        every pixel of the order inside a window is flagged as clipped before the fit. The spline drops the knots that
        have no samples and interpolates the sky across the window. When two or more windows agree on one redshift,
        the weaker companion lines of the host that the detection cannot find on their own (such as [NII] 6548) get
        windows too. A frame with no window is not touched, so its products are those of a run with the mask switched
        off. The detection only flags pixels: when it cannot run, the log says why and the sky is fitted as before.
        Sets ``self.hostLineWindows``, ``self.hostRedshift`` and ``self.hostInferredWindows`` (the companion windows
        that are new, that is, that touch no detected window of any order).

        **Key Arguments:**

        - ``allimageMapOrder`` -- list of clipped order dataframes, flagged in place
        """
        from soxspipe.commonutils.host_line_mask import host_line_pixel_mask, new_windows
        from soxspipe.commonutils.nod_host_contamination import merge_host_features

        self.hostLineWindows = ()
        self.hostRedshift = None
        self.hostInferredWindows = ()
        isOn, sigmaLimit, minSlitContrast, paddingLines = self._host_line_settings()
        if not isOn:
            return
        try:
            detected, added, redshift = self._find_host_line_windows(
                allimageMapOrder, sigmaLimit, minSlitContrast, paddingLines
            )
        except Exception as e:
            self.log.warning(
                f"The search for host emission lines could not run, so none is left out of the sky fit: {e}",
                exc_info=True,
            )
            return

        for imageMapOrder, windows, extra in zip(allimageMapOrder, detected, added, strict=True):
            if windows or extra:
                isInWindow = host_line_pixel_mask(imageMapOrder["wavelength"].to_numpy(dtype=float), (*windows, *extra))
                imageMapOrder.loc[isInWindow, "flagged_all_clipped"] = True
        allDetected = [window for windows in detected for window in windows]
        allAdded = merge_host_features(window for windows in added for window in windows)
        self.hostLineWindows = merge_host_features([*allDetected, *allAdded])
        self.hostRedshift = redshift
        self.hostInferredWindows = new_windows(allAdded, allDetected)
        self._log_host_line_windows()

    def _find_host_line_windows(self, allimageMapOrder, sigmaLimit, minSlitContrast, paddingLines):
        """*the detected windows and the companion windows of each order, and the inferred redshift*

        A line list that cannot be read is logged with its traceback, and the detected windows are kept without a
        redshift.

        **Key Arguments:**

        - ``allimageMapOrder`` -- list of clipped order dataframes
        - ``sigmaLimit`` -- the ``host-line-sigma`` setting
        - ``minSlitContrast`` -- the ``host-line-min-slit-contrast`` setting
        - ``paddingLines`` -- the ``host-line-padding-pixels`` setting

        **Return:**

        - ``detected`` -- a tuple of the detected windows of each order
        - ``added`` -- a tuple of the companion windows of each order, all empty when no redshift is inferred
        - ``redshift`` -- the ``host_redshift`` inferred from the detected windows, or *None*
        """
        from soxspipe.commonutils.host_line_mask import (
            companion_windows,
            find_host_line_windows,
            infer_host_redshift,
            load_host_lines,
        )
        from soxspipe.commonutils.toolkit import get_skylines_dataframe

        skylines = get_skylines_dataframe(self.log, self.settings, self.arm, minBrightnessVIS=0, minBrightnessNIR=0)[
            "WAVELENGTH"
        ].to_numpy(dtype=float)
        detected = tuple(
            find_host_line_windows(imageMapOrder, skylines, sigmaLimit, minSlitContrast, paddingLines)
            for imageMapOrder in allimageMapOrder
        )
        try:
            restLines = load_host_lines()
        except ValueError as e:
            self.log.warning(
                f"The host emission line list could not be read, so no host redshift is inferred: {e}", exc_info=True
            )
            return detected, tuple(() for _ in detected), None
        redshift = infer_host_redshift([window for windows in detected for window in windows], restLines)
        if redshift is None:
            return detected, tuple(() for _ in detected), None
        added = tuple(
            companion_windows(imageMapOrder, windows, redshift, restLines, skylines)
            for imageMapOrder, windows in zip(allimageMapOrder, detected, strict=True)
        )
        return detected, added, redshift

    def _log_host_line_windows(self):
        """*print the host-line windows left out of the sky fit, and the redshift and new companions, if any*"""
        if not self.hostLineWindows:
            return
        ranges = ", ".join(f"{w.wavelengthMinNm:0.2f}-{w.wavelengthMaxNm:0.2f} nm" for w in self.hostLineWindows)
        self.log.print(
            f"\n\t{len(self.hostLineWindows)} HOST EMISSION LINE WINDOW(S) LEFT OUT OF THE SKY FIT, "
            f"THE SKY IS INTERPOLATED ACROSS THEM: {ranges}\n"
        )
        if self.hostRedshift is None:
            return
        added = ", ".join(f"{w.wavelengthMinNm:0.2f}-{w.wavelengthMaxNm:0.2f} nm" for w in self.hostInferredWindows)
        self.log.print(
            f"\n\tHOST REDSHIFT {self.hostRedshift.z:0.4f} FROM {self.hostRedshift.nWindows} DETECTED WINDOW(S) "
            f"({', '.join(self.hostRedshift.lineNames)}). {len(self.hostInferredWindows)} COMPANION WINDOW(S) ADDED: "
            f"{added or 'NONE IN THE ORDERS'}\n"
        )

    def _record_host_line_windows(self):
        """*record the host-line windows left out of the sky fit as QCs, when there are any (DY-2242)*

        The QCs are information only and have no acceptable range. ``SKY HOST LINES MASKED`` counts every merged window.
        When a redshift was inferred, ``SKY HOST REDSHIFT`` and ``SKY HOST LINES INFERRED`` (the companion windows) are
        added. A frame with no window gets no row, so its QC table is that of a run with the mask switched off. Updates
        ``self.qc``.
        """
        from soxspipe.commonutils.toolkit import append_qc, utcnow_string

        if not self.hostLineWindows:
            return
        rows = [
            (
                HOST_LINE_QC_NAME,
                len(self.hostLineWindows),
                "Host emission lines that fill the slit, left out of the sky fit (wavelength windows)",
            )
        ]
        if self.hostRedshift is not None:
            rows.append(
                (HOST_REDSHIFT_QC_NAME, self.hostRedshift.z, "Host redshift inferred from the detected windows")
            )
            rows.append(
                (
                    HOST_INFERRED_QC_NAME,
                    len(self.hostInferredWindows),
                    "Companion host-line windows added at the inferred redshift",
                )
            )
        reductionDateUtc = utcnow_string()
        for qcName, qcValue, qcComment in rows:
            self.qc = append_qc(
                self.qc,
                recipeName=self.recipeName,
                qcName=qcName,
                qcValue=qcValue,
                qcComment=qcComment,
                obsDateUtc=self.dateObs,
                reductionDateUtc=reductionDateUtc,
                qcUnit=None,
                toHeader=True,
            )

    def _object_wing_settings(self):
        """*the object-wing correction switch and leak gate, with defaults for older workspace settings (DY-1279)*

        **Return:**

        - ``isOn`` -- True when the object-wing correction runs
        - ``minLeakSigma`` -- an order is corrected only when the object light in its sky model is above this many
          times the flux error of a faint-sky pixel (DY-1964)
        - ``minSkySigma`` -- an order is corrected only when the median of its sky model is above this many times the
          same flux error (DY-1975)
        """
        from soxspipe.commonutils.object_wing_model import DEFAULT_MIN_SKY_SIGMA

        skySettings = self.recipeSettings["sky-subtraction"]
        # WORKSPACE SETTINGS ARE COPIED ONCE AT SETUP, SO AN OLDER WORKSPACE HAS NEITHER KEY
        isOn = bool(skySettings.get("object_wing_correction", DEFAULT_OBJECT_WING_CORRECTION))
        # AN OLDER WORKSPACE MAY STILL CARRY object_wing_gate_fraction, WHICH NOTHING READS SINCE DY-1964
        minLeakSigma = float(skySettings.get("object_wing_min_leak_sigma", DEFAULT_OBJECT_WING_MIN_LEAK_SIGMA))
        if not (math.isfinite(minLeakSigma) and minLeakSigma >= 0):
            raise ValueError(
                "the sky-subtraction setting object_wing_min_leak_sigma must be a finite number >= 0, "
                f"got {minLeakSigma}"
            )
        minSkySigma = float(skySettings.get("object_wing_min_sky_sigma", DEFAULT_MIN_SKY_SIGMA))
        if not (math.isfinite(minSkySigma) and minSkySigma >= 0):
            raise ValueError(
                f"the sky-subtraction setting object_wing_min_sky_sigma must be a finite number >= 0, got {minSkySigma}"
            )
        return isOn, minLeakSigma, minSkySigma

    def _refit_without_object_wings(self, preFitOrder, fitResult, minLeakSigma, minSkySigma):
        """*estimate the object light in an order's first sky fit and, if it is significant, refit without it (DY-1279)*

        The object's spatial profile, with its zero point at its mean level more than 3 arcsec from the object, gives a
        model of the object light at every pixel (``object_wing_model``). The sky is refitted to the flux minus that
        model. The returned order carries the real flux, and its sky-subtracted flux is the real flux minus the
        refitted sky.

        **Key Arguments:**

        - ``preFitOrder`` -- copy of the clipped order dataframe taken before the first fit
        - ``fitResult`` -- the tuple returned by ``fit_bspline_curve_to_sky`` for the first fit
        - ``minLeakSigma`` -- the ``object_wing_min_leak_sigma`` setting
        - ``minSkySigma`` -- the ``object_wing_min_sky_sigma`` setting

        **Return:**

        - ``fitResult`` -- the first fit unchanged when the order is not corrected, else the refit's tuple
        """
        import numpy as np
        import pandas as pd

        from soxspipe.commonutils.object_wing_model import estimate_object_wings, wing_model

        firstFit = fitResult[0]
        # THE FIT SORTED ITS ORDER BY WAVELENGTH; THE INDEX STILL MATCHES THE COPY TAKEN BEFORE IT
        skyModel = firstFit["sky_model"].reindex(preFitOrder.index).to_numpy(dtype=float)
        wavelength = preFitOrder["wavelength"].to_numpy(dtype=float)
        slitPosition = preFitOrder["slit_position"].to_numpy(dtype=float)
        flux = preFitOrder["flux"].to_numpy(dtype=float)
        error = preFitOrder["error"].to_numpy(dtype=float)
        isUsable = (
            ~preFitOrder["flagged_edge_clipped"].to_numpy(dtype=bool)
            & ~preFitOrder["flagged_bad_pixel_clipped"].to_numpy(dtype=bool)
            & np.isfinite(flux)
            & np.isfinite(error)
            & np.isfinite(skyModel)
        )
        # THE UPPER-ONLY CLIP KEEPS THE BRIGHTER WING PIXELS OUT OF THE FIT, SO THE PROFILE USES ONLY THE PIXELS IT USED
        isFitted = ~firstFit["flagged_all_clipped"].reindex(preFitOrder.index, fill_value=True).to_numpy(dtype=bool)
        estimate = estimate_object_wings(
            wavelength,
            slitPosition,
            flux,
            skyModel,
            error,
            isUsable,
            minLeakSigma,
            isFitted=isFitted,
            minSkySigma=minSkySigma,
        )
        order = int(preFitOrder["order"].values[0])
        if not estimate.isCorrected:
            # A CROWDED-SLIT, FAINT-SKY OR HIGH SKY-TO-CORE SKIP COULD BE MISTAKEN FOR A MISSED CORRECTION, SO IT IS
            # PRINTED
            if estimate.isCrowdedSlit or estimate.isSkyBelowNoise or estimate.isSkyToCoreHigh:
                self.log.print(f"\n\tORDER {order}: NO OBJECT-WING CORRECTION - {estimate.reason.upper()}\n")
            else:
                self.log.debug(f"order {order}: no object-wing correction ({estimate.reason})")
            return fitResult

        # LABEL THE WINGS NOW: THE REFIT SORTS ITS INPUT IN PLACE, SO ITS INDEX NO LONGER MATCHES THE ARRAY ORDER
        wings = pd.Series(wing_model(estimate, slitPosition), index=preFitOrder.index)
        refitInput = preFitOrder.copy()
        refitInput["flux"] = flux - wings.to_numpy()
        try:
            refitOrder, *rest = self.fit_bspline_curve_to_sky(refitInput)
        except ValueError as exc:
            self.log.warning(f"order {order}: the object-wing refit failed, so the first sky fit is kept ({exc})")
            return fitResult
        refitOrder["flux"] = preFitOrder["flux"].reindex(refitOrder.index)
        refitOrder["object_wing_model"] = wings.reindex(refitOrder.index)
        # THE WEIGHTED RESIDUAL COLUMNS AND THE FIT METRICS STILL DESCRIBE THE FIT TO THE WING-SUBTRACTED FLUX
        refitOrder["sky_subtracted_flux"] = refitOrder["flux"] - refitOrder["sky_model"]
        self.log.print(_object_wing_log_line(order, estimate))
        return (refitOrder, *rest)

    def get_over_sampled_sky_from_order(
        self,
        imageMapOrder: pd.DataFrame,
        clipBPs: bool = True,
        clipSlitEdge: float | bool = False,
        coverageEdges: tuple[float, float, bool, bool] | None = None,
    ) -> pd.DataFrame | None:
        """*unpack the over sampled sky from an order*

        **Key Arguments:**

        - ``imageMapOrder`` -- single order dataframe from object image and 2D map
        - ``clipBPs`` -- clip bad-pixels? Default *True*
        - ``clipSlitEdge`` -- clip the slit edges. Percentage of slit width to clip. Default *False*
        - ``coverageEdges`` -- for an order the uncovered mask trims, its full slit range and trimmed ends, from
          `_coverage_edges`. The edge clip is then sized from the full range and applies at the ends not trimmed.
          Default *None*, for the range of ``imageMapOrder`` and both ends

        **Return:**

        - `imageMapOrder` -- input order dataframe with outlying pixels masked AND object pixels masked
            - a new dataframe, stable-sorted by wavelength; each row keeps its own index

        **Usage:**

        ```python
        imageMapOrderWithObject, imageMapOrderSkyOnly = skymodel.get_over_sampled_sky_from_order(imageMapOrder, o, ignoreBP=False, clipSlitEdge=0.00)
        ```
        """
        self.log.debug("starting the ``get_over_sampled_sky_from_order`` method")

        # COLLECT SETTINGS
        percentile_clipping_sigma = self.recipeSettings["sky-subtraction"]["percentile_clipping_sigma"]
        percentile_clipping_iterations = self.recipeSettings["sky-subtraction"]["percentile_clipping_iterations"]
        percentile_rolling_window_size = self.recipeSettings["sky-subtraction"]["percentile_rolling_window_size"]
        self.rollingWindowSize = int(percentile_rolling_window_size)

        imageMapOrder["flagged_all_clipped"] = False
        imageMapOrder["flagged_object_clipped"] = False
        imageMapOrder["flagged_bspline_clipped"] = False
        imageMapOrder["flagged_bspline_clipped_high"] = False
        imageMapOrder["flagged_edge_clipped"] = False
        imageMapOrder["flagged_bad_pixel_clipped"] = False

        # ASSIGN ORDER-EDGE PIXELS A 'clipped' FLAG
        if clipSlitEdge:
            lowest, highest = imageMapOrder["slit_position"].min(), imageMapOrder["slit_position"].max()
            isLowTrimmed = isHighTrimmed = False
            if coverageEdges is not None:
                lowest, highest, isLowTrimmed, isHighTrimmed = coverageEdges
            clipSlitEdge *= highest - lowest
            slit = imageMapOrder["slit_position"]
            mask = ((slit > highest - clipSlitEdge) & (not isHighTrimmed)) | (
                (slit < lowest + clipSlitEdge) & (not isLowTrimmed)
            )
            imageMapOrder.loc[mask, "flagged_edge_clipped"] = True
            imageMapOrder.loc[mask, "flagged_all_clipped"] = True

        # ASSIGN BAD-PIXELS A 'clipped' FLAG?
        if clipBPs:
            mask = imageMapOrder["mask"] == True
            imageMapOrder.loc[mask, "flagged_bad_pixel_clipped"] = True
            imageMapOrder.loc[mask, "flagged_all_clipped"] = True

        # CLIP THE MOST DEVIANT PIXELS WITHIN A WAVELENGTH ROLLING WINDOW - BAD-PIXELS AND CRHs AND OBJECTS
        imageMapOrder = self.rolling_window_clipping(
            imageMapOrderDF=imageMapOrder,
            windowSize=self.rollingWindowSize,
            sigma_clip_limit=percentile_clipping_sigma,
            max_iterations=percentile_clipping_iterations,
        )

        self.log.debug("completed the ``get_over_sampled_sky_from_order`` method")
        return imageMapOrder

    @closes_its_figures
    def plot_sky_sampling(self, order, imageMapOrderDF, tck=False, knotLocations=False):
        """*generate a plot of sky sampling*

        **Key Arguments:**

        - ``order`` -- the order number.
        - ``imageMapOrderDF`` -- dataframe with various processed data for order
        - ``tck`` -- spline parameters to replot
        - ``knotLocations`` -- wavelength locations of all knots used in the fit

        **Return:**

        - ``filePath`` -- path to the generated QC plots PDF

        **Usage:**

        ```python
        self.plot_sky_sampling(
            order=myOrder,
            imageMapOrderDF=imageMapOrder
        )
        ```
        """
        from soxspipe.commonutils.toolkit import save_qc_plot

        self.log.debug("starting the ``plot_sky_sampling`` method")

        from copy import copy

        import matplotlib.patches as mpatches
        import matplotlib.pyplot as plt
        import numpy as np
        import numpy.ma as ma
        from matplotlib import cm, colors

        # SET COLOURS FOR VARIOUS STAGES
        red = "#dc322f"
        blue = "#268bd2"
        black = "#002b36"
        grey = "#93a1a1"
        green = "green"
        orange = "#cb4b16"
        violet = "#6c71c4"
        purple = "purple"

        # MAKE A COPY OF THE FRAME TO NOT ALTER ORIGINAL DATA
        frame = self.objectFrame.copy()

        from soxspipe.commonutils.toolkit import quicklook_image

        quicklook_image(
            log=self.log,
            CCDObject=frame,
            show=False,
            ext="data",
            stdWindow=3,
            title=False,
            surfacePlot=True,
            saveToPath=False,
        )

        # SETUP THE PLOT SUB-PANELS
        # print("FIX ME")
        if True:
            fig = plt.figure(figsize=(8, 9), constrained_layout=True, dpi=180)
        else:
            # REMOVE ME
            fig = plt.figure(figsize=(8, 9), constrained_layout=True, dpi=180)

        gs = fig.add_gridspec(11, 4)
        # CREATE THE GID OF AXES
        onerow = fig.add_subplot(gs[1:2, :])
        tworow = fig.add_subplot(gs[2:4, :])
        threerow = fig.add_subplot(gs[4:5:, :])
        fourrow = fig.add_subplot(gs[5:6:, :])
        fiverow = fig.add_subplot(gs[6:7:, :])
        sixrow = fig.add_subplot(gs[7:8:, :])
        sevenrow = fig.add_subplot(gs[8:9:, :])
        eightrow = fig.add_subplot(gs[9:10:, :])
        ninerow = fig.add_subplot(gs[10:11:, :])

        # FIND ORDER PIXELS - MASK THE REST
        nonOrderMask = np.ones_like(frame.data)
        orderRows, orderColumns = self._detector_rows_and_columns(imageMapOrderDF)
        nonOrderMask[orderRows, orderColumns] = 0

        # CONVERT TO BOOLEAN MASK AND MERGE WITH BPM
        nonOrderMask = ma.make_mask(nonOrderMask)
        from soxspipe.commonutils.qual_bits import bad_pixels

        combinedMask = (nonOrderMask == 1) | bad_pixels(frame.mask)
        frame.mask = nonOrderMask == 1

        # ORIENT EVERY IMAGE PANEL LIKE THE OTHER QC PLOTS, AND FRAME THE ORDER WHERE IT LANDS
        xLabel, yLabel = self._qc_display_axis_labels()
        orderPixels = np.zeros(frame.data.shape, dtype=bool)
        orderPixels[orderRows, orderColumns] = True
        displayRows, displayColumns = np.nonzero(self._qc_display_image(orderPixels))
        imageYLimits = (displayRows.min() - 10, displayRows.max() + 10)
        imageXLimits = (displayColumns.min() - 10, displayColumns.max() + 10)

        # RAW IMAGE PANEL
        rotatedImg = self._qc_display_image(frame)
        # FORCE CONVERSION OF CCDData OBJECT TO NUMPY ARRAY
        maskedDataArray = np.ma.array(frame.data, mask=combinedMask)
        maskedDataValues = np.array(maskedDataArray.filled(np.nan), dtype=float, copy=True)
        std = np.nanstd(maskedDataValues)
        mean = np.nanmean(maskedDataValues)
        vmax = mean + 2 * std
        vmin = mean - 1 * std
        im = onerow.imshow(rotatedImg, vmin=vmin, vmax=vmax, cmap="gray", alpha=1, interpolation="none")
        medianValue = np.median(np.ma.getdata(rotatedImg).ravel())
        color = im.cmap(im.norm(medianValue))
        patches = [mpatches.Patch(color=color, label="unprocessed frame")]

        onerow.set_title("Object & Sky Frame", fontsize=10)
        onerow.set_xlabel(xLabel, fontsize=10)
        onerow.set_ylabel(yLabel, fontsize=10)
        onerow.set_ylim(*imageYLimits)
        onerow.set_xlim(*imageXLimits)

        # ORIGINAL DATA AND PERCENTILE SMOOTHED WAVELENGTH VS FLUX
        tworow.plot(
            imageMapOrderDF["wavelength"].values,
            imageMapOrderDF["flux"].values,
            label="unprocessed",
            alpha=0.2,
            c=grey,
            zorder=0,
        )
        tworow.set_title(
            "STEP 1. Identify and clip outlying pixels (CRHs etc) and pixels containing object flux.",
            fontsize=10,
        )

        # RAW MARKERS
        tworow.scatter(
            imageMapOrderDF.loc[imageMapOrderDF["flagged_all_clipped"] == False, "wavelength"].values,
            imageMapOrderDF.loc[imageMapOrderDF["flagged_all_clipped"] == False, "flux"].values,
            label="unclipped",
            s=0.5,
            c=black,
            alpha=1.0,
            zorder=1,
        )

        columnName = [
            "flagged_object_clipped",
            "flagged_bad_pixel_clipped",
            "flagged_edge_clipped",
            "flagged_bspline_clipped",
        ]
        colours = [blue, orange, green, purple]
        alphas = [0.2, 0.3, 0.8, 1.0]
        labels = [
            "flagged_object_clipped",
            "bad pixels",
            "order edges",
            "bspline clipped",
        ]

        for cn, cl, lb, al in zip(columnName, colours, labels, alphas):
            tworow.scatter(
                imageMapOrderDF.loc[imageMapOrderDF[cn] == True, "wavelength"].values,
                imageMapOrderDF.loc[imageMapOrderDF[cn] == True, "flux"].values,
                label=lb,
                s=8,
                marker="x",
                c=cl,
                zorder=3,
                alpha=al,
            )

        # PERCENTILE LINE
        tworow.plot(
            imageMapOrderDF.loc[
                (imageMapOrderDF["flagged_all_clipped"] == False)
                & (imageMapOrderDF["flagged_object_clipped"] == False),
                "wavelength",
            ].values,
            imageMapOrderDF.loc[
                (imageMapOrderDF["flagged_all_clipped"] == False)
                & (imageMapOrderDF["flagged_object_clipped"] == False),
                "flux_percentile_smoothed",
            ].values,
            label="percentile-smoothed",
            c=blue,
            zorder=3,
        )

        # SIGMA RESIDUAL
        weights = tworow.plot(
            imageMapOrderDF.loc[imageMapOrderDF["flagged_all_clipped"] == False, "wavelength"].values,
            imageMapOrderDF.loc[imageMapOrderDF["flagged_all_clipped"] == False, "residual_windowed_std"].values
            - imageMapOrderDF.loc[imageMapOrderDF["flagged_all_clipped"] == False, "residual_windowed_std"].max() * 1.2,
            label="$\\sigma$ residual scatter (shifted)",
            c=black,
        )
        ylimmin = (
            -imageMapOrderDF.loc[imageMapOrderDF["flagged_all_clipped"] == False, "residual_windowed_std"].max() * 1.3
        )

        if ylimmin < -3000:
            ylimmin = -300

        from astropy.stats import mad_std, sigma_clip

        # SIGMA-CLIP THE DATA
        masked = sigma_clip(
            imageMapOrderDF["flux"],
            sigma_lower=30,
            sigma_upper=30,
            maxiters=1,
            cenfunc="median",
            stdfunc=mad_std,
        )

        tworow.set_ylim(ylimmin, masked.max())

        tworow.set_ylabel("flux ($e^{-}$)", fontsize=10)
        tworow.set_xlabel("wavelength", fontsize=10)
        tworow.legend(loc=2, fontsize=8, bbox_to_anchor=(1.05, 1), borderaxespad=0.0)
        # tworow.set_xticks([], [])

        # SLIT-POSITION RESIDUAL PANEL (SHOWING OBJECT)
        std = imageMapOrderDF.loc[imageMapOrderDF["flagged_all_clipped"] == True, "residual_global_sigma"].std()
        median = imageMapOrderDF.loc[imageMapOrderDF["flagged_all_clipped"] == True, "residual_global_sigma"].median()

        threerow.scatter(
            imageMapOrderDF.loc[imageMapOrderDF["flagged_all_clipped"] == False, "slit_position"].values,
            imageMapOrderDF.loc[imageMapOrderDF["flagged_all_clipped"] == False, "residual_global_sigma"].values,
            label="deviations",
            s=0.5,
            alpha=0.5,
            c=grey,
            zorder=1,
        )

        columnName = [
            "flagged_object_clipped",
            "flagged_bad_pixel_clipped",
            "flagged_bspline_clipped",
        ]
        colours = [blue, orange, purple]
        alphas = [0.2, 1, 1]
        labels = ["flagged_object_clipped", "bad pixels", "bspline clipped"]

        for cn, cl, lb, al in zip(columnName, colours, labels, alphas):
            threerow.scatter(
                imageMapOrderDF.loc[imageMapOrderDF[cn] == True, "slit_position"].values,
                imageMapOrderDF.loc[imageMapOrderDF[cn] == True, "residual_global_sigma"].values,
                label=lb,
                s=3,
                marker="x",
                c=cl,
                zorder=3,
                alpha=al,
            )

        print(f"DEBUG: median {median}, std {std}")

        if np.isnan(std):
            std = 500

        if np.isnan(median):
            median = 0

        threerow.set_ylim(median - 3 * std, median + 7 * std)
        threerow.set_xlabel("slit-position relative to slit centre (arcsec)", fontsize=10)
        threerow.set_ylabel("flux minus smoothed flux residual ($\\sigma$)", fontsize=10)

        threerow.legend(loc=2, fontsize=8, bbox_to_anchor=(1.05, 1), borderaxespad=0.0)

        # IMAGE SHOWING CLIPPED PIXEL MASK
        im = fourrow.imshow(rotatedImg, vmin=vmin, vmax=vmax, cmap="gray", alpha=1, interpolation="none")

        columnName = [
            "flagged_object_clipped",
            "flagged_bad_pixel_clipped",
            "flagged_edge_clipped",
            "flagged_bspline_clipped",
        ]
        colours = [blue, orange, green, purple]
        alphas = [1, 1, 1, 1]
        labels = [
            "flagged_object_clipped",
            "bad pixels",
            "order edges",
            "bspline clipped",
        ]
        patches = []

        for cn, cl, lb, al in zip(columnName, colours, labels, alphas):
            clippedMask = nonOrderMask
            clippedMask = np.zeros_like(frame.data)
            clippedPixels = imageMapOrderDF.loc[imageMapOrderDF[cn].eq(True)]
            clippedRows, clippedColumns = self._detector_rows_and_columns(clippedPixels)
            clippedMask[clippedRows, clippedColumns] = 1
            clippedMask = ma.make_mask(clippedMask)
            imageMask = np.ma.array(np.ones_like(frame.data), mask=~clippedMask)
            # MAKE A COLOR MAP OF FIXED COLORS
            cmap = colors.ListedColormap([cl, cl])
            bounds = [0, 5, 10]
            norm = colors.BoundaryNorm(bounds, cmap.N)
            cmap.set_bad(cl, 0.0)
            imageMask = self._qc_display_image(imageMask)

            fourrow.imshow(
                imageMask,
                cmap=cmap,
                norm=norm,
                alpha=al,
                interpolation="none",
            )

            patches.append(mpatches.Patch(color=cl, label=lb))

        fourrow.legend(handles=patches, bbox_to_anchor=(1.05, 1), loc=2, borderaxespad=0.0)

        nonOrderMask = nonOrderMask == 0
        imageMask = self._qc_display_image(np.ma.array(np.ones_like(frame.data), mask=nonOrderMask))
        cmap = copy(cm.gray)
        cmap.set_bad("green", 0.0)
        fourrow.imshow(imageMask, vmin=-10, vmax=-9, cmap=cmap, alpha=1.0, interpolation="none")
        fourrow.set_xlabel(xLabel, fontsize=10)
        fourrow.set_ylabel(yLabel, fontsize=10)
        fourrow.set_ylim(*imageYLimits)
        fourrow.set_xlim(*imageXLimits)
        # fourrow.invert_xaxis()

        # PLOT WAVELENGTH VS FLUX SKY MODEL
        fiverow.set_title(
            "STEP 2. Fit a univariate bspline to sky-flux as a function of wavelength",
            fontsize=10,
        )
        fiverow.scatter(
            imageMapOrderDF.loc[(imageMapOrderDF["flagged_all_clipped"] == False), "wavelength"].values,
            imageMapOrderDF.loc[(imageMapOrderDF["flagged_all_clipped"] == False), "flux"].values,
            s=1,
            c=black,
            alpha=0.1,
            zorder=1,
            label="unclipped pixels",
        )

        if False:
            fiverow.scatter(
                imageMapOrderDF.loc[imageMapOrderDF["flagged_bspline_clipped"] == True, "wavelength"].values,
                imageMapOrderDF.loc[imageMapOrderDF["flagged_bspline_clipped"] == True, "flux"].values,
                s=8,
                c=violet,
                marker="x",
                alpha=1.0,
                zorder=1,
                label="flagged_all_clipped",
            )

        if tck:
            wl = np.linspace(
                imageMapOrderDF["wavelength"].min(),
                imageMapOrderDF["wavelength"].max(),
                1000000,
            )
            sky = _evaluate_sky_spline(wl, tck)
            # sky = ip.splev(wl, tck, der=1)
            # sky = ip.splev(wl, tck, der=2)
            if not isinstance(knotLocations, bool) and len(knotLocations):
                knotSky = _evaluate_sky_spline(knotLocations, tck)
                fiverow.scatter(
                    knotLocations,
                    knotSky,
                    marker=7,
                    s=5,
                    alpha=0.2,
                    c=red,
                    zorder=3,
                    label="knots",
                )
            skymodel = fiverow.plot(wl, sky, label="sky model", c=blue, zorder=3)
        else:
            skymodel = fiverow.plot(
                imageMapOrderDF["wavelength"].values,
                imageMapOrderDF["sky_model"].values,
                label="sky model",
                c=blue,
                zorder=3,
            )
        if ylimmin < -3000:
            ylimmin = -300
        fiverow.set_ylim(
            imageMapOrderDF["flux_percentile_smoothed"].min() - 30,
            imageMapOrderDF["flux_percentile_smoothed"].max() * 1.2,
        )
        fiverow.set_ylabel("counts", fontsize=10)
        fiverow.legend(loc=2, fontsize=8, bbox_to_anchor=(1.05, 1), borderaxespad=0.0)

        # BUILD IMAGE OF SKY MODEL
        skyModelImage = np.zeros_like(frame.data)
        skyModelImage[orderRows, orderColumns] = imageMapOrderDF["sky_model"].to_numpy()
        nonOrderMask = nonOrderMask == 0
        skyModelImage = np.ma.array(skyModelImage, mask=nonOrderMask)
        cmap = copy(cm.gray)
        std = np.nanstd(skyModelImage)
        mean = np.nanmean(skyModelImage)
        vmax = mean + 2 * std
        vmin = mean - 1 * std
        skyModelImage = self._qc_display_image(skyModelImage)

        im = sixrow.imshow(
            skyModelImage,
            vmin=vmin,
            vmax=vmax,
            cmap=cmap,
            alpha=1.0,
            interpolation="none",
        )
        sixrow.set_ylabel(yLabel, fontsize=10)
        sixrow.set_ylim(*imageYLimits)
        sixrow.set_xlim(*imageXLimits)
        # sixrow.invert_xaxis()
        medianValue = np.median(skyModelImage.ravel())
        color = im.cmap(im.norm(medianValue))
        patches = [mpatches.Patch(color=color, label="sky model")]
        sixrow.legend(handles=patches, bbox_to_anchor=(1.05, 1), loc=2, borderaxespad=0.0)
        sixrow.set_xticks([], [])

        # BUILD SKY-SUBTRACTED IMAGE
        skySubImage = np.zeros_like(frame.data)
        skySubImage[orderRows, orderColumns] = imageMapOrderDF["sky_subtracted_flux"].to_numpy()
        skySubMask = nonOrderMask == 1
        skySubImage = np.ma.array(skySubImage, mask=skySubMask)
        cmap = copy(cm.gray)
        std = np.nanstd(skySubImage)
        mean = np.nanmedian(skySubImage)
        vmax = mean + 0.2 * std
        vmin = mean - 0.2 * std
        skySubImageTmp = self._qc_display_image(skySubImage)
        im = sevenrow.imshow(skySubImageTmp, vmin=0, vmax=50, cmap=cmap, alpha=1.0, interpolation="none")
        sevenrow.set_title("STEP 3. Subtract the sky-model from the original data.", fontsize=10)
        sevenrow.set_xlabel(xLabel, fontsize=10)
        sevenrow.set_ylabel(yLabel, fontsize=10)
        sevenrow.set_ylim(*imageYLimits)
        sevenrow.set_xlim(*imageXLimits)
        # sevenrow.invert_xaxis()
        medianValue = np.median(skySubImage.data.ravel())
        color = im.cmap(im.norm(medianValue))
        patches = [mpatches.Patch(color=color, label="sky-subtracted frame")]
        sevenrow.legend(handles=patches, bbox_to_anchor=(1.05, 1), loc=2, borderaxespad=0.0)

        # SUBTRACTED SKY RESIDUAL PANEL
        eightrow.scatter(
            imageMapOrderDF.loc[
                (imageMapOrderDF["flagged_all_clipped"] == False) & (imageMapOrderDF["slit_position"] > 0),
                "wavelength",
            ].values,
            imageMapOrderDF.loc[
                (imageMapOrderDF["flagged_all_clipped"] == False) & (imageMapOrderDF["slit_position"] > 0),
                "sky_subtracted_flux",
            ].values,
            s=3,
            alpha=0.2,
            c="orange",
            zorder=1,
            label="slit position > 0",
        )
        eightrow.scatter(
            imageMapOrderDF.loc[
                (imageMapOrderDF["flagged_all_clipped"] == False) & (imageMapOrderDF["slit_position"] < 0),
                "wavelength",
            ].values,
            imageMapOrderDF.loc[
                (imageMapOrderDF["flagged_all_clipped"] == False) & (imageMapOrderDF["slit_position"] < 0),
                "sky_subtracted_flux",
            ].values,
            s=3,
            alpha=0.2,
            c=blue,
            zorder=1,
            label="slit position < 0",
        )
        eightrow.scatter(
            knotLocations,
            np.zeros_like(knotLocations),
            marker=7,
            s=15,
            alpha=0.7,
            c=red,
            zorder=3,
            label="knots",
        )
        eightrow.legend(loc=2, fontsize=8, bbox_to_anchor=(1.05, 1), borderaxespad=0.0)

        mean = np.absolute(
            imageMapOrderDF.loc[imageMapOrderDF["flagged_all_clipped"] == False, "sky_subtracted_flux"]
        ).mean()
        std = np.absolute(
            imageMapOrderDF.loc[imageMapOrderDF["flagged_all_clipped"] == False, "sky_subtracted_flux"]
        ).std()

        eightrow.set_ylim(-1000, 1000)
        eightrow.set_xlabel("wavelength (nm)", fontsize=10)
        eightrow.set_ylabel("residual", fontsize=10)

        # SUBTRACTED SKY RESIDUAL/ERROR PANEL
        ninerow.scatter(
            imageMapOrderDF.loc[
                (imageMapOrderDF["flagged_all_clipped"] == False) & (imageMapOrderDF["slit_position"] > 0),
                "wavelength",
            ].values,
            imageMapOrderDF.loc[
                (imageMapOrderDF["flagged_all_clipped"] == False) & (imageMapOrderDF["slit_position"] > 0),
                "sky_subtracted_flux_weighted",
            ].values,
            s=3,
            alpha=0.2,
            c="orange",
            zorder=1,
        )
        ninerow.scatter(
            imageMapOrderDF.loc[
                (imageMapOrderDF["flagged_all_clipped"] == False) & (imageMapOrderDF["slit_position"] < 0),
                "wavelength",
            ].values,
            imageMapOrderDF.loc[
                (imageMapOrderDF["flagged_all_clipped"] == False) & (imageMapOrderDF["slit_position"] < 0),
                "sky_subtracted_flux_weighted",
            ].values,
            s=3,
            alpha=0.2,
            c=blue,
            zorder=1,
        )
        ninerow.scatter(
            knotLocations,
            np.zeros_like(knotLocations),
            marker=7,
            s=15,
            alpha=0.7,
            c=red,
            zorder=3,
        )

        mean = np.absolute(
            imageMapOrderDF.loc[
                imageMapOrderDF["flagged_all_clipped"] == False,
                "sky_subtracted_flux_weighted",
            ]
        )[100:-100].mean()
        std = np.absolute(
            imageMapOrderDF.loc[
                imageMapOrderDF["flagged_all_clipped"] == False,
                "sky_subtracted_flux_weighted",
            ]
        )[100:-100].std()

        try:
            ninerow.set_ylim(mean - 10 * std, mean + 10 * std)
        except ValueError as e:
            self.log.debug(f"plot_sky_sampling: `ninerow.set_ylim(mean - 10 * std, mean +...` failed, continuing: {e}")

        ninerow.set_xlabel("wavelength (nm)", fontsize=10)
        ninerow.set_ylabel("residual (weighted)", fontsize=10)

        fig.suptitle(f"{self.arm} sky model: order {order}", fontsize=12, y=0.97)

        filename = self.filenameTemplate.replace(".fits", f"_SKYMODEL_QC_PLOTS_ORDER_{int(order)}.pdf")

        filePath = f"{self.qcDir}/{filename}"

        if self.debug:
            plt.show()
        save_qc_plot(filePath, bboxInches=None)
        plt.close("all")

        self.log.debug("completed the ``plot_sky_sampling`` method")
        return filePath

    def rolling_window_clipping(self, imageMapOrderDF, windowSize, sigma_clip_limit=5, max_iterations=10):
        """*clip pixels in a rolling wavelength window*

        **Key Arguments:**

        - ``imageMapOrderDF`` --  dataframe with various processed data for a given order
        - ``windowSize`` -- the window-size used to perform rolling window clipping (number of data-points)
        - ``sigma_clip_limit`` -- clip data values straying beyond this sigma limit. Default *5*
        - ``max_iterations`` -- maximum number of iterations when clipping

        The rolling windows run in wavelength order.
        For finite, distinct wavelengths, the result does not depend on the row order of the input (DY-1528).
        A VIS order with under 5% of its pixels clipped after 5 iterations retries with a lower limit.
        It does not retry when the clip already removes ``RETRY_NOISE_SHARE_FRACTION`` of the Gaussian noise share.

        **Return:**

        - ``imageMapOrderDF`` -- image order dataframe with 'clipped' == True for those pixels that have been clipped via rolling window clipping
            - a new dataframe, stable-sorted by wavelength; each row keeps its own index
            - ``None`` for a VIS order that is too bright to model (DY-1285)
            - a warning names the order, and the caller skips sky subtraction for that order only

        **Usage:**

        ```python
        imageMapOrder = self.rolling_window_clipping(
            imageMapOrderDF=imageMapOrder,
            windowSize=23,
            sigma_clip_limit=4,
            max_iterations=10
        )
        ```
        """
        self.log.debug("starting the ``rolling_window_clipping`` method")

        import numpy as np

        isFiniteNumber = (
            isinstance(sigma_clip_limit, numbers.Real)
            and not isinstance(sigma_clip_limit, bool)
            and math.isfinite(sigma_clip_limit)
        )
        if not isFiniteNumber:
            raise ValueError(
                f"the sky-subtraction setting percentile_clipping_sigma must be a finite number, got {sigma_clip_limit}"
            )

        # THE ROLLING WINDOWS ARE WAVELENGTH WINDOWS, SO THEY MUST RUN IN WAVELENGTH ORDER WHATEVER THE INPUT ROW ORDER
        imageMapOrderDF = imageMapOrderDF.sort_values("wavelength", kind="stable")

        allPixels = len(imageMapOrderDF.index)
        order = imageMapOrderDF["order"].values[0]
        # THE PIXELS THE EDGE AND BAD-PIXEL FLAGS LEAVE FOR THE CLIP TO JUDGE
        judgedPixels = int((~imageMapOrderDF["flagged_all_clipped"].astype(bool)).sum())

        iteration = 0
        quantile = 0.3
        lastClipped = -1
        while iteration < max_iterations:
            iteration += 1
            # CALCULATE PERCENTILE SMOOTH DATA & RESIDUALS
            mask_clipped = imageMapOrderDF["flagged_all_clipped"] == True
            mask_object = imageMapOrderDF["flagged_object_clipped"] == True

            # RESETS
            imageMapOrderDF["flux_std"] = np.nan
            imageMapOrderDF["flux_upper_limit"] = np.nan
            imageMapOrderDF["flux_minus_smoothed_residual"] = np.nan
            imageMapOrderDF["flux_minus_smoothed_residual_std"] = np.nan
            imageMapOrderDF["flux_minus_smoothed_residual_upper_limit"] = np.nan

            if iteration <= 2:
                imageMapOrderDF["flux_percentile_smoothed"] = np.nan
                imageMapOrderDF.loc[~mask_clipped, "flux_percentile_smoothed"] = (
                    imageMapOrderDF.loc[~mask_clipped, "flux"]
                    .rolling(window=windowSize, center=True, closed="both")
                    .quantile(quantile)
                )

            imageMapOrderDF.loc[~mask_clipped, "flux_minus_smoothed_residual"] = (
                imageMapOrderDF.loc[~mask_clipped, "flux"]
                - imageMapOrderDF.loc[~mask_clipped, "flux_percentile_smoothed"]
            )

            # imageMapOrderDF.loc[~mask_clipped & ~mask_object, "flux_minus_smoothed_residual_std"] = (
            #     imageMapOrderDF.loc[~mask_clipped & ~mask_object, "flux_minus_smoothed_residual"]
            #     .rolling(window=windowSize * 10, center=True, min_periods=windowSize, closed="both")
            #     .std()
            # )

            imageMapOrderDF.loc[~mask_clipped, "flux_minus_smoothed_residual_std"] = (
                imageMapOrderDF.loc[~mask_clipped, "flux_minus_smoothed_residual"]
                .rolling(window=windowSize, center=True, closed="both")
                .std()
            )

            imageMapOrderDF.loc[~mask_clipped, "flux_minus_smoothed_residual_upper_limit"] = (
                imageMapOrderDF.loc[~mask_clipped, "flux_minus_smoothed_residual_std"] * sigma_clip_limit
            )

            imageMapOrderDF.loc[~mask_clipped, "flux_upper_limit"] = (
                imageMapOrderDF.loc[~mask_clipped, "flux_percentile_smoothed"]
                + imageMapOrderDF.loc[~mask_clipped, "flux_minus_smoothed_residual_upper_limit"]
            )

            # NOW CLIP THE OBJECT PIXELS
            masked = imageMapOrderDF.loc[~mask_clipped, "flux"] > imageMapOrderDF.loc[~mask_clipped, "flux_upper_limit"]
            imageMapOrderDF.loc[(~mask_clipped & ~mask_object & masked), "flagged_object_clipped"] = True

            # RESET MASKS
            mask_object = imageMapOrderDF["flagged_object_clipped"] == True
            imageMapOrderDF.loc[(mask_object), "flagged_all_clipped"] = True
            mask_clipped = imageMapOrderDF["flagged_all_clipped"] == True

            # masked = (
            #     imageMapOrderDF.loc[~mask_clipped & ~mask_object, "flux"]
            #     < imageMapOrderDF.loc[~mask_clipped & ~mask_object, "flux_percentile_smoothed"]
            #     - 1.0 * imageMapOrderDF.loc[~mask_clipped & ~mask_object, "flux_std"]
            # )
            # imageMapOrderDF.loc[(~mask_clipped & ~mask_object & masked), "flagged_object_clipped"] = True

            totalClipped = len(imageMapOrderDF.loc[(imageMapOrderDF["flagged_object_clipped"] == True)].index)
            percent = (float(totalClipped) / float(allPixels)) * 100.0
            # print(f"ORDER {order}: iteration {iteration} - {totalClipped} pixels clipped in total = {percent:1.1f}%")

            if totalClipped == lastClipped:
                # print("NO CHANGE IN CLIPPED PIXELS - STOPPING ITERATIONS")
                break
            lastClipped = totalClipped

            if self.debug and True:
                # PLOT THE CLIPPED PIXELS IN EACH ITERATION
                self.plot_order_skymodel_fitting_quicklook(
                    imageMapOrderDF,
                    None,
                    title=f"clipping pixels containing object flux\niteration {iteration} - {percent:1.1f}% clipped",
                )

            if self.arm.upper() == "VIS" and iteration == 5 and percent < 5:
                if imageMapOrderDF.loc[~mask_clipped, "flux_percentile_smoothed"].mean() > BRIGHT_ORDER_SKY_LIMIT:
                    self.log.warning(
                        f"ORDER {order}: OBJECT IS LIKELY VERY BRIGHT - SKIPPING SKY-SUBTRACTION FOR THIS ORDER"
                    )
                    return None
                retrySigma = round(sigma_clip_limit - RETRY_SIGMA_STEP, RETRY_SIGMA_DECIMALS)
                noiseClipped = _gaussian_clip_share(sigma_clip_limit, quantile) * judgedPixels
                if totalClipped >= RETRY_NOISE_SHARE_FRACTION * noiseClipped:
                    # THE CLIP ALREADY REMOVES ABOUT HALF WHAT SKY NOISE WOULD: A LOWER LIMIT CUTS THE NOISE TAIL
                    self.log.debug(f"ORDER {order}: CLIPPING REMOVES THE SKY NOISE TAIL - NOT RETRYING")
                elif retrySigma < MIN_CLIP_SIGMA:
                    self.log.warning(
                        f"ORDER {order}: OBJECT CLIPPING IS AT OR BELOW THE MINIMUM SIGMA LIMIT OF {MIN_CLIP_SIGMA} "
                        "WITH UNDER 5% OF PIXELS CLIPPED - NOT RETRYING"
                    )
                else:
                    imageMapOrderDF["flagged_object_clipped"] = False
                    self._rebuild_all_clipped_flag(imageMapOrderDF)
                    sigma_clip_limit = retrySigma
                    if quantile > 0.1:
                        quantile -= 0.05
                    iteration = 0
                    # THE RETRY STARTS FROM NOTHING CLIPPED, SO AN EQUAL COUNT IS NOT CONVERGENCE
                    lastClipped = -1
                # if iteration == max_iterations:
                #     totalClipped = len(imageMapOrderDF.loc[(imageMapOrderDF["flagged_object_clipped"] == True)].index)
                #     percent = (float(totalClipped) / float(allPixels)) * 100.0
                #     if percent > 70:
                #         print("FIXING PERCENT > 70")
                #         imageMapOrderDF["flagged_object_clipped"] = False
                #         windowSize = windowSize + 1
                #         iteration = 0

        totalClipped = len(imageMapOrderDF.loc[(imageMapOrderDF["flagged_object_clipped"] == True)].index)
        percent = (float(totalClipped) / float(allPixels)) * 100.0

        percent = (float(totalClipped) / float(allPixels)) * 100.0
        self.log.print(f"\tORDER {order}: {totalClipped} pixels clipped in total = {percent:1.1f}%)")

        if percent > 85.0:
            imageMapOrderDF["flagged_object_clipped"] = False
            self._rebuild_all_clipped_flag(imageMapOrderDF)
            self.log.warning(
                f"ORDER {order}: More than 85% of pixels flagged to be clipped ({percent:1.1f}%). Clipping 0% instead."
            )

        std = imageMapOrderDF.loc[
            imageMapOrderDF["flagged_all_clipped"] == False,
            "flux_minus_smoothed_residual",
        ].std()
        imageMapOrderDF["residual_global_sigma"] = imageMapOrderDF["flux_minus_smoothed_residual"] / std

        self.log.debug("completed the ``rolling_window_clipping`` method")
        return imageMapOrderDF

    def _rebuild_all_clipped_flag(self, imageMapOrderDF):
        """*recompute ``flagged_all_clipped`` as the union of the edge, bad-pixel and object clipping flags*

        Call this after resetting ``flagged_object_clipped``.
        Released pixels are then no longer excluded from the sky fit.
        Before and during rolling-window clipping, ``flagged_all_clipped`` is set only from these three flags.
        No other exclusion is lost.

        **Key Arguments:**

        - ``imageMapOrderDF`` -- order dataframe carrying the component flag columns. Updated in place.
            - ``flagged_edge_clipped``, ``flagged_bad_pixel_clipped`` and ``flagged_object_clipped`` are all required
                - a missing column raises a ``KeyError``
        """
        imageMapOrderDF["flagged_all_clipped"] = (
            imageMapOrderDF["flagged_edge_clipped"]
            | imageMapOrderDF["flagged_bad_pixel_clipped"]
            | imageMapOrderDF["flagged_object_clipped"]
        )

    @staticmethod
    def _read_noise(headerValue, defaultRon, log):
        """*return the read noise (e-) for the sky-fit noise model: the frame's header value, else the default*

        **Key Arguments:**

        - ``headerValue`` -- the frame's read-noise keyword value, or ``None`` when the keyword is missing
        - ``defaultRon`` -- the detector-parameter read noise (e-)
        - ``log`` -- logger

        **Return:**

        - ``ron`` -- the header value when it is a finite, positive number; otherwise ``defaultRon``.
          A header value that is present but unusable logs a warning
        """
        import numpy as np

        try:
            # A BOOLEAN WOULD CONVERT TO A READ NOISE OF 0 OR 1
            ron = math.nan if isinstance(headerValue, (bool, np.bool_)) else float(headerValue)
        except (TypeError, ValueError):
            ron = math.nan
        if math.isfinite(ron) and ron > 0:
            return ron
        if headerValue is not None:
            log.warning(
                f"The frame's read noise ({headerValue!r}) is not a positive number; "
                f"the sky fit uses the detector default of {defaultRon} e-."
            )
        # THE RECIPES HOLD THE DEFAULT AS AN ASTROPY QUANTITY IN ELECTRONS, THE LOOKUP AS A PLAIN FLOAT
        return float(getattr(defaultRon, "value", defaultRon))

    @staticmethod
    def _inverse_noise_weights(skyModel, ron, flat=None, ndit: int = 1):
        """*return the B-spline sky-fit weights, 1/σ, from a noise model of the sky (DY-1282)*

        σ² = (max(skyModel, 0) + ron²) / NDIT, because the frame is the mean of NDIT integrations of ``ron``
        each (DY-2323). The weights come from a model of the sky, never from the measured flux, so they do not
        correlate with the noise in each pixel and cannot bias the fit.

        The fit runs on flat-fielded flux. A pixel with master flat ``f`` collected ``f`` times the sky in
        electrons, so its σ² = (max(skyModel, 0) · f + ron²) / (f² · NDIT) and its weight is
        sqrt(NDIT) · f / sqrt(max(skyModel, 0) · f + ron²). A low flat therefore gives a low weight (DY-1517).

        **Key Arguments:**

        - ``skyModel`` -- array of model sky values (e-), one per pixel. NaN and -inf are treated as 0
        - ``ron`` -- the detector read noise (e-), finite and positive
        - ``flat`` -- array of master flat values, one per pixel. A flat that is not finite and positive gives a
          weight of 0. Default *None*, which applies no flat
        - ``ndit`` -- the number of integrations the frame averages (``ndit.read_ndit``). NDIT 1 gives the
          weights of the model without NDIT, bit for bit. Default *1*

        **Return:**

        - ``weights`` -- numpy array of finite, non-negative weights, one per pixel; a +inf model sky gives 0
        """
        import numpy as np

        from soxspipe.commonutils.ndit import scale_by_sqrt_ndit

        skyModel = np.nan_to_num(np.asarray(skyModel, dtype=float), nan=0.0, posinf=np.inf, neginf=0.0)
        positiveSky = np.clip(skyModel, 0.0, None)
        if flat is None:
            weights = 1.0 / np.sqrt(positiveSky + ron**2)
        else:
            flat = np.asarray(flat, dtype=float)
            isUsable = np.isfinite(flat) & (flat > 0)
            usableFlat = np.where(isUsable, flat, 1.0)
            weights = np.where(isUsable, usableFlat / np.sqrt(positiveSky * usableFlat + ron**2), 0.0)
        return scale_by_sqrt_ndit(weights, ndit)

    @staticmethod
    def _raw_flux_sky(imageMapOrder, tck):
        """*the sky of a fitted spline in the raw-flux units of the pixels, spline × ``slit_normalisation_ratio``*

        **Key Arguments:**

        - ``imageMapOrder`` -- order dataframe with ``wavelength`` and ``slit_normalisation_ratio`` columns
        - ``tck`` -- a spline fitted to ``flux / slit_normalisation_ratio``

        **Return:**

        - ``rawSky`` -- numpy array of the model sky, one value per pixel
        """
        spline = _evaluate_sky_spline(imageMapOrder["wavelength"].to_numpy(), tck)
        return spline * imageMapOrder["slit_normalisation_ratio"].to_numpy(dtype=float)

    def _fit_weights(self, imageMapOrder, rawSky):
        """*return the B-spline sky-fit weights of the fitted data, ``flux / slit_normalisation_ratio`` (DY-2152)*

        The noise model gives the weight of a pixel in raw-flux units. The fitted value is the flux divided by the
        ratio ``r``, so its noise is σ / r and its weight is ``r`` times the noise-model weight. With ``r`` = 1 the
        weights are the noise-model weights.

        **Key Arguments:**

        - ``imageMapOrder`` -- order dataframe with a ``slit_normalisation_ratio`` column and, when the map carries
          one, ``flat``
        - ``rawSky`` -- array of model sky values in raw-flux units, one per pixel; never the measured flux (DY-1282)

        **Return:**

        - ``weights`` -- numpy array of finite, non-negative weights, one per pixel
        """
        noiseWeights = self._inverse_noise_weights(rawSky, self.ron, self._flat_values(imageMapOrder), ndit=self.ndit)
        return noiseWeights * imageMapOrder["slit_normalisation_ratio"].to_numpy(dtype=float)

    @staticmethod
    def _flat_values(imageMapOrder):
        """*the master flat of each pixel of an order, or None when the map carries no flat*

        **Key Arguments:**

        - ``imageMapOrder`` -- dataframe of the pixels of one order

        **Return:**

        - ``flat`` -- numpy array of master flat values, or None without a ``flat`` column
        """
        if "flat" not in imageMapOrder.columns:
            return None
        return imageMapOrder["flat"].to_numpy(dtype=float)

    @staticmethod
    def _fill_nans_by_interpolation(values):
        """*replace the NaN values of a 1D array by linear interpolation over its other values*

        **Key Arguments:**

        - ``values`` -- 1D array. An array that is all NaN is returned as zeros

        **Return:**

        - ``filled`` -- a new array with no NaN values
        """
        import numpy as np

        filled = np.array(values, dtype=float)
        isNan = np.isnan(filled)
        if isNan.all():
            return np.zeros_like(filled)
        filled[isNan] = np.interp(np.flatnonzero(isNan), np.flatnonzero(~isNan), filled[~isNan])
        return filled

    def _spline_fit_samples(self, imageMapOrder, mask_all_clipped, starterKnots):
        """*return the wavelengths, fluxes and weights of the unclipped pixels, with the order-end anchors applied*

        **Key Arguments:**

        - ``imageMapOrder`` -- wavelength-sorted order dataframe with ``flux``, ``slit_normalisation_ratio``
          and ``weights`` columns
        - ``mask_all_clipped`` -- boolean series, True for the pixels left out of the fit
        - ``starterKnots`` -- the starter knots that bound the order-end anchor windows

        **Return:**

        - ``goodWl`` -- series of the unclipped wavelengths
        - ``goodFlux`` -- new array of the unclipped fluxes; the first and last carry the end-anchor values
        - ``goodWeights`` -- new array of the unclipped weights; the first and last carry ``ANCHOR_WEIGHT``
        """
        goodWl = imageMapOrder.loc[~mask_all_clipped, "wavelength"]
        goodFlux = (
            imageMapOrder.loc[~mask_all_clipped, "flux"]
            / imageMapOrder.loc[~mask_all_clipped, "slit_normalisation_ratio"]
        ).to_numpy(dtype=float, copy=True)
        goodWeights = imageMapOrder.loc[~mask_all_clipped, "weights"].to_numpy(dtype=float, copy=True)
        goodFlux[0], goodFlux[-1] = self._end_anchor_values(goodWl.values, goodFlux, starterKnots)
        goodWeights[0] = ANCHOR_WEIGHT
        goodWeights[-1] = ANCHOR_WEIGHT
        return goodWl, goodFlux, goodWeights

    def _flag_residual_outliers(self, imageMapOrder, tck, sigma):
        """*flag the unclipped pixels whose residual exceeds ``sigma`` times the noise, on both sides of the fit*

        The residual is measured from its rolling median over the neighbouring unclipped pixels in
        wavelength, so a misfit that neighbouring wavelengths share, such as a skyline that the current
        knots do not yet resolve, is left for knot insertion; an isolated outlier is flagged.
        The noise model is the one that weights the fit (DY-1282), σ² = max(sky, 0) + RON², with the sky taken as
        the model plus that local median residual. Once the knots resolve the sky, the local residual is near zero.
        The model and the residual are in the fitted space, ``flux / slit_normalisation_ratio``, so the noise model
        is given that sky times the ratio (raw-flux units) and its noise is divided by the ratio: the clip noise is
        1 / ``_fit_weights`` (DY-2152). With a ratio of 1 this is the noise of the sky itself.
        Where the neighbouring residuals scatter more than the noise model (a misfit that varies along the slit),
        their robust (MAD) scatter is used instead, so the clip does not hide that misfit from knot insertion.
        Flagged pixels get ``flagged_bspline_clipped`` and ``flagged_all_clipped`` (DY-1281). Each one also gets
        ``flagged_bspline_clipped_high``: True when it was clipped above the local fit, False when below (DY-2601).
        The column is only meaningful where ``flagged_bspline_clipped`` is True.

        **Key Arguments:**

        - ``imageMapOrder`` -- order dataframe. Updated in place.
        - ``tck`` -- the fitted spline
        - ``sigma`` -- the clipping limit, in units of the noise model

        **Return:**

        - ``newlyClipped`` -- boolean array, True for the pixels this call flagged
        """
        import numpy as np

        model = _evaluate_sky_spline(imageMapOrder["wavelength"].to_numpy(), tck)
        residual = (imageMapOrder["flux"] / imageMapOrder["slit_normalisation_ratio"]).to_numpy(dtype=float) - model
        isUnclipped = ~imageMapOrder["flagged_all_clipped"].to_numpy(dtype=bool)
        localResidual, localScatter = _local_residual_and_scatter(residual, isUnclipped)
        noise = self._residual_clip_noise(imageMapOrder, model, localResidual, localScatter)
        # A NAN RESIDUAL COMPARES FALSE, SO IT IS NEVER FLAGGED HERE
        deviation = residual - localResidual
        newlyClipped = isUnclipped & (np.abs(deviation) > sigma * noise)
        imageMapOrder.loc[newlyClipped, "flagged_bspline_clipped"] = True
        imageMapOrder.loc[newlyClipped, "flagged_all_clipped"] = True
        # THE DIRECTION OF THE CLIP ITSELF: ONLY A PIXEL CLIPPED ABOVE THE SKY IS MASKED IN SKYSUB (DY-2601)
        if "flagged_bspline_clipped_high" not in imageMapOrder.columns:
            imageMapOrder["flagged_bspline_clipped_high"] = False
        imageMapOrder.loc[newlyClipped, "flagged_bspline_clipped_high"] = deviation[newlyClipped] > 0
        return newlyClipped

    def _residual_clip_noise(self, imageMapOrder, model, localResidual, localScatter):
        """*the noise the residual clip compares each pixel's deviation with, in the fitted space (DY-1282, DY-2152)*

        **Key Arguments:**

        - ``imageMapOrder`` -- order dataframe with a ``slit_normalisation_ratio`` column
        - ``model`` -- the spline evaluated at every pixel
        - ``localResidual`` -- the local median residual at every pixel
        - ``localScatter`` -- the local robust scatter of the residual at every pixel

        **Return:**

        - ``noise`` -- the larger of the noise model of the local sky and the local scatter, one value per pixel
        """
        import numpy as np

        # THE NOISE OF THE LOCAL SKY, NOT OF A MODEL THAT MAY NOT YET RESOLVE A SKYLINE
        ratio = imageMapOrder["slit_normalisation_ratio"].to_numpy(dtype=float)
        noise = 1.0 / self._fit_weights(imageMapOrder, (model + localResidual) * ratio)
        # A MISFIT THAT VARIES ALONG THE SLIT (E.G. A SMALL WAVELENGTH ERROR ON A SKYLINE FLANK) SCATTERS THE
        # NEIGHBOURS TOO; THE CLIP NEVER CUTS INSIDE THAT SCATTER, AND NEVER INSIDE THE NOISE MODEL
        return np.fmax(noise, localScatter)

    def _flag_prefit_clipped_outliers(self, imageMapOrder, tck):
        """*flag the pixels the pre-fit clip removed off the object that lie far above the final sky model (DY-2622)*

        The rolling-percentile clip removes most cosmic-ray pixels before the fit (``flagged_object_clipped``), so
        the residual clip, which tests only the fitted pixels, never sees them. This step tests them once against the
        final spline, with the residual clip's rule (``_flag_residual_outliers``), on the high side only. The local
        median residual and scatter of a tested pixel are interpolated in wavelength from those of the fitted pixels.
        The flux is taken without the object-wing model when the order has one, the flux the final spline was fitted
        to. The tested pixels are those of ``_prefit_clipped_candidates``, which keeps the order's own object out
        (``_order_object_centre``, DY-2651). The step does not refit: the sky model is unchanged. Pixels that fail get
        ``flagged_prefit_clipped_high``, which ``_mask_high_sky_fit_outliers`` writes to the mask.

        **Key Arguments:**

        - ``imageMapOrder`` -- the fitted order dataframe. Updated in place.
        - ``tck`` -- the final spline of the order

        **Return:**

        - ``isFlagged`` -- boolean array, True for the pixels this call flagged
        """
        import numpy as np

        isFlagged = np.zeros(len(imageMapOrder.index), dtype=bool)
        imageMapOrder["flagged_prefit_clipped_high"] = isFlagged
        if not self.objectSlitRanges:
            return isFlagged

        wavelength = imageMapOrder["wavelength"].to_numpy(dtype=float)
        model = _evaluate_sky_spline(wavelength, tck)
        ratio = imageMapOrder["slit_normalisation_ratio"].to_numpy(dtype=float)
        objectCentre = self._order_object_centre(imageMapOrder, model, ratio)
        isCandidate = self._prefit_clipped_candidates(imageMapOrder, wavelength, objectCentre)
        isFitted = ~imageMapOrder["flagged_all_clipped"].to_numpy(dtype=bool)
        if not isCandidate.any() or not isFitted.any():
            return isFlagged

        wings = (
            imageMapOrder["object_wing_model"].to_numpy(dtype=float) if "object_wing_model" in imageMapOrder else 0.0
        )
        # THE RESIDUAL CLIP'S OWN LIMIT; NO SETTING OF ITS OWN (DY-2622)
        sigma = self.recipeSettings["sky-subtraction"]["bspline_fitting_residual_clipping_sigma"]
        # AFTER THE OBJECT-WING REFIT THE FINAL SPLINE IS FITTED TO THE FLUX MINUS THE WING MODEL, WHILE THE flux
        # COLUMN HOLDS THE REAL FLUX: THE WINGS ARE TAKEN OFF SO THEY ARE NOT MISTAKEN FOR AN EXCESS ABOVE THE SKY
        residual = (imageMapOrder["flux"].to_numpy(dtype=float) - wings) / ratio - model
        localResidual, localScatter = _local_residual_and_scatter(residual, isFitted)
        # A TESTED PIXEL TAKES THE LOCAL VALUES INTERPOLATED IN WAVELENGTH FROM THE FITTED PIXELS
        byWavelength = np.argsort(wavelength[isFitted], kind="stable")
        fittedWavelength = wavelength[isFitted][byWavelength]
        localResidual = np.where(
            isCandidate, np.interp(wavelength, fittedWavelength, localResidual[isFitted][byWavelength]), localResidual
        )
        localScatter = np.where(
            isCandidate, np.interp(wavelength, fittedWavelength, localScatter[isFitted][byWavelength]), localScatter
        )
        noise = self._residual_clip_noise(imageMapOrder, model, localResidual, localScatter)
        # HIGH SIDE ONLY: A PIXEL FAR ABOVE THE SKY IS A COSMIC RAY; A NAN RESIDUAL COMPARES FALSE
        isFlagged = isCandidate & (residual - localResidual > sigma * noise)
        imageMapOrder["flagged_prefit_clipped_high"] = isFlagged
        self.log.info(
            f"\t\t{int(isFlagged.sum())} of {int(isCandidate.sum())} pixels clipped before the fit of order "
            f"{imageMapOrder['order'].values[0]} lie more than {sigma} sigma above the final sky model.\n"
        )
        return isFlagged

    def _order_object_centre(self, imageMapOrder, model, ratio):
        """*the slit position of the object in this order: the peak of its median profile above the sky (DY-2651)*

        The object slit ranges come from all orders together, but the object sits at a different slit position in
        each order, so the order's own centre is found here. The profile is the flux, object wings included, minus
        the final sky model, over the pixels that are not edge-clipped or bad.

        **Key Arguments:**

        - ``imageMapOrder`` -- the fitted order dataframe
        - ``model`` -- the final sky spline at every pixel
        - ``ratio`` -- the slit normalisation ratio of every pixel

        **Return:**

        - ``centre`` -- the slit position in arcsec of the brightest profile bin. NaN when no bin has enough pixels
        """
        import numpy as np

        from soxspipe.commonutils.object_wing_model import profile_peak

        slitPosition = imageMapOrder["slit_position"].to_numpy(dtype=float)
        residual = imageMapOrder["flux"].to_numpy(dtype=float) / ratio - model
        isUsable = (
            ~imageMapOrder["flagged_edge_clipped"].to_numpy(dtype=bool)
            & ~imageMapOrder["flagged_bad_pixel_clipped"].to_numpy(dtype=bool)
            & np.isfinite(slitPosition)
            & np.isfinite(residual)
        )
        if not isUsable.any():
            return float("nan")
        return profile_peak(slitPosition[isUsable], residual[isUsable])

    def _prefit_clipped_candidates(self, imageMapOrder, wavelength, objectCentre):
        """*the pixels the pre-fit clip removed that ``_flag_prefit_clipped_outliers`` tests (DY-2622)*

        Only pixels outside every object slit range that ``clip_object_slit_positions`` found are tested, because the
        object flag also holds the object trace. With no object range found (or no aggressive masking), nothing is
        tested, since an undetected object may sit anywhere. The ranges come from all orders together, so pixels
        within ``FAR_SLIT_ARCSEC`` of the order's own object centre, where the object-wing model allows object light,
        are not tested either; with no centre, nothing is tested (DY-2651). Pixels in a host-line window, edge-clipped
        and bad pixels, pixels with no slit position, and pixels the residual clip already flagged are not tested.

        **Key Arguments:**

        - ``imageMapOrder`` -- the fitted order dataframe with the component clipping flags
        - ``wavelength`` -- the wavelength of each row, as a numpy array
        - ``objectCentre`` -- the order's object centre in arcsec, from ``_order_object_centre``

        **Return:**

        - ``isCandidate`` -- boolean array, True for the pixels to test
        """
        import numpy as np

        from soxspipe.commonutils.host_line_mask import host_line_pixel_mask
        from soxspipe.commonutils.object_wing_model import FAR_SLIT_ARCSEC

        slitPosition = imageMapOrder["slit_position"].to_numpy(dtype=float)
        if np.isnan(objectCentre):
            return np.zeros(slitPosition.shape, dtype=bool)
        # A NAN SLIT POSITION COMPARES FALSE HERE AND IS DROPPED BY THE isfinite TERM BELOW
        isInObject = np.abs(slitPosition - objectCentre) <= FAR_SLIT_ARCSEC
        for lower, upper in self.objectSlitRanges:
            isInObject |= (slitPosition >= lower) & (slitPosition <= upper)
        return (
            imageMapOrder["flagged_object_clipped"].to_numpy(dtype=bool)
            & ~imageMapOrder["flagged_edge_clipped"].to_numpy(dtype=bool)
            & ~imageMapOrder["flagged_bad_pixel_clipped"].to_numpy(dtype=bool)
            & ~imageMapOrder["flagged_bspline_clipped"].to_numpy(dtype=bool)
            & np.isfinite(slitPosition)
            & ~isInObject
            & ~host_line_pixel_mask(wavelength, self.hostLineWindows)
        )

    def _clip_residual_outliers_and_refit(self, imageMapOrder, tck, allKnots, starterKnots, sigma):
        """*refit without the residual outliers, then clip and refit with the same knots until none is new (DY-1281)*

        Cosmic-ray residuals, object wings and cold pixels all pull an unclipped spline.
        The pixels already flagged ``flagged_bspline_clipped`` (by the clip after the last knot-growth fit)
        are still in ``tck``, so the first pass refits without them. Each later pass flags the outliers of the
        current fit and refits. As in every fit, the weights come from the noise of the previous model.
        The passes stop when a pass flags no new pixel, or after ``BSPLINE_CLIP_MAX_PASSES`` refits,
        so the returned spline is always fitted without every flagged pixel.
        A refit that FITPACK cannot make, or reports as poor, is not applied: the flags it was made for are
        removed and the previous spline is kept.

        **Key Arguments:**

        - ``imageMapOrder`` -- wavelength-sorted order dataframe. Its clipping flags and ``weights`` are
          updated in place.
        - ``tck`` -- the fitted spline
        - ``allKnots`` -- the interior knots of ``tck``
        - ``starterKnots`` -- the starter knots that bound the order-end anchor windows
        - ``sigma`` -- the clipping limit, in units of the noise model

        **Return:**

        - ``tck`` -- the spline fitted to the pixels left after clipping
        - ``allKnots`` -- its interior knots
        """
        import scipy.interpolate as ip

        order = imageMapOrder["order"].values[0]
        notYetRefit = imageMapOrder["flagged_bspline_clipped"].to_numpy(dtype=bool, copy=True)
        refits = 0
        while notYetRefit.any():
            # THE WEIGHTS OF THIS REFIT COME FROM THE FIT BEFORE IT, AS IN EVERY FIT (DY-1282)
            imageMapOrder["weights"] = self._fit_weights(imageMapOrder, self._raw_flux_sky(imageMapOrder, tck))
            mask_all_clipped = imageMapOrder["flagged_all_clipped"].astype(bool)
            if int((~mask_all_clipped).sum()) <= self.bspline_order:
                ier, msg = POOR_FITPACK_IER, "too few unclipped pixels left to fit"
            else:
                goodWl, goodFlux, goodWeights = self._spline_fit_samples(imageMapOrder, mask_all_clipped, starterKnots)
                refitKnots = self._drop_knots_without_samples(allKnots, goodWl.values, order)
                try:
                    refitTck, _, ier, msg = ip.splrep(
                        goodWl, goodFlux, t=refitKnots, k=self.bspline_order, w=goodWeights, full_output=True
                    )
                except (ValueError, TypeError, RuntimeError) as e:
                    ier, msg = POOR_FITPACK_IER, str(e)
            if ier >= POOR_FITPACK_IER:
                imageMapOrder.loc[notYetRefit, "flagged_bspline_clipped"] = False
                imageMapOrder.loc[notYetRefit, "flagged_all_clipped"] = False
                self.log.warning(
                    f"\t\tThe sky refit without {int(notYetRefit.sum())} residual outliers of order {order} "
                    f"failed (FITPACK: {msg}). Keeping the fit that includes them.\n"
                )
                break
            tck, allKnots = refitTck, refitKnots
            refits += 1
            if refits >= BSPLINE_CLIP_MAX_PASSES:
                break
            notYetRefit = self._flag_residual_outliers(imageMapOrder, tck, sigma)

        self.log.info(
            f"\t\tResidual clipping flagged {int(imageMapOrder['flagged_bspline_clipped'].sum())} pixels "
            f"of order {order} at {sigma} sigma.\n"
        )
        return tck, allKnots

    @staticmethod
    def _check_order_has_usable_sky(imageMapOrder, isClipped):
        """*stop the fit of an order with no usable sky pixels, with an error that names the order (DY-2773)*

        **Key Arguments:**

        - ``imageMapOrder`` -- single order dataframe, as given to ``fit_bspline_curve_to_sky``
        - ``isClipped`` -- boolean series, True for each pixel left out of the fit

        **Raises:**

        - ``ValueError`` -- if no unmasked pixel has a flux, or too few are left for the rolling windows to have
          measured the noise of the order anywhere
        """
        import numpy as np

        isUsable = ~isClipped & np.isfinite(imageMapOrder["flux"])
        hasNoise = np.isfinite(imageMapOrder["residual_windowed_std"]).any()
        if isUsable.any() and hasNoise:
            return
        order = int(imageMapOrder["order"].iloc[0])
        raise ValueError(
            f"order {order} has no usable sky pixels, or too few to fit its sky: {int(isUsable.sum())} of "
            f"{len(imageMapOrder)} are left after masking. The usual cause is a calibration frame that masks the "
            "whole order: check the bad pixels (`QUAL`) of this order in the master dark and master flat."
        )

    def fit_bspline_curve_to_sky(self, imageMapOrder):
        """*fit a single-order univariate bspline to the unclipped sky pixels (wavelength vs flux)*

        **Key Arguments:**

        - ``imageMapOrder`` -- single order dataframe, containing sky flux with object(s) and CRHs removed
        - ``order`` -- the order number

        **Return:**

        - ``imageMapOrder`` -- same `imageMapOrder` as input but now with `sky_model` (bspline fit of the sky) and `sky_subtracted_flux` columns
        - ``tck`` -- the fitted bspline components. t for knots, c of coefficients, k for order

        **Raises:**

        - ``ValueError`` -- if the order has no usable sky pixels, naming the order (DY-2773)
        - ``ValueError`` -- if FITPACK cannot fit the spline (for example, too many knots for the number of data points)
        - ``ValueError`` -- if FITPACK reports a poor fit (``ier`` of 10 or more, which includes 50)
          on the first iteration, as there is no earlier fit to revert to
            - on a later iteration a poor fit does not raise: the last good spline and its knots are returned

        **Usage:**

        ```python
        imageMapOrder, tck = self.fit_bspline_curve_to_sky(
            imageMapOrder
        )
        ```

        """
        self.log.debug("starting the ``fit_bspline_curve_to_sky`` method")

        import numpy as np
        import scipy.interpolate as ip

        # CAN NOT ADD ANOTHER KNOT TO A GROUP OF DATA POINTS SMALLER THAN min_points_per_knot
        min_points_per_knot = self.recipeSettings["sky-subtraction"]["min_points_per_knot"]
        # WHEN REFINING THE BSPLINE FIT, USE THIS SIGMA FOR CLIPPING
        bsplineSigma = self.recipeSettings["sky-subtraction"]["bspline_fitting_residual_clipping_sigma"]
        # NUMBER OF ITERATIONS USED TO FIT THE BSPLINE
        bsplineIterations = self.recipeSettings["sky-subtraction"]["bspline_iteration_limit"]

        # SORT BY COLUMN NAME
        imageMapOrder.sort_values(by=["wavelength"], inplace=True, kind="stable")
        order = imageMapOrder["order"].values[0]

        # CREATE ARRAYS NEEDED FOR BSPLINE FITTING
        mask_all_clipped = imageMapOrder["flagged_all_clipped"].eq(True)
        self._check_order_has_usable_sky(imageMapOrder, mask_all_clipped)
        goodWl = imageMapOrder.loc[~mask_all_clipped, "wavelength"]

        # REPLACE NANS IN residual_windowed_std
        data = imageMapOrder["residual_windowed_std"].values
        mask = np.isnan(data)
        data[mask] = np.interp(np.flatnonzero(mask), np.flatnonzero(~mask), data[~mask])
        imageMapOrder["residual_windowed_std"] = data

        # THE FIRST FIT IS WEIGHTED BY THE ROLLING-PERCENTILE SKY; EACH LATER FIT BY THE PREVIOUS FIT (DY-1282).
        # noiseModelSky IS ALWAYS THE RAW-FLUX SKY: THE PERCENTILE-SMOOTHED FLUX FIRST, THE SPLINE TIMES THE RATIO AFTER
        noiseModelSky = self._fill_nans_by_interpolation(imageMapOrder["flux_percentile_smoothed"].values)

        # THE RATIO IS 1 UNLESS THE FLAT-DERIVED ALONG-SLIT ILLUMINATION IS ON (DY-2147)
        imageMapOrder["slit_normalisation_ratio"] = self._slit_normalisation_ratio(imageMapOrder)

        # FOR WEIGHTED BSPLINES WE ONLY NEED *INTERIOR* KNOTS (DON'T GO BEYOND RANGE OF DATA)
        # CAN'T HAVE MORE KNOTS THAN DATA POINTS
        # THE STARTER KNOTS ARE A COARSE SEED; EVERY LATER KNOT IS PLACED BY THE DATA (THE SKYLINE RULE AND THE
        # NOISE-GATED SPLIT, DY-2505)
        if self.arm.upper() == "NIR":
            starterPointsPerKnot = 300
        else:
            starterPointsPerKnot = 1000

        if self.binx > 1:
            starterPointsPerKnot /= self.binx
        if self.biny > 1:
            starterPointsPerKnot /= self.biny

        if self.debug:
            print(f"min_points_per_knot: {min_points_per_knot}, order: {order}")
            print(f"starterPointsPerKnot: {starterPointsPerKnot}, order: {order}")

        starterPointsPerKnot = int(starterPointsPerKnot)
        structureMinPoints = self._structure_min_points(imageMapOrder, ~mask_all_clipped, min_points_per_knot)

        n_interior_knots = int(goodWl.values.shape[0] / starterPointsPerKnot)
        # QUANTILE SPACES - i.e. PERCENTAGE VALUES TO PLACE THE KNOTS, FROM 0-1, ALONG WAVELENGTH RANGE
        qs = np.linspace(0, 1, n_interior_knots + 2)[1:-1]
        starterKnots = np.quantile(goodWl, qs)

        if self.debug:
            print("starter knot count", len(starterKnots))

        extraKnots = np.array([])
        iterationCount = -3
        residualFloor = np.nan

        # CLIP NAN FLUX
        imageMapOrder.loc[imageMapOrder["flux"].isnull(), "flagged_all_clipped"] = True
        mask_all_clipped = imageMapOrder["flagged_all_clipped"].eq(True)
        # THE PIXELS CLIPPED BEFORE THE FIT; THE RESIDUAL CLIP ADDS TO THESE AFRESH AFTER EACH FIT (DY-1281)
        mask_clipped_before_fit = mask_all_clipped.to_numpy(dtype=bool, copy=True)
        if "flagged_bspline_clipped" not in imageMapOrder.columns:
            imageMapOrder["flagged_bspline_clipped"] = False

        # THE STARTER GRID STAYS AS THE COARSE BASE; RETIRING IT LEAVES LINE-FREE ORDERS TOO FEW KNOTS (DY-2505)
        baseKnots = starterKnots
        lastExtraKnotCount = -1
        tck_previous = None
        allKnotsPrevious = None
        while iterationCount < bsplineIterations:
            iterationCount += 1

            if tck_previous is not None:
                noiseModelSky = self._raw_flux_sky(imageMapOrder, tck_previous)
            imageMapOrder["weights"] = self._fit_weights(imageMapOrder, noiseModelSky)

            goodWl, goodFlux, goodWeights = self._spline_fit_samples(imageMapOrder, mask_all_clipped, starterKnots)

            if self.debug:
                print("base knot count", len(baseKnots), iterationCount)
                print("extra knot count", len(extraKnots), iterationCount)

            allKnots = np.sort(np.concatenate((extraKnots, baseKnots)))

            if self.debug:
                print("total knot count", len(allKnots), iterationCount)

            if iterationCount > 1:
                # POTENTIAL NEW KNOTS PLACED HALF WAY BETWEEN ADJACENT CURRENT KNOTS
                meanResiduals = []

                # FIND ALL EXISTING KNOTS THAT ARE IN THE NOISE
                nosiyRegionMask = imageMapOrder["flagged_noisy_region"] == True
                df = imageMapOrder.loc[~mask_all_clipped & nosiyRegionMask]
                allKnots = self._prune_knots_in_noise(allKnots, df["wavelength"].values, order)

                # GROUP ALL DATA POINTS BETWEEN KNOTS
                nosiyRegionMask = imageMapOrder["flagged_noisy_region"] == True
                df = imageMapOrder.loc[~mask_all_clipped & ~nosiyRegionMask]
                ind = np.digitize(df["wavelength"], allKnots)

                ## GROUP ALL UNCLIPPED DATA POINTS BETWEEN KNOTS WHERE THERE ARE SKYLINES
                group = imageMapOrder.loc[~mask_all_clipped & ~nosiyRegionMask].groupby(ind)

                ## ANY GROUPS WITH A MEAN > 0 WILL CONTAIN HIGH RESIDUALS SOMEWHERE
                meanResiduals = group["sky_local_vs_global"].mean()
                summedResiduals = group["sky_local_vs_global"].sum()

                counts = group.size()
                index = group.indices.keys()
                potentialNewKnots2 = group["wavelength"].mean() - group["wavelength"].std()
                potentialNewKnots3 = group["wavelength"].mean() + group["wavelength"].std()

                mask = counts < min_points_per_knot
                meanResiduals[mask] = -100000

                meanResiduals = np.array(meanResiduals)

                mask = np.ma.masked_where((meanResiduals > 0) & (summedResiduals > 9), meanResiduals).mask
                # ELSE ADD NEW KNOT IF ABOVE FLOOR
                for nk in [potentialNewKnots2, potentialNewKnots3]:
                    nk = np.ma.compressed(np.ma.masked_array(np.array(nk), ~mask))
                    allKnots = np.sort(np.concatenate((nk, allKnots)))
                    extraKnots = np.sort(np.concatenate((nk, extraKnots)))

            if iterationCount >= STRUCTURE_START_ITERATION and tck_previous is not None:
                structureKnots = self._structure_knots(
                    imageMapOrder, ~mask_all_clipped, tck_previous, allKnots, structureMinPoints
                )
                allKnots = np.sort(np.concatenate((structureKnots, allKnots)))
                extraKnots = np.sort(np.concatenate((structureKnots, extraKnots)))

            knotsBeforeDrop = allKnots
            allKnots = self._drop_knots_without_samples(allKnots, goodWl.values, order)
            # A DROPPED EXTRA KNOT LEAVES extraKnots TOO, SO RE-PROPOSING IT LATER DOES NOT COUNT AS A NEW KNOT
            droppedKnots = np.setdiff1d(knotsBeforeDrop, allKnots)
            extraKnots = np.setdiff1d(np.unique(extraKnots[np.isfinite(extraKnots)]), droppedKnots)

            try:
                tck, fp, ier, msg = ip.splrep(
                    goodWl,
                    goodFlux,
                    t=allKnots,
                    k=self.bspline_order,
                    w=goodWeights,
                    full_output=True,
                )
            except (ValueError, TypeError, RuntimeError) as e:
                self.log.debug(f"fit_bspline_curve_to_sky: `tck, fp, ier, msg = ip.splrep(...` failed, continuing: {e}")
                raise ValueError(
                    f"BSpline fit failed for order {order} on iteration {iterationCount}. Possibly too many knots ({len(allKnots)}) for the number of data points ({goodWl.values.shape[0]})."
                )
            t, c, k = tck

            if ier >= POOR_FITPACK_IER:
                if tck_previous is None:
                    raise ValueError(
                        f"BSpline fit failed for order {order} on iteration {iterationCount}. "
                        f"FITPACK reported ier={ier}: {msg}"
                    )
                self.log.info(
                    f"\t\tpoor fit on iteration {iterationCount} for order {imageMapOrder['order'].values[0]}. Reverting to last iteration.\n"
                )
                tck = tck_previous
                allKnots = allKnotsPrevious
                break
            tck_previous = tck
            allKnotsPrevious = allKnots

            # TWO-SIDED RESIDUAL CLIP AFTER EACH FIT; THE NEXT ITERATION REFITS WITHOUT THE CLIPPED PIXELS (DY-1281).
            # THE CLIP STARTS AFRESH EACH TIME, SO A SKYLINE CLIPPED BY A FIT WITH TOO FEW KNOTS RETURNS ONCE RESOLVED
            imageMapOrder["flagged_bspline_clipped"] = False
            imageMapOrder["flagged_bspline_clipped_high"] = False
            imageMapOrder["flagged_all_clipped"] = mask_clipped_before_fit
            self._flag_residual_outliers(imageMapOrder, tck, bsplineSigma)
            mask_all_clipped = imageMapOrder["flagged_all_clipped"].astype(bool)

            if iterationCount > 0:
                imageMapOrder, residualFloor = self.determine_residual_floor(imageMapOrder, tck, iterationCount)
            else:
                imageMapOrder.loc[~mask_all_clipped, "sky_residuals"] = self._normalised_abs_residuals(
                    imageMapOrder, ~mask_all_clipped, tck
                )

            if iterationCount >= 5:
                window = 15
            else:
                window = 25

            ## USE ROLLING MEAN TO ESTIMATE THE LOCAL RESIDUALS, WHICH CAN BE USED TO ADD NEW KNOTS IN HIGH-RESIDUAL AREAS
            imageMapOrder.loc[~mask_all_clipped, "sky_residual_rolling_average"] = _sliding_mean(
                imageMapOrder.loc[~mask_all_clipped, "sky_residuals"].values,
                window=window,
            )

            if self.debug and iterationCount > 0 and order == 12:
                self.plot_order_skymodel_fitting_quicklook(
                    imageMapOrder,
                    tck,
                    title=f"Fitting the sky model for order {order}\niteration {iterationCount}. #knots: {len(allKnots)}. \n{self.debugInfo}",
                    knots=allKnots,
                )

            # GENERATE SKY-MODEL FROM BSPLINE
            imageMapOrder["sky_model_wl"] = _evaluate_sky_spline(imageMapOrder["wavelength"].values, tck)
            imageMapOrder["sky_model_wl_derivative"] = _evaluate_sky_spline(
                imageMapOrder["wavelength"].values, tck, derivative=True
            )
            imageMapOrder["sky_subtracted_flux"] = (
                imageMapOrder["flux"] / imageMapOrder["slit_normalisation_ratio"]
            ) - imageMapOrder["sky_model_wl"]
            imageMapOrder["sky_subtracted_flux_weighted"] = (
                imageMapOrder["sky_subtracted_flux"]
                * imageMapOrder["sky_model_wl_derivative"].abs()
                / imageMapOrder["residual_windowed_std"]
            )
            imageMapOrder["sky_subtracted_flux_weighted_abs"] = imageMapOrder["sky_subtracted_flux_weighted"].abs()

            flux_error_ratio = imageMapOrder.loc[
                imageMapOrder["flagged_all_clipped"] == False,
                "sky_subtracted_flux_weighted",
            ].values

            if flux_error_ratio[1000:-1000].shape[0]:
                flux_error_ratio = flux_error_ratio[1000:-1000]

            erase_previous_line()
            # THE FAILING CALL WOULD BE THE PROGRESS LOGGER ITSELF, SO REPORTING THROUGH IT COULD RAISE AGAIN
            with contextlib.suppress(ValueError, TypeError, OSError):
                self.log.print(
                    f"\tOrder: {order}, Iteration {iterationCount}, RES {flux_error_ratio.mean():0.3f}, STD {flux_error_ratio.std():0.3f}, MEDIAN {np.median(flux_error_ratio):0.3f}, MAX {flux_error_ratio.max():0.3f}, MIN {flux_error_ratio.min():0.3f}"
                )

            if iterationCount >= 5 and lastExtraKnotCount == len(extraKnots):
                self.log.info(f"\t\tNo new knots added on iteration {iterationCount}. Stopping iterations.\n")
                break

            lastExtraKnotCount = len(extraKnots)

        # REFIT WITHOUT THE CLIPPED PIXELS, THEN CLIP AND REFIT WITH THE FINAL KNOTS UNTIL NONE IS NEW (DY-1281)
        tck, allKnots = self._clip_residual_outliers_and_refit(imageMapOrder, tck, allKnots, starterKnots, bsplineSigma)

        imageMapOrder["sky_model_wl"] = _evaluate_sky_spline(imageMapOrder["wavelength"].values, tck)
        imageMapOrder["sky_model_wl_derivative"] = _evaluate_sky_spline(
            imageMapOrder["wavelength"].values, tck, derivative=True
        )
        # THE MODEL IS NOT CLIPPED AT ZERO: A NEGATIVE EXCURSION IS NOISE, AND A CLIP BIASES A FAINT SKY HIGH (DY-1282)
        imageMapOrder["sky_model"] = imageMapOrder["sky_model_wl"] * imageMapOrder["slit_normalisation_ratio"]

        imageMapOrder["sky_subtracted_flux"] = imageMapOrder["flux"] - imageMapOrder["sky_model"]
        imageMapOrder["sky_subtracted_flux_weighted"] = (
            imageMapOrder["sky_subtracted_flux"]
            * imageMapOrder["sky_model_wl_derivative"].abs()
            / (imageMapOrder["residual_windowed_std"] * 10)
        )

        imageMapOrder["sky_subtracted_flux_weighted_abs"] = imageMapOrder["sky_subtracted_flux_weighted"].abs()
        flux_error_ratio = imageMapOrder.loc[
            imageMapOrder["flagged_all_clipped"] == False,
            "sky_subtracted_flux_weighted",
        ].values
        if flux_error_ratio[1000:-1000].shape[0]:
            flux_error_ratio = flux_error_ratio[1000:-1000]

        self.log.debug("completed the ``fit_bspline_curve_to_sky`` method")
        return imageMapOrder, tck, allKnots, flux_error_ratio, residualFloor

    def _end_anchor_values(self, wavelength, flux, starterKnots):
        """*the local flux values that anchor the blue and red ends of the sky fit*

        **Key Arguments:**

        - ``wavelength`` -- sorted wavelengths of the unclipped sky samples
        - ``flux`` -- the flux of those samples
        - ``starterKnots`` -- sorted starter knot wavelengths that bound the two end windows

        **Return:**

        - ``blueAnchor``, ``redAnchor`` -- the value at the bluest and at the reddest sample of a fitted line
            - the line is fitted to the samples bluer than the first starter knot (blue) or redder than the last (red)
            - the fit is sigma-clipped and refitted so that skylines inside an end window do not pull the anchor
            - a window with fewer than two distinct wavelengths cannot be fitted, so its anchor is its median flux
            - an end window with no samples falls back to the flux of the bluest or reddest unclipped sample
            - with no starter knots both ends fall back in the same way

        **Usage:**

        ```python
        blueAnchor, redAnchor = self._end_anchor_values(
            goodWl, goodFlux, starterKnots
        )
        ```

        """
        import numpy as np

        if len(starterKnots) == 0:
            return flux[0], flux[-1]

        def window_anchor(isInWindow, endWavelength, endFlux):
            windowWavelength = wavelength[isInWindow]
            windowFlux = flux[isInWindow]
            if windowFlux.size == 0:
                return endFlux
            if np.unique(windowWavelength).size < 2:
                return np.median(windowFlux)
            return self._clipped_line_value(windowWavelength, windowFlux, endWavelength)

        blueAnchor = window_anchor(wavelength < starterKnots[0], wavelength[0], flux[0])
        redAnchor = window_anchor(wavelength > starterKnots[-1], wavelength[-1], flux[-1])
        return blueAnchor, redAnchor

    def _clipped_line_value(self, wavelength, flux, evaluationWavelength):
        """*the value of a sigma-clipped straight-line fit at one wavelength, kept within the surviving flux range*

        **Key Arguments:**

        - ``wavelength`` -- wavelengths of the samples, at least two of them distinct
        - ``flux`` -- the flux of those samples
        - ``evaluationWavelength`` -- the wavelength at which to evaluate the fitted line

        **Return:**

        - ``value`` -- the fitted line at ``evaluationWavelength``
            - the line is fitted to the samples that survive iterated residual clipping
            - each pass clips only the samples still kept, so a rejected sample is never re-admitted
            - a clip pass leaving fewer than three samples, or fewer than two distinct wavelengths, is not applied
            - the line is evaluated at a sample inside the window
            - the value is clamped to the flux range of the surviving samples,
              so a noisy window's fit cannot overshoot that range

        **Usage:**

        ```python
        value = self._clipped_line_value(wavelength, flux, endWavelength)
        ```

        """
        import numpy as np
        from astropy.stats import mad_std, sigma_clip

        keep = np.ones(wavelength.size, dtype=bool)
        coefficients = np.polyfit(wavelength, flux, 1)
        for _ in range(ANCHOR_CLIP_MAX_PASSES):
            residuals = flux[keep] - np.polyval(coefficients, wavelength[keep])
            clipped = sigma_clip(
                residuals,
                sigma=ANCHOR_CLIP_SIGMA,
                maxiters=1,
                cenfunc="median",
                stdfunc=mad_std,
            )
            # MAP THE PASS BACK ONTO THE FULL SAMPLE ARRAY SO EARLIER REJECTIONS ARE KEPT
            newKeep = keep.copy()
            newKeep[np.flatnonzero(keep)] = ~np.ma.getmaskarray(clipped)
            isFittable = newKeep.sum() >= ANCHOR_MIN_FIT_SAMPLES and np.unique(wavelength[newKeep]).size >= 2
            if np.array_equal(newKeep, keep) or not isFittable:
                break
            keep = newKeep
            coefficients = np.polyfit(wavelength[keep], flux[keep], 1)
        value = np.polyval(coefficients, evaluationWavelength)
        return np.clip(value, flux[keep].min(), flux[keep].max())

    def _prune_knots_in_noise(self, allKnots, noisyWavelengths, order):
        """*remove the knots that bound a knot interval containing noisy pixels*

        **Key Arguments:**

        - ``allKnots`` -- sorted array of the current interior knot wavelengths
        - ``noisyWavelengths`` -- wavelengths of the unclipped pixels in noisy regions
        - ``order`` -- the order number, used in the log message

        **Return:**

        - ``allKnots`` -- a new array without the knots bounding a noisy pixel
            - a pixel bluer than the first knot or redder than the last knot removes only that end knot
            - the knots are returned unchanged if no pixel is noisy or if every knot would be removed

        **Usage:**

        ```python
        allKnots = self._prune_knots_in_noise(allKnots, noisyWavelengths, order)
        ```

        """
        import numpy as np

        # KNOT INTERVAL i IS BOUNDED BY KNOTS i - 1 AND i; THE TWO END INTERVALS HAVE ONE BOUNDING KNOT
        intervalIndex = np.unique(np.digitize(noisyWavelengths, allKnots))
        boundingIndex = np.concatenate((intervalIndex - 1, intervalIndex))
        boundingIndex = boundingIndex[(boundingIndex >= 0) & (boundingIndex < len(allKnots))]
        keepMask = np.ones(len(allKnots), dtype=bool)
        keepMask[boundingIndex] = False

        if len(allKnots) and not keepMask.any():
            self.log.warning(
                f"\t\tNoisy-region pruning would remove every knot for order {order}. Keeping the knots unchanged.\n"
            )
            return allKnots.copy()
        return allKnots[keepMask]

    def _drop_knots_without_samples(self, allKnots, wavelength, order):
        """*drop the knots that would leave a knot interval with no sample in it*

        Knot addition can propose a duplicate knot, a knot outside the sampled wavelength range, or
        two knots with no sample between them, and FITPACK rejects those knot vectors with ``ier=30``
        (DY-697). A sample in every knot interval is necessary for a valid fit, not sufficient: too
        many knots for the samples can still make FITPACK report a poor fit.

        **Key Arguments:**

        - ``allKnots`` -- the proposed interior knot wavelengths, in any order
        - ``wavelength`` -- the sorted wavelengths of the samples the spline is fitted to
        - ``order`` -- the order number, used in the log message

        **Return:**

        - ``keptKnots`` -- a new sorted array of the knots with a sample since the previous kept knot and one after
            - of two knots with no sample between them, the bluer knot is kept
            - a sample exactly on a knot counts for neither neighbouring interval
            - a warning is logged when knots were proposed and none is kept

        **Usage:**

        ```python
        allKnots = self._drop_knots_without_samples(allKnots, goodWl.values, order)
        ```

        """
        import numpy as np

        proposedKnots = np.sort(np.asarray(allKnots, dtype=float))
        keptKnots = []
        if len(wavelength):
            lastWavelength = wavelength[-1]
            # THE FIRST KNOT NEEDS A SAMPLE BLUEWARD OF IT; EACH LATER KNOT NEEDS ONE SINCE THE LAST KEPT KNOT
            lowerBound = -np.inf
            for knot in proposedKnots:
                if knot >= lastWavelength:
                    break
                # lowerBound IS -inf OR A KEPT KNOT BELOW lastWavelength, SO A SAMPLE ABOVE IT ALWAYS EXISTS
                firstSampleAbove = np.searchsorted(wavelength, lowerBound, side="right")
                if wavelength[firstSampleAbove] < knot:
                    keptKnots.append(knot)
                    lowerBound = knot

        if len(proposedKnots) and not keptKnots:
            self.log.warning(
                f"\t\tEvery proposed b-spline knot for order {order} lacks samples in its interval. "
                "Fitting without knots.\n"
            )
        return np.array(keptKnots, dtype=float)

    @staticmethod
    def _structure_min_points(imageMapOrder, isFitted, minPointsPerKnot):
        """*the fewest fitted pixels a knot interval needs before the noise-gated split may cut it in two (DY-2505)*

        **Key Arguments:**

        - ``imageMapOrder`` -- order dataframe; ``x`` and ``y`` columns give the dispersion-axis pixel count
        - ``isFitted`` -- boolean series, True for the pixels the fit uses
        - ``minPointsPerKnot`` -- the ``min_points_per_knot`` setting

        **Return:**

        - ``minPoints`` -- twice ``minPointsPerKnot``, or the pixels of ``STRUCTURE_MIN_INTERVAL_DISPERSION_PIXELS``
          dispersion-axis pixels when that is more. Without ``x`` and ``y`` columns only the first applies
        """
        minPoints = STRUCTURE_MIN_HALVES_PER_INTERVAL * minPointsPerKnot
        if not {"x", "y"} <= set(imageMapOrder.columns):
            return minPoints
        fitted = imageMapOrder.loc[isFitted]
        dispersionPixels = max(fitted["x"].nunique(), fitted["y"].nunique())
        if dispersionPixels == 0:
            return minPoints
        pixelsPerDispersionPixel = len(fitted) / dispersionPixels
        return max(minPoints, int(STRUCTURE_MIN_INTERVAL_DISPERSION_PIXELS * pixelsPerDispersionPixel))

    @staticmethod
    def _structure_knots(imageMapOrder, isFitted, tck, knots, minPoints):
        """*the knots the noise-gated split adds where the residual of the last fit is not noise (DY-2505)*

        The residual of each fitted pixel outside a noisy region is taken in units of its fit weight (the noise model),
        and the order's robust scatter of those residuals, never below 1, scales the gate.

        **Key Arguments:**

        - ``imageMapOrder`` -- order dataframe with ``flux``, ``slit_normalisation_ratio``, ``weights``,
          ``wavelength`` and ``flagged_noisy_region`` columns
        - ``isFitted`` -- boolean series, True for the pixels the fit uses
        - ``tck`` -- the last fitted spline
        - ``knots`` -- the current interior knots, sorted
        - ``minPoints`` -- from ``_structure_min_points``

        **Return:**

        - ``newKnots`` -- sorted array of new knots, possibly empty
        """
        import numpy as np

        isNoisy = imageMapOrder["flagged_noisy_region"].to_numpy(dtype=bool)
        isUsed = isFitted.to_numpy(dtype=bool) & ~isNoisy
        used = imageMapOrder.loc[isUsed]
        wavelength = used["wavelength"].to_numpy(dtype=float)
        fitFlux = used["flux"].to_numpy(dtype=float) / used["slit_normalisation_ratio"].to_numpy(dtype=float)
        weights = used["weights"].to_numpy(dtype=float)
        z = (fitFlux - _evaluate_sky_spline(wavelength, tck)) * weights
        z[weights <= 0] = np.nan
        finite = z[np.isfinite(z)]
        if finite.size == 0:
            return np.array([], dtype=float)
        noiseScale = max(1.0, MAD_TO_SIGMA * float(np.median(np.abs(finite - np.median(finite)))))
        return _structure_split_knots(wavelength, z, knots, minPoints, noiseScale)

    def create_placeholder_images(self):
        """*create placeholder images for the sky model and sky-subtracted frame*

        **Return:**

        - ``skymodelCCDData`` -- placeholder for sky model image
        - ``skySubtractedCCDData`` -- placeholder for sky-subtracted image

        **Usage:**

        ```python
        skymodelCCDData, skySubtractedCCDData = self.create_placeholder_images()
        ```
        """
        self.log.debug("starting the ``create_placeholder_images`` method")

        import numpy as np

        # CREATE AN IMAGE ARRAY TO HOST WAVELENGTH AND SLIT-POSITIONS
        skymodelCCDData = self.objectFrame.copy()
        skymodelCCDData.data[:] = np.nan
        skySubtractedCCDData = skymodelCCDData.copy()
        skySubtractedResidualsCCDData = skymodelCCDData.copy()

        self.log.debug("completed the ``create_placeholder_images`` method")
        return skymodelCCDData, skySubtractedCCDData, skySubtractedResidualsCCDData

    def _qc_quarter_turns(self):
        """*the number of anticlockwise quarter turns the QC plots apply to a detector image*

        **Return:**

        - ``quarterTurns`` -- ``rotate-qc-plot`` (in degrees) divided by 90

        **Usage:**

        ```python
        quarterTurns = self._qc_quarter_turns()
        ```
        """
        rotateImage = self.detectorParams["rotate-qc-plot"]
        if not rotateImage:
            return 0
        if rotateImage % 90:
            raise ValueError(
                f"the rotate-qc-plot detector parameter must be a multiple of 90 degrees, not {rotateImage}"
            )
        return int(rotateImage) // 90

    def _qc_display_image(self, image):
        """*orient a detector image the way the QC plots show it*

        The image is rotated by the ``rotate-qc-plot`` detector parameter (in degrees),
        then flipped up-down if ``flip-qc-plot`` is set. This matches the other QC plots,
        such as those of ``detect_continuum`` and ``detect_order_edges``.

        **Key Arguments:**

        - ``image`` -- a 2D array (or masked array) in detector (row, column) layout

        **Return:**

        - ``displayImage`` -- the image as it is drawn on the QC plot

        **Usage:**

        ```python
        displayImage = self._qc_display_image(skyModelImage)
        ```
        """
        import numpy as np

        quarterTurns = self._qc_quarter_turns()
        if quarterTurns:
            image = np.rot90(image, quarterTurns)
        if self.detectorParams["flip-qc-plot"]:
            image = np.flipud(image)
        return image

    def _qc_display_axis_labels(self):
        """*the detector axis that each axis of an oriented QC image shows*

        **Return:**

        - ``xLabel``, ``yLabel`` -- labels for the horizontal and vertical axes of an image
          drawn with ``_qc_display_image``

        **Usage:**

        ```python
        xLabel, yLabel = self._qc_display_axis_labels()
        ```
        """
        # AN ODD NUMBER OF QUARTER TURNS PUTS THE DETECTOR COLUMNS (X) DOWN THE DISPLAY ROWS
        if self._qc_quarter_turns() % 2:
            return "y-axis", "x-axis"
        return "x-axis", "y-axis"

    def _detector_rows_and_columns(self, pixelsDF):
        """*the detector (row, column) index arrays of a dataframe's pixels*

        The dataframe holds each pixel's position in the ``axisA`` and ``axisB`` columns.
        For an x-dispersion arm ``axisA`` is the detector column, for a y-dispersion arm it is the detector row.

        **Key Arguments:**

        - ``pixelsDF`` -- dataframe with ``axisA`` and ``axisB`` pixel-position columns

        **Return:**

        - ``rows``, ``columns`` -- numpy index arrays giving each pixel's detector row and column

        **Usage:**

        ```python
        rows, columns = self._detector_rows_and_columns(imageMapOrderDF)
        image[rows, columns] = imageMapOrderDF["sky_model"].to_numpy()
        ```
        """
        axisAPositions = pixelsDF[self.axisA].to_numpy()
        axisBPositions = pixelsDF[self.axisB].to_numpy()
        if self.axisA == "x":
            return axisBPositions, axisAPositions
        return axisAPositions, axisBPositions

    def add_data_to_placeholder_images(
        self,
        imageMapOrderDF,
        skymodelCCDData,
        skySubtractedCCDData,
        skySubtractedResidualsCCDData,
    ):
        """*add sky-model and sky-subtracted data to placeholder images*

        **Key Arguments:**

        - ``imageMapOrderDF`` -- single order dataframe from object image and 2D map
        - ``skymodelCCDData`` -- the sky model
        - ``skySubtractedCCDData`` -- the sky-subtracted data

        **Usage:**

        ```python
        self.add_data_to_placeholder_images(imageMapOrderSkyOnly, skymodelCCDData, skySubtractedCCDData)
        ```
        """
        self.log.debug("starting the ``add_data_to_placeholder_images`` method")

        for x, y, skypixel in zip(
            imageMapOrderDF[self.axisA],
            imageMapOrderDF[self.axisB],
            imageMapOrderDF["sky_model"],
        ):
            if self.detectorParams["dispersion-axis"] == "x":
                skymodelCCDData.data[y][x] = skypixel
            else:
                skymodelCCDData.data[x][y] = skypixel

        for x, y, skypixel in zip(
            imageMapOrderDF[self.axisA],
            imageMapOrderDF[self.axisB],
            imageMapOrderDF["sky_subtracted_flux"],
        ):
            if self.detectorParams["dispersion-axis"] == "x":
                skySubtractedCCDData.data[y][x] = skypixel
            else:
                skySubtractedCCDData.data[x][y] = skypixel
        for x, y, skypixel in zip(
            imageMapOrderDF[self.axisA],
            imageMapOrderDF[self.axisB],
            imageMapOrderDF["sky_subtracted_flux"] / imageMapOrderDF["error"],
        ):
            if self.detectorParams["dispersion-axis"] == "x":
                skySubtractedResidualsCCDData.data[y][x] = skypixel
            else:
                skySubtractedResidualsCCDData.data[x][y] = skypixel

        self._mask_high_sky_fit_outliers(imageMapOrderDF, skySubtractedCCDData)

        self.log.debug("completed the ``add_data_to_placeholder_images`` method")
        return skymodelCCDData, skySubtractedCCDData, skySubtractedResidualsCCDData

    def _mask_high_sky_fit_outliers(self, imageMapOrderDF, skySubtractedCCDData):
        """*mask the pixels the b-spline residual clip flagged above the sky in the sky-subtracted frame (DY-2601)*

        A pixel the clip flagged above the sky model is a cosmic-ray track, or a wing of one that L.A.Cosmic did not
        flag, and carries no recoverable signal. It is flagged in the ``mask`` (``QUAL``) of the sky-subtracted frame,
        so the 2D products mask it. A pixel the clip flagged below the sky model (a cold pixel) is not masked here.
        The direction is the clip's own (``flagged_bspline_clipped_high``), not the sign of ``sky_subtracted_flux``:
        after the object-wing refit that column holds the real flux, wings included, while the clip judged the flux
        without the wings. The sky model is good at these pixels, so its mask is not changed.
        The pixels the pre-fit clip removed that lie far above the final model (``flagged_prefit_clipped_high``, see
        ``_flag_prefit_clipped_outliers``) are masked the same way (DY-2622).
        A pixel within ``FAR_SLIT_ARCSEC`` of the order's own object centre (``_order_object_centre``) is never masked
        here: the object sits at a different slit position in each order, so its wing can lie outside the object ranges
        found from all orders together, and the clip then flags the wing as too high (DY-2738). The centre is the peak
        bin of the order's median residual profile, with no test that the peak is an object. So an order with no visible
        object is protected around its noise peak, and a cosmic ray there stays unmasked. The centre is NaN only when no
        profile bin has enough usable pixels, and then every flagged pixel is masked.

        **Key Arguments:**

        - ``imageMapOrderDF`` -- single order dataframe. Without the ``flagged_bspline_clipped`` and
          ``flagged_bspline_clipped_high`` columns, or the ``flagged_prefit_clipped_high`` column, those pixels are
          not masked. When any pixel is flagged high, the ``flux``, ``sky_model``, ``slit_normalisation_ratio``,
          ``slit_position``, ``flagged_edge_clipped`` and ``flagged_bad_pixel_clipped`` columns are required too.
        - ``skySubtractedCCDData`` -- the sky-subtracted frame. Its mask is updated in place.
        """
        import numpy as np

        from soxspipe.commonutils.object_wing_model import FAR_SLIT_ARCSEC

        # AN ORDER WITH NO CLIP COLUMN HAD NO PIXEL CLIPPED, AS IN ``fit_bspline_curve_to_sky``
        isHigh = np.zeros(len(imageMapOrderDF.index), dtype=bool)
        if {"flagged_bspline_clipped", "flagged_bspline_clipped_high"} <= set(imageMapOrderDF.columns):
            isHigh |= imageMapOrderDF["flagged_bspline_clipped"].to_numpy(dtype=bool) & imageMapOrderDF[
                "flagged_bspline_clipped_high"
            ].to_numpy(dtype=bool)
        # THE PRE-FIT-CLIPPED PIXELS FAR ABOVE THE FINAL MODEL ARE COSMIC RAYS TOO (DY-2622)
        if "flagged_prefit_clipped_high" in imageMapOrderDF.columns:
            isHigh |= imageMapOrderDF["flagged_prefit_clipped_high"].to_numpy(dtype=bool)
        if not isHigh.any():
            return
        ratio = imageMapOrderDF["slit_normalisation_ratio"].to_numpy(dtype=float)
        objectCentre = self._order_object_centre(
            imageMapOrderDF, imageMapOrderDF["sky_model"].to_numpy(dtype=float) / ratio, ratio
        )
        # A NAN CENTRE COMPARES FALSE, SO IT PROTECTS NOTHING
        isNearObject = np.abs(imageMapOrderDF["slit_position"].to_numpy(dtype=float) - objectCentre) <= FAR_SLIT_ARCSEC
        isHigh &= ~isNearObject
        columns = imageMapOrderDF[self.axisA].to_numpy(dtype=int)[isHigh]
        rows = imageMapOrderDF[self.axisB].to_numpy(dtype=int)[isHigh]
        if self.detectorParams["dispersion-axis"] != "x":
            rows, columns = columns, rows
        mask = np.zeros(skySubtractedCCDData.data.shape, dtype=bool)
        if skySubtractedCCDData.mask is not None:
            mask |= np.asarray(skySubtractedCCDData.mask, dtype=bool)
        mask[rows, columns] = True
        skySubtractedCCDData.mask = mask

    def _flag_and_zero_fill_missing_pixels(self, skymodelCCDData, skySubtractedCCDData):
        """*flag every pixel that has no sky model, sky-subtracted value or uncertainty, and set its data to 0*

        The pixels are flagged in the ``mask`` (``QUAL``) of both frames. An uncertainty is never set to 0, because
        a 0 uncertainty gives an infinite weight in the optimal extraction. A NaN uncertainty stays NaN under the flag.

        **Key Arguments:**

        - ``skymodelCCDData`` -- the sky model. Updated in place.
        - ``skySubtractedCCDData`` -- the sky-subtracted data. Updated in place.

        **Usage:**

        ```python
        self._flag_and_zero_fill_missing_pixels(skymodelCCDData, skySubtractedCCDData)
        ```
        """
        import numpy as np

        frames = (skymodelCCDData, skySubtractedCCDData)
        isMissing = np.zeros(skymodelCCDData.data.shape, dtype=bool)
        for frame in frames:
            isMissing |= np.isnan(frame.data) | np.isnan(frame.uncertainty.array)

        for frame in frames:
            # A NEW ARRAY PER FRAME, SO THE TWO MASKS NEVER SHARE MEMORY
            frame.mask = isMissing | (False if frame.mask is None else frame.mask)
            frame.data[np.isnan(frame.data)] = 0

        self.log.debug(f"flagged {np.count_nonzero(isMissing)} pixels with no sky model or uncertainty")

    def _pass_through_unmodelled_order(
        self,
        imageMapOrderDF,
        skymodelCCDData,
        skySubtractedCCDData,
        skySubtractedResidualsCCDData,
    ):
        """*write an order that has no sky model into the output images as measured, with its model flagged*

        The order is too bright to fit a sky model to (DY-1285), so nothing is subtracted from it.
        Its sky-subtracted pixels and residuals are the measured flux and error, so the extraction still sees the data.
        Its residuals are therefore flux over error, the signal-to-noise of the unsubtracted data, not a sky residual.
        Its sky-model pixels are 0 and are flagged in the sky-model mask (the QUAL extension).
        This stops the 0 being mistaken for a measured sky.
        Uncertainties are left as the object frame's, never 0.

        **Key Arguments:**

        - ``imageMapOrderDF`` -- the single-order dataframe, with ``flux`` and ``error`` columns
        - ``skymodelCCDData`` -- the sky model image. Updated in place.
        - ``skySubtractedCCDData`` -- the sky-subtracted image. Updated in place.
        - ``skySubtractedResidualsCCDData`` -- the residuals image. Updated in place.

        **Return:**

        - ``skymodelCCDData``, ``skySubtractedCCDData``, ``skySubtractedResidualsCCDData`` -- the updated images
        """
        import numpy as np

        unsubtractedOrder = imageMapOrderDF.assign(sky_model=0.0, sky_subtracted_flux=imageMapOrderDF["flux"])
        skymodelCCDData, skySubtractedCCDData, skySubtractedResidualsCCDData = self.add_data_to_placeholder_images(
            unsubtractedOrder,
            skymodelCCDData,
            skySubtractedCCDData,
            skySubtractedResidualsCCDData,
        )
        if skymodelCCDData.mask is None:
            skymodelCCDData.mask = np.zeros(skymodelCCDData.data.shape, dtype=bool)
        rows, columns = self._detector_rows_and_columns(unsubtractedOrder)
        skymodelCCDData.mask[rows, columns] = True
        return skymodelCCDData, skySubtractedCCDData, skySubtractedResidualsCCDData

    @closes_its_figures
    def plot_image_comparison(self, objectFrame, skyModelFrame, skySubFrame):
        """*generate a plot of original image, sky-model and sky-subtraction image*

        **Key Arguments:**

        - ``objectFrame`` -- object frame
        - ``skyModelFrame`` -- sky model frame
        - ``skySubFrame`` -- sky subtracted frame

        **Return:**

        - ``filePath`` -- path to the plot pdf
        """
        self.log.debug("starting the ``plot_results`` method")

        import matplotlib.pyplot as plt
        import numpy as np
        import numpy.ma as ma

        from soxspipe.commonutils.toolkit import save_qc_plot

        arm = self.arm
        xLabel, yLabel = self._qc_display_axis_labels()

        # a = plt.figure(figsize=(40, 15))
        if arm == "UVB":
            fig = plt.figure(figsize=(6, 13.5), constrained_layout=True)
        else:
            fig = plt.figure(figsize=(6, 11), constrained_layout=True)
        gs = fig.add_gridspec(6, 4)

        # CREATE THE GRID OF AXES
        toprow = fig.add_subplot(gs[0:2, :])
        midrow = fig.add_subplot(gs[2:4, :])
        bottomrow = fig.add_subplot(gs[4:6, :])

        # FIND ORDER PIXELS - MASK THE REST
        nonOrderMask = np.ones_like(objectFrame.data)
        mapRows, mapColumns = self._detector_rows_and_columns(self.mapDF)
        nonOrderMask[mapRows, mapColumns] = 0

        # CONVERT TO BOOLEAN MASK AND MERGE WITH BPM
        nonOrderMask = ma.make_mask(nonOrderMask)
        from soxspipe.commonutils.qual_bits import bad_pixels

        combinedMask = (nonOrderMask == 1) | bad_pixels(objectFrame.mask)

        # ORIENT THE IMAGE AS THE OTHER QC PLOTS DO
        rotatedImg = self._qc_display_image(objectFrame.data)
        maskedDataArray = np.ma.array(objectFrame.data, mask=combinedMask)
        maskedDataValues = np.array(maskedDataArray.filled(np.nan), dtype=float, copy=True)

        try:
            std = np.nanstd(maskedDataValues)
            mean = np.nanmean(maskedDataValues)
        except (TypeError, ValueError) as e:
            self.log.debug(f"plot_image_comparison: `std = np.nanstd(maskedDataValues)` failed, continuing: {e}")
            std = np.std(maskedDataValues)
            mean = np.mean(maskedDataValues)
        vmax = mean + 1 * std
        vmin = mean - 0.1 * std
        toprow.imshow(rotatedImg, vmin=0, vmax=100, cmap="gray", alpha=1.0, interpolation="none")
        toprow.set_title(f"Original {arm} Frame", fontsize=10)
        toprow.set_ylabel(yLabel, fontsize=8)
        toprow.set_xlabel(xLabel, fontsize=8)
        toprow.tick_params(axis="both", which="major", labelsize=9)

        rotatedImg = self._qc_display_image(skyModelFrame.data)
        maskedDataArray = np.ma.array(skyModelFrame.data, mask=combinedMask)
        maskedDataValues = np.array(maskedDataArray.filled(np.nan), dtype=float, copy=True)
        std = np.nanstd(maskedDataValues)
        mean = np.nanmean(maskedDataValues)
        vmax = mean + 1 * std
        vmin = mean - 1 * std
        midrow.imshow(rotatedImg, vmin=0, vmax=100, cmap="gray", alpha=1.0, interpolation="none")
        midrow.set_title(f"Sky-model for {arm} Frame", fontsize=10)
        midrow.set_ylabel(yLabel, fontsize=8)
        midrow.set_xlabel(xLabel, fontsize=8)
        midrow.tick_params(axis="both", which="major", labelsize=9)

        rotatedImg = self._qc_display_image(skySubFrame.data)
        maskedDataArray = np.ma.array(skySubFrame.data, mask=combinedMask)
        maskedDataValues = np.array(maskedDataArray.filled(np.nan), dtype=float, copy=True)

        try:
            std = np.nanstd(maskedDataValues)
            mean = np.nanmean(maskedDataValues)
        except (TypeError, ValueError) as e:
            self.log.debug(f"plot_image_comparison: `std = np.nanstd(maskedDataValues)` failed, continuing: {e}")
            std = np.std(maskedDataValues)
            mean = np.mean(maskedDataValues)

        vmax = 0 + std
        vmin = 0
        bottomrow.imshow(rotatedImg, vmin=vmin, vmax=30, cmap="gray", alpha=1.0, interpolation="none")
        bottomrow.set_title(f"Sky-subtracted {arm} Frame", fontsize=10)
        bottomrow.set_ylabel(yLabel, fontsize=8)
        bottomrow.set_xlabel(xLabel, fontsize=8)
        bottomrow.tick_params(axis="both", which="major", labelsize=9)

        # plt.show()
        filename = self.filenameTemplate.replace(".fits", "_skysub_quicklook.pdf")

        filePath = f"{self.qcDir}/{filename}"
        save_qc_plot(filePath, bboxInches=None)
        plt.close("all")

        self.log.debug("completed the ``plot_results`` method")
        return filePath

    def _object_slit_ranges(self, counts, binEdges, edgeMargin):
        """*the slit-position ranges of the runs of positive bins that are objects*

        **Key Arguments:**

        - ``counts`` -- the background-subtracted counts of object-flagged pixels in each slit-position bin
        - ``binEdges`` -- the edges of those bins, one more than the counts
        - ``edgeMargin`` -- the number of bins at each end of the slit that are not examined

        **Return:**

        - ``objectRanges`` -- a ``[lower, upper]`` slit-position pair for each object
            - ``lower`` is the left edge of the run's first positive bin and ``upper`` the right edge of its last
            - an object run has more than ``OBJECT_MIN_RUN_BINS`` positive bins and a count above ``OBJECT_PEAK_COUNT``
            - a run that reaches the last examined bin is judged by the same rules

        **Usage:**

        ```python
        object_ranges = self._object_slit_ranges(
            result.to_numpy(), bins, edges
        )
        ```

        """
        objectRanges = []
        runStart = None
        runPeak = 0.0
        lastExamined = len(counts) - edgeMargin
        # A NON-POSITIVE SENTINEL BIN AFTER THE LAST EXAMINED BIN CLOSES A RUN THAT REACHES IT
        for binIndex in range(edgeMargin, lastExamined + 1):
            count = counts[binIndex] if binIndex < lastExamined else 0
            if count > 0:
                if runStart is None:
                    runStart = binIndex
                runPeak = max(runPeak, count)
                continue
            isLongRun = runStart is not None and binIndex - runStart > OBJECT_MIN_RUN_BINS
            if isLongRun and runPeak > OBJECT_PEAK_COUNT:
                objectRanges.append([binEdges[runStart], binEdges[binIndex]])
            runStart = None
            runPeak = 0.0
        return objectRanges

    def _object_bin_edges(self, minSlitPosition, maxSlitPosition):
        """*the slit-position bin edges of the object search, on a fixed grid anchored at slit position 0*

        **Key Arguments:**

        - ``minSlitPosition`` -- the smallest flagged slit position
        - ``maxSlitPosition`` -- the largest flagged slit position

        **Return:**

        - ``binEdges`` -- whole multiples of ``OBJECT_BIN_WIDTH``
            - the first is the multiple at or below ``minSlitPosition``
            - the last is the multiple above ``maxSlitPosition``
            - a change of the extent inside its outer bin moves no edge

        **Usage:**

        ```python
        bins = self._object_bin_edges(-5.04, 4.9)
        ```
        """
        import numpy as np

        firstBin = int(np.floor(minSlitPosition / OBJECT_BIN_WIDTH))
        lastBin = int(np.floor(maxSlitPosition / OBJECT_BIN_WIDTH)) + 1
        # THE DIVISION AND THE MULTIPLICATION ROUND DIFFERENTLY, SO THE FIRST EDGE CAN LAND ABOVE THE MINIMUM. THE LAST
        # EDGE CANNOT LAND BELOW THE MAXIMUM BECAUSE OF THE EXTRA BIN ADDED TO lastBin
        if firstBin * OBJECT_BIN_WIDTH > minSlitPosition:
            firstBin -= 1
        return np.arange(firstBin, lastBin + 1) * OBJECT_BIN_WIDTH

    def _normalised_object_counts(self, slitPositions):
        """*the flagged pixel counts per slit-position bin of the object search, one per bin for a uniform distribution*

        **Key Arguments:**

        - ``slitPositions`` -- the slit positions of the flagged pixels; positions that are not finite are ignored

        **Return:**

        - ``binEdges`` -- the bin edges from ``_object_bin_edges``
        - ``counts`` -- a pandas series of the counts, divided by their total and multiplied by the number of bins
            - they sum to the number of bins
            - both are empty when no finite slit position is flagged

        **Usage:**

        ```python
        bins, counts = self._normalised_object_counts(allimageMapOrder["slit_position"])
        ```
        """
        import numpy as np
        import pandas as pd

        positions = np.asarray(slitPositions, dtype=float)
        positions = positions[np.isfinite(positions)]
        if not len(positions):
            return np.array([]), pd.Series(dtype=float)
        binEdges = self._object_bin_edges(positions.min(), positions.max())
        counts = np.histogram(positions, bins=binEdges)[0]
        return binEdges, pd.Series(counts / counts.sum() * (len(binEdges) - 1))

    def clip_object_slit_positions(self, order_dataframes, aggressive=False):
        """*clip out pixels flagged as an object*

        **Key Arguments:**

        - ``order_dataframes`` -- a list of order data-frames with pixels potentially containing the object flagged.

        **Return:**

        - ``order_dataframes`` -- the order dataframes with the object(s) slit-ranges clipped, and the
          ``residual_windowed_long_median`` column holding the long rolling median of the residual in units of the
          pixel noise, σ = 1 / ``_inverse_noise_weights`` of the percentile-smoothed sky and the order's flat (DY-1517)
        - ``sky_only_dataframes`` -- dataframes with object removed

        **Usage:**

        ```python
        allimageMapOrder = self.clip_object_slit_positions(
            allimageMapOrder,
            aggressive=True
        )
        ```
        """
        self.log.debug("starting the ``clip_object_slit_positions`` method")

        import numpy as np
        import pandas as pd

        # COMBINE ALL ORDERS AND KEEP ONLY PIXELS FLAGGED AS POTENTIAL OBJECT
        allimageMapOrder = pd.concat(order_dataframes)
        mask = allimageMapOrder["flagged_object_clipped"] == True
        allimageMapOrder = allimageMapOrder.loc[mask]

        percentile_rolling_window_size = self.recipeSettings["sky-subtraction"]["percentile_rolling_window_size"]
        noise_rolling_window_size = self.recipeSettings["sky-subtraction"]["noise_rolling_window_size"]

        if aggressive:
            # BIN FLAGGED PIXEL COUNTS INTO DISCRETE SLIT-POSITION RANGES ON A FIXED GRID (DY-1982)
            bins, result = self._normalised_object_counts(allimageMapOrder["slit_position"])
            object_ranges = []
            if len(result):
                # REMOVE MEDIAN x 3 -- ONLY OBJECTS SHOULD REMAIN POSITIVE IN COUNTS
                result -= result.median()
                result -= result.abs().median()

                # AVOID EDGES WHEN SELECTING OBJECT SLIT-POSITIONS
                object_ranges = self._object_slit_ranges(result.to_numpy(), bins, OBJECT_EDGE_MARGIN_BINS)

        # THE STEP AFTER THE FIT TESTS ONLY THE PRE-FIT-CLIPPED PIXELS OUTSIDE THESE RANGES (DY-2622)
        self.objectSlitRanges = tuple(object_ranges) if aggressive else ()

        # READ THE SETTING ON EVERY PATH, SO A BAD VALUE RAISES WHETHER OR NOT ANYTHING IS RESTORED (DY-1972)
        isRestoreEnabled = self._restore_skyline_cores_enabled()
        # WITH NO DETECTED OBJECT RANGE, AN UNDETECTED FAINT OBJECT MUST STAY MASKED, SO NOTHING IS RESTORED (DY-1972)
        isRestoringCores = aggressive and bool(object_ranges) and isRestoreEnabled

        # NOW FOR EACH OBJECT SLIT-RANGE, FLAG AS CLIPPED IN ORIGINAL ORDER DATAFRAMES
        for df in order_dataframes:
            if aggressive:
                if isRestoringCores:
                    self._restore_skyline_cores_outside_object(df, object_ranges)
                for objectt in object_ranges:
                    df.loc[
                        (df["slit_position"].between(objectt[0], objectt[1])),
                        "flagged_all_clipped",
                    ] = True
                    df.loc[
                        (df["slit_position"].between(objectt[0], objectt[1])),
                        "flagged_object_clipped",
                    ] = True
                    df.loc[(df["flagged_object_clipped"] == True), "flagged_all_clipped"] = True
            else:
                # df.loc[((df['slit_position'].between(object[0], object[1])) & (df['object'] == True)), "flagged_all_clipped"] = True
                df.loc[(df["flagged_object_clipped"] == True), "flagged_all_clipped"] = True
            # df.loc[
            #     ((df["flagged_all_clipped"] == False) & (df["flagged_object_clipped"] == True)),
            #     "flagged_object_clipped",
            # ] = False

            notClippedOrObjectMask = (df["flagged_all_clipped"] == False) & (df["flagged_object_clipped"] == False)

            df.loc[notClippedOrObjectMask, "residual_windowed_std"] = (
                df.loc[notClippedOrObjectMask, "flux_minus_smoothed_residual"]
                .rolling(
                    percentile_rolling_window_size,
                    center=True,
                    min_periods=3,
                    closed="both",
                )
                .std()
            )

            # THE RESIDUAL IN UNITS OF ITS OWN NOISE (1/WEIGHT), SO A LOW FLAT'S LARGER NOISE IS NOT A NOISY REGION
            # (DY-1517)
            residualInNoiseUnits = df.loc[notClippedOrObjectMask, "flux_minus_smoothed_residual"] * (
                self._inverse_noise_weights(
                    df.loc[notClippedOrObjectMask, "flux_percentile_smoothed"].to_numpy(dtype=float),
                    self.ron,
                    self._flat_values(df.loc[notClippedOrObjectMask]),
                    ndit=self.ndit,
                )
            )

            # GENERATE A LARGER ROLLING WINDOWED MEDIAN TO BE USED IN DETERMINING NOISE
            df.loc[notClippedOrObjectMask, "residual_windowed_long_median"] = residualInNoiseUnits.rolling(
                noise_rolling_window_size,
                center=True,
                min_periods=30,
                closed="both",
            ).median()

            # GENERATE A LARGER ROLLING WINDOWED STD TO BE USED IN DETERMINING NOISE
            df.loc[notClippedOrObjectMask, "flux_windowed_long_median"] = (
                df.loc[notClippedOrObjectMask, "flux_percentile_smoothed"]
                .rolling(
                    noise_rolling_window_size,
                    center=True,
                    min_periods=30,
                    closed="both",
                )
                .median()
            )

        self.log.debug("completed the ``clip_object_slit_positions`` method")
        return order_dataframes

    def _arm_default_flag(self, key, defaultArms, soxsOnlyArms=frozenset()):
        """*a boolean sky-subtraction setting, with a default by arm for a workspace whose settings predate the key*

        **Key Arguments:**

        - ``key`` -- the name of the ``sky-subtraction`` setting
        - ``defaultArms`` -- the arms (upper case) for which the setting is True when the key is absent
        - ``soxsOnlyArms`` -- more arms for which it is True when the key is absent and the ``instrument`` setting is
          ``soxs`` (``soxs`` when that setting is absent too)

        **Return:**

        - ``isOn`` -- the value of the setting
            - the value must be a bool (or a numpy bool): any other value (a quoted ``"False"``, a number, null)
              raises a ``ValueError``
            - when the key is absent it is True for the arms in ``defaultArms``, for the arms in ``soxsOnlyArms``
              when the instrument is SOXS, and False for the rest
        """
        import numpy as np

        skySettings = self.recipeSettings["sky-subtraction"]
        if key not in skySettings:
            arm = self.arm.upper()
            if arm in defaultArms:
                return True
            return arm in soxsOnlyArms and self.settings.get("instrument", SOXS_INSTRUMENT) == SOXS_INSTRUMENT
        isOn = skySettings[key]
        if not isinstance(isOn, (bool, np.bool_)):
            raise ValueError(f"the sky-subtraction setting `{key}` must be true or false, not {isOn!r}")
        return bool(isOn)

    def _restore_skyline_cores_enabled(self):
        """*whether skyline cores outside the object are restored to the sky fit (DY-1972)*

        **Return:**

        - ``isOn`` -- the ``restore_skyline_cores_outside_object`` sky-subtraction setting. When the key is absent it
          is True for the arms in ``RESTORE_SKYLINE_CORES_ARMS`` (NIR) and, for SOXS only, for the arms in
          ``RESTORE_SKYLINE_CORES_NARROW_SLIT_SOXS_ARMS`` (VIS) when the slit is at most
          ``RESTORE_SKYLINE_CORES_MAX_SLIT_ARCSEC`` (1.5 arcsec) wide. A slit name that gives no width gives False.
          See ``_arm_default_flag``
        """
        narrowSlitArms = frozenset()
        slit = getattr(self, "slit", None)
        widthArcsec = slit_width_arcsec(slit)
        if widthArcsec is None:
            self.log.debug(f"the slit name {slit!r} gives no width, so it gets no narrow-slit skyline-core restore")
        elif widthArcsec <= RESTORE_SKYLINE_CORES_MAX_SLIT_ARCSEC:
            narrowSlitArms = RESTORE_SKYLINE_CORES_NARROW_SLIT_SOXS_ARMS
        return self._arm_default_flag(RESTORE_SETTING_KEY, RESTORE_SKYLINE_CORES_ARMS, narrowSlitArms)

    def _error_inflation_enabled(self):
        """*whether the sky-subtracted errors are inflated by the sky-residual scatter (DY-1973)*

        **Return:**

        - ``isOn`` -- the ``sky_error_inflation`` sky-subtraction setting, True by default for the arms in
          ``ERROR_INFLATION_ARMS`` (NIR) and, for SOXS only, ``ERROR_INFLATION_SOXS_ONLY_ARMS`` (VIS). See
          ``_arm_default_flag``
        """
        return self._arm_default_flag(ERROR_INFLATION_KEY, ERROR_INFLATION_ARMS, ERROR_INFLATION_SOXS_ONLY_ARMS)

    def _flat_slit_gradient_enabled(self):
        """*whether the along-slit illumination of the sky is taken from the master flat (DY-2147)*

        **Return:**

        - ``isOn`` -- the ``flat-slit-gradient`` sky-subtraction setting, False when the key is absent. See
          ``_arm_default_flag``
        """
        return self._arm_default_flag(FLAT_SLIT_GRADIENT_KEY, frozenset())

    def _slit_normalisation_ratio(self, imageMapOrder):
        """*the along-slit illumination ratio of each pixel of an order, the sky fit's ``slit_normalisation_ratio``*

        The fit divides the flux by this ratio and multiplies its sky model by it. With ``flat-slit-gradient`` off it
        is 1. With it on, it is ``1 / P(s)`` from the master flat (see ``flat_slit_ratio``), normalised to mean 1
        over the pixels the fit uses, and 1 again, with the reason logged, for an order that has no master flat or
        no kept slit range. The gradient of P(s) is first scaled by the factor k of the order, from the
        ``flat-slit-gradient-scale`` table of the arm's detector parameters, loaded once in ``__init__`` (see
        ``load_gradient_scales``, DY-2150).

        **Key Arguments:**

        - ``imageMapOrder`` -- single order dataframe sorted by wavelength, with ``order``, ``slit_position`` and
          ``flagged_all_clipped`` columns and, when the map carries one, ``flat``

        **Return:**

        - ``ratio`` -- the scalar 1 when the setting is off, else a numpy array with one value per row
        """
        if not self._flat_slit_gradient_enabled():
            return 1

        from soxspipe.commonutils.flat_slit_gradient import UNSCALED, flat_slit_ratio

        order = int(imageMapOrder["order"].values[0])
        return flat_slit_ratio(
            self.log,
            order,
            self._flat_values(imageMapOrder),
            imageMapOrder["slit_position"].to_numpy(dtype=float),
            imageMapOrder["wavelength"].to_numpy(dtype=float),
            (self.flatFitRanges or {}).get(order),
            ~imageMapOrder["flagged_all_clipped"].to_numpy(dtype=bool),
            gradientScale=self.gradientScales.get(order, UNSCALED),
        )

    def _inflate_order_errors(self, imageMapOrderDF, skySubtractedCCDData):
        """*multiply the uncertainty of every pixel of an order by the local scatter of its sky-fit residuals (DY-1973)*

        The sky-subtracted uncertainty is the object frame's, so it carries no sky-model term, and a systematic skyline
        residual enters the extraction with error bars that are too small. The residual is
        ``(flux - sky_model) / error`` over the pixels the sky fit used. Its scatter is measured along wavelength by
        ``_sky_residual_scatter_factor``, and never lowers an error.

        **Key Arguments:**

        - ``imageMapOrderDF`` -- the fitted order dataframe with the ``wavelength``, ``flux``, ``error``,
          ``sky_model`` and ``flagged_all_clipped`` columns
        - ``skySubtractedCCDData`` -- the sky-subtracted frame. Its uncertainty is updated in place.

        **Return:**

        - ``factor`` -- the factor applied to each pixel of the order, in the order of ``imageMapOrderDF``
        """
        import numpy as np

        error = imageMapOrderDF["error"].to_numpy(dtype=float)
        isUsed = ~imageMapOrderDF["flagged_all_clipped"].eq(True).to_numpy() & np.isfinite(error) & (error > 0)
        # THE OBJECT-WING REFIT FITTED THE SKY TO THE FLUX MINUS THE WING MODEL, SO THE WINGS ARE NOT SKY RESIDUAL
        wings = (
            imageMapOrderDF["object_wing_model"].to_numpy(dtype=float)
            if "object_wing_model" in imageMapOrderDF
            else 0.0
        )
        with np.errstate(divide="ignore", invalid="ignore"):
            residual = (
                imageMapOrderDF["flux"].to_numpy(dtype=float)
                - wings
                - imageMapOrderDF["sky_model"].to_numpy(dtype=float)
            ) / error
        factor = _sky_residual_scatter_factor(
            imageMapOrderDF["wavelength"].to_numpy(dtype=float), np.where(isUsed, residual, np.nan)
        )
        rows, columns = self._detector_rows_and_columns(imageMapOrderDF)
        skySubtractedCCDData.uncertainty.array[rows, columns] *= factor
        self.log.debug(
            f"order {imageMapOrderDF['order'].iloc[0]} errors inflated by a median {np.median(factor):0.2f} "
            f"(maximum {factor.max():0.2f})"
        )
        return factor

    def _restore_skyline_cores_outside_object(self, imageMapOrderDF, objectRanges):
        """*release the skyline pixels the pre-fit clip flagged as object that lie outside every object slit range*

        The pre-fit clip flags pixels above the rolling percentile by a few sigma, and a skyline narrower than its
        window has its core flagged. Only the pixels inside an object range are the object. The same clip also flags
        hot pixels and the positive noise tail of a dark order, so only the pixels on a skyline (see
        ``_skyline_pixel_mask``) are released, and the rest stay flagged (DY-1972).

        **Key Arguments:**

        - ``imageMapOrderDF`` -- order dataframe with the component clipping flags. Updated in place.
        - ``objectRanges`` -- the ``[lower, upper]`` slit-position pairs of the detected objects
            - a pixel with no slit position is never released
        """
        import numpy as np

        slitPosition = imageMapOrderDF["slit_position"].to_numpy(dtype=float)
        isInObject = np.zeros(len(imageMapOrderDF.index), dtype=bool)
        for lower, upper in objectRanges:
            isInObject |= (slitPosition >= lower) & (slitPosition <= upper)
        isOnLine = _skyline_pixel_mask(
            imageMapOrderDF["wavelength"].to_numpy(),
            imageMapOrderDF["flux"].to_numpy(),
            imageMapOrderDF["error"].to_numpy(),
        )
        isReleased = np.isfinite(slitPosition) & ~isInObject & isOnLine
        imageMapOrderDF.loc[isReleased, "flagged_object_clipped"] = False
        self._rebuild_all_clipped_flag(imageMapOrderDF)

    @staticmethod
    def _normalised_abs_residuals(imageMapOrder, isUsed, tck):
        """*the absolute residuals of the sky spline in noise units, in the space the spline was fitted in*

        The spline is fitted to ``flux / slit_normalisation_ratio``, so the residual is that minus the spline, and its
        noise is ``error / slit_normalisation_ratio`` (DY-2147). With a ratio of 1 this is ``|flux - spline| / error``.

        **Key Arguments:**

        - ``imageMapOrder`` -- order dataframe with ``flux``, ``error``, ``wavelength`` and ``slit_normalisation_ratio``
        - ``isUsed`` -- boolean series, True for the pixels to measure
        - ``tck`` -- the fitted spline

        **Return:**

        - ``residuals`` -- series of the absolute residuals of the used pixels. Infinite where the error is 0
        """
        used = imageMapOrder.loc[isUsed]
        spline = _evaluate_sky_spline(used["wavelength"].values, tck)
        # A FRAME THAT NO FIT HAS GIVEN A RATIO YET IS IN THE SPACE OF THE DATA
        ratio = used["slit_normalisation_ratio"] if "slit_normalisation_ratio" in used.columns else 1
        return (used["flux"] / ratio - spline).abs() / (used["error"] / ratio)

    def determine_residual_floor(self, imageMapOrder, tck, iteration):
        """*determine residual floor and flag sky-lines*

        A region is noisy when its long rolling median of the residual, in units of the pixel noise (see
        ``clip_object_slit_positions``), is high against the other regions of the order, or when its long rolling
        median of the flux is low (DY-1517).

        **Key Arguments:**
            - ``imageMapOrder`` -- dataframe with various processed data for a given order, including the
              ``residual_windowed_long_median`` column in noise units
            - ``tck`` -- the fitted bspline components. t for knots, c for coefficients, k for order
            - ``iteration`` -- the iteration number of the sky-subtraction loop, used to determine how aggressive to be in flagging sky-lines

        **Return:**

        - `imageMapOrder` -- same dataframe but now with sky-line locations flagged
        - `residualFloor` -- the median of the measured local residual floor over the unclipped pixels

        **Usage:**

        ```python
        imageMapOrder, residualFloor = self.determine_residual_floor(imageMapOrder, tck, iteration)
        ```
        """
        self.log.debug("starting the ``determine_residual_floor`` method")

        import numpy as np
        from astropy.stats import sigma_clipped_stats

        sky_settings = self.recipeSettings["sky-subtraction"]
        residual_floor_percentile = sky_settings["residual_floor_percentile"]
        noise_significance = sky_settings["noise_sigma"]

        # INITIALISE COLUMNS
        imageMapOrder["sky_residuals"] = np.nan
        imageMapOrder["sky_residuals_clipped"] = False
        if "flagged_sky_line" not in imageMapOrder.columns:
            imageMapOrder["flagged_sky_line"] = SKY_LINE_NOT_FLAGGED

        mask_unclipped = imageMapOrder["flagged_all_clipped"] == False

        imageMapOrder.loc[mask_unclipped, "sky_residuals"] = self._normalised_abs_residuals(
            imageMapOrder, mask_unclipped, tck
        )
        # INF ARISES WHEN ERROR == 0 (NO DARK SUBTRACTION); REPLACE WITH 1 TO AVOID MASKING GOOD PIXELS
        # RESTRICTED TO sky_residuals SO NO OTHER COLUMN (E.G. THE FIT WEIGHTS) IS REWRITTEN (DY-1253)
        imageMapOrder["sky_residuals"] = imageMapOrder["sky_residuals"].replace([np.inf, -np.inf], 1)

        # ROLLING QUANTILE OVER A LONG WINDOW TO ESTIMATE THE LOCAL RESIDUAL FLOOR
        window = max(int(20000 / iteration), 1000)
        if iteration < 5:
            imageMapOrder.loc[mask_unclipped, "sky_residual_floor"] = (
                imageMapOrder.loc[mask_unclipped, "sky_residuals"]
                .rolling(window=window, center=True, closed="both", min_periods=25)
                .quantile(residual_floor_percentile / 100.0)
            )

        # FLAG NOISY REGIONS: HIGH RESIDUAL WINDOWED MEDIAN (IN NOISE UNITS, SO THE THRESHOLD IS IN SIGMA) OR DEEPLY
        # NEGATIVE FLUX
        imageMapOrder["flagged_noisy_region"] = False

        _, median_resid, std_resid = sigma_clipped_stats(
            imageMapOrder.loc[mask_unclipped, "residual_windowed_long_median"],
            sigma=2.0,
            stdfunc="mad_std",
            cenfunc="median",
            maxiters=10,
        )
        # NEVER LET THE SPREAD FALL BELOW ONE NOISE UNIT, SO A REGION IS NOISY ONLY WHEN ITS MEDIAN RESIDUAL IS AT LEAST
        # noise_sigma TIMES THE PIXEL NOISE ABOVE THE REST OF THE ORDER
        std_resid = max(std_resid, 1.0)
        mask_high_resid = imageMapOrder["residual_windowed_long_median"] > median_resid + noise_significance * std_resid

        _, median_flux, std_flux = sigma_clipped_stats(
            imageMapOrder.loc[mask_unclipped, "flux_windowed_long_median"],
            sigma=2.0,
            stdfunc="std",
            cenfunc="mean",
            maxiters=5,
        )

        if noise_significance:
            mask_low_flux = imageMapOrder["flux_windowed_long_median"] < median_flux - noise_significance * std_flux
            imageMapOrder.loc[mask_unclipped & (mask_high_resid | mask_low_flux), "flagged_noisy_region"] = True

        # REFRESH MASKS AFTER NOISE FLAGGING
        mask_unclipped = imageMapOrder["flagged_all_clipped"] == False
        mask_unnoisy = imageMapOrder["flagged_noisy_region"] == False

        # FLAG PIXELS WHERE LOCAL RESIDUALS EXCEED THE RESIDUAL FLOOR AS SKY LINES
        imageMapOrder.loc[mask_unclipped, "sky_local_vs_global"] = (
            imageMapOrder.loc[mask_unclipped, "sky_residual_rolling_average"].abs()
            - imageMapOrder.loc[mask_unclipped, "sky_residual_floor"]
        )

        mask_skyline = imageMapOrder.loc[mask_unclipped, "sky_local_vs_global"] > 0
        mask_negative = imageMapOrder.loc[mask_unclipped, "sky_local_vs_global"] < 0
        imageMapOrder.loc[mask_unclipped & mask_negative, "sky_local_vs_global"] = 0
        imageMapOrder.loc[mask_unclipped & mask_skyline, "flagged_sky_line"] = "line"

        # FLAG HIGH-FLUX PEAKS THAT WEREN'T CAUGHT BY THE RESIDUAL CRITERION
        mask_non_skyline = imageMapOrder["flagged_sky_line"] == SKY_LINE_NOT_FLAGGED
        # THE FLUX IS TAKEN IN THE SPACE THE SPLINE WAS FITTED IN, SO A SLIT GRADIENT DOES NOT MAKE ONE END A PEAK
        # (DY-2147)
        fitSpaceFlux = imageMapOrder["flux"] / imageMapOrder.get("slit_normalisation_ratio", 1)
        sky_flux = fitSpaceFlux[mask_unclipped & mask_unnoisy].values
        sky_flux_threshold = np.median(sky_flux) + 1.5 * sky_flux.std()
        mask_high_flux = fitSpaceFlux > sky_flux_threshold
        imageMapOrder.loc[
            mask_unclipped & mask_unnoisy & mask_non_skyline & mask_high_flux,
            "flagged_sky_line",
        ] = "peak"

        residualFloor = float(imageMapOrder.loc[mask_unclipped, "sky_residual_floor"].median())

        self.log.debug("completed the ``determine_residual_floor`` method")
        return imageMapOrder, residualFloor

    @closes_its_figures
    def plot_order_skymodel_fitting_quicklook(self, imageMapOrder, tck, title=None, knots=False):
        """Quick-look diagnostic plot of the sky-model fit for a single order."""
        import matplotlib.pyplot as plt
        import numpy as np
        import pandas as pd
        from astropy.stats import sigma_clipped_stats

        from soxspipe.commonutils.toolkit import get_skylines_dataframe

        skylinesDF = get_skylines_dataframe(self.log, self.settings, self.arm)

        # GENERATE THE FIGURE FOR THE PLOT
        from matplotlib.gridspec import GridSpec

        fig = plt.figure(
            num=None,
            figsize=(24, 10),
            dpi=150,
            facecolor=None,
            edgecolor=None,
            frameon=True,
        )
        gs = GridSpec(2, 1, figure=fig, height_ratios=[3, 1], hspace=0.4)
        ax = fig.add_subplot(gs[0])
        ax2 = fig.add_subplot(gs[1])
        ax.set_xlabel("wavelength (nm)")
        ax.set_ylabel("Counts")
        ax2.set_title("sky subtraction residuals", fontsize=12)
        ax2.set_xlabel("wavelength (nm)")
        ax2.set_ylabel("residual / error")
        if title:
            ax.set_title(title, fontsize=14)

        def refresh_and_plot(pause=None):
            for axis in [ax, ax2]:
                handles, labels = axis.get_legend_handles_labels()
                unique_handles = []
                unique_labels = []

                for handle, label in zip(handles, labels):
                    if not label or label.startswith("_") or label in unique_labels:
                        continue

                    unique_handles.append(handle)
                    unique_labels.append(label)

                existing_legend = getattr(axis, "legend_", None)
                if existing_legend is not None:
                    existing_legend.remove()

                if unique_handles:
                    lgnd = axis.legend(
                        unique_handles,
                        unique_labels,
                        loc="upper right",
                        bbox_to_anchor=(1.2, 1.0),
                        prop={"size": 8},
                    )
                    for legobj in lgnd.legend_handles:
                        try:
                            legobj.set_sizes([30])
                            legobj.set_alpha(0.7)
                        except AttributeError as e:
                            self.log.debug(f"refresh_and_plot: `legobj.set_sizes([30])` failed, continuing: {e}")
            fig.canvas.draw()
            fig.canvas.flush_events()
            if pause:
                plt.pause(pause)
            else:
                plot.show()

        # BUILD THE MASKS FOR PLOTTING VARIOUS DATA POINTS
        mask_everything = imageMapOrder["wavelength"] > 0.0
        mask_object = imageMapOrder["flagged_object_clipped"] == True
        mask_all_clipped = (imageMapOrder["flagged_all_clipped"] == True) | (
            imageMapOrder["flagged_object_clipped"] == True
        )
        mask_bad_pixel = imageMapOrder["flagged_bad_pixel_clipped"] == True
        mask_order_edge = imageMapOrder["flagged_edge_clipped"] == True

        # LINES
        wl_not_clipped = imageMapOrder.loc[~mask_all_clipped, "wavelength"].values
        flux_not_clipped = imageMapOrder.loc[~mask_all_clipped, "flux"].values
        flux_percentile_smoothed = imageMapOrder.loc[~mask_all_clipped, "flux_percentile_smoothed"].values
        flux_minus_smoothed_residuals = imageMapOrder.loc[~mask_all_clipped, "flux_minus_smoothed_residual"].values
        flux_minus_smoothed_residual_upper_limit = imageMapOrder.loc[
            ~mask_all_clipped, "flux_minus_smoothed_residual_upper_limit"
        ].values
        flux_upper_limit = imageMapOrder.loc[~mask_all_clipped, "flux_upper_limit"].values

        if tck:
            mask_noisy = imageMapOrder["flagged_noisy_region"] == True
            mask_nonSkyline = imageMapOrder["flagged_sky_line"] == SKY_LINE_NOT_FLAGGED
            mask_skyline = imageMapOrder["flagged_sky_line"].isin(["rise", "fall", "line"])
            mask_skynode = imageMapOrder["flagged_sky_line"].isin(["node"])
            mask_bspline_clipped = imageMapOrder["flagged_bspline_clipped"] == True
            flux_bspline_sky_residuals = imageMapOrder.loc[~mask_all_clipped, "sky_residuals"].values
            # sky_flux_rolling_median = imageMapOrder.loc[~mask_all_clipped, "sky_flux_rolling_median"].values
            sky_residual_floor = imageMapOrder.loc[~mask_all_clipped, "sky_residual_floor"].values
            sky_residual_rolling_average = imageMapOrder.loc[~mask_all_clipped, "sky_residual_rolling_average"].values

        # SET PLOT LIMITS
        mean, median, std = sigma_clipped_stats(
            imageMapOrder.loc[~mask_all_clipped & (imageMapOrder["flux"] > -50), "flux"].values,
            sigma=7.0,
            maxiters=3,
        )
        range_sigma = 11
        ax.set_ylim(mean - std, mean + range_sigma * std)

        # PLOT SKY LINES AS VERTICAL LINES ON SKY PANEL
        mask = skylinesDF["ISOLATED"] == True
        calibrationSkylines = pd.to_numeric(skylinesDF.loc[mask, "WAVELENGTH"], errors="coerce").dropna().to_numpy()
        otherSkylines = pd.to_numeric(skylinesDF.loc[~mask, "WAVELENGTH"], errors="coerce").dropna().to_numpy()

        for ww in calibrationSkylines:
            ax.axvline(ww, color="blue", alpha=0.5, linewidth=0.6)
            ax2.axvline(ww, color="blue", alpha=0.5, linewidth=0.6)
        if len(calibrationSkylines):
            ax.plot([], [], color="blue", alpha=0.7, linewidth=0.8, label="calibration skyline")
            ax2.plot([], [], color="blue", alpha=0.7, linewidth=0.8, label="calibration skyline")

        for ww in otherSkylines:
            ax.axvline(ww, color="gray", alpha=0.5, linewidth=0.6)
            ax2.axvline(ww, color="gray", alpha=0.5, linewidth=0.6)
        if len(otherSkylines):
            ax.plot([], [], color="gray", alpha=0.7, linewidth=0.8, label="skyline")
            ax2.plot([], [], color="gray", alpha=0.7, linewidth=0.8, label="skyline")

        mmin = imageMapOrder.loc[(~mask_object), "wavelength"].values.min()
        mmax = imageMapOrder.loc[(~mask_object), "wavelength"].values.max()
        ax.set_xlim(mmin, mmax)
        ax2.set_xlim(mmin, mmax)

        # Put a legend on plot
        box = ax.get_position()
        ax.set_position([box.x0, box.y0, box.width * 0.95, box.height])
        box2 = ax2.get_position()
        ax2.set_position([box2.x0, box2.y0, box2.width * 0.95, box2.height])

        # FLUX - SMOOTHED RESIDUALS
        if True and not tck:
            mean, median, std = sigma_clipped_stats(
                imageMapOrder.loc[
                    ~mask_all_clipped & (imageMapOrder["flux_minus_smoothed_residual"] > -50),
                    "flux_minus_smoothed_residual",
                ].values,
                sigma=3.0,
                maxiters=3,
            )
            range_sigma = 5
            ax2.set_ylim(mean - range_sigma * std, mean + range_sigma * std)
            ax2.scatter(
                wl_not_clipped,
                flux_minus_smoothed_residuals,
                s=1,
                c="grey",
                alpha=0.2,
                zorder=1,
                label="flux residuals (windowed)",
            )

            if False:
                ax2.scatter(
                    wl_not_clipped,
                    flux_minus_smoothed_residual_upper_limit,
                    s=1,
                    c="red",
                    alpha=0.01,
                    zorder=1,
                    label="flux residuals upper limit",
                )
        elif True:
            mean, median, std = sigma_clipped_stats(
                imageMapOrder.loc[
                    ~mask_all_clipped & (imageMapOrder["sky_residuals"] > -50),
                    "sky_residuals",
                ].values,
                sigma=5.0,
                maxiters=3,
            )
            range_sigma = 7
            ax2.set_ylim(0, mean + range_sigma * std)
            ax2.scatter(
                wl_not_clipped,
                flux_bspline_sky_residuals,
                s=1,
                c="grey",
                alpha=0.2,
                zorder=1,
                label="flux residuals (windowed)",
            )
            ax2.plot(
                wl_not_clipped,
                sky_residual_floor,
                c="blue",
                alpha=0.2,
                zorder=1,
                label="sky residual floor",
            )

            ax2.plot(
                wl_not_clipped,
                sky_residual_rolling_average,
                c="green",
                alpha=0.5,
                zorder=1,
                label="sky residual rolling average",
            )

            if not isinstance(knots, bool):
                ax2.scatter(
                    knots,
                    np.zeros_like(knots) + 0.5,
                    marker="v",
                    s=1,
                    c="red",
                    alpha=0.5,
                    zorder=10,
                    label="bspline knots",
                )

        ## UNCLIPPED
        if True:
            ax.scatter(
                wl_not_clipped,
                flux_not_clipped,
                s=1,
                c="green",
                alpha=0.1,
                zorder=1,
                label="unclipped",
            )
        if False:
            ax.scatter(
                wl_not_clipped,
                flux_upper_limit,
                s=1,
                c="red",
                alpha=0.01,
                zorder=1,
                label="flux upper limit (windowed)",
            )
        if True and not tck:
            # SHOW ROLLING SCATTER
            ax.scatter(
                wl_not_clipped,
                flux_percentile_smoothed,
                s=1,
                c="blue",
                alpha=0.01,
                zorder=5,
                label="flux percentile smoothed (windowed)",
            )

        ## EDGES
        if False and not tck:
            ax.scatter(
                imageMapOrder.loc[mask_order_edge, "wavelength"].values,
                imageMapOrder.loc[mask_order_edge, "flux"].values,
                s=1,
                marker="x",
                c="green",
                alpha=0.1,
                zorder=2,
                label="edge clipped",
            )

        ## BAD PIXELS
        if True and not tck:
            ax.scatter(
                imageMapOrder.loc[mask_bad_pixel, "wavelength"].values,
                imageMapOrder.loc[mask_bad_pixel, "flux"].values,
                s=1,
                marker="v",
                c="red",
                alpha=0.1,
                zorder=2,
                label="bad pixels clipped",
            )
        # refresh_and_plot(0.2)

        ## OBJECT
        if True and not tck:
            ax.scatter(
                imageMapOrder.loc[mask_object, "wavelength"].values,
                imageMapOrder.loc[mask_object, "flux"].values,
                s=1,
                c="cyan",
                alpha=0.1,
                zorder=2,
                label="object",
            )
            # refresh_and_plot(0.2)

        if not tck:
            plt.pause(1)
            plt.close("all")  # close the figure
            return

        ## SHOT-NOISE
        if False:
            ax.scatter(
                imageMapOrder.loc[(~mask_all_clipped & mask_nonSkyline), "wavelength"].values,
                imageMapOrder.loc[(~mask_all_clipped & mask_nonSkyline), "flux"].values,
                s=1,
                c="green",
                alpha=0.1,
                zorder=1,
                label="shot-noise",
            )
            refresh_and_plot(0.2)

        # PREDICTED SKYLINES - ORANGE
        if True:
            ax.scatter(
                imageMapOrder.loc[(~mask_all_clipped & mask_skyline), "wavelength"].values,
                imageMapOrder.loc[(~mask_all_clipped & mask_skyline), "flux"].values,
                s=1,
                c="orange",
                alpha=0.3,
                zorder=2,
                label="predicted skyline",
            )
            # refresh_and_plot(0.2)

        # PREDICTED SKYLINE WINGS - RED
        if True:
            ax.scatter(
                imageMapOrder.loc[(~mask_all_clipped & mask_skynode), "wavelength"].values,
                imageMapOrder.loc[(~mask_all_clipped & mask_skynode), "flux"].values,
                s=1,
                c="red",
                alpha=0.3,
                zorder=3,
                label="predicted skyline wings/peak",
            )
            # refresh_and_plot(0.2)

        # BSPLINE CLIPPED
        if True:
            # SHOW BSPLINE CLIPPED FROM PREVIOUS ITERATION
            ax.scatter(
                imageMapOrder.loc[(mask_bspline_clipped), "wavelength"].values,
                imageMapOrder.loc[(mask_bspline_clipped), "flux"].values,
                s=1,
                c="blue",
                alpha=1,
                zorder=10,
                label="bspline clipped",
            )
            # refresh_and_plot(0.2)

        # NOISY DATA REGION
        if True:
            ax.scatter(
                imageMapOrder.loc[(mask_noisy), "wavelength"].values,
                imageMapOrder.loc[(mask_noisy), "flux"].values,
                s=2,
                marker="x",
                c="grey",
                alpha=0.3,
                zorder=4,
                label="noisy region",
            )
            # refresh_and_plot(0.2)

        # PLOT SKY RESIDUALS
        if False:
            ax.scatter(
                imageMapOrder.loc[mask_all_clipped, "wavelength"].values,
                imageMapOrder.loc[mask_all_clipped, "sky_residuals"].values,
                s=1,
                c="green",
                alpha=1,
                zorder=13,
                label="sky residuals",
            )
            refresh_and_plot(0.2)

        # CLIPPED RESIDUALS
        if False:
            ax.scatter(
                imageMapOrder.loc[(imageMapOrder["sky_residuals_clipped"] == True), "wavelength"].values,
                imageMapOrder.loc[(imageMapOrder["sky_residuals_clipped"] == True), "sky_residuals"].values,
                s=5,
                c="red",
                marker="x",
                alpha=1,
                zorder=13,
                label="clipped residuals",
            )
            refresh_and_plot(0.2)

        wl = np.linspace(
            imageMapOrder["wavelength"].min(),
            imageMapOrder["wavelength"].max(),
            1000000,
        )
        sky = _evaluate_sky_spline(wl, tck)
        # sky_d1 = ip.splev(wl, tck, der=1)
        # sky_d2 = ip.splev(wl, tck, der=2)
        # sky_d3 = ip.splev(wl, tck, der=3)
        # ax.plot(wl, sky, label="sky model", c="#268bd2", zorder=10, alpha=0.7)

        ## BSPLINE SKY
        if True:
            ax.plot(
                wl,
                sky,
                label="sky model bspline",
                c="purple",
                zorder=3,
                alpha=0.5,
            )
            # refresh_and_plot(0.2)
            # ax.plot(wl, sky_d2 / 100, label="sky model 2nd derivative / 100", c="violet", zorder=3, alpha=0.2)

        # ROLLING MEDIAN OF THE SKY SUBTRACTED FLUX
        if False:
            ax.plot(
                wl_not_clipped,
                sky_flux_rolling_median,
                label="sky flux_rolling_median",
                c="purple",
                zorder=3,
                alpha=0.5,
            )
            # ax.plot(wl, sky_d2 / 100, label="sky model 2nd derivative / 100", c="violet", zorder=3, alpha=0.2)

        if False:
            ax.plot(
                wl,
                sky_d1,
                label="sky model derivative",
                c="pink",
                zorder=5,
                alpha=0.5,
            )
            refresh_and_plot(0.2)
            # ax.plot(wl, sky_d2 / 100, label="sky model 2nd derivative / 100", c="violet", zorder=3, alpha=0.2)

        if False:
            ax.plot(
                wl,
                sky_d3,
                label="sky model derivative 3",
                c="orange",
                zorder=5,
                alpha=0.5,
            )
            refresh_and_plot(0.2)

        if False:
            # SHOW ROLLING SCATTER
            ax.plot(
                imageMapOrder.loc[(mask_all_clipped), "wavelength"].values,
                imageMapOrder.loc[(mask_all_clipped), "residual_windowed_long_median"].values - 2 * std,
                c="black",
                alpha=0.3,
                zorder=0,
                label="residual windowed std",
            )
            refresh_and_plot(0.2)

        ax2.legend(loc="upper right", bbox_to_anchor=(1.05, 1.0), prop={"size": 8})
        ax.legend(loc="upper right", bbox_to_anchor=(1.05, 1.0), prop={"size": 8})

        # plt.pause(0.4)
        plt.show()
        plt.close("all")  # close the figure

    # use the tab-trigger below for new method
    # xt-class-method
