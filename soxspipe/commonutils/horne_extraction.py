#!/usr/bin/env python
"""
*perform optimal source extraction using the Horne method (Horne 1986)*

Author
: Marco Landoni & David Young

Date Created
: May 17, 2023
"""

import os
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from types import MappingProxyType
from typing import TYPE_CHECKING, Any, NamedTuple

from .barycentric_correction import with_soxs_velocity_cards
from .base_util import base_util
from .extraction_notes import extraction_note_logger, format_extraction_notes
from .figure_guard import closes_its_figures
from .filenamer import filenamer
from .instrument_identifier import SOXS_INSTRUMENT, instrument_identifier
from .on_target_frames import with_frame_accounting
from .qual_bits import (
    QUAL_CLIP_REJECTED,
    QUAL_COLUMN,
    QUAL_MASKED_PIXEL,
    QUAL_NO_DATA,
    QUAL_SLIT_EDGE,
    SLICE_QUAL_COLUMN,
    SLICE_SHARE_COLUMNS,
)
from .sky_shift_error import (
    ATTACHED_ARC_KEY,
    NIR_FIT_BASIS,
    NIR_OFFSET_BASIS,
    NIR_UNTUNED_BASIS,
    NIR_VELOCITY_BASIS,
    NIR_VELOCITY_OFFSET_BASIS,
    SOURCE_GLOBAL,
    SOURCE_OWN_OFFSET,
    SOURCE_OWN_SEED,
    UNCERTAINTY_KEY,
    UNTUNED_KEY,
    median_standard_error_nm,
    nir_shift_error_for,
    sky_shift_error_qc_name,
    uncertainty_of_untuned_order_nm,
)
from .spectrum_ascii import ascii_spectrum_path, write_ascii_spectrum
from .spectrum_columns import ERR_COUNTS_COLUMN, FLUX_BOXCAR_COUNTS_COLUMN
from .spectrum_names import SPECTRUM_SUFFIX, SPECTRUM_TABLE_LABEL
from .wavelength_keywords import with_merged_spectrum_cards

if TYPE_CHECKING:
    import numpy as np
    import pandas as pd
    from astropy.io.fits import Header

    from soxspipe.commonutils.order_blaze_curves import order_curve

    from .image_transformer import image_transformer
    from .log_grid_merge import OrderPixels
    from .nir_sky_refit import order_sky_correction, sky_refit_result, sky_tuning_settings
    from .rotator_flexure import flexure_coeffs, order_shift, sky_measurement
    from .slit_end_margin import object_position, position_check
    from .telluric_correction import telluric_correction
    from .telluric_shift import telluric_shift_result

os.environ["TERM"] = "vt100"


class profile_clip_cap_rows(NamedTuple):
    """Slit rows of one order that stopped at the profile clipping iteration limit while still clipping.

    ``zeroed`` counts the rows that held too few points for the polynomial order at the first fit and got a zero
    profile. Rows with no usable points at all are not counted, because fully masked or off-order rows are routine.
    """

    refitted: int
    kept: int
    zeroed: int = 0


class shift_source(NamedTuple):
    """Where one order's applied sky shift came from (DY-2461): ``value`` is ``SHIFT_SOURCE_MEASURED``,
    ``SHIFT_SOURCE_MODEL`` or ``SHIFT_SOURCE_NONE``, and ``comment`` is the short reason, which fits the header comment
    of the ``SKY SHIFT O<n> SRC`` card."""

    value: str
    comment: str


class shift_error(NamedTuple):
    """The uncertainty of one order's applied sky shift (DY-2359): ``valueNm`` is the ``SKY SHIFT O<n> ERR`` value and
    ``comment`` says which formula gave it, short enough for the ``SKY SHIFT O<n> ERR`` header card."""

    valueNm: float
    comment: str


# THE VALUES OF THE SKY SHIFT O<n> SRC CARD: THE SHIFT COMES FROM THE ORDER'S OWN SKY LINES, INCLUDING A NIR OWN-SEED
# ORDER (MEASURED), FROM A PREDICTION (MODEL: VIS r PREDICTED OR COMBINED, VIS u/g, NIR GLOBAL-FIT ORDERS WITH SOURCE
# global OR own-offset, AND ANY ORDER SHIFTED BY THE ROTATOR-FLEXURE MODEL), OR WAS NEVER APPLIED, SO THE 0 IN ITS
# SKY SHIFT O<n> CARD IS A PLACEHOLDER (NONE)
SHIFT_SOURCE_MEASURED = "measured"
SHIFT_SOURCE_MODEL = "model"
SHIFT_SOURCE_NONE = "none"
# AN ORDER THE TUNING NEVER MEASURED (NO DATA OR NO MATCHED LINE) HAS NO STATISTICS TO CARRY ITS SOURCE
NO_SKY_LINE_SHIFT_SOURCE = shift_source(SHIFT_SOURCE_NONE, "no sky line matched")
# MINIMUM DISTINCT CATALOGUE SKY LINES KEPT AFTER CLIPPING FOR AN ORDER'S OWN SHIFT TO BE APPLIED, ON EVERY PER-ORDER
# PATH (DY-1645 FOR SOXS VIS, DY-2731 FOR THE REST)
MIN_SHIFT_LINES = 2
# THE SKY SHIFT O<n> SRC CLASS OF A NIR GLOBAL-FIT ORDER BY ITS SOURCE: ONLY AN OWN-SEED ORDER KEEPS ITS MEASURED SHIFT
NIR_SOURCE_CLASSES = {
    SOURCE_GLOBAL: SHIFT_SOURCE_MODEL,
    SOURCE_OWN_OFFSET: SHIFT_SOURCE_MODEL,
    SOURCE_OWN_SEED: SHIFT_SOURCE_MEASURED,
}
# THE 80-CHARACTER FITS CARD LEAVES ABOUT 31 CHARACTERS FOR THE COMMENT OF A SKY SHIFT O<n> SRC CARD
SNR_REFUSAL_COMMENT = "sky-line SNR below threshold"
SECOND_LINE_REFUSAL_COMMENT = "2nd sky line SNR below min"
R_PREDICTED_COMMENT = "predicted from i and ABSROT"
R_COMBINED_COMMENT = "combined with i prediction"
UG_MODEL_COMMENT = "predicted from r/i and ABSROT"
UG_SKIPPED_COMMENT = "u/g transfer model not applied"
UG_NO_MODEL_COMMENT = "no u/g transfer model"
NO_GLOBAL_CORRECTION_COMMENT = "no global-fit correction"
NO_FLEXURE_CURVE_COMMENT = "no flexure curve for the order"
# WHERE A SHIFT OF THE ROTATOR-FLEXURE MODEL CAME FROM, IN THE LOG LINE OF THE SHIFT
FLEXURE_LOG_SOURCE = " (from the rotator-flexure model)"
# THE COMMENTS OF THE SKY SHIFT O<n> ERR CARD, ONE PER FORMULA (DY-2359)
ERROR_MEASURED_COMMENT = "SE of median of sky lines"
ERROR_R_PREDICTED_COMMENT = "r-from-i model rms"
ERROR_R_COMBINED_COMMENT = "measured + r-from-i model"
ERROR_UG_MODEL_COMMENT = "u/g model rms"
ERROR_UNTUNED_COMMENT = "untuned arm value"
ERROR_ATTACHED_ARC_COMMENT = "attached-arc arm value"
ERROR_FLEXURE_COMMENT = "flexure model rms"
# THE ERROR CARD IS WRITTEN TO THE 5TH DECIMAL (0.01 pm): THE VALUES ARE 0.0008 TO 0.08 nm
SHIFT_ERROR_DECIMALS = 5
# THE LEGEND LABEL (AND LINE GID) OF THE 1-SIGMA ERROR LINE ON THE OPTIMAL-FLUX PANEL OF THE EXTRACTED-SPECTRUM QC PLOT
EXTRACTION_ERROR_LABEL = "1σ Error (√variance)"
# THE COMMENT OF THE ERROR CARD OF AN ORDER THE TUNING LEFT UNSHIFTED, BY THE KEY OF ITS sky-shift-uncertainty-nm VALUE
UNTUNED_ERROR_COMMENTS = {UNTUNED_KEY: ERROR_UNTUNED_COMMENT, ATTACHED_ARC_KEY: ERROR_ATTACHED_ARC_COMMENT}
# THE COMMENT OF THE ERROR CARD OF A NIR ORDER, BY WHAT ITS ERROR IS BASED ON (nir_shift_error_for)
NIR_ERROR_COMMENTS = {
    NIR_OFFSET_BASIS: "SE of own offset",
    NIR_FIT_BASIS: "global-fit rms",
    NIR_VELOCITY_BASIS: "velocity-fit rms",
    NIR_VELOCITY_OFFSET_BASIS: "velocity rms + offset SE",
    NIR_UNTUNED_BASIS: ERROR_UNTUNED_COMMENT,
}

# WIDTH IN COLUMNS OVER WHICH THE LOCAL FRACTION OF USABLE PIXELS IS MEASURED IN EACH SLIT ROW
PROFILE_SUPPORT_WINDOW = 51
# A MASKED PIXEL IN A ROW WITH LESS LOCAL USABLE FRACTION THAN THIS HAS AN UNCONSTRAINED PROFILE
PROFILE_MIN_LOCAL_SUPPORT = 0.5
# A COLUMN SPILLS IF THE USABLE ROW NEXT TO THE UNSUPPORTED EDGE HOLDS THIS FRACTION OF THE COLUMN PEAK
SLIT_EDGE_PEAK_FRACTION = 0.5
# AN ORDER SPILLS IF MORE THAN THIS FRACTION OF ITS COLUMNS ARE TRUNCATED AT THE SLIT EDGE
SLIT_EDGE_ORDER_FRACTION = 0.2
# WARN WHEN THE SLIT-END MARGIN CHECK COVERS LESS THAN THIS FRACTION OF THE SLICES OF AN ORDER AT ONE NOD POSITION
MINIMUM_CHECKED_FRACTION = 0.5
SLIT_END_MARGIN_SETTING = "slit-end-margin-arcsec"

# SLIT POSITION (ARCSEC) ON WHICH THE BOXCAR FALLBACK IS CENTRED WHEN NO OBJECT TRACE WAS FOUND
SLIT_CENTRE_ARCSEC = 0.0

# SHORT ENOUGH TO FIT ON THE FITS HEADER CARD NEXT TO THE HIERARCH KEYWORD AND THE TEXT VALUE
EXTRACT_METHOD_QC_COMMENT = "Optimal, or boxcar if no trace"
SKY_TUNING_QC_COMMENT = "Wavelength tuning to sky lines"
SKY_TUNING_SKIPPED_QC_VALUE = "skipped: attached arc"
# THE RECIPE SETTING THAT SWITCHES THE SKYLINE WAVELENGTH TUNING ON OR OFF (DY-1154), AND ITS QC VALUE WHEN OFF
SKY_TUNING_SETTING = "tune-wavelength-to-skylines"
SKY_TUNING_SWITCHED_OFF_QC_VALUE = "skipped: switched off"
# THE SKY TUNING QC VALUES OF THE NIR GLOBAL FIT, AND OF ITS FALLBACK TO ONE MEDIAN SHIFT PER ORDER (DY-1968)
SKY_TUNING_GLOBAL_QC_VALUE = "skylines-global"
SKY_TUNING_PER_ORDER_QC_VALUE = "skylines-per-order"

# THE RECIPE SETTING THAT SWITCHES THE TELLURIC-LINE SHIFT MEASUREMENT OFF WHEN IT IS False (DY-1969). THE MEASUREMENT
# NEVER FAILS A RECIPE. WITH IT OFF THERE IS NO SHIFT TO APPLY, SO THE NIR TELLURIC CORRECTION (DY-2462) CHANGES NO
# WAVELENGTH EITHER
TELLURIC_SHIFT_SETTING = "measure-telluric-shift"

# A NIR SKY LINE MUST STAND OUT FROM ITS SURROUNDINGS BY THIS MANY TIMES THE SAMPLE-TO-SAMPLE NOISE (DY-1968)
NIR_SKY_PEAK_PROMINENCE_SIGMA = 5
# TWO PEAKS CLOSER THAN THIS (IN SAMPLES) ARE ONE BLENDED LINE, SO ONLY THE HIGHER IS KEPT
NIR_SKY_PEAK_MIN_SEPARATION_PX = 5

# SKY-LINE MATCH TOLERANCES (nm) FOR THE THREE TUNING ITERATIONS OF AN ORDER MEASURED FROM SCRATCH
SKYLINE_TOLERANCES_NM = (0.5, 0.1, 0.1)
# MATCH TOLERANCE (nm) FOR EACH ITERATION OF THE VIS r ORDER WHEN IT STARTS AT THE SHIFT PREDICTED FROM i (DY-1645)
R_SEEDED_TOLERANCE_NM = 0.05

# THE RECIPE SETTING FOR THE ORDER MERGE: A PIXEL WITH MORE THAN THIS MANY TIMES THE LOCAL MEDIAN VARIANCE IS DROPPED
# BEFORE THE MERGE RESAMPLES (DY-2078). 1e6 SITS ABOVE THE LARGEST RATIO OF A SKYLINE PIXEL (5.6e5) AND BELOW THE
# DY-2078 PIXEL (6.6e6) ON THE RECORDED NIR AND VIS EXTRACTIONS. A SETTINGS FILE WITHOUT THE KEY USES THE DEFAULT
MERGE_VARIANCE_CLIP_SETTING = "merge-variance-clip-factor"
MERGE_VARIANCE_CLIP_DEFAULT = 1.0e6
# NUMBER OF NEIGHBOURING PIXELS, IN WAVELENGTH ORDER, THAT THE LOCAL MEDIAN VARIANCE IS TAKEN OVER
MERGE_VARIANCE_WINDOW = 101

# THE RECIPE SETTING FOR THE OPTIMAL EXTRACTION: A SLICE WHOSE UNMASKED PIXELS HOLD LESS THAN THIS FRACTION OF THE
# NORMALISED OBJECT PROFILE GETS NO OPTIMAL FLUX AND IS DROPPED (DY-2195; THE DEFAULT IS CHOSEN IN THE HORNE EXTRACTION
# DOCS). A SETTINGS FILE WITHOUT THE KEY USES THE DEFAULT; 0 KEEPS EVERY SLICE
MINIMUM_PROFILE_FRACTION_SETTING = "horne-extraction-minimum-profile-fraction"
MINIMUM_PROFILE_FRACTION_DEFAULT = 0.05

# THE RECIPE SETTING FOR THE OPTIMAL EXTRACTION: A PIXEL WHOSE RESIDUAL FROM THE PROFILE MODEL, (D - P.f)^2 / V, IS
# MORE THAN THE SQUARE OF THIS SIGMA IS LEFT OUT OF THE OPTIMAL FLUX (HORNE 1986 STEP 8, DY-2221). ONE PIXEL PER
# WAVELENGTH COLUMN IS REJECTED PER PASS, FOR AT MOST RESIDUAL_CLIP_MAX_PASSES PASSES
RESIDUAL_CLIPPING_SIGMA_SETTING = "horne-extraction-residual-clipping-sigma"
RESIDUAL_CLIPPING_SIGMA_DEFAULT = 5.0
RESIDUAL_CLIP_MAX_PASSES = 5

# THE RECIPE SETTING FOR THE QUAL COLUMN OF THE MERGED SPECTRUM: A BIN GETS QUAL_MASKED_PIXEL OR QUAL_CLIP_REJECTED ONLY
# WHEN THE MASKED, OR THE CLIP-REJECTED, PIXELS HOLD MORE THAN THIS SHARE OF ITS EXTRACTION WEIGHT (DY-2741). A SETTINGS
# FILE WITHOUT THE KEY USES THE DEFAULT
QUAL_WEIGHT_THRESHOLD_SETTING = "qual-weight-threshold"
QUAL_WEIGHT_THRESHOLD_DEFAULT = 0.05


class OrderExtraction(NamedTuple):
    """The extraction of an order, and the pixels its residual clip rejected (DY-2626).

    ``extractions`` is the dataframe of the extracted slices. ``clipRejects`` is a boolean image on the rectified grid
    of the order, *True* for a pixel the residual clip rejected, or *None* for a boxcar-only extraction, which has no
    clip. It stays on the grid of the order, not sorted or filtered with the slices, so it can be mapped back to the
    detector pixels.
    """

    extractions: "pd.DataFrame"
    clipRejects: "np.ndarray | None"


@dataclass(frozen=True)
class FlatPassHandoff:
    """*what the flattened extraction of a frame hands to the not-flattened extraction of the same frame (DY-1680)*

    The not-flattened (response) extraction runs no skyline peak matching. It applies the per-order shifts that the
    flattened extraction of the same frame or nod pair measured. Both extractions trace the same unflattened frame, so
    the not-flattened extraction also reuses the flattened extraction's object trace instead of detecting it again
    (DY-1650).

    **Key Arguments:**

    - ``skyShiftsNm`` -- ``{order: wavelength shift (nm)}`` that the flattened extraction applied, or *None* when it
      skipped skyline tuning (attached arc, DY-1665)
    - ``objectTracePath`` -- path to the object-trace table the flattened extraction wrote, or *None* when it found
      no object trace
    - ``skyCorrections`` -- ``{order: order_sky_correction}`` of the NIR global sky-line fit (DY-1968), whose
      row-by-row wavelength correction the not-flattened extraction applies in place of the constant per-order
      shifts. *None* when the flattened extraction tuned each order on its own, or skipped tuning. Default *None*
    - ``telluricCorrection`` -- the ``telluric_correction`` the flattened extraction applied after the sky shifts
      (DY-2462), which the not-flattened extraction applies too, or *None* when it applied none. Default *None*
    """

    skyShiftsNm: Mapping[int | str, float] | None
    objectTracePath: str | None
    skyCorrections: Mapping[int, "order_sky_correction"] | None = None
    telluricCorrection: "telluric_correction | None" = None

    # COMPARABLE BUT NOT HASHABLE: THE SHIFTS ARE A READ-ONLY MAPPING, WHICH HAS NO HASH
    __hash__ = None

    def __post_init__(self) -> None:
        if self.skyShiftsNm is not None:
            object.__setattr__(self, "skyShiftsNm", MappingProxyType(dict(self.skyShiftsNm)))
        if self.skyCorrections is not None:
            object.__setattr__(self, "skyCorrections", MappingProxyType(dict(self.skyCorrections)))

    def __reduce__(self):
        # A MAPPINGPROXY CANNOT BE PICKLED, SO PICKLE (AND DEEP-COPY) THROUGH A PLAIN DICT
        shifts = None if self.skyShiftsNm is None else dict(self.skyShiftsNm)
        corrections = None if self.skyCorrections is None else dict(self.skyCorrections)
        return (type(self), (shifts, self.objectTracePath, corrections, self.telluricCorrection))


# TODO: revisit how the wavelength for each slice is calculated ... take from the continuum, or the central 3-5 pixels?


class horne_extraction(base_util):
    """
    *perform optimal source extraction using the Horne method (Horne 1986)*

    **Key Arguments:**

    - ``log`` -- logger
    - ``settings`` -- the settings dictionary
    - ``recipeSettings`` -- the recipe specific settings
    - ``skySubtractedFrame`` -- path to sky subtracted frame
    - ``unflattenedFrame`` -- path to unflattened frame
    - ``subtractedFrame`` -- path to the frame that has been subtracted in the AB or BA sequence. This is use to extract a sky spectrum. Default *False* (i.e. not used)
    - ``twoDMapPath`` -- path to 2D dispersion map image path
    - ``recipeName`` -- name of the recipe as it appears in the settings dictionary
    - ``qcTable`` -- the data frame to collect measured QC metrics
    - ``productsTable`` -- the data frame to collect output products (if False no products are saved to file)
    - ``dispersionMap`` -- the FITS binary table containing dispersion map polynomial
    - ``sofName`` -- the set-of-files filename
    - ``locationSetIndex`` -- the index of the AB cycle locations, or the offset stack's own index (nodding and
      offset modes only). Default *False*
    - ``startNightDate`` -- YYYY-MM-DD date of the observation night. Default ""
    - ``notFlattened`` -- flag to indicate if the frame is flattened or not. Default *False*
    - ``debug`` -- flag to indicate if debug mode is on (shows plots). Default *False*
    - ``turnOffMP`` -- turn off multiprocessing. True or False. Default *False*. If True, multiprocessing will be turned off and the recipe will run in serial. This is useful for debugging.
    - ``noTraceFallback`` -- if no object trace is found, fall back to a robust boxcar extraction centred on
      ``noTraceCentreArcsec`` instead of giving up. The fallback is flagged by ``traceFallback``, a warning in
      ``extractionNotes``, the ``EXTRACT METHOD`` QC and the plot label. Default *False* (no spectrum is extracted
      when there is no trace)
    - ``noTraceCentreArcsec`` -- the slit position (arcsec) the fallback aperture is centred on in every order. A nod
      frame gives the position its offset header predicts (DY-2746). Default is the slit centre, 0 arcsec
    - ``isKnownUntraced`` -- the recipe already knows that the frame has no object trace, so the trace is not looked
      for and the fallback extraction is made at once. Needs ``noTraceFallback``. Default *False*
    - ``scienceHeaders`` -- the headers of the raw science frames of the observation block. The attached-arc test
      measures the arc from the first frame's start and the last frame's end (DY-1666). Default *False* uses the
      header of ``skySubtractedFrame``
    - ``flatPass`` -- the ``FlatPassHandoff`` of the flattened extraction of the same frame. It is required when
      ``notFlattened`` is set, and a ``ValueError`` is raised without it. The not-flattened extraction applies its sky
      shifts and runs no skyline peak matching (DY-1680), and it reuses its object trace instead of detecting the trace
      again (DY-1650). Ignored by a flattened extraction. Default *None*
    - ``readNoise`` -- the read noise (e-) of one integration that the recipe resolved for the frame (the
      ``ESO DET NDSAMPLES`` table for SOXS NIR), for the signal-to-noise of the sky lines. Default *None* uses the
      detector default of the extractor's own detector lookup (DY-2323)
    - ``onTargetFrames`` -- the on-target frames that reach this extraction (``on_target_frame`` tuple). The merged
      spectrum gets their frame-accounting cards, on a copy of its header. Default *None* adds none (DY-2356)
    - ``slitEndMarginArcsec`` -- the margin (arcsec) that the object of a flux standard must keep from a usable slit
      end. An order where the object centre is within the margin in more than ``SLIT_EDGE_ORDER_FRACTION`` of the
      slices is kept in ``nearSlitEdgeOrders`` and counts in the ``N ORDERS NEAR SLIT EDGE`` QC. The slit image moves
      along the slit with the rotator, so the rotator-0 slit ends are not exact (DY-2509). Default *None* does not check
    - ``objectPositions`` -- the ``slit_end_margin.object_position`` of each nod position whose object the frame holds,
      each checked against the slit ends of its own difference frame. A frame that combines the A-B and the shifted B-A
      difference holds both, and its own mask does not show the slit ends of B (DY-2739). Default *None* checks the
      object trace in the frame itself
    - ``saturatedMask`` -- boolean image of the saturated raw pixels of the frames in the extraction, the shape of the
      frame. The flattened extraction counts the dispersion pixels whose object trace (within 3 arcsec of the fitted
      object centre, or of the slit centre of a fallback extraction, inside the order's WLMIN-WLMAX window) holds one.
      It keeps the count in ``saturatedTraceCount`` and adds the ``N SATURATED TRACE`` QC (DY-2721). Default *None*
      counts nothing
    - ``writeOrdersTable`` -- write the per-order ``_EXTRACTED_ORDERS`` table even when ``productsTable`` is False. No
      other product is written. The flattened extraction keeps the table's products-table row in
      ``ordersTableProduct`` for the recipe to add (DY-2718). Default *False*

    **Usage:**

    To setup your logger, settings and database connections, please use the ``fundamentals`` package (see tutorial here https://fundamentals.readthedocs.io/en/main/initialisation.html).

    To initiate a horne_extraction object, use the following:

    ```python
    from soxspipe.commonutils import horne_extraction
    optimalExtractor = horne_extraction(
        log=log,
        skySubtractedFrame=skySubtractedFrame,
        unflattenedFrame=unflattenedFrame,
        subtractedFrame=subtractedFrame,
        twoDMapPath=twoDMap,
        settings=settings,
        recipeName="soxs-stare",
        qcTable=qc,
        productsTable=products,
        dispersionMap=dispMap,
        sofName=sofName,
        locationSetIndex=locationSetIndex,
        startNightDate=startNightDate,
        debug=debug,
        turnOffMP=turnOffMP

    )
    qc, products = optimalExtractor.extract()
    ```

    """

    # THE SATURATED-PIXEL MASK GIVEN, AND THE SATURATED-TRACE COUNT `extract` SETS (DY-2721). CLASS ATTRIBUTES, SO AN
    # EXTRACTOR BUILT WITHOUT `__init__` COUNTS NOTHING
    saturatedMask = None
    saturatedTraceCount = None

    # THE NUMBER OF INTEGRATIONS THE SKY-SUBTRACTED FRAME AVERAGES; SET BY __init__ (DY-2323). A DOUBLE BUILT WITHOUT
    # __init__ THEREFORE GETS THE NDIT 1 SKY-LINE SNR
    ndit = 1

    # THE READ NOISE (E-) THE RECIPE RESOLVED FOR THE SKY-LINE SNR, OR NONE FOR THE DETECTOR DEFAULT (DY-2323)
    readNoise = None

    # SET TRUE IN __init__ WHEN NO OBJECT TRACE WAS FOUND AND noTraceFallback ASKED FOR A BOXCAR EXTRACTION INSTEAD
    noTraceFallback = False
    traceFallback = False
    # THE SLIT POSITION (ARCSEC) OF THE FALLBACK APERTURE, AND WHETHER THE TRACE SEARCH IS SKIPPED (DY-2746)
    noTraceCentreArcsec = SLIT_CENTRE_ARCSEC
    isKnownUntraced = False

    # WHETHER THE ORDER-MERGED SPECTRUM CARRIES A SKY_COUNTS COLUMN. NOD AND OFFSET EXTRACTIONS TURN IT OFF: THEIR "SKY"
    # FRAME IS THE OTHER NOD POSITION, NOT A SKY MODEL
    carrySkyCounts = True

    # {ORDER: SLIT-ILLUMINATION OFFSET (ARCSEC)} FOR THE FAINT-ORDER TRACE, OR NONE WHEN NOT MEASURED
    slitOffsetsArcsec = None

    # BLEND-MERGED VIS CALIBRATION SKYLINES, BUILT ON FIRST USE (SEE ``_merged_skylines``)
    _mergedSkylinesDF = None

    # THE FLATTENED PASS'S HAND-OFF READ BY A NOT-FLATTENED EXTRACTION (__init__), AND THE ONE THIS EXTRACTION BUILT
    flatPass = None
    flatPassHandoff = None
    # THE DETECTOR PIXELS THE RESIDUAL CLIP OF THE LAST EXTRACTION REJECTED (A BOOLEAN IMAGE OF THE FRAME), OR None WHEN
    # IT REJECTED NONE OR THE EXTRACTION IS BOXCAR ONLY (DY-2626)
    clipRejectMask = None
    # {ORDER: SHIFT (nm)} APPLIED BY THE LAST SKYLINE TUNING, OR None WHEN TUNING WAS SKIPPED
    skyShiftsNm = None
    # {ORDER: shift_source} OF THE SHIFTS IN skyShiftsNm (DY-2461), OR None WHEN TUNING WAS SKIPPED OR NOT BY ORDER
    skyShiftSources = None
    # THE NIR GLOBAL SKY-FIT SETTINGS (``sky_tuning_settings``), OR None OUTSIDE THE NIR ARM AND FOR AN X-SHOOTER
    # SETTINGS FILE WITHOUT A ``sky-tuning`` BLOCK. A DOUBLE BUILT WITHOUT __init__ THEREFORE KEEPS THE PER-ORDER TUNING
    nirSkyTuning = None
    # {ORDER: order_sky_correction} APPLIED BY THE LAST NIR GLOBAL FIT, OR None WHEN IT WAS NOT USED
    skyCorrections = None
    # THE telluric_correction THE LAST EXTRACTION APPLIED AFTER THE SKY SHIFTS, OR None FOR NONE (DY-2462)
    telluricCorrection = None
    # PATH TO THE OBJECT-TRACE TABLE THIS EXTRACTION USED, OR None WHEN NO TRACE WAS FOUND
    objectTracePath = None
    # THE TRACE'S PIXEL TABLE, OR None WHEN THERE IS NOTHING TO EXTRACT
    orderPixelTable = None
    # THE FRACTION OF THE TRACE SAMPLES IN WHICH THIS EXTRACTION DETECTED THE OBJECT, OR None WHEN IT SAMPLED NO TRACE.
    # THE QC TABLE CANNOT TELL: IT ALSO HOLDS THE ROWS OF EARLIER EXTRACTIONS (DY-2649)
    detectedFraction = None
    # THE ON-TARGET FRAMES THAT GIVE THE MERGED SPECTRUM ITS FRAME-ACCOUNTING CARDS, OR None WHEN IT GETS NONE
    onTargetFrames = None
    # THE MASK OF THE MERGED BINS THAT NO PIXEL OVERLAPS, SET BY THE SOXS LOG-GRID MERGE FOR THE QUAL COLUMN (DY-2352)
    noDataBins = None
    # TRUE FOR A FLUX STANDARD WHOSE FLAT-FIELDED EXTRACTION MEASURES THE ORDER-LEVEL RATIOS (DY-2485)
    measureOrderLevels = False
    # {ORDER: LEVEL FACTOR} FROM THE RESPONSE PRODUCT, APPLIED BEFORE THE MERGE, OR None (DY-2485)
    orderLevelFactors = None
    # THE ``join_ratio`` OF EACH JOIN THAT THIS EXTRACTION MEASURED, EMPTY WHEN IT MEASURED NONE (DY-2485)
    joinRatios = ()
    # {ORDER: order_curve} FROM THE RESPONSE PRODUCT, APPLIED BEFORE THE MERGE, OR None (DY-2717)
    orderCurves = None
    # THE ``curve_samples`` OF THE CURVE ORDERS THAT THIS STANDARD'S EXTRACTION COLLECTED FOR THE RESPONSE (DY-2717)
    curveSamples = ()
    # THE MARGIN (ARCSEC) A FLUX STANDARD'S OBJECT MUST KEEP FROM A USABLE SLIT END, OR None FOR NO CHECK (DY-2509)
    slitEndMarginArcsec = None
    # THE NOD POSITIONS OF THE OBJECT THAT THE MARGIN IS CHECKED AT, OR None FOR THE OBJECT TRACE ALONE (DY-2739)
    objectPositions = None
    # THE ORDERS WHERE THE OBJECT IS WITHIN THAT MARGIN, AS near_slit_end RECORDS
    nearSlitEdgeOrders = ()
    # TRUE TO WRITE THE ``_EXTRACTED_ORDERS`` TABLE WITHOUT A PRODUCTS TABLE (THE NOD AND OFFSET RECIPES, DY-2718)
    writeOrdersTable = False
    # THE PRODUCTS-TABLE ROW OF THAT TABLE, FOR THE RECIPE TO ADD, OR None WHEN NONE WAS WRITTEN OR IT HAS NO ROW
    ordersTableProduct = None

    def __init__(
        self,
        log,
        settings,
        recipeSettings,
        skySubtractedFrame,
        unflattenedFrame,
        twoDMapPath,
        subtractedFrame=False,
        recipeName=False,
        qcTable=False,
        productsTable=False,
        dispersionMap=False,
        sofName=False,
        locationSetIndex=False,
        startNightDate="",
        notFlattened=False,
        debug=False,
        turnOffMP=False,
        noTraceFallback=False,
        scienceHeaders=False,
        flatPass=None,
        slitOffsetsArcsec=None,
        carrySkyCounts=True,
        readNoise=None,
        onTargetFrames: Sequence[Any] | None = None,
        measureOrderLevels: bool = False,
        orderLevelFactors: Mapping[int, float] | None = None,
        orderCurves: "Mapping[int, order_curve] | None" = None,
        slitEndMarginArcsec: float | None = None,
        objectPositions: "Sequence[object_position] | None" = None,
        saturatedMask: "np.ndarray | None" = None,
        writeOrdersTable: bool = False,
        noTraceCentreArcsec: float = SLIT_CENTRE_ARCSEC,
        isKnownUntraced: bool = False,
    ):
        from astropy import units as u
        from astropy.nddata import CCDData

        from soxspipe.commonutils.fits_headers import read_ccd
        from soxspipe.commonutils.ndit import read_ndit
        from soxspipe.commonutils.toolkit import nodding_sequence_suffix

        # COLLECT THE WARNINGS AND ERRORS OF THE EXTRACTION AND THE HELPERS IT BUILDS, TO PRINT ON THE QC PLOTS
        log = extraction_note_logger(log)

        super().__init__(
            log, settings, associatedFrame=skySubtractedFrame, dispersionMap=dispersionMap, twoDMapPath=twoDMapPath
        )

        log.debug("instantiating a new 'horne_extraction' object")
        self.twoDMapPath = twoDMapPath
        self.products = productsTable
        self.writeOrdersTable = writeOrdersTable
        self.qc = qcTable
        self.slitEdgeOrders = []
        self.recipeName = recipeName
        self.sofName = sofName
        self.noddingSequence = ""
        self.recipeSettings = recipeSettings
        self.startNightDate = startNightDate
        self.debug = debug
        self.unflattenedFrame = unflattenedFrame
        self.turnOffMP = turnOffMP
        self.subtractedFrame = subtractedFrame
        self.noTraceFallback = noTraceFallback
        self.noTraceCentreArcsec = noTraceCentreArcsec
        self.isKnownUntraced = isKnownUntraced
        self.flatPass = flatPass
        self.slitOffsetsArcsec = slitOffsetsArcsec
        self.carrySkyCounts = carrySkyCounts
        self.readNoise = readNoise
        self.onTargetFrames = onTargetFrames
        self.measureOrderLevels = measureOrderLevels
        self.orderLevelFactors = orderLevelFactors
        self.orderCurves = orderCurves
        self.slitEndMarginArcsec = slitEndMarginArcsec
        self.objectPositions = objectPositions
        self.nearSlitEdgeOrders = []
        self.saturatedMask = saturatedMask
        # SET BY extract WHEN THERE IS A SATURATED-PIXEL MASK TO COUNT (DY-2721)
        self.saturatedTraceCount = None
        # THE telluric_correction THE LAST EXTRACTION APPLIED, SET BY _apply_telluric_shift (DY-2462)
        self.telluricCorrection = None

        if notFlattened and flatPass is None:
            raise ValueError(
                "A not-flattened extraction reads the object trace and the sky shifts of the flattened extraction of "
                "the same frame, so it needs the flat pass hand-off (`flatPass`)."
            )
        if isKnownUntraced and not noTraceFallback:
            raise ValueError("An extraction with `isKnownUntraced` has no object trace, so it needs `noTraceFallback`.")
        self.notFlattened = "_NOTFLAT" if notFlattened else ""

        # DETECTING SEQUENCE AUTOMATICALLY. A STARE RECIPE MAKES ONE SPECTRUM OF ITS SOF, WHATEVER THE NODDING OFFSET OF
        # THE FRAMES, SO ITS FILE IS THE ONE FLUX CALIBRATION REPLACES (DY-2627). THE NOD POSITIONS OF A STARE-MODE
        # REDUCTION ARE TOLD APART BY THE SOF NAME THEY ARE GIVEN
        self.noddingSequence = (
            ""
            if self._is_stare_recipe()
            else nodding_sequence_suffix(
                header=skySubtractedFrame.header, locationSetIndex=locationSetIndex, recipeName=recipeName
            )
        )

        # COLLECT SETTINGS FROM SETTINGS FILE
        # HALF LENGTH KEPT AS THE SETTING / 2 (MAY END IN .5) SO THE EXTRACTED SLIT IS AS LONG AS THE SETTING
        self.slitHalfLength = self.recipeSettings["horne-extraction-slit-length"] / 2
        self.clippingSigma = self.recipeSettings["horne-extraction-profile-clipping-sigma"]
        self.clippingIterationLimit = self.recipeSettings["horne-extraction-profile-clipping-iteration-count"]

        # OPEN THE SKY-SUBTRACTED FRAME
        if isinstance(skySubtractedFrame, CCDData):
            self.skySubtractedFrame = skySubtractedFrame
        else:
            self.skySubtractedFrame = read_ccd(
                skySubtractedFrame,
                hdu=0,
                unit=u.electron,
                hdu_uncertainty="ERRS",
                hdu_mask="QUAL",
                hdu_flags="FLAGS",
                key_uncertainty_type="UTYPE",
            )

        # THE RAW SCIENCE FRAMES OF THE OBSERVATION BLOCK, WHOSE FIRST START AND LAST END THE ATTACHED-ARC TEST USES
        self.scienceHeaders = list(scienceHeaders) if scienceHeaders else [self.skySubtractedFrame.header]

        # THE NUMBER OF INTEGRATIONS THE FRAME AVERAGES, FOR THE SKY-LINE SNR (DY-2323)
        self.ndit = read_ndit(self.skySubtractedFrame.header, self.kw, self.log)

        # THE INSTRUMENT, READ BEFORE THE TRACE BRANCH SO THE NO-TRACE FALLBACK HAS IT TOO. A FRAME WITH NO INSTRUME
        # CARD TAKES THE INSTRUMENT OF THE SETTINGS
        headerInstrument = self.skySubtractedFrame.header.get(self.kw("INSTRUME"))
        self.inst = (
            self.settings.get("instrument", SOXS_INSTRUMENT)
            if headerInstrument is None
            else instrument_identifier(headerInstrument)
        )
        self.nirSkyTuning = self._read_nir_sky_tuning()

        # USE SUBTRACTED FRAME (NODDING ONLY) TO EXTRACT A SKY SPECTRUM
        if subtractedFrame == False:
            self.subtractedFrame = None
        else:
            # OPEN THE SKY-MODEL FRAME
            if isinstance(subtractedFrame, CCDData):
                self.subtractedFrame = subtractedFrame
            else:
                self.subtractedFrame = read_ccd(
                    subtractedFrame,
                    hdu=0,
                    unit=u.electron,
                    hdu_uncertainty="ERRS",
                    hdu_mask="QUAL",
                    hdu_flags="FLAGS",
                    key_uncertainty_type="UTYPE",
                )

        # GET A TEMPLATE FILENAME USED TO NAME PRODUCTS
        if self.sofName:
            self.filenameTemplate = self.sofName + ".fits"
        else:
            self.filenameTemplate = filenamer(log=self.log, frame=self.skySubtractedFrame, settings=self.settings)

        from soxspipe.commonutils.toolkit import utility_setup

        self.qcDir, self.productDir = utility_setup(
            log=self.log,
            settings=settings,
            recipeName=recipeName,
            startNightDate=startNightDate,
        )

        # ADJUST SLIT HEIGHT IF BINNING IN USE
        if self.binx > 1 or self.biny > 1:
            if self.detectorParams["dispersion-axis"] == "x":
                self.slitHalfLength /= self.binx
            else:
                self.slitHalfLength /= self.biny

        # REMOVE ZEROS
        mask = (self.imageMap["wavelength"] == 0) & (self.imageMap["slit_position"] == 0)
        self.imageMap = self.imageMap.loc[~mask]

        if not self._find_object_trace(locationSetIndex):
            return

        # CHECK DIFFERENCE IN TIME BETWEEN OBJECT AND MPH FRAME
        mjdDispMap = self.twoDMap["WAVELENGTH"].header[self.kw("MJDOBS")]
        mjdObject = self.skySubtractedFrame.header[self.kw("MJDOBS")]
        self.log.print(f"\nTime difference between object and dispersion map: {mjdObject - mjdDispMap:.4f} days")

        # xpd-update-filter-dataframe-column-values

    def _find_object_trace(self, locationSetIndex) -> bool:
        """*find the object trace in each order, or reuse the trace the flattened extraction found (DY-1650)*

        Sets ``orderPixelTable`` and ``objectTracePath``. A flattened extraction also starts its ``flatPassHandoff``
        with the trace, so the not-flattened extraction of the same frame can reuse it even when this extraction finds
        no trace and stops early. A not-flattened extraction runs no continuum detection and adds no trace files,
        products or QCs. When the flat pass found no trace its hand-off holds no trace path, and the not-flattened
        extraction finds no trace either (a nod position can lack a trace while the other has one).

        **Key Arguments:**

        - ``locationSetIndex`` -- the index of the AB cycle locations, or the offset stack's own index

        **Return:**

        - ``hasTrace`` -- *False* when no trace was found and there is no boxcar fallback, so nothing can be extracted
        """
        from soxspipe.commonutils import detect_continuum
        from soxspipe.commonutils.detect_continuum import NoObjectTraceError
        from soxspipe.commonutils.toolkit import unpack_order_table

        if self.notFlattened:
            # BOTH PASSES TRACE THE SAME UNFLATTENED FRAME, SO THE FLATTENED PASS'S TRACE IS READ, NOT FOUND AGAIN
            productPath = self.flatPass.objectTracePath
            self.orderPixelTable = None
        elif self.isKnownUntraced:
            productPath = None
        else:
            detector = detect_continuum(
                log=self.log,
                traceFrame=self.unflattenedFrame,
                dispersion_map=self.dispersionMap,
                settings=self.settings,
                recipeSettings=self.recipeSettings,
                sofName=self.sofName,
                recipeName=self.recipeName,
                qcTable=self.qc,
                productsTable=self.products,
                locationSetIndex=locationSetIndex,
                startNightDate=self.startNightDate,
                debug=self.debug,
                slitOffsetsArcsec=self.slitOffsetsArcsec,
            )
            try:
                productPath, self.qc, self.products, _, self.orderPixelTable, _ = detector.get()
                self.detectedFraction = detector.detectedFraction
            except NoObjectTraceError as error:
                # NO SAMPLE OF ANY ORDER HOLDS A TRACE, WHICH IS ALSO A FRAME WITH NO TRACE (DY-2746)
                self.log.print(str(error))
                productPath, self.orderPixelTable = None, None

        self.objectTracePath = productPath
        if not self.notFlattened:
            self.flatPassHandoff = FlatPassHandoff(skyShiftsNm=None, objectTracePath=productPath)

        if productPath is None:
            # FAILED TO FIND THE TRACE
            if not self.noTraceFallback:
                return False
            self._use_boxcar_fallback()
        else:
            self._unpack_trace(productPath, unpack_order_table)
        return True

    def _use_boxcar_fallback(self):
        """*prepare a robust boxcar extraction at* ``noTraceCentreArcsec``, *for when no object trace was found*

        Sets ``orderPixelTable`` to a table of every order (the one slit position is then used for all of them), flags
        the fallback and logs a warning that reaches the QC plots.
        """
        import pandas as pd

        self.orderPixelTable = pd.DataFrame({"order": self.orderNums})
        self.traceFallback = True
        centre = (
            "the slit centre (slit position 0 arcsec)"
            if self.noTraceCentreArcsec == SLIT_CENTRE_ARCSEC
            else f"slit position {self.noTraceCentreArcsec:+.2f} arcsec, where the nod offset puts the object"
        )
        self.log.warning(
            "No object trace was found, so optimal extraction is not possible. "
            f"The spectrum is a robust boxcar extraction of a {2 * self.slitHalfLength:g}-pixel aperture "
            f"centred on {centre}. Check that the object is on the slit."
        )

    def _record_extract_method_qc(self):
        """*add the ``EXTRACT METHOD`` QC: ``optimal``, or ``boxcar`` when no object trace was found*

        Only the flattened extraction of a recipe that asks for the fallback records it, so the nodding and offset
        recipes and the unflattened re-extraction are unchanged.
        """
        from soxspipe.commonutils.toolkit import append_qc, utcnow_string

        if not self.noTraceFallback or self.notFlattened or isinstance(self.qc, bool):
            return
        self.qc = append_qc(
            self.qc,
            recipeName=self.recipeName,
            qcName="EXTRACT METHOD",
            qcValue="boxcar" if self.traceFallback else "optimal",
            qcComment=EXTRACT_METHOD_QC_COMMENT,
            obsDateUtc=self.dateObs,
            reductionDateUtc=utcnow_string(),
            qcUnit=None,
            toHeader=True,
        )

    def _record_aperture_width_qc(self, orderRectifiedImages: "list[dict[str, np.ndarray]]") -> None:
        """*add the ``EXTRACT APERTURE WIDTH`` QC: the rows of the rectified sky, which the flux calibration reads for
        BGFLUX (DY-2351)*

        ``SKY_COUNTS`` is the mean of the rectified sky over these rows, so the sky summed over the extraction aperture
        is that mean times their number. Every order has the same number of rows. Only the flattened extraction of a
        run that subtracted a sky model and carries ``SKY_COUNTS`` records it, so a nod or offset spectrum, and a stare
        spectrum with no sky model, get no ``BGFLUX``. The row is kept out of the header.

        **Key Arguments:**

        - ``orderRectifiedImages`` -- the rectified images of each order, whose ``fluxSky`` has one row per aperture
          pixel

        **Raises:**

        - ``ValueError`` -- if the ``fluxSky`` images of the orders differ in their number of rows
        """
        from soxspipe.commonutils.background_flux import APERTURE_WIDTH_QC_NAME
        from soxspipe.commonutils.toolkit import append_qc, utcnow_string

        if self.subtractedFrame is None or not self.carrySkyCounts or self.notFlattened or isinstance(self.qc, bool):
            return
        skyImages = [images["fluxSky"] for images in orderRectifiedImages if "fluxSky" in images]
        if not skyImages:
            return
        rowCounts = sorted({int(image.shape[0]) for image in skyImages})
        if len(rowCounts) > 1:
            raise ValueError(
                "The rectified sky images of the orders have different numbers of rows "
                f"({', '.join(map(str, rowCounts))}), so there is no single aperture width to sum the sky over."
            )
        self.qc = append_qc(
            self.qc,
            recipeName=self.recipeName,
            qcName=APERTURE_WIDTH_QC_NAME,
            qcValue=rowCounts[0],
            qcComment="Extraction aperture width the sky is summed over",
            obsDateUtc=self.dateObs,
            reductionDateUtc=utcnow_string(),
            qcUnit="px",
            toHeader=False,
        )

    def _count_saturated_trace(self, transformer: "image_transformer") -> int | None:
        """*count the dispersion pixels whose object trace holds a saturated raw pixel (DY-2721)*

        The trace of each order is the slit-centre curve the transformer centres its rectified grid on: the fitted
        object trace, or the slit centre of a fallback extraction.

        **Key Arguments:**

        - ``transformer`` -- the ``image_transformer`` of the extraction

        **Return:**

        - ``count`` -- the number of (order, dispersion pixel) pairs, or *None* for a not-flattened extraction or when
          there is no saturated-pixel mask

        **Raises:**

        - ``ValueError`` -- if the mask does not have the shape of the 2D map
        """
        from soxspipe.commonutils.saturation import (
            count_saturated_trace_pixels,
            saturated_trace_warning,
            transformer_order_traces,
        )

        if self.saturatedMask is None or self.notFlattened:
            return None
        orderImage = self.twoDMap["ORDER"].data
        if self.saturatedMask.shape != orderImage.shape:
            raise ValueError(
                f"The saturated-pixel mask has shape {self.saturatedMask.shape}, but the 2D map of the frame has shape "
                f"{orderImage.shape}."
            )
        count = count_saturated_trace_pixels(
            self.saturatedMask,
            orderImage,
            self.twoDMap["WAVELENGTH"].data,
            self.twoDMap["SLIT"].data,
            transformer_order_traces(transformer),
            self.dispersionAxis,
        )
        warning = saturated_trace_warning(count, self.recipeName, f"{self.sofName}{self.noddingSequence}")
        if warning:
            self.log.warning(warning)
        return count

    def _record_saturated_trace_qc(self) -> None:
        """*add the ``N SATURATED TRACE`` QC when the saturated trace was counted (DY-2721)*

        A nod or offset recipe extracts more than one difference into one QC table, and `report_output` keeps only the
        last row of a QC name, so each row holds the largest count of the table so far.
        """
        import pandas as pd

        from soxspipe.commonutils.saturation import SATURATED_TRACE_QC, SATURATED_TRACE_QC_COMMENT
        from soxspipe.commonutils.toolkit import append_qc, utcnow_string

        if self.saturatedTraceCount is None or isinstance(self.qc, bool):
            return
        earlier = pd.to_numeric(self.qc.loc[self.qc["qc_name"] == SATURATED_TRACE_QC, "qc_value"], errors="coerce")
        self.qc = append_qc(
            self.qc,
            recipeName=self.recipeName,
            qcName=SATURATED_TRACE_QC,
            qcValue=int(max([self.saturatedTraceCount, *earlier.dropna()])),
            qcComment=SATURATED_TRACE_QC_COMMENT,
            obsDateUtc=self.dateObs,
            reductionDateUtc=utcnow_string(),
            qcUnit="pixel",
            toHeader=True,
        )

    def _unpack_trace(self, productPath, unpack_order_table):
        """*read the detected object trace and drop the orders of a SOXS VIS continuum that was badly fitted*

        **Key Arguments:**

        - ``productPath`` -- path to the object-trace order table
        - ``unpack_order_table`` -- the toolkit function, imported by the caller
        """
        # UNPACK THE ORDER TABLE
        orderPolyTable, self.orderPixelTable, orderMetaTable = unpack_order_table(
            log=self.log, orderTablePath=productPath
        )

        # ORDER CHECK IN CASE OF POOR CONTINUUM FITTING
        # GET UNIQUE VALUES IN COLUMN
        if self.arm.upper() == "VIS" and self.inst == SOXS_INSTRUMENT:
            keepOrders = []
            uniqueOrders = self.orderPixelTable["order"].unique()
            for o in uniqueOrders:
                mask = self.orderPixelTable["order"] == o
                if self.orderPixelTable.loc[mask][f"{self.axisA}coord_centre"].std() < 100:
                    keepOrders.append(o)
                else:
                    self.log.warning(f"Bad continuum fit to order {o}; this order will not be extracted")
            mask = self.orderPixelTable["order"].isin(keepOrders)
            self.orderPixelTable = self.orderPixelTable.loc[mask]

    def extract(self):
        """*extract the full spectrum order-by-order and return FITS Binary table containing order-merged spectrum*

        **Return:**

        - ``qcTable`` -- the data frame to collect measured QC metrics
        - ``productsTable`` -- the data frame to collect output products
        - ``mergedSpectumDF`` -- path to the FITS binary table containing the merged spectrum
        """
        self.log.debug("starting the ``extract`` method")

        if self.orderPixelTable is None:
            self.log.error("No trace found in the data, optimal extraction cannot be performed.")
            return self.qc, self.products, None, None, None

        self._record_extract_method_qc()

        # MAKE RELATIVE HOME PATH ABSOLUTE
        from datetime import datetime

        import pandas as pd
        from astropy.table import Table

        from soxspipe.commonutils.phase3 import PER_ARM_MODE, with_flux_calibration_cards, write_fits_table_to_disk
        from soxspipe.commonutils.toolkit import (
            add_snr_efficiency_qcs,
        )

        arm = self.arm

        extractions = []

        self.log.print("\n# PERFORMING OPTIMAL SOURCE EXTRACTION (Horne Method)")

        self.log.print("\tBuilding wavelength, slit-position, flux, error and bad-pixel arrays")

        # BUILD THE DICTIONARY OF ARRAYS TO ZOOM AND REBIN — KEYS BECOME COLUMN NAMES IN THE ORDER TABLE
        # THIS IS (D-S) IN HORNE 1986, I.E. THE SKY-SUBTRACTED FLUX
        frameArrays = {
            "wavelength": self.twoDMap["WAVELENGTH"].data,
            "fluxRaw": self.skySubtractedFrame.data,
            "slit": self.twoDMap["SLIT"].data,
            "sliceError": self.skySubtractedFrame.uncertainty.array,
        }
        if self.subtractedFrame:
            frameArrays["fluxSky"] = self.subtractedFrame.data

        from soxspipe.commonutils.image_transformer import image_transformer

        # ZOOM AND REBIN ALL ARRAYS ORDER-BY-ORDER, ALSO SIGMA-CLIPPING THE BAD-PIXEL MASK
        transformer = image_transformer(
            log=self.log,
            settings=self.settings,
            orderPixelTable=self.orderPixelTable,
            twoDMapPath=self.twoDMapPath,
            dispersionMap=self.dispersionMap,
            associatedFrame=self.skySubtractedFrame,
            slitHalfLength=self.slitHalfLength,
            fixedSlitCentreArcsec=self.noTraceCentreArcsec if self.traceFallback else None,
        )
        # THE DRIFT IS MEASURED FROM THE FITTED OBJECT TRACE, WHICH A FALLBACK EXTRACTION DOES NOT HAVE
        if not self.traceFallback:
            self.plot_slit_drift_qc(transformer=transformer)
        if self.subtractedFrame:
            from soxspipe.commonutils.slit_mean_sky import cache_sky_frame

            cache_sky_frame(transformer, self.subtractedFrame)
        transformer.cache_image("fluxRaw", self.skySubtractedFrame.data, associatedMask=self.skySubtractedFrame.mask)
        # VARIANCE IS RECTIFIED WITH THE SAME LINEAR AREA WEIGHTS AS FLUX, NOT THEIR SQUARES. NEIGHBOURING
        # RECTIFIED PIXELS SHARE DETECTOR PIXELS, AND THE EXTRACTION SUMS ACROSS THEM: LINEAR WEIGHTS APPROXIMATE
        # THAT SUM'S VARIANCE BY COUNTING EACH DETECTOR PIXEL'S VARIANCE ABOUT ONCE, WHEREAS SQUARED WEIGHTS
        # DROP THE COVARIANCE AND UNDERESTIMATE THE NOISE (~1.55x INFLATED SNR ON REAL DATA)
        # THE SAME BAD-PIXEL MASK KEEPS FLAGGED PIXELS OUT OF THE VARIANCE SUMS TOO,
        # SO FLUX AND VARIANCE CELLS ARE RENORMALISED ALIKE
        transformer.cache_image(
            "variance", self.skySubtractedFrame.uncertainty.array**2, associatedMask=self.skySubtractedFrame.mask
        )

        self.saturatedTraceCount = self._count_saturated_trace(transformer)
        self._record_saturated_trace_qc()

        orderSlices = transformer.get_order_slices()
        wlMinMax = transformer.get_order_wavelength_ranges()
        orderRectifiedImages = transformer.get_order_rectified()
        self._record_aperture_width_qc(orderRectifiedImages)

        # IF NO SKY FRAME WAS PROVIDED, FILL THE SKY COLUMN WITH ZEROS
        if not self.subtractedFrame:
            for orderTable in orderSlices:
                orderTable["fluxSky"] = [0] * len(orderTable)

        self.log.print(f"\tExtracting {len(orderSlices)} orders\n\n")

        from fundamentals import fmultiprocess

        inputArray = [[s, r] for s, r in zip(orderSlices, orderRectifiedImages, strict=True)]

        # EXTRACTION RUNS IN-PROCESS (turnOffMP=True BELOW). WARNINGS LOGGED INSIDE WORKER PROCESSES WOULD NOT REACH
        # THE PLOT NOTES, BECAUSE EACH WORKER RECORDS INTO ITS OWN COPY OF self.log
        orderExtractions = fmultiprocess(
            log=self.log,
            function=extract_single_order,
            inputArray=inputArray,
            poolSize=False,
            timeout=300,
            funclog=self.log,
            slitHalfLength=self.slitHalfLength,
            clippingSigma=self.clippingSigma,
            clippingIterationLimit=self.clippingIterationLimit,
            axisA=self.axisA,
            axisB=self.axisB,
            hornePolyOrder=self.recipeSettings["horne-extraction-profile-poly-order"],
            minimumProfileFraction=read_minimum_profile_fraction(self.recipeSettings),
            residualClippingSigma=read_residual_clipping_sigma(self.recipeSettings),
            debug=self.debug,
            boxcarOnly=self.traceFallback,
            turnOffMP=True,
            progressBar=True,
        )

        # AN ORDER THAT GAVE NO SLICE IS NONE
        extractions = [None if result is None else result.extractions for result in orderExtractions]
        self.clipRejectMask = detector_clip_rejects(
            transformer, [None if result is None else result.clipRejects for result in orderExtractions]
        )

        updatedExtractions = []
        for e, wlTuple in zip(extractions, wlMinMax):
            # FILTER DATA FRAME
            # FIRST CREATE THE MASK
            if e is not None:
                mask = (e["wavelengthMean"] > wlTuple[0]) & (e["wavelengthMean"] < wlTuple[1])
                e = e.loc[mask]
                updatedExtractions.append(e)

        self._check_slit_end_margin(updatedExtractions, transformer)
        extractions = self._summarise_slit_edge_spill(updatedExtractions)

        self.plot_extracted_spectrum_qc(extractions=extractions)

        # MERGE THE ORDER SPECTRA
        extractedOrdersDF = pd.concat(extractions, ignore_index=True)
        extractedOrdersDF = extractedOrdersDF.loc[
            extractedOrdersDF["pixelScaleNm"] < 3
        ]  # FILTER OUT ANY REMAINING BAD PIXELS WITH UNREALISTICALLY LARGE PIXEL SCALE (I.E. WAVELENGTH JUMPS BETWEEN ADJACENT PIXELS)
        extractedOrdersDF = self._correct_wavelengths(extractedOrdersDF, arm)
        telluricResult = self._measure_telluric_shift(extractedOrdersDF, arm)
        extractedOrdersDF = self._apply_telluric_shift(extractedOrdersDF, arm, telluricResult)

        # THE EXTRACTION TABLE IS WRITTEN AS MEASURED; THE MERGE TAKES THE LEVEL-CORRECTED ORDERS (DY-2485)
        mergedSpectumDF, orderJoins = self.merge_extracted_orders(self._level_corrected_orders(extractedOrdersDF))

        self.qc = add_snr_efficiency_qcs(
            log=self.log,
            spectrumDF=mergedSpectumDF,
            qcTable=self.qc,
            orderJoins=orderJoins,
            recipeName=self.recipeName,
            dateObs=self.dateObs,
            arm=arm,
        )

        if not isinstance(self.products, bool):
            header = self._product_header(arm)
            orderRow = self._write_extracted_orders_table(extractedOrdersDF, header)
            if orderRow is not None:
                self.products = pd.concat([self.products, orderRow], ignore_index=True)

            # NOW MERGED SPECTRUM
            filename = self.filenameTemplate.replace(
                ".fits",
                f"{SPECTRUM_SUFFIX}{self.noddingSequence}{self.notFlattened}.fits",
            )
            filePath = f"{self.productDir}/{filename}"

            def _round_scalar_or_quantity(value, decimals):
                if hasattr(value, "value"):
                    value = value.value
                return round(float(value), decimals)

            # ROUND INTO A NEW FRAME SO THE SPECTRUM RETURNED TO THE CALLER KEEPS ITS QUANTITY COLUMNS AT FULL
            # PRECISION. BUILD IT ONE COLUMN AT A TIME: DataFrame.copy() CONSOLIDATES THE MIXED-UNIT QUANTITY
            # COLUMNS AND RAISES UnitConversionError. ONLY THE NOT-FLATTENED SPECTRUM HAS A FLUX DENSITY COLUMN.
            # ON THE LOG GRID ONLY SNR IS ROUNDED: ROUNDING WAVE WOULD MOVE A POINT BY UP TO 0.005 NM, AND THE COUNTS
            # KEEP THEIR FULL PRECISION (DY-2350). X-SHOOTER KEEPS THE 2-DECIMAL WAVE OF ITS LINEAR GRID AND ITS
            # 3-DECIMAL COUNTS
            roundingDecimals = {"SNR": 2}
            if not self._uses_log_wavelength_grid():
                roundingDecimals.update({"WAVE": 2, "FLUX_COUNTS": 3, "FLUX_DENSITY_COUNTS": 3})
            roundedMergedDF = pd.DataFrame(index=mergedSpectumDF.index)
            for col in mergedSpectumDF.columns:
                values = mergedSpectumDF[col]
                if col in roundingDecimals:
                    values = values.apply(_round_scalar_or_quantity, decimals=roundingDecimals[col])
                roundedMergedDF[col] = values

            mergedTable = Table.from_pandas(roundedMergedDF)
            utcnow = datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%S")
            write_fits_table_to_disk(
                log=self.log,
                settings=self.settings,
                header=with_flux_calibration_cards(self._merged_spectrum_header(header), isCalibrated=False),
                tables=[mergedTable],
                filePath=filePath,
                qc=self.qc,
                phase3=PER_ARM_MODE,
                extname="SPECTRUM",
            )

            # THE ASCII FILE OF THE FLATTENED PASS OF A STARE RUN IS WRITTEN AFTER FLUX CALIBRATION, BY THE RECIPE (SEE
            # spectrum_ascii). A NOT-FLATTENED SPECTRUM AND THE SPECTRUM OF ONE NOD OR OFFSET POSITION ARE NEVER FLUX
            # CALIBRATED, SO THEY GET THEIR ASCII FILE NOW. A NOD OR OFFSET RECIPE REGISTERS NO ROW FOR A SINGLE
            # POSITION: IT REGISTERS THE STACKED ONE ITSELF, AND A NOT-FLATTENED SPECTRUM HAS NO ROW EITHER
            isNodPosition = bool(self.noddingSequence)
            if isNodPosition or self.notFlattened:
                write_ascii_spectrum(filePath, ascii_spectrum_path(filePath))
            if not isNodPosition and not self.notFlattened:
                self.products = pd.concat(
                    [
                        self.products,
                        pd.DataFrame(
                            [
                                {
                                    "soxspipe_recipe": self.recipeName,
                                    "product_label": SPECTRUM_TABLE_LABEL,
                                    "file_name": filename,
                                    "file_type": "FITS",
                                    "obs_date_utc": self.dateObs,
                                    "reduction_date_utc": utcnow,
                                    "product_desc": "Table of the extracted, order-merged spectrum",
                                    "file_path": filePath,
                                    "label": "PROD",
                                }
                            ]
                        ),
                    ],
                    ignore_index=True,
                )
            extractionFilepath = filePath
        else:
            extractionFilepath = False
            if self.writeOrdersTable:
                self.ordersTableProduct = self._write_extracted_orders_table(
                    extractedOrdersDF, self._product_header(arm)
                )

        self.log.debug("completed the ``extract`` method")
        return self.qc, self.products, mergedSpectumDF, orderJoins, extractionFilepath

    def _product_header(self, arm: str) -> "Header":
        """*the header of the extraction products: a copy of the frame header without its raw-frame cards*

        **Key Arguments:**

        - ``arm`` -- the arm of the frame

        **Return:**

        - ``header`` -- the new header
        """
        import copy
        from contextlib import suppress

        from soxspipe.commonutils.fits_headers import set_header_card

        kw = self.kw
        header = copy.deepcopy(self.skySubtractedFrame.header)
        for key in ("DPR_CATG", "DPR_TYPE", "DET_READ_SPEED", "CONAD", "GAIN", "RON"):
            with suppress(KeyError):
                header.pop(kw(key))

        set_header_card(header, kw("SEQ_ARM"), arm)
        set_header_card(header, kw("PRO_TYPE"), "REDUCED")
        set_header_card(header, kw("PRO_CATG"), f"SCI_SLIT_FLUX_{arm}".upper())
        return header

    def _write_extracted_orders_table(
        self, extractedOrdersDF: "pd.DataFrame", header: "Header"
    ) -> "pd.DataFrame | None":
        """*write the table of the extracted source in each order, ``<stem>_EXTRACTED_ORDERS<sequence>[_NOTFLAT].fits``*

        **Key Arguments:**

        - ``extractedOrdersDF`` -- the extracted orders, as measured
        - ``header`` -- the product header from `_product_header`

        **Return:**

        - ``productRow`` -- the one-row products table of the file, or *None* for a not-flattened extraction, whose
          table has no row (as in the stare recipe)
        """
        from datetime import datetime

        import pandas as pd

        from soxspipe.commonutils.phase3 import write_fits_table_to_disk

        filename = self.filenameTemplate.replace(
            ".fits",
            f"_EXTRACTED_ORDERS{self.noddingSequence}{self.notFlattened}.fits",
        )
        filePath = f"{self.productDir}/{filename}"

        write_fits_table_to_disk(
            log=self.log,
            settings=self.settings,
            header=header,
            tables=[extractedOrdersDF],
            filePath=filePath,
            qc=self.qc,
        )

        if self.notFlattened:
            return None
        return pd.DataFrame(
            [
                {
                    "soxspipe_recipe": self.recipeName,
                    "product_label": f"EXTRACTED_ORDERS_TABLE{self.noddingSequence}",
                    "file_name": filename,
                    "file_type": "FITS",
                    "obs_date_utc": self.dateObs,
                    "reduction_date_utc": datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%S"),
                    "product_desc": "Table of the extracted source in each order",
                    "file_path": filePath,
                    "label": "PROD",
                }
            ]
        )

    def _merged_spectrum_header(self, header: "Header") -> "Header":
        """*the header of the merged spectrum: the frame header with the on-target list and wavelength solution cards*

        The not-flattened spectrum feeds the response only, so it gets no wavelength-calibration, resolution or
        ``SPEC_SYE`` cards (DY-2358, DY-2359). It still gets ``SPECSYS`` and the velocity cards, as every merged
        spectrum does (rule DY-2303, code DY-2361). ``SPEC_SYE`` is the largest ``SKY SHIFT O<n> ERR`` in the QC table.
        The cards go on a copy.

        **Key Arguments:**

        - ``header`` -- the header of the sky-subtracted frame, without the cards the product drops

        **Return:**

        - ``stamped`` -- a stamped copy of ``header``
        """
        if self.notFlattened:
            stamped = with_frame_accounting(header, self.onTargetFrames, self.log)
            return with_soxs_velocity_cards(stamped, self.onTargetFrames, self.settings, self.log)
        return with_merged_spectrum_cards(
            header, self.onTargetFrames, self.dispersionMap, self.arm, self.kw, self.settings, self.log, self.qc
        )

    def _is_stare_recipe(self) -> bool:
        """*decide whether a stare recipe runs this extraction, as opposed to a nod or offset recipe*

        ``nod --stare`` reduces nodding frames through the stare recipe, so the frames' nodding offset says nothing
        about the caller.

        **Return:**

        - ``isStare`` -- True when the recipe name is a stare recipe
        """
        return isinstance(self.recipeName, str) and "stare" in self.recipeName.lower()

    @property
    def extractionNotes(self) -> list[tuple[str, str]]:  # noqa: N802
        """*the warnings and errors logged during this extraction*

        **Return:**

        - ``notes`` -- a list of ``(level, message)`` pairs, empty if the extractor's log is not a note collector
        """
        if isinstance(self.log, extraction_note_logger):
            return self.log.notes
        return []

    def _summarise_slit_edge_spill(self, extractions):
        """*find the orders where the object spills over the slit edge, report them and drop the per-slice flag*

        Sets ``self.slitEdgeOrders``. Unless this is the unflattened re-extraction, also logs one error naming
        the spilled orders and adds the ``N ORDERS SLIT EDGE`` QC.

        **Key Arguments:**

        - ``extractions`` -- the list of per-order extraction data-frames, each with a ``slitEdgeTruncated`` column

        **Return:**

        - ``extractions`` -- the data-frames without the ``slitEdgeTruncated`` column
        """
        self.slitEdgeOrders = _spilled_orders(extractions)

        if not self.notFlattened:
            self._report_slit_edge_spill()

        return [e.drop(columns=["slitEdgeTruncated"]) for e in extractions]

    def _report_slit_edge_spill(self):
        """*log the slit-edge spill error and add the ``N ORDERS SLIT EDGE`` QC*"""
        from soxspipe.commonutils.toolkit import append_qc, utcnow_string

        if self.slitEdgeOrders:
            self.log.error(
                f"The object spills over the slit edge in order(s) {self._describe_orders(self.slitEdgeOrders)}. "
                "Flux beyond the slit edge is lost and the extraction in these orders is unreliable."
            )

        if isinstance(self.qc, bool):
            return
        self.qc = append_qc(
            self.qc,
            recipeName=self.recipeName,
            qcName="N ORDERS SLIT EDGE",
            qcValue=len(self.slitEdgeOrders),
            qcComment="Number of orders where the object spills over the slit edge",
            obsDateUtc=self.dateObs,
            reductionDateUtc=utcnow_string(),
            qcUnit=None,
            toHeader=True,
        )

    def _check_slit_end_margin(self, extractions: "list[pd.DataFrame]", transformer: "image_transformer") -> None:
        """*find the orders whose object centre is within the slit-end margin and report them (DY-2509, DY-2739)*

        Sets ``self.nearSlitEdgeOrders``. The object centre of a slice is the object trace, moved to each nod position
        of ``self.objectPositions``. The usable slit ends are those of the whole slit. With no margin
        (``slitEndMarginArcsec`` is *None*) nothing is checked. Otherwise, unless this is the unflattened
        re-extraction, it also logs one error naming the orders and adds the ``N ORDERS NEAR SLIT EDGE`` QC. A warning
        names each order and nod position that was not checked in full. An extraction with no object trace has no object
        to check, so it gets a count of 0 and a warning.

        **Key Arguments:**

        - ``extractions`` -- the list of per-order extraction data-frames
        - ``transformer`` -- the image transformer, which holds the object trace of each order
        """
        self.nearSlitEdgeOrders = []
        if self.slitEndMarginArcsec is None:
            return

        if self.traceFallback:
            self._warn_of_unchecked_slit_ends(["every order (no object trace)"])
        else:
            checks = self._slit_end_checks(extractions, transformer)
            self.nearSlitEdgeOrders = [check.nearEnd for check in checks if check.nearEnd]
            self._warn_of_unchecked_slit_ends(_unchecked_slit_ends(checks, transformer))

        if not self.notFlattened:
            self._report_near_slit_edge()

    def _slit_end_checks(
        self, extractions: "list[pd.DataFrame]", transformer: "image_transformer"
    ) -> "list[position_check]":
        """*check the object centre of each extracted order, at each nod position, against the usable slit ends*

        **Key Arguments:**

        - ``extractions`` -- the list of per-order extraction data-frames
        - ``transformer`` -- the image transformer, which holds the object trace of each order

        **Return:**

        - ``checks`` -- a ``slit_end_margin.position_check`` for each order with a slice, at each nod position
        """
        import numpy as np

        from soxspipe.commonutils.slit_end_margin import check_slit_ends, object_position, two_d_map

        images = two_d_map(*(self.twoDMap[name].data for name in ("ORDER", "WAVELENGTH", "SLIT")), self.dispersionAxis)
        positions = self.objectPositions or [object_position("", self.skySubtractedFrame.mask)]
        centreCoeffs = dict(zip(transformer.uniqueOrders, transformer.orderSlitCentreCoeffs, strict=True))
        checks = []
        for e in extractions:
            if e.empty:
                continue
            order = int(e["order"].iloc[0])
            wavelengths = e["wavelengthMean"].to_numpy(dtype=float)
            checks += check_slit_ends(
                order=order,
                wavelengths=wavelengths,
                centres=np.polyval(centreCoeffs[order], wavelengths),
                positions=positions,
                images=images,
                marginArcsec=self.slitEndMarginArcsec,
                minimumFraction=SLIT_EDGE_ORDER_FRACTION,
            )
        return checks

    def _warn_of_unchecked_slit_ends(self, unchecked: "Sequence[str]") -> None:
        """*warn about the orders that could not be tested against the slit-end margin in full*

        **Key Arguments:**

        - ``unchecked`` -- one description for each order and nod position, with the reason
        """
        if unchecked:
            self.log.warning(
                f"The `{SLIT_END_MARGIN_SETTING}` check could not be made in full, so it cannot be relied on, for "
                f"{', '.join(unchecked)}. A slice is checked where the object centre is known and a usable slit end "
                "is measured close to its wavelength."
            )

    def _report_near_slit_edge(self):
        """*log the slit-end margin error and add the ``N ORDERS NEAR SLIT EDGE`` QC*"""
        from soxspipe.commonutils.slit_end_margin import describe_near_slit_ends
        from soxspipe.commonutils.toolkit import append_qc, utcnow_string

        if self.nearSlitEdgeOrders:
            self.log.error(
                f"The object centre comes within {self.slitEndMarginArcsec:g} arcsec of the usable slit end in "
                f"order(s) {self._describe_orders([near[:4] for near in self.nearSlitEdgeOrders])} "
                f"({describe_near_slit_ends(self.nearSlitEdgeOrders)}). The slit image moves with the rotator, so the "
                "slit end of the rotator-0 flat can lie under the object. The margin is the "
                f"`{SLIT_END_MARGIN_SETTING}` setting."
            )

        if isinstance(self.qc, bool):
            return
        self.qc = append_qc(
            self.qc,
            recipeName=self.recipeName,
            qcName="N ORDERS NEAR SLIT EDGE",
            qcValue=len({near.order for near in self.nearSlitEdgeOrders}),
            qcComment="Number of orders where the object is within the slit-end margin",
            obsDateUtc=self.dateObs,
            reductionDateUtc=utcnow_string(),
            qcUnit=None,
            toHeader=True,
        )

    def _describe_orders(self, orders):
        """*name orders for an error message: number, SOXS VIS band, wavelength range and share of slices*

        **Key Arguments:**

        - ``orders`` -- ``(order, wlMin, wlMax, fraction)`` tuples

        **Return:**

        - ``description`` -- the orders, comma separated
        """
        from soxspipe.commonutils.toolkit import SOXS_VIS_ORDER_BANDS

        bands = SOXS_VIS_ORDER_BANDS if self.arm.upper() == "VIS" else {}
        parts = []
        for order, wlMin, wlMax, fraction in orders:
            band = f"{bands[order]}, " if order in bands else ""
            parts.append(f"{order} ({band}{wlMin:0.1f}-{wlMax:0.1f} nm, {fraction:.0%} of slices)")
        return ", ".join(parts)

    def weighted_average(self, group):
        import numpy as np

        group["FLUX_COUNTS"] = (group["flux_resampled"] * np.abs(group["snr"])).sum() / np.abs(group["snr"]).sum()
        # group['wf'] = group['flux_resampled'].mean()

        return group["FLUX_COUNTS"]

    def residual_merge(self, group):
        import numpy as np

        # residual = np.abs(group[0]['flux_resampled']) -  np.abs(group[1]['flux_resampled'])
        # if residual <= 0:
        #     group['wf'] = group[0]['flux_resampled']
        # else:
        #     group['wf'] = group[1]['flux_resampled']
        if len(group) > 1:
            if np.abs(group.iloc[0]["flux_resampled"]) >= np.abs(group.iloc[1]["flux_resampled"]):
                group["FLUX_COUNTS"] = group.iloc[1]["flux_resampled"]
            else:
                group["FLUX_COUNTS"] = group.iloc[0]["flux_resampled"]
        else:
            group["FLUX_COUNTS"] = group.iloc[0]["flux_resampled"]

        return group["FLUX_COUNTS"]

    def _arc_attachment(self):
        """*the offsets ``(minutes, rotatorDegrees)`` of an attached SOXS arc from the science block, or None*

        The arc is the dispersion map's primary header and the block is ``self.scienceHeaders``. X-Shooter, an
        unreadable header and an arc that is not attached (``within_attached_arc_limits``) all give *None*.
        """
        from soxspipe.commonutils.ug_wavelength_transfer import attached_arc_offsets, within_attached_arc_limits

        if self.inst != SOXS_INSTRUMENT:
            return None
        arcHeader = self._dispersion_map_header()
        if arcHeader is None:
            return None
        offsets = attached_arc_offsets(self.scienceHeaders, arcHeader, self.kw)
        return offsets if within_attached_arc_limits(offsets) else None

    def _correct_wavelengths(self, extractedOrdersDF, arm):
        """*tune the flattened extraction to the sky lines, or give the not-flattened one the flattened pass's shifts*

        The flattened extraction tunes (or skips, ``_tune_or_skip``) and keeps the result as ``flatPassHandoff``. The
        not-flattened extraction runs no skyline peak matching and records no sky QCs, so the reported SKY SHIFT QCs
        are those of the flattened extraction (DY-1680).

        **Key Arguments:**

        - ``extractedOrdersDF`` -- a data-frame containing the extracted orders
        - ``arm`` -- the arm of the instrument

        **Return:**

        - ``extractedOrdersDF`` -- the wavelength-corrected data-frame
        """
        if self.notFlattened:
            return self._apply_flat_pass_shifts(extractedOrdersDF, arm)
        # CLEARED FIRST, SO A REPEATED extract() NEVER HANDS ON AN EARLIER CALL'S SHIFTS
        self.skyShiftsNm = None
        self.skyShiftSources = None
        self.skyCorrections = None
        tuned = self._tune_or_skip(extractedOrdersDF, arm)
        self.flatPassHandoff = FlatPassHandoff(
            skyShiftsNm=self.skyShiftsNm, objectTracePath=self.objectTracePath, skyCorrections=self.skyCorrections
        )
        return tuned

    def _measure_telluric_shift(self, extractedOrdersDF: "pd.DataFrame", arm: str) -> "telluric_shift_result | None":
        """*record the wavelength shift of the star's telluric lines as QCs and a QC plot (DY-1969)*

        The flattened extraction measures the sky-tuned orders, before the merge, flux calibration and any barycentric
        correction. The not-flattened extraction measures nothing. The measurement itself changes no wavelength (the
        correction is ``_apply_telluric_shift``) and never stops the recipe. An error inside it is logged as a warning,
        and a defect of the shipped line list as an error. The recipe setting ``measure-telluric-shift`` switches it
        off when it is ``False``. A settings file without the key, or with a value that is not ``True`` or ``False``,
        measures (the second case also logs a warning).

        **Key Arguments:**

        - ``extractedOrdersDF`` -- a data-frame containing the extracted, sky-tuned orders (not changed)
        - ``arm`` -- the arm of the instrument

        **Return:**

        - ``result`` -- the ``telluric_shift_result``, or *None* when nothing was measured
        """
        from soxspipe.commonutils.telluric_shift import TelluricLineListError

        switchedOn = self.recipeSettings.get(TELLURIC_SHIFT_SETTING, True)
        if not isinstance(switchedOn, bool):
            self.log.warning(
                f"The `{TELLURIC_SHIFT_SETTING}` setting must be True or False, not {switchedOn!r}; "
                "the telluric-line shift is measured as if it were True"
            )
            switchedOn = True
        if self.notFlattened or not switchedOn:
            return None
        if isinstance(self.qc, bool):
            self.log.debug("The telluric-line shift is not measured: there is no QC table to record it in")
            return None
        try:
            return self._record_telluric_shift(extractedOrdersDF, arm)
        except TelluricLineListError as error:
            self.log.error(f"The telluric-line shift is not measured, the shipped line list is faulty: {error}")
        except Exception as error:  # noqa: BLE001 - AN INFORMATIONAL QC MUST NEVER STOP A RECIPE
            self.log.warning(f"The telluric-line shift could not be measured: {error!r}")
        return None

    def _record_telluric_shift(self, extractedOrdersDF: "pd.DataFrame", arm: str) -> "telluric_shift_result | None":
        """*measure the telluric-line shift, append its QCs and write and register its QC plot*

        **Key Arguments:**

        - ``extractedOrdersDF`` -- a data-frame containing the extracted, sky-tuned orders
        - ``arm`` -- the arm of the instrument

        **Return:**

        - ``result`` -- the ``telluric_shift_result``, or *None* when the instrument has no line list
        """
        from soxspipe.commonutils import telluric_shift
        from soxspipe.commonutils.toolkit import append_product, utcnow_string

        lines = telluric_shift.load_telluric_lines(self.log, self.settings, arm)
        if lines is None:
            self.log.print("\tNo telluric line list for this instrument, so no telluric-line shift is measured")
            return None
        result = telluric_shift.measure_telluric_shift(extractedOrdersDF, lines)
        utcnow = utcnow_string()
        self.qc = telluric_shift.record_telluric_qcs(self.qc, result, self.recipeName, self.dateObs, utcnow)
        self.log.print(telluric_shift.telluric_shift_summary(result))

        filename = self.filenameTemplate.replace(".fits", f"_TELLURIC_SHIFT_QC_PLOT{self.noddingSequence}.pdf")
        filePath = f"{self.qcDir}/{filename}"
        telluric_shift.plot_telluric_shift_qc(result, filePath, f"Telluric-line shift of the star ({arm.upper()})")
        if not isinstance(self.products, bool):
            self.products = append_product(
                self.products,
                recipeName=self.recipeName,
                productLabel=f"TELLURIC_SHIFT_QC_PLOT{self.noddingSequence}",
                fileName=filename,
                filePath=filePath,
                productDesc="Telluric-line shift of the star against wavelength",
                obsDateUtc=self.dateObs,
                reductionDateUtc=utcnow,
                fileType="PDF",
                label="QC",
            )
        return result

    def _apply_telluric_shift(
        self, extractedOrdersDF: "pd.DataFrame", arm: str, result: "telluric_shift_result | None"
    ) -> "pd.DataFrame":
        """*correct the wavelengths with the measured telluric-line shift of the star (DY-2462)*

        The flattened extraction fits one pixel offset to the measured bands (``telluric_correction``) and subtracts
        it, times each pixel's scale, from every order, for the NIR arm in the 5 arcsec slit with the recipe setting
        ``apply-telluric-shift`` on. It records ``TELL CORR`` (T/F) whenever the shift was measured, or when the
        recipe has the setting, and hands the correction to the not-flattened extraction of the same frame, which
        applies it without a QC. A failed fit is logged as a warning and changes no wavelength.

        **Key Arguments:**

        - ``extractedOrdersDF`` -- a data-frame containing the extracted, sky-tuned orders (not changed)
        - ``arm`` -- the arm of the instrument
        - ``result`` -- the ``telluric_shift_result`` of this extraction, or *None* when nothing was measured

        **Return:**

        - ``extractedOrdersDF`` -- the corrected orders, or the input when no correction applies
        """
        from soxspipe.commonutils import telluric_correction as tc
        from soxspipe.commonutils.toolkit import utcnow_string

        self.telluricCorrection = None
        if self.notFlattened:
            correction = None if self.flatPass is None else self.flatPass.telluricCorrection
        elif isinstance(self.qc, bool):
            return extractedOrdersDF
        elif result is None:
            # A RECIPE THAT CORRECTS BUT MEASURED NOTHING STILL SAYS SO, SO THAT SPEC_SYE OF A STACK MIXING CORRECTED
            # AND UNCORRECTED EXTRACTIONS KEEPS THE SKY-SHIFT ERROR OF THE UNCORRECTED ONES
            if tc.APPLY_SETTING in self.recipeSettings:
                self.qc = tc.record_correction_qcs(self.qc, None, self.recipeName, self.dateObs, utcnow_string())
            return extractedOrdersDF
        else:
            correction = self._fit_telluric_correction(extractedOrdersDF, arm, result)
            self.qc = tc.record_correction_qcs(self.qc, correction, self.recipeName, self.dateObs, utcnow_string())
        if correction is None:
            return extractedOrdersDF
        self.log.print(tc.telluric_correction_summary(correction))
        self.telluricCorrection = correction
        if self.flatPassHandoff is not None and not self.notFlattened:
            self.flatPassHandoff = replace(self.flatPassHandoff, telluricCorrection=correction)
        return tc.apply_telluric_correction(extractedOrdersDF, correction)

    def _fit_telluric_correction(
        self, extractedOrdersDF: "pd.DataFrame", arm: str, result: "telluric_shift_result"
    ) -> "telluric_correction | None":
        """*the telluric correction of a flattened extraction, or None when none applies (the log says why)*"""
        from soxspipe.commonutils import telluric_correction as tc
        from soxspipe.commonutils.telluric_shift import load_telluric_lines

        isWanted, reason = tc.correction_wanted(self.recipeSettings, arm, self._slit_name(arm), self.log)
        if not isWanted:
            self.log.print(f"\tTelluric-line shift not applied: {reason}")
            return None
        try:
            lines = load_telluric_lines(self.log, self.settings, arm)
            correction = (
                None if lines is None else tc.fit_telluric_correction(result, extractedOrdersDF, lines, self.log)
            )
        except Exception as error:  # noqa: BLE001 - A FAILED FIT LEAVES THE SKYLINE WAVELENGTHS AS THEY ARE
            self.log.warning(f"The telluric-line shift could not be applied: {error!r}")
            return None
        if correction is None:
            self.log.print("\tTelluric-line shift not applied: no telluric band passed the gate with a finite fit")
        return correction

    def _slit_name(self, arm: str) -> str | None:
        """*the slit name of the science frames of an arm, from the sky-subtracted frame header, or None*"""
        try:
            card = self.kw(f"SLIT_{arm}".upper())
        except KeyError:
            return None
        return self.skySubtractedFrame.header.get(card)

    def _apply_flat_pass_shifts(self, extractedOrdersDF, arm):
        """*shift each order by the sky shift the flattened extraction of the same frame applied (DY-1680)*

        Orders the flattened pass did not shift are left as they are. A flattened pass that skipped tuning leaves the
        spectrum unchanged.

        **Key Arguments:**

        - ``extractedOrdersDF`` -- a data-frame containing the extracted orders
        - ``arm`` -- the arm of the instrument

        **Return:**

        - ``extractedOrdersDF`` -- the shifted data-frame
        """
        if self.flatPass.skyShiftsNm is None:
            self.log.print("\tSkyline tuning was skipped in the flattened extraction, so it is skipped here too")
            return extractedOrdersDF

        if self.flatPass.skyCorrections:
            return self._apply_flat_pass_corrections(extractedOrdersDF)
        return self._shift_orders(
            extractedOrdersDF, self.flatPass.skyShiftsNm.items(), arm, source=" (from the flattened extraction)"
        )

    def _apply_flat_pass_corrections(self, extractedOrdersDF):
        """*add the flattened pass's NIR global-fit corrections to the wavelengths, row by row (DY-1968)*

        **Key Arguments:**

        - ``extractedOrdersDF`` -- a data-frame containing the extracted orders

        **Return:**

        - ``extractedOrdersDF`` -- a new data-frame with the corrected wavelengths
        """
        from soxspipe.commonutils.nir_sky_refit import apply_sky_corrections

        for o, correction in self.flatPass.skyCorrections.items():
            self.log.print(
                f"\t\t{correction.shift_nm:0.2f} nm shift (slope {correction.slope_px:0.2f} px) "
                f"(from the flattened extraction) applied to order {o}"
            )
        return apply_sky_corrections(extractedOrdersDF, self.flatPass.skyCorrections)

    def _shift_orders(self, extractedOrdersDF, orderShifts, arm, source=""):
        """*add each order's wavelength shift to its ``wavelengthMean`` rows, logging one line per order*

        **Key Arguments:**

        - ``extractedOrdersDF`` -- a data-frame containing the extracted orders (shifted in place and returned)
        - ``orderShifts`` -- ``(order, shift nm)`` pairs; the order ``"all"`` shifts every order
        - ``arm`` -- the arm of the instrument
        - ``source`` -- text naming where the shifts came from, for the log. Default ""

        **Return:**

        - ``extractedOrdersDF`` -- the shifted data-frame
        """
        from soxspipe.commonutils.toolkit import order_label

        for o, s in orderShifts:
            mask = self._order_mask(extractedOrdersDF, o)
            orderText = o if o == "all" else order_label(o, arm)
            self.log.print(f"\t\t{s:0.2f} nm shift{source} applied to order {orderText}")
            extractedOrdersDF.loc[mask, "wavelengthMean"] += s
        return extractedOrdersDF

    def _tune_or_skip(self, extractedOrdersDF, arm):
        """*tune the wavelength solution to the sky lines, unless tuning is switched off or a SOXS arc is attached*

        The recipe setting ``tune-wavelength-to-skylines`` switches tuning off when it is ``False`` (DY-1154). A
        settings file without the key tunes. When tuning is switched off, the skip is logged, noted on the QC plots and
        recorded as the ``SKY TUNING`` QC.

        With an attached arc (``_arc_attachment``) the arc solution is accurate enough that tuning only adds noise
        (DY-1665), so the skip is logged, noted on the QC plots and recorded as the ``SKY TUNING`` QC.

        Either way, the orders with a rotator-flexure curve then take the shift that the model predicts for the
        frame's rotator angle (``_apply_flexure_model``, DY-2486).

        **Key Arguments:**

        - ``extractedOrdersDF`` -- a data-frame containing the extracted orders
        - ``arm`` -- the arm of the instrument

        **Return:**

        - ``extractedOrdersDF`` -- the tuned data-frame, or the input if tuning was skipped and the flexure model gives
          no shift

        **Raises:**

        - ``ValueError`` -- if ``tune-wavelength-to-skylines`` or ``apply-flexure-model`` is neither ``True`` nor
          ``False``
        """
        from soxspipe.commonutils.toolkit import append_qc, utcnow_string

        untunedKind = None
        if not self._skyline_tuning_switched_on():
            tuned = self._skip_tuning(extractedOrdersDF, "Skyline wavelength tuning is switched off in the settings")
            qcValue, untunedKind = SKY_TUNING_SWITCHED_OFF_QC_VALUE, UNTUNED_KEY
        elif (attachment := self._arc_attachment()) is None:
            tuned, qcValue = self._tune_to_skylines(extractedOrdersDF, arm)
        else:
            message = (
                f"Attached arc (Δt {attachment[0]:0.1f} min, Δrot {attachment[1]:0.1f}°): "
                "skyline wavelength tuning skipped"
            )
            tuned = self._skip_tuning(extractedOrdersDF, message)
            qcValue, untunedKind = SKY_TUNING_SKIPPED_QC_VALUE, ATTACHED_ARC_KEY

        modelled = {}
        if untunedKind is not None:
            tuned, modelled = self._apply_flexure_model(tuned, arm)
        if not isinstance(self.qc, bool):
            self.qc = append_qc(
                self.qc,
                recipeName=self.recipeName,
                qcName="SKY TUNING",
                qcValue=qcValue,
                qcComment=SKY_TUNING_QC_COMMENT,
                obsDateUtc=self.dateObs,
                reductionDateUtc=utcnow_string(),
                qcUnit=None,
                toHeader=True,
            )
            if untunedKind is not None:
                # NEXT TO AN ATTACHED ARC THE MODEL ONLY ADDS THE SMALL DIFFERENTIAL, SO THE ARC'S OWN ERROR STANDS
                modelErrors = self._flexure_errors(modelled) if untunedKind == UNTUNED_KEY else {}
                self._record_untuned_error_qcs(extractedOrdersDF, arm, untunedKind, modelErrors)
                self._record_flexure_qcs(arm, [])
        return tuned

    def _skyline_tuning_switched_on(self):
        """*whether the recipe setting ``tune-wavelength-to-skylines`` switches the skyline tuning on (DY-1154)*

        A recipe settings file from before the key existed has none, and tunes.

        **Return:**

        - ``switchedOn`` -- *True* unless the setting is ``False``

        **Raises:**

        - ``ValueError`` -- if the setting is neither ``True`` nor ``False``
        """
        switchedOn = self.recipeSettings.get(SKY_TUNING_SETTING, True)
        if not isinstance(switchedOn, bool):
            raise ValueError(f"The `{SKY_TUNING_SETTING}` setting must be True or False, not {switchedOn!r}")
        return switchedOn

    def _skip_tuning(self, extractedOrdersDF, message):
        """*log and note why the skyline tuning is skipped, and return the spectrum unchanged with no sky shifts*

        **Key Arguments:**

        - ``extractedOrdersDF`` -- a data-frame containing the extracted orders
        - ``message`` -- the reason the tuning is skipped, for the log and the QC plots

        **Return:**

        - ``extractedOrdersDF`` -- the input data-frame
        """
        self.log.print(message)
        if isinstance(self.log, extraction_note_logger):
            self.log.note(message)
        self.skyShiftsNm = None
        self.skyShiftSources = None
        return extractedOrdersDF

    def _predicted_flexure_shifts(
        self,
        arm: str,
        orders: Sequence[Any],
        dispersions: Mapping[Any, float],
        models: "dict[int | str, flexure_coeffs] | None" = None,
    ) -> dict[Any, "order_shift"]:
        """*the shift the rotator-flexure model predicts for each order that has a curve (DY-2486)*

        An arm with no model (X-Shooter), a recipe with ``apply-flexure-model`` set to ``False`` and a frame with no
        usable ``ABSROT`` give no shifts. Neither does an arc whose header cannot be read, which logs a warning. VIS u
        and g have no curve.

        **Key Arguments:**

        - ``arm`` -- the arm of the instrument
        - ``orders`` -- the orders to predict
        - ``dispersions`` -- ``{order: signed dispersion (nm/px)}``
        - ``models`` -- the curves, if the caller has loaded them (``_flexure_models``). Default *None* loads them

        **Return:**

        - ``shifts`` -- ``{order: order_shift}``

        **Raises:**

        - ``ValueError`` -- if ``apply-flexure-model`` is neither ``True`` nor ``False``
        """
        from soxspipe.commonutils import rotator_flexure

        models = models or self._flexure_models()
        if models is None or not orders:
            return {}
        shifts, reason = rotator_flexure.predict_order_shifts(
            models,
            orders,
            dispersions,
            self.skySubtractedFrame.header,
            self._flexure_arc_header(),
            self.kw,
        )
        if reason is not None:
            self.log.debug(f"{arm.upper()} orders with no rotator-flexure shift: {reason}")
        return shifts

    def _flexure_arc_header(self) -> "Header | None":
        """Return the arc's header for a flexure shift, or None, with a warning, if it cannot be read (DY-2486)."""
        header = self._dispersion_map_header()
        if header is None:
            self.log.warning("No rotator-flexure shift: the arc header could not be read from the dispersion map")
        return header

    def _flexure_models(self) -> "dict[int | str, flexure_coeffs] | None":
        """Return the arm's rotator-flexure curves, or None if it has none or ``apply-flexure-model`` is ``False``."""
        from soxspipe.commonutils import rotator_flexure

        if not rotator_flexure.flexure_switched_on(self.recipeSettings):
            return None
        return rotator_flexure.load_flexure_models(self.detectorParams)

    @staticmethod
    def _flexure_errors(modelled: Mapping[Any, "order_shift"]) -> dict[Any, shift_error]:
        """Return the uncertainty of each order the flexure model shifted: the curve's rms times the dispersion."""
        return {o: shift_error(shift.errorNm, ERROR_FLEXURE_COMMENT) for o, shift in modelled.items()}

    def _apply_flexure_model(
        self, extractedOrdersDF: "pd.DataFrame", arm: str
    ) -> tuple["pd.DataFrame", dict[int, "order_shift"]]:
        """*shift the orders of a frame whose skyline tuning was skipped by the rotator-flexure model (DY-2486)*

        The shift is the flexure of the science frame minus that of the arc, so next to an attached arc it is the small
        differential between the two rotator angles. When the model shifts an order, every order gets its
        ``SKY SHIFT O<n>``, ``PX`` and ``SRC`` QCs (``model``, or 0 and ``none`` without a curve), and the shifts are
        kept for the not-flattened extraction. When it shifts none, nothing is recorded.

        **Key Arguments:**

        - ``extractedOrdersDF`` -- a data-frame containing the extracted orders (not changed)
        - ``arm`` -- the arm of the instrument

        **Return:**

        - ``extractedOrdersDF`` -- a shifted copy of the data-frame, or the input itself if the model shifts no order
        - ``modelled`` -- ``{order: order_shift}`` of the shifted orders
        """
        import numpy as np

        from soxspipe.commonutils.rotator_flexure import FLEXURE_SHIFT_COMMENT

        models = self._flexure_models()
        if not self.dispersionMap or models is None:
            return extractedOrdersDF, {}
        orders = [int(o) for o in np.sort(extractedOrdersDF["order"].unique())]
        dispersions = self._order_dispersions(extractedOrdersDF, orders, True)
        modelled = self._predicted_flexure_shifts(arm, orders, dispersions, models)
        if not modelled:
            return extractedOrdersDF, {}

        self._print_and_note("Skyline tuning skipped: the rotator-flexure model shifts the orders that have a curve")
        noCurve = shift_source(SHIFT_SOURCE_NONE, NO_FLEXURE_CURVE_COMMENT)
        sources = {
            o: shift_source(SHIFT_SOURCE_MODEL, FLEXURE_SHIFT_COMMENT) if o in modelled else noCurve for o in orders
        }
        self.skyShiftsNm = {o: modelled[o].shiftNm if o in modelled else 0.0 for o in orders}
        self.skyShiftSources = {o: source.value for o, source in sources.items()}
        if not isinstance(self.qc, bool):
            for o in orders:
                unshiftedPx = 0.0 if o in dispersions else None
                self._record_order_shift_qc(
                    o, self.skyShiftsNm[o], modelled[o].shiftPx if o in modelled else unshiftedPx
                )
                self._record_order_source_qc(o, sources[o])
        appliedNm = [(o, shift.shiftNm) for o, shift in modelled.items()]
        return self._shift_orders(extractedOrdersDF.copy(), appliedNm, arm, source=FLEXURE_LOG_SOURCE), modelled

    def _read_nir_sky_tuning(self) -> "sky_tuning_settings | None":
        """*the ``sky-tuning`` settings of a NIR extraction, or None for any other arm*

        A SOXS recipe settings file from before the block existed has none, and gets the defaults. An X-Shooter recipe
        settings file without the block gives *None*, so it keeps the per-order tuning: the code defaults name SOXS
        order numbers (DY-2682).

        **Return:**

        - ``settings`` -- the ``sky_tuning_settings``, or *None*

        **Raises:**

        - ``ValueError`` -- if the block holds a key or value that cannot drive the fit
        """
        from soxspipe.commonutils.nir_sky_refit import read_sky_tuning_settings

        if self.arm.upper() != "NIR":
            return None
        block = self.recipeSettings.get("sky-tuning")
        if block is None and self.inst != SOXS_INSTRUMENT:
            return None
        return read_sky_tuning_settings(block)

    def _uses_nir_global_fit(self, arm: str) -> bool:
        """Return whether the arm is NIR with the global sky-line fit switched on (DY-1968, X-Shooter DY-2682)."""
        return self.nirSkyTuning is not None and self.nirSkyTuning.globalFit and arm.upper() == "NIR"

    def _tune_to_skylines(self, extractedOrdersDF, arm):
        """*tune the wavelengths to the sky lines by the method the arm uses*

        **Key Arguments:**

        - ``extractedOrdersDF`` -- a data-frame containing the extracted orders
        - ``arm`` -- the arm of the instrument

        **Return:**

        - ``tuned`` -- the tuned data-frame
        - ``qcValue`` -- the ``SKY TUNING`` QC value naming the method
        """
        if self._uses_nir_global_fit(arm):
            return self._tune_nir_globally(extractedOrdersDF, arm)
        return self.tune_wavelength_calibration_to_skylines(extractedOrdersDF, arm=arm), "skylines"

    def _tune_nir_globally(self, extractedOrdersDF, arm):
        """*tune the NIR orders with one fit over all their sky lines (DY-1968, DY-2477)*

        Each order is first measured on its own, as before, to seed the matching with the shift of the line-rich orders
        and to have a per-order fallback. The sky lines of every order are then matched with a tight tolerance and
        fitted together (``nir_sky_velocity``): one velocity (``Δλ/λ``) that is a polynomial in wavelength for every
        order except those of the ``own-correction-orders`` setting, which keep their own pixel correction
        (``nir_sky_refit``). If only the velocity fit fails, every order keeps its pixel correction, the reason is
        logged and the ``SKY TUNING`` QC stays ``skylines-global``. If no order gives a seed, the rotator-flexure model
        gives it (DY-2486). If the pixel fit itself falls back, or there is no seed at all, the frame is tuned order by
        order and the QC says ``skylines-per-order``.

        **Key Arguments:**

        - ``extractedOrdersDF`` -- a data-frame containing the extracted orders
        - ``arm`` -- the arm of the instrument

        **Return:**

        - ``tuned`` -- the tuned data-frame
        - ``qcValue`` -- ``skylines-global``, or ``skylines-per-order`` after a fallback
        """
        import numpy as np

        from soxspipe.commonutils import nir_sky_refit, nir_sky_velocity

        orders = np.sort(extractedOrdersDF["order"].unique())
        dispersions = self._signed_order_dispersions(extractedOrdersDF, orders)
        shiftsNm, orderStats = self._measure_orders(extractedOrdersDF, orders, arm, False, dispersions)
        geometry, orderLines = self._nir_order_lines(extractedOrdersDF, orders, dispersions)
        lineCounts = {o: stats["nLines"] for o, stats in orderStats.items()}
        seedPx = nir_sky_refit.global_seed_px(shiftsNm, lineCounts, dispersions)
        if seedPx is None:
            seedPx = self._flexure_seed_px(arm)
        result = nir_sky_velocity.fit_nir_sky_corrections(
            orderLines,
            geometry,
            seedPx,
            self.nirSkyTuning,
            ownSeedsPx=nir_sky_refit.own_seeds_px(shiftsNm, lineCounts, dispersions),
        )

        if result.fallbackReason is not None:
            self._print_and_note(f"Global sky-line fit not used ({result.fallbackReason}): tuning each order alone")
            tuned = self._apply_per_order_shifts(
                extractedOrdersDF, arm, orders, shiftsNm, orderStats, dispersions, True
            )
            return tuned, SKY_TUNING_PER_ORDER_QC_VALUE
        if result.velocityFallbackReason is not None:
            self._print_and_note(
                f"Velocity sky-line fit not used ({result.velocityFallbackReason}): "
                "every order takes the pixel-shift correction"
            )
        return self._apply_global_fit(extractedOrdersDF, orders, result, dispersions), SKY_TUNING_GLOBAL_QC_VALUE

    def _flexure_seed_px(self, arm: str) -> float | None:
        """Return the rigid detector shift (px) the flexure model predicts for the NIR line matching, or None."""
        from soxspipe.commonutils.rotator_flexure import flexure_reference_order, predict_frame_px

        models = self._flexure_models()
        if models is None:
            return None
        seedPx, reason = predict_frame_px(
            models,
            flexure_reference_order(arm),
            self.skySubtractedFrame.header,
            self._flexure_arc_header(),
            self.kw,
        )
        if seedPx is None:
            self.log.info(f"No seed from the rotator-flexure model: {reason}")
        else:
            self.log.info(f"No order gave a seed shift: the rotator-flexure model gives {seedPx:+0.2f} px")
        return seedPx

    def _print_and_note(self, message):
        """Print a message and, when the log collects extraction notes, note it for the QC plots."""
        self.log.print(message)
        if isinstance(self.log, extraction_note_logger):
            self.log.note(message)

    def _nir_order_lines(self, extractedOrdersDF, orders, dispersions):
        """*the geometry and the detected sky lines of every NIR order that can take part in the global fit*

        An order with no dispersion is left unshifted. An order whose sky is too faint to
        centre its lines (``MIN_SKY_LINE_SNR``, DY-1663) takes the fitted shift but supplies no lines.

        **Key Arguments:**

        - ``extractedOrdersDF`` -- a data-frame containing the extracted orders
        - ``orders`` -- the orders
        - ``dispersions`` -- ``{order: signed dispersion (nm/px)}``

        **Return:**

        - ``geometry`` -- ``{order: order_geometry}``
        - ``orderLines`` -- ``{order: nir_order_sky_lines}``
        """
        from soxspipe.commonutils.nir_sky_refit import geometry_from_rows

        arcRmsPx = self._arc_rms_px()
        geometry = {}
        orderLines = {}
        for o in orders:
            if o not in dispersions:
                self.log.info(f"order {o}: no dispersion; no sky shift applied")
                continue
            orderDF = self._order_slice(extractedOrdersDF, o)
            try:
                geometry[int(o)] = geometry_from_rows(
                    orderDF["wavelengthMean"], orderDF["pixelScaleNm"], dispersions[o]
                )
            except ValueError as e:
                self.log.info(f"order {o}: {e}; no sky shift applied")
                continue
            lines = self._detect_nir_order_lines(orderDF, o, dispersions[o], arcRmsPx)
            if lines is not None:
                orderLines[int(o)] = lines
        return geometry, orderLines

    def _detect_nir_order_lines(self, orderDF, o, dispersion, arcRmsPx):
        """*the sky-line centres and calibration lines of one order, or None if its sky is too faint or has none*"""
        import numpy as np

        from soxspipe.commonutils.nir_sky_refit import match_tolerance_nm, merge_doublet_lines, nir_order_sky_lines
        from soxspipe.commonutils.sky_line_snr import combine_line_snrs
        from soxspipe.commonutils.ug_wavelength_transfer import sky_line_snr_reason

        orderDF["wavelength_shifted"] = orderDF["wavelengthMean"]
        wave, sky, objectFlux = self._extract_order_arrays(orderDF)
        valid = wave.notna() & sky.notna()
        if not valid.any():
            return None
        reason = sky_line_snr_reason(o, combine_line_snrs(self._order_sky_line_snrs(orderDF, o)))
        if reason is not None:
            self.log.info(f"{reason}; the order supplies no sky lines to the global fit")
            return None
        skyVals, peaks, waveVals = self._detect_nir_sky_peaks(wave, sky, valid)
        peakNm = np.asarray(self._measure_peak_centres(waveVals, skyVals, peaks), dtype=float)
        _, catalogueNm = self._get_local_skylines_for_order(np.nanmin(waveVals), np.nanmax(waveVals), o, "wavelength")
        if peakNm.size == 0 or len(catalogueNm) == 0:
            return None
        pixelScaleNm = np.interp(peakNm, waveVals, orderDF.loc[valid, "pixelScaleNm"].to_numpy(dtype=float))
        merged = merge_doublet_lines(catalogueNm)
        return nir_order_sky_lines(
            order=int(o),
            peakNm=peakNm,
            catalogueNm=merged.centreNm,
            pixelScaleNm=pixelScaleNm,
            toleranceNm=match_tolerance_nm(arcRmsPx, dispersion),
            halfWidthNm=merged.halfWidthNm,
        )

    def _arc_rms_px(self):
        """*the arc solution's median residual along the dispersion direction (px), or None without that card*

        In dispersion-map pixel coordinates the dispersion direction is ``axisB``, the opposite of the raw-frame
        ``dispersion-axis`` detector parameter (NIR: ``y`` there, ``x`` in the map).
        """
        header = self._dispersion_map_header()
        if header is None:
            return None
        try:
            return float(header.get(f"ESO QC {self.axisB.upper()} RES MEDIAN"))
        except (TypeError, ValueError):
            return None

    def _flexure_corrections(
        self,
        extractedOrdersDF: "pd.DataFrame",
        arm: str,
        orders: Sequence[Any],
        dispersions: Mapping[Any, float],
    ) -> tuple[dict[int, "order_sky_correction"], dict[int, shift_error]]:
        """*the rigid flexure-model corrections of the NIR orders the global fit gave none, and their errors (DY-2486)*

        **Key Arguments:**

        - ``extractedOrdersDF`` -- a data-frame containing the extracted orders
        - ``arm`` -- the arm of the instrument
        - ``orders`` -- the orders with no correction of the fit
        - ``dispersions`` -- ``{order: signed dispersion (nm/px)}``

        **Return:**

        - ``corrections`` -- ``{order: order_sky_correction}``, without the orders the model cannot shift
        - ``errors`` -- ``{order: shift_error}`` of the same orders
        """
        from soxspipe.commonutils.rotator_flexure import rigid_flexure_correction

        if not orders:
            return {}, {}
        modelled = {int(o): shift for o, shift in self._predicted_flexure_shifts(arm, orders, dispersions).items()}
        corrections = {}
        for o, shift in modelled.items():
            rows = self._order_slice(extractedOrdersDF, o)
            corrections[o] = rigid_flexure_correction(
                o, shift.shiftPx, rows["wavelengthMean"], dispersions[o], rows["pixelScaleNm"]
            )
        return corrections, self._flexure_errors(modelled)

    def _apply_global_fit(self, extractedOrdersDF, orders, result, dispersions):
        """*add the global fit's corrections to the wavelengths and record the sky-shift, error and fit QCs*

        An order the fit gives no correction takes the rigid shift of the rotator-flexure model, if it has one
        (DY-2486). Such an order counts neither in the fit's errors nor in the flexure QCs.

        **Key Arguments:**

        - ``extractedOrdersDF`` -- a data-frame containing the extracted orders
        - ``orders`` -- the orders, in the order the QCs are recorded
        - ``result`` -- the ``sky_refit_result`` of a fit that did not fall back
        - ``dispersions`` -- ``{order: signed dispersion (nm/px)}``

        **Return:**

        - ``tuned`` -- a new data-frame with the corrected wavelengths
        """
        from soxspipe.commonutils.nir_sky_refit import MAX_TIGHT_TOLERANCE_NM, apply_sky_corrections
        from soxspipe.commonutils.rotator_flexure import FLEXURE_SHIFT_COMMENT, sky_measurement
        from soxspipe.commonutils.toolkit import order_label

        uncorrected = [o for o in orders if int(o) not in result.corrections]
        modelled, modelErrors = self._flexure_corrections(extractedOrdersDF, self.arm, uncorrected, dispersions)
        corrections = {**result.corrections, **modelled}
        self.skyCorrections = corrections
        self.skyShiftsNm = {o: c.shift_nm for o, c in corrections.items()}
        sources = {}
        for o in orders:
            correction = corrections.get(int(o))
            if correction is None:
                self._record_order_shift_qc(o, 0.0)
                sources[int(o)] = shift_source(SHIFT_SOURCE_NONE, NO_GLOBAL_CORRECTION_COMMENT)
                self._record_order_source_qc(o, sources[int(o)])
                continue
            orderText = order_label(o, self.arm)
            if int(o) in modelled:
                self.log.print(
                    f"\t\t{correction.shift_nm:0.2f} nm shift{FLEXURE_LOG_SOURCE} applied to order {orderText}"
                )
                self._record_order_shift_qc(o, correction.shift_nm, correction.shiftPx)
                sources[int(o)] = shift_source(SHIFT_SOURCE_MODEL, FLEXURE_SHIFT_COMMENT)
                self._record_order_source_qc(o, sources[int(o)])
                continue
            ownLines = "none" if correction.ownSeedLines is None else correction.ownSeedLines
            seedText = (
                ""
                if correction.globalSeedLines is None
                else (
                    f"; seed matches within {MAX_TIGHT_TOLERANCE_NM} nm: "
                    f"global {correction.globalSeedLines}, own {ownLines}"
                )
            )
            self.log.print(
                f"\t\t{correction.shift_nm:0.2f} nm shift (slope {correction.slope_px:0.2f} px) applied to order "
                f"{orderText} from {correction.nLines} sky lines ({correction.source}{seedText})"
            )
            if correction.source == SOURCE_OWN_SEED:
                self.log.info(
                    f"order {orderText}: {correction.nLines} sky lines are too few for an offset, "
                    "so the order keeps its own measured shift"
                )
            self._record_order_shift_qc(o, correction.shift_nm, correction.shiftPx)
            sourceValue = NIR_SOURCE_CLASSES[correction.source]
            sources[int(o)] = shift_source(sourceValue, f"{correction.source} fit, {correction.nLines} sky lines")
            self._record_order_source_qc(o, sources[int(o)])
        self.skyShiftSources = {o: source.value for o, source in sources.items()}
        if self._has_sky_shift_error_formulas(self.arm):
            self._record_global_fit_errors([o for o in orders if int(o) not in modelled], result)
            for o, error in modelErrors.items():
                self._record_order_error_qc(o, error)
        self._record_global_fit_qcs(result)
        self._record_flexure_qcs(self.arm, [sky_measurement(c.shiftPx, c.nLines) for c in result.corrections.values()])
        if self.debug:
            self._plot_nir_sky_fit(result)
        return apply_sky_corrections(extractedOrdersDF, corrections)

    @staticmethod
    def _measured_flexure_samples(
        arm: str,
        uniqueOrders: Sequence[Any],
        shiftsNm: Mapping[Any, float],
        sources: Mapping[Any, shift_source],
        orderStats: Mapping[Any, dict[str, Any]],
        dispersions: Mapping[Any, float],
    ) -> list["sky_measurement"]:
        """*the sky-measured shift (px) and line count of each order that the flexure QCs compare with the model*

        VIS uses order i only (``flexure_reference_order``). Any other arm uses every order. An order counts only if its
        ``SKY SHIFT O<n> SRC`` is ``measured``, so a modelled order or one with no shift never counts.

        **Key Arguments:**

        - ``arm`` -- the arm of the instrument
        - ``uniqueOrders`` -- the orders that got a shift
        - ``shiftsNm`` -- ``{order: applied wavelength shift (nm)}``
        - ``sources`` -- ``{order: shift_source}``
        - ``orderStats`` -- per measured order, its sky-line statistics
        - ``dispersions`` -- ``{order: signed dispersion (nm/px)}``

        **Return:**

        - ``samples`` -- a list of ``sky_measurement``
        """
        from soxspipe.commonutils.rotator_flexure import flexure_reference_order, sky_measurement
        from soxspipe.commonutils.ug_wavelength_transfer import nm_shift_to_detector_px

        referenceOrder = flexure_reference_order(arm)
        orders = uniqueOrders if referenceOrder is None else [o for o in uniqueOrders if o == referenceOrder]
        return [
            sky_measurement(nm_shift_to_detector_px(shiftsNm[o], dispersions[o]), orderStats[o]["nLines"])
            for o in orders
            if sources[o].value == SHIFT_SOURCE_MEASURED and o in dispersions and o in orderStats
        ]

    def _record_flexure_qcs(self, arm: str, samples: Sequence["sky_measurement"]) -> None:
        """*record the ``SKY FLEX PRED PX`` and ``SKY FLEX RESID PX`` QCs, and warn on a large residual (DY-2486)*

        A frame with no sky-measured shift has nothing to compare, so it records ``SKY FLEX PRED PX`` alone.

        The cards compare the sky-measured shift with the rotator-flexure model. They change no wavelength and have no
        acceptable range, so they never fail a recipe. An arm with no model, a recipe with ``apply-flexure-model`` set
        to ``False`` and a run with no QC table record nothing. A frame without a usable ``ABSROT`` records
        nothing, logs one info line and drops the cards of an earlier extraction.

        **Key Arguments:**

        - ``arm`` -- the arm of the instrument
        - ``samples`` -- the ``sky_measurement`` of each sky-measured order

        **Raises:**

        - ``ValueError`` -- if ``apply-flexure-model`` is neither ``True`` nor ``False``
        """
        from soxspipe.commonutils import rotator_flexure

        models = self._flexure_models()
        if models is None or isinstance(self.qc, bool):
            return
        check, reason = rotator_flexure.evaluate_flexure(
            models,
            rotator_flexure.flexure_reference_order(arm),
            samples,
            self.skySubtractedFrame.header,
            self._dispersion_map_header(),
            self.kw,
        )
        if check is None:
            self.log.info(f"No rotator-flexure QCs: {reason}")
            self.qc = rotator_flexure.drop_flexure_qcs(self.qc)
            return
        self.qc = rotator_flexure.record_flexure_qcs(self.qc, self.recipeName, self.dateObs, check)
        warning = rotator_flexure.flexure_warning(check)
        if warning is not None:
            self.log.warning(warning)

    def _record_global_fit_qcs(self, result):
        """Append the ``SKY FIT RMS PX`` and ``SKY FIT NLINES`` QCs of the NIR global sky-line fit (DY-1968)."""
        from soxspipe.commonutils.toolkit import append_qc, utcnow_string

        reductionDate = utcnow_string()
        rows = [
            ("SKY FIT RMS PX", round(result.rmsPx, 3), "px", "Scatter of the sky lines about the global fit"),
            ("SKY FIT NLINES", result.nLines, None, "Sky lines kept by the global fit"),
        ]
        for name, value, unit, comment in rows:
            self.qc = append_qc(
                self.qc,
                recipeName=self.recipeName,
                qcName=name,
                qcValue=value,
                qcComment=comment,
                obsDateUtc=self.dateObs,
                reductionDateUtc=reductionDate,
                qcUnit=unit,
                toHeader=True,
            )

    def tune_wavelength_calibration_to_skylines(self, extractedOrdersDF, arm, byOrder=True):
        """Skyline-based wavelength calibration tuning helper.

        Not called for a SOXS arc attached to the science frame (``_tune_or_skip``, DY-1665): its wavelength
        solution is accurate enough that tuning only adds noise.

        In the SOXS VIS arm, tuned order by order, the i order is measured before r, and no order is shifted from
        fewer than two sky lines or from a sky too faint for its lines to be centred (``MIN_SKY_LINE_SNR``, DY-1663;
        see ``_tune_vis_order``). The VIS u and g orders are never measured.

        **Key Arguments:**

        - ``extractedOrdersDF`` -- a data-frame containing the extracted orders
        - ``arm`` -- the arm of the instrument
        - ``byOrder`` -- whether to tune calibration order by order, or globally (default: True)

        **Return:**

        - ``extractedOrdersDF`` -- wavelength-corrected dataframe
        """

        self.log.debug("starting the ``tune_wavelength_calibration_to_skylines`` method")

        import numpy as np

        uniqueOrders = ["all"] if not byOrder else np.sort(extractedOrdersDF["order"].unique())
        # THE DY-1645 VIS BEHAVIOUR IS FOR SOXS ONLY, AND ONLY WHEN TUNING ORDER BY ORDER
        isSoxsVis = byOrder and self._is_soxs_vis(arm)
        dispersions = self._order_dispersions(extractedOrdersDF, uniqueOrders, isSoxsVis) if byOrder else {}
        shiftsNm, orderStats = self._measure_orders(extractedOrdersDF, uniqueOrders, arm, isSoxsVis, dispersions)
        return self._apply_per_order_shifts(
            extractedOrdersDF, arm, uniqueOrders, shiftsNm, orderStats, dispersions, byOrder
        )

    def _measure_orders(self, extractedOrdersDF, uniqueOrders, arm, isSoxsVis, dispersions):
        """*measure every order's wavelength shift from its own sky lines*

        In the SOXS VIS arm the i order is measured before r, because the r shift is predicted from it. The VIS u and
        g orders are never measured.

        **Key Arguments:**

        - ``extractedOrdersDF`` -- a data-frame containing the extracted orders
        - ``uniqueOrders`` -- the orders to measure (``["all"]`` to measure every order together)
        - ``arm`` -- the arm of the instrument
        - ``isSoxsVis`` -- whether the SOXS VIS guards apply
        - ``dispersions`` -- ``{order: signed dispersion (nm/px)}``

        **Return:**

        - ``shiftsNm`` -- ``{order: measured wavelength shift (nm)}``, 0 for an order that was not measured
        - ``orderStats`` -- ``{order: {"nLines": int, "scatterNm": float, "shiftSource": shift_source, ...}}`` for each
          measured order. ``shiftSource`` is where the returned shift comes from (DY-2461); an order with no entry
          was not measured
        """
        from soxspipe.commonutils.ug_wavelength_transfer import PREDICTED_ORDERS, VIS_I_ORDER

        isVis = arm.upper() == "VIS"
        shiftsNm = dict.fromkeys(uniqueOrders, 0.0)
        # SKY LINES KEPT, SHIFT SCATTER AND (SOXS VIS) SKY-LINE SNRS PER MEASURED ORDER (THE r AND u/g GUARDS)
        orderStats = {}

        # IN VIS i IS MEASURED FIRST, BECAUSE THE r SHIFT IS PREDICTED FROM IT
        sequence = sorted(uniqueOrders, key=lambda o: not (isSoxsVis and o == VIS_I_ORDER))
        for o in sequence:
            orderDF = self._order_slice(extractedOrdersDF, o)
            if orderDF.empty or (isVis and o in PREDICTED_ORDERS):
                continue
            if isSoxsVis:
                shiftsNm[o], stats = self._tune_vis_order(orderDF, o, shiftsNm, orderStats, dispersions)
            else:
                shiftsNm[o], stats = self._tune_generic_order(orderDF, o)
            if stats is not None:
                orderStats[o] = stats
        return shiftsNm, orderStats

    def _apply_per_order_shifts(self, extractedOrdersDF, arm, uniqueOrders, shiftsNm, orderStats, dispersions, byOrder):
        """*finalise the measured per-order shifts, record their QCs and add them to the wavelengths*

        **Key Arguments:**

        - ``extractedOrdersDF`` -- a data-frame containing the extracted orders (shifted in place and returned)
        - ``arm`` -- the arm of the instrument
        - ``uniqueOrders`` -- the orders, in the order the shifts are returned
        - ``shiftsNm`` -- ``{order: measured wavelength shift (nm)}``
        - ``orderStats`` -- the sky-line statistics of each measured order
        - ``dispersions`` -- ``{order: signed dispersion (nm/px)}``
        - ``byOrder`` -- whether the orders were tuned one by one (otherwise ``uniqueOrders`` is ``["all"]``)

        **Return:**

        - ``extractedOrdersDF`` -- the shifted data-frame
        """
        if byOrder:
            orderShifts, sources = self._finalise_order_shifts(arm, uniqueOrders, shiftsNm, orderStats, dispersions)
            self.skyShiftSources = {int(o): source.value for o, source in sources.items()}
        else:
            orderShifts = [shiftsNm[o] for o in uniqueOrders]
            self.skyShiftSources = None

        # APPLY PER-ORDER SHIFTS TO WAVELENGTH COLUMN IN FULL DATAFRAME
        self.skyShiftsNm = {
            (o if o == "all" else int(o)): float(s) for o, s in zip(uniqueOrders, orderShifts, strict=True)
        }
        self._shift_orders(extractedOrdersDF, zip(uniqueOrders, orderShifts, strict=True), arm)

        return extractedOrdersDF

    def _is_soxs_vis(self, arm):
        """Return whether the arm is the SOXS VIS arm, the only one with the DY-1645 guards and r prediction."""
        return arm.upper() == "VIS" and self.inst == SOXS_INSTRUMENT

    def _is_soxs_nir(self, arm):
        """Return whether the arm is the SOXS NIR arm (DY-2360)."""
        return arm.upper() == "NIR" and self.inst == SOXS_INSTRUMENT

    def _has_sky_shift_error_formulas(self, arm):
        """Return whether the arm has ``SKY SHIFT O<n> ERR`` QCs: the SOXS VIS and NIR arms (DY-2359, DY-2360)."""
        return self._is_soxs_vis(arm) or self._is_soxs_nir(arm)

    def _order_dispersions(self, extractedOrdersDF, uniqueOrders, tolerateReadErrors):
        """*the signed dispersion of each order, optionally returning none if the dispersion map cannot be read*

        An unreadable dispersion map only costs the SOXS VIS r prediction, so there (``tolerateReadErrors``) a map
        that is missing, not a FITS file or holds no table is logged and no dispersions are returned. Only that read
        is guarded: any error in the dispersion computation itself goes through, and so does every error on the
        other arms, as it always has.
        """
        from soxspipe.commonutils.dispersion_map_to_pixel_arrays import read_dispersion_map_axes

        if tolerateReadErrors and self.dispersionMap:
            try:
                read_dispersion_map_axes(self.dispersionMap)
            except (OSError, ValueError) as e:
                self.log.info(
                    f"could not read the dispersion map to sign the order dispersions ({type(e).__name__}: {e})"
                )
                return {}
        return self._signed_order_dispersions(extractedOrdersDF, uniqueOrders)

    @staticmethod
    def _order_mask(extractedOrdersDF, order):
        """Return the row mask of one order; the dummy mask for ``"all"`` selects every order."""
        return extractedOrdersDF["order"] < 100 if order == "all" else extractedOrdersDF["order"] == order

    def _order_slice(self, extractedOrdersDF, order):
        """Return the rows of one order (every order for ``"all"``), sorted by wavelength."""
        mask = self._order_mask(extractedOrdersDF, order)
        return extractedOrdersDF.loc[mask].sort_values("wavelengthMean", kind="stable").copy()

    def _tune_generic_order(self, orderDF: "pd.DataFrame", o: "int | str") -> tuple[float, dict[str, Any] | None]:
        """*measure one order's shift on its own, applying it only when at least ``MIN_SHIFT_LINES`` lines are kept*

        This is the per-order path of every arm except SOXS VIS, and the first pass that seeds the NIR global fit. An
        order that keeps too few lines, including one whose last iteration keeps none, gets a shift of 0, so its
        ``none`` source and its shift agree (DY-2731).

        **Key Arguments:**

        - ``orderDF`` -- the order's rows, sorted by wavelength
        - ``o`` -- the order

        **Return:**

        - ``shiftNm`` -- the order's wavelength shift (nm)
        - ``stats`` -- the order's sky-line statistics with the ``shiftSource`` of its shift, or *None* if no data
        """
        shiftNm, keptShifts = self._measure_order_shift(orderDF, o)
        stats = self._order_stats(keptShifts)
        source = self._per_order_shift_source(stats)
        if source.value == SHIFT_SOURCE_NONE:
            if stats is not None:
                self.log.info(f"order {o}: {source.comment}; no shift applied")
            shiftNm = 0.0
        return shiftNm, self._with_shift_source(stats, source)

    @staticmethod
    def _order_stats(keptShifts):
        """Return the sky lines kept and their shift scatter (nm) for the last iteration, or None if unmeasured.

        The matcher pairs each catalogue line with at most one peak, so the kept shifts count distinct catalogue lines.
        """
        import numpy as np

        if keptShifts is None:
            return None
        keptShifts = np.ravel(keptShifts)
        return {
            "nLines": int(keptShifts.size),
            "scatterNm": float(np.std(keptShifts)) if keptShifts.size else float("nan"),
        }

    @staticmethod
    def _with_shift_source(stats: dict[str, Any] | None, source: shift_source) -> dict[str, Any] | None:
        """Return the order's sky-line statistics with the source of its shift added, or None if it has no data."""
        return None if stats is None else {**stats, "shiftSource": source}

    @staticmethod
    def _kept_line_count(stats: dict[str, Any] | None) -> int:
        """Return the sky lines an order kept, 0 if it has no statistics."""
        return 0 if stats is None else stats["nLines"]

    @staticmethod
    def _per_order_shift_source(stats: dict[str, Any] | None) -> shift_source:
        """Return the source of an order tuned on its own: measured if it kept at least ``MIN_SHIFT_LINES`` distinct
        sky lines, otherwise none."""
        nLines = horne_extraction._kept_line_count(stats)
        if nLines < 1:
            return NO_SKY_LINE_SHIFT_SOURCE
        if nLines < MIN_SHIFT_LINES:
            return horne_extraction._too_few_lines_source(nLines)
        return shift_source(SHIFT_SOURCE_MEASURED, f"{nLines} sky lines kept")

    @staticmethod
    def _too_few_lines_source(nLines: int) -> shift_source:
        """Return the ``none`` source of an order that kept fewer than ``MIN_SHIFT_LINES`` distinct sky lines."""
        return shift_source(SHIFT_SOURCE_NONE, f"{nLines} sky lines kept (min {MIN_SHIFT_LINES})")

    def _measure_order_shift(self, orderDF, o, seedNm=0.0, tolerances=SKYLINE_TOLERANCES_NM):
        """*measure one order's wavelength shift from the sky lines*

        **Key Arguments:**

        - ``orderDF`` -- the order's rows, sorted by wavelength
        - ``o`` -- the order
        - ``seedNm`` -- the shift (nm) the first iteration starts from. Default *0*
        - ``tolerances`` -- the catalogue match tolerance (nm) of each iteration

        **Return:**

        - ``orderShift`` -- the total wavelength shift (nm), including the seed
        - ``keptShifts`` -- the per-line shifts kept in the last iteration, or *None* if no iteration found data
        """
        # PRIME THE SHIFT COLUMN WITH THE ORIGINAL VALUES, PLUS THE SEED
        orderDF["wavelength_shifted"] = orderDF["wavelengthMean"] + seedNm
        orderShift = seedNm
        keptShifts = None
        for iteration, tolerance in enumerate(tolerances):
            result = self._measure_shift_iteration(orderDF, o, tolerance, iteration)
            if result is None:
                continue
            medianShift, keptShifts = result
            # APPLY MEDIAN SHIFT TO CURRENT ITERATION
            orderDF["wavelength_shifted"] += medianShift
            orderShift += medianShift

        return orderShift, keptShifts

    def _measure_shift_iteration(self, orderDF, o, tolerance, iteration):
        """*match the sky lines of one tuning iteration and measure the median shift*

        **Key Arguments:**

        - ``orderDF`` -- the order's rows, with the current ``wavelength_shifted`` column
        - ``o`` -- the order
        - ``tolerance`` -- the catalogue match tolerance (nm)
        - ``iteration`` -- the iteration number, for the diagnostic plot

        **Return:**

        - ``(medianShift, keptShifts)`` -- the median shift (nm) and the per-line shifts kept after clipping, or
          *None* if the order holds no valid data
        """
        import numpy as np

        # EXTRACT NUMERIC ARRAYS FROM ORDER DATAFRAME
        wave, sky, objectFlux = self._extract_order_arrays(orderDF)
        valid = wave.notna() & sky.notna()
        if not valid.any():
            return None

        # DETECT PEAKS IN SMOOTHED SKY SPECTRUM
        skyValsOriginal, skyVals, peaks, waveVals, objectVals = self._detect_sky_peaks(wave, sky, objectFlux, valid)
        wmin, wmax = np.nanmin(waveVals), np.nanmax(waveVals)

        # MAP CATALOGUE SKYLINES TO WAVELENGTH COORDINATES FOR THIS ORDER
        localSkylines, calibrationSkylines = self._get_local_skylines_for_order(wmin, wmax, o, "wavelength")

        # MEASURE SUB-SAMPLE LINE CENTRES, SO A FLAT-TOPPED WIDE-SLIT LINE IS NOT CENTRED ON A SHOULDER
        peakCentres = self._measure_peak_centres(waveVals, skyVals, peaks)

        # MATCH LINE CENTRES TO CALIBRATION CATALOGUE SKYLINES
        matchedSkylinePixels, matchedShifts = self._match_peaks_to_skylines(
            peakCentres, calibrationSkylines, tolerance=tolerance
        )

        # SIGMA-CLIP SHIFT DISTRIBUTION AND COMPUTE MEDIAN
        clippedWave, clippedShifts, medianShift, keptShifts = self._compute_clipped_shift(
            matchedSkylinePixels, matchedShifts
        )

        # DIAGNOSTIC PLOT SHOWING SKY, SHIFTS, AND OBJECT SPECTRA
        if self.debug:
            self._plot_skyline_shift_diagnostic(
                waveVals,
                skyValsOriginal,
                skyVals,
                peaks,
                objectVals,
                localSkylines,
                calibrationSkylines,
                matchedSkylinePixels,
                matchedShifts,
                clippedWave,
                clippedShifts,
                medianShift,
                o,
                wmin,
                wmax,
                np.median(orderDF["pixelScaleNm"]),
                "wavelength (nm)",
                iteration,
                "nm",
            )

        return medianShift, keptShifts

    def _tune_vis_order(self, orderDF, o, shiftsNm, orderStats, dispersions):
        """*measure one VIS order's shift, refusing a shift from fewer than two sky lines or from a faint sky*

        The r order may instead be predicted from the already measured i order (``_tune_vis_r_order``).

        **Key Arguments:**

        - ``orderDF`` -- the order's rows, sorted by wavelength
        - ``o`` -- the order
        - ``shiftsNm`` -- ``{order: wavelength shift (nm)}`` of the orders measured so far
        - ``orderStats`` -- ``{order: {"nLines": int, "scatterNm": float, "lineSnr": float, ...}}`` of the orders
          measured so far
        - ``dispersions`` -- ``{order: signed dispersion (nm/px)}``

        **Return:**

        - ``shiftNm`` -- the order's wavelength shift (nm)
        - ``stats`` -- the order's sky-line statistics with the ``shiftSource`` of its shift, or *None* if no data
        """
        from soxspipe.commonutils.ug_wavelength_transfer import VIS_R_ORDER

        if o == VIS_R_ORDER:
            return self._tune_vis_r_order(orderDF, shiftsNm, orderStats, dispersions)
        shiftNm, keptShifts = self._measure_order_shift(orderDF, o)
        stats = self._with_line_snr(orderDF, o, self._order_stats(keptShifts))
        reason = self._unusable_shift_reason(o, stats)
        if reason is not None:
            self.log.info(f"{reason}; no shift applied")
            return 0.0, self._with_shift_source(stats, self._refused_shift_source(stats))
        return shiftNm, self._with_shift_source(stats, self._per_order_shift_source(stats))

    def _with_line_snr(self, orderDF, o, stats):
        """*return the order's sky-line statistics with its sky-line SNRs added, or None if it has no data*

        ``lineSnr`` is the combined SNR of the order's calibration lines and ``secondLineSnr`` the SNR of its
        second-brightest one (0 when it has fewer than two).
        """
        from soxspipe.commonutils.sky_line_snr import combine_line_snrs

        if stats is None:
            return None
        snrs = self._order_sky_line_snrs(orderDF, o)
        return {
            **stats,
            "lineSnr": combine_line_snrs(snrs),
            "secondLineSnr": float(snrs[1]) if snrs.size > 1 else 0.0,
        }

    def _order_sky_line_snrs(self, orderDF, o):
        """*the photon-noise SNR of each of the order's calibration sky lines at its arc-solution position, brightest
        first*"""
        import numpy as np
        import pandas as pd

        from soxspipe.commonutils.sky_line_snr import sky_line_snrs

        wave = pd.to_numeric(orderDF["wavelengthMean"], errors="coerce")
        sky = pd.to_numeric(orderDF["skyFlux"], errors="coerce")
        if not wave.notna().any():
            return np.array([])
        _, calibrationSkylines = self._get_local_skylines_for_order(wave.min(), wave.max(), o, "wavelength")
        readNoise = self.detectorParams["ron"] if self.readNoise is None else self.readNoise
        return sky_line_snrs(wave, sky, calibrationSkylines, readNoise, ndit=self.ndit)

    @staticmethod
    def _unusable_shift_reason(o, stats):
        """Return why an order's measured shift must not be applied, or None if enough sky lines were kept from a
        bright enough sky."""
        from soxspipe.commonutils.ug_wavelength_transfer import sky_line_snr_reason

        nLines = 0 if stats is None else stats["nLines"]
        if nLines < MIN_SHIFT_LINES:
            return f"order {o}: {nLines} sky lines kept (min {MIN_SHIFT_LINES})"
        return sky_line_snr_reason(o, stats["lineSnr"])

    @staticmethod
    def _refused_shift_source(stats: dict[str, Any] | None) -> shift_source:
        """Return the ``none`` source of an order that ``_unusable_shift_reason`` refuses, naming the guard.

        The SNR is not quoted: ``SKY LINE SNR O<n>`` is rounded to 0.1, so a refusal just below the threshold reads as
        the threshold itself.
        """
        nLines = horne_extraction._kept_line_count(stats)
        if nLines < MIN_SHIFT_LINES:
            return horne_extraction._too_few_lines_source(nLines)
        return shift_source(SHIFT_SOURCE_NONE, SNR_REFUSAL_COMMENT)

    def _tune_vis_r_order(self, orderDF, shiftsNm, orderStats, dispersions):
        """*decide the VIS r shift from its own sky lines and the shift predicted from i (DY-1645)*

        When i passes its guards and the science rotator angle is usable, r is predicted from i. r is then measured
        only within ``R_SEEDED_TOLERANCE_NM`` of that prediction. With two or more r lines kept, the measurement and
        the prediction are combined by inverse variance; with fewer, the prediction is used. Otherwise r is
        measured on its own and applied only when two or more lines are kept.

        **Key Arguments:**

        - ``orderDF`` -- the r order's rows, sorted by wavelength
        - ``shiftsNm`` -- ``{order: wavelength shift (nm)}``, holding the i shift
        - ``orderStats`` -- ``{order: {"nLines": int, "scatterNm": float, "lineSnr": float, ...}}``, holding the i
          statistics
        - ``dispersions`` -- ``{order: signed dispersion (nm/px)}``

        **Return:**

        - ``shiftNm`` -- the r wavelength shift (nm)
        - ``stats`` -- the r sky-line statistics with the ``shiftSource`` of the shift, flagged ``transferred`` when the
          i prediction contributed
        """
        from soxspipe.commonutils import ug_wavelength_transfer as ug_transfer

        coeffs = ug_transfer.load_r_transfer_coefficients(self.detectorParams)
        predictedPx, reason = self._predict_r_shift_px(shiftsNm, orderStats, dispersions, coeffs)
        if predictedPx is None:
            return self._measure_r_alone(orderDF, coeffs is not None, reason)

        dispersion = dispersions[ug_transfer.VIS_R_ORDER]
        predictedNm = ug_transfer.detector_px_to_nm_shift(predictedPx, dispersion)
        measuredNm, keptShifts = self._measure_order_shift(
            orderDF,
            ug_transfer.VIS_R_ORDER,
            seedNm=predictedNm,
            tolerances=(R_SEEDED_TOLERANCE_NM,) * len(SKYLINE_TOLERANCES_NM),
        )
        stats = self._order_stats(keptShifts) or {"nLines": 0, "scatterNm": float("nan")}
        stats = self._with_line_snr(orderDF, ug_transfer.VIS_R_ORDER, stats)
        nLines = stats["nLines"]
        snrReason = ug_transfer.sky_line_snr_reason(ug_transfer.VIS_R_ORDER, stats["lineSnr"])
        if nLines < MIN_SHIFT_LINES:
            source, shiftNm, sourceComment = "predicted", predictedNm, R_PREDICTED_COMMENT
            comment = f"predicted from i and ABSROT; {nLines} sky lines kept"
            errorPx, errorComment = coeffs[ug_transfer.RMS_TERM], ERROR_R_PREDICTED_COMMENT
        elif snrReason is not None:
            source, shiftNm, sourceComment = "predicted", predictedNm, R_PREDICTED_COMMENT
            comment = f"predicted from i and ABSROT; {snrReason}"
            errorPx, errorComment = coeffs[ug_transfer.RMS_TERM], ERROR_R_PREDICTED_COMMENT
        else:
            measuredPx = ug_transfer.nm_shift_to_detector_px(measuredNm, dispersion)
            sigmaPx = stats["scatterNm"] / abs(dispersion) / nLines**0.5
            combinedPx = ug_transfer.combine_r_shift_px(measuredPx, sigmaPx, predictedPx, coeffs[ug_transfer.RMS_TERM])
            source, shiftNm = "combined", ug_transfer.detector_px_to_nm_shift(combinedPx, dispersion)
            sourceComment = R_COMBINED_COMMENT
            comment = f"measured ({nLines} lines) combined with i prediction"
            errorPx = ug_transfer.combine_r_sigma_px(sigmaPx, coeffs[ug_transfer.RMS_TERM])
            errorComment = ERROR_R_COMBINED_COMMENT
        self._record_shift_source_qc("R SHIFT SOURCE", source, comment)
        shiftSource = shift_source(SHIFT_SOURCE_MODEL, sourceComment)
        shiftError = shift_error(errorPx * abs(dispersion), errorComment)
        return shiftNm, {**stats, "transferred": True, "shiftSource": shiftSource, "shiftError": shiftError}

    def _measure_r_alone(self, orderDF, hasCoefficients, reason):
        """Measure the VIS r order without a prediction, applying it only when two or more sky lines are kept from a
        bright enough sky whose second-brightest line is above the noise."""
        from soxspipe.commonutils.ug_wavelength_transfer import VIS_R_ORDER, r_second_line_snr_reason

        shiftNm, keptShifts = self._measure_order_shift(orderDF, VIS_R_ORDER)
        stats = self._with_line_snr(orderDF, VIS_R_ORDER, self._order_stats(keptShifts))
        # NO STATS GIVES A "0 SKY LINES" REASON, SO THE SECOND-LINE CHECK ONLY EVER READS A MEASURED ORDER
        guardReason = self._unusable_shift_reason(VIS_R_ORDER, stats)
        unusableReason = guardReason or r_second_line_snr_reason(stats["secondLineSnr"])
        if hasCoefficients:
            self.log.info(f"r shift not predicted from i: {reason}")
        if unusableReason is None:
            source, comment = "measured", f"measured from {stats['nLines']} sky lines"
            shiftSource = self._per_order_shift_source(stats)
        else:
            self.log.info(f"{unusableReason}; no shift applied")
            source, comment, shiftNm = "none", unusableReason, 0.0
            shiftSource = (
                self._refused_shift_source(stats)
                if guardReason
                else shift_source(SHIFT_SOURCE_NONE, SECOND_LINE_REFUSAL_COMMENT)
            )
        if hasCoefficients:
            self._record_shift_source_qc("R SHIFT SOURCE", source, comment)
        return shiftNm, self._with_shift_source(stats, shiftSource)

    def _predict_r_shift_px(self, shiftsNm, orderStats, dispersions, coeffs):
        """*predict the r detector shift (px) from the i shift, or explain why it cannot be*

        **Key Arguments:**

        - ``shiftsNm`` -- ``{order: wavelength shift (nm)}``, holding the i shift
        - ``orderStats`` -- ``{order: {"nLines": int, "scatterNm": float, "lineSnr": float, ...}}``, holding the i
          statistics
        - ``dispersions`` -- ``{order: signed dispersion (nm/px)}``
        - ``coeffs`` -- the ``r-from-i-transfer`` coefficients, or *None* for an arm without them

        **Return:**

        - ``predictedPx`` -- the predicted r detector shift (px), or *None*
        - ``reason`` -- why there is no prediction, or *None*
        """
        from soxspipe.commonutils import ug_wavelength_transfer as ug_transfer

        if coeffs is None:
            return None, "the arm has no r-from-i coefficients"
        missing = [o for o in (ug_transfer.VIS_I_ORDER, ug_transfer.VIS_R_ORDER) if o not in dispersions]
        if missing:
            return None, f"order {missing[0]}: no dispersion"
        iStats = orderStats.get(ug_transfer.VIS_I_ORDER)
        iDispersion = dispersions[ug_transfer.VIS_I_ORDER]
        if iStats is not None:
            iStats = {"nLines": iStats["nLines"], "lineSnr": iStats["lineSnr"]}
        scienceAngle = ug_transfer.usable_rotator_angle(self.skySubtractedFrame.header, self.kw)
        reason = ug_transfer.r_prediction_skip_reason(iStats, scienceAngle)
        if reason is not None:
            return None, reason
        deltaIpx = ug_transfer.nm_shift_to_detector_px(shiftsNm[ug_transfer.VIS_I_ORDER], iDispersion)
        calibrationAngle = ug_transfer.calibration_rotator_angle(self._dispersion_map_header() or {}, self.kw)
        return ug_transfer.predict_r_detector_shift(deltaIpx, scienceAngle, calibrationAngle, coeffs), None

    def _extract_order_arrays(self, orderDF):
        """Extract numeric series for wave, spatial coord, sky, and object flux from an order slice."""
        import numpy as np
        import pandas as pd

        wave = pd.to_numeric(orderDF["wavelength_shifted"], errors="coerce")
        # axisBcoord = pd.to_numeric(orderDF[f"{self.axisB}coord"], errors="coerce")
        sky = pd.to_numeric(orderDF["skyFlux"], errors="coerce")
        if "extractedFluxOptimal" in orderDF.columns:
            objectFlux = pd.to_numeric(orderDF["extractedFluxOptimal"], errors="coerce")
        else:
            objectFlux = pd.Series(np.nan, index=orderDF.index)

        return wave, sky, objectFlux

    def _detect_sky_peaks(self, wave, sky, objectFlux, valid):
        """Smooth sky spectrum with Savitzky-Golay filter and detect peaks above median."""
        import numpy as np
        from astropy import units as u
        from scipy.signal import find_peaks, savgol_filter

        from soxspipe.commonutils.specutils_calls import fit_generic_continuum_quietly, spectrum1d_quietly

        skyValsOriginal = sky[valid].to_numpy()
        waveVals = wave.loc[valid].to_numpy()
        objectVals = objectFlux.loc[valid].to_numpy()
        skyVals = savgol_filter(sky[valid], window_length=3, polyorder=2)

        spec = spectrum1d_quietly(flux=skyValsOriginal * u.Unit(""), spectral_axis=waveVals * u.nm)
        cont_fit = fit_generic_continuum_quietly(spec)
        continuum = cont_fit(waveVals * u.nm)
        skyVals = skyValsOriginal / continuum.value

        peaks, _ = find_peaks(skyVals, height=np.mean(skyVals) + 1 * np.std(skyVals), distance=5)

        waveVals = wave.loc[valid].to_numpy()
        objectVals = objectFlux.loc[valid].to_numpy()
        # axisBVals = axisBcoord.loc[valid].to_numpy()

        return skyValsOriginal, skyVals, peaks, waveVals, objectVals

    def _detect_nir_sky_peaks(self, wave, sky, valid):
        """*the sky lines of a NIR order, found as peaks of the raw sky flux that stand out from the noise*

        The shared ``_detect_sky_peaks`` divides the sky by an unconstrained continuum fit, and on a NIR order that
        division makes false maxima that set a threshold no real line reaches (DY-1968). Here a peak must have a
        prominence of ``NIR_SKY_PEAK_PROMINENCE_SIGMA`` times the noise. The noise is the standard deviation of the
        first differences of the sky divided by the square root of 2. A smooth continuum barely affects it, but the
        line flanks are in the differences too, so the threshold can grow with the line content of the order. This is
        deliberately conservative. The differences are taken over the compacted valid samples, so a masked gap inside
        the valid range joins its two neighbours into one difference. Such gaps are assumed to be rare. Two peaks
        closer than ``NIR_SKY_PEAK_MIN_SEPARATION_PX`` samples count as one line.

        **Key Arguments:**

        - ``wave`` -- the wavelength of each sample (a series)
        - ``sky`` -- the sky flux of each sample (a series)
        - ``valid`` -- the mask of the samples to use

        **Return:**

        - ``skyVals`` -- the raw sky flux of the valid samples
        - ``peaks`` -- the indices of the detected lines in the valid samples. Empty if the noise is zero or unknown
        - ``waveVals`` -- the wavelengths of the valid samples
        """
        import numpy as np
        from scipy.signal import find_peaks

        skyVals = sky[valid].to_numpy(dtype=float)
        waveVals = wave.loc[valid].to_numpy()
        differences = np.diff(skyVals)
        differences = differences[np.isfinite(differences)]
        if differences.size < 2:
            return skyVals, np.array([], dtype=int), waveVals
        noise = np.std(differences) / np.sqrt(2)
        if not noise > 0:
            return skyVals, np.array([], dtype=int), waveVals
        peaks, _ = find_peaks(
            skyVals, prominence=NIR_SKY_PEAK_PROMINENCE_SIGMA * noise, distance=NIR_SKY_PEAK_MIN_SEPARATION_PX
        )
        return skyVals, peaks, waveVals

    def _get_local_skylines_for_order(self, wmin, wmax, order, calibrationCol):
        """Fetch catalogue skylines within wavelength range and project to pixel/wavelength coordinates.

        Returns every catalogue line in range (for plotting) and the calibration lines to match against. In the VIS arm
        of both instruments the calibration lines of an order are the blend-merged, isolated centroids
        (``merge_blended_skylines``, DY-1645 for SOXS, DY-2730 for X-Shooter); everywhere else they are the lines
        flagged ``ISOLATED``.
        """
        import pandas as pd

        localSkylinesDF = self._project_skylines(self.skylinesDF, wmin, wmax, order)
        localSkylines = pd.to_numeric(localSkylinesDF[calibrationCol], errors="coerce").dropna().to_numpy()

        if order != "all" and self.arm.upper() == "VIS":
            calibrationSkylinesDF = self._project_skylines(self._merged_skylines(), wmin, wmax, order)
        elif "ISOLATED" in self.skylinesDF.columns:
            # ISOLATED FLAG MARKS LINES SUITABLE FOR CENTROIDING
            # `== True` IS KEPT: A BARE TRUTH MASK WOULD TREAT A NON-BOOLEAN ISOLATED COLUMN DIFFERENTLY
            calibrationSkylinesDF = localSkylinesDF.loc[localSkylinesDF["ISOLATED"] == True]  # noqa: E712
        else:
            return localSkylines, []
        calibrationSkylines = pd.to_numeric(calibrationSkylinesDF[calibrationCol], errors="coerce").dropna().to_numpy()

        return localSkylines, calibrationSkylines

    def _project_skylines(self, skylinesDF, wmin, wmax, order):
        """Return the catalogue lines in a wavelength range, projected to detector pixels unless ``order`` is "all"."""
        from soxspipe.commonutils import dispersion_map_to_pixel_arrays

        localSkylinesDF = skylinesDF.loc[skylinesDF["WAVELENGTH"].between(wmin, wmax)].copy()
        localSkylinesDF.rename(columns={"WAVELENGTH": "wavelength"}, inplace=True)
        localSkylinesDF["order"] = order
        localSkylinesDF["slit_position"] = 0

        if order != "all":
            localSkylinesDF = dispersion_map_to_pixel_arrays(
                log=self.log, dispersionMapPath=self.dispersionMap, orderPixelTable=localSkylinesDF
            )
        return localSkylinesDF

    def _merged_skylines(self):
        """Return the blend-merged calibration lines, built once from the catalogue without its brightness cut.

        ``self.skylinesDF`` drops the faint lines, but the merge needs them to weight a doublet and to find close
        neighbours, so the full table is loaded here. ``self.skylinesDF`` itself is left as it is. The merge uses the
        blend widths of the instrument (``skyline_blend_widths``).
        """
        from soxspipe.commonutils.toolkit import (
            SKYLINE_MIN_LINE_FLUX,
            get_skylines_dataframe,
            merge_blended_skylines,
            skyline_blend_widths,
        )

        if self._mergedSkylinesDF is None:
            fullDF = get_skylines_dataframe(self.log, self.settings, self.arm, minBrightnessVIS=SKYLINE_MIN_LINE_FLUX)
            mergeNm, isolationNm = skyline_blend_widths(self.inst, self.arm)
            self._mergedSkylinesDF = merge_blended_skylines(fullDF, mergeNm=mergeNm, isolationNm=isolationNm)
        return self._mergedSkylinesDF

    def _measure_peak_centres(self, shiftArray, skyVals, peaks):
        """Return one sub-sample centre per sky line holding the detected peaks (see ``skyline_centres``)."""
        from soxspipe.commonutils.skyline_centres import measure_line_centres

        return measure_line_centres(shiftArray, skyVals, peaks)

    def _match_peaks_to_skylines(self, peakPositions, calibrationSkylines, tolerance=15):
        """*match observed sky-line centres to catalogue sky lines within a tolerance, one to one*

        A catalogue line and a peak are paired only when each is the other's nearest and they lie within the tolerance
        (``nir_sky_refit.match_peaks_to_catalogue``), so one catalogue line never counts as several lines (DY-2731).

        **Key Arguments:**

        - ``peakPositions`` -- the observed sky-line centres, in the same unit as the catalogue (nm in sky tuning)
        - ``calibrationSkylines`` -- the catalogue sky lines
        - ``tolerance`` -- the largest separation of a pair. Default *15*

        **Return:**

        - ``matchedSkylinePixels`` -- the matched catalogue lines, in catalogue order
        - ``matchedShifts`` -- the catalogue line minus its peak, for each matched line
        """
        import numpy as np

        from soxspipe.commonutils.nir_sky_refit import match_peaks_to_catalogue

        peakPositions = np.asarray(peakPositions, dtype=float)
        peakPositions = peakPositions[np.isfinite(peakPositions)]
        catalogue = np.asarray(calibrationSkylines, dtype=float)
        catalogue = catalogue[np.isfinite(catalogue)]
        peakIndex, catalogueIndex = match_peaks_to_catalogue(peakPositions, catalogue, tolerance)
        byCatalogue = np.argsort(catalogueIndex, kind="stable")
        peakIndex, catalogueIndex = peakIndex[byCatalogue], catalogueIndex[byCatalogue]
        matchedSkylinePixels = catalogue[catalogueIndex].tolist()
        matchedShifts = (catalogue[catalogueIndex] - peakPositions[peakIndex]).tolist()
        return matchedSkylinePixels, matchedShifts

    def _compute_clipped_shift(self, matchedSkylinePixels, matchedShifts):
        """Sigma-clip matched shift distribution and return outlier arrays, median shift and the kept shifts."""
        import numpy as np
        from astropy.stats import sigma_clip

        if len(matchedShifts) == 0:
            return np.array([]), np.array([]), 0.0, np.array([])

        maskedShifts = sigma_clip(
            matchedShifts, sigma_lower=2.5, sigma_upper=2.5, maxiters=5, cenfunc="mean", stdfunc="std"
        )
        clippedWave = np.asarray(matchedSkylinePixels)[np.asarray(maskedShifts.mask)]
        clippedShifts = np.asarray(maskedShifts.data)[np.asarray(maskedShifts.mask)]
        goodShifts = np.asarray(maskedShifts.data)[~np.asarray(maskedShifts.mask)]

        medianShift = float(np.median(goodShifts)) if len(goodShifts) > 0 else 0.0
        if np.isnan(medianShift):
            medianShift = 0.0

        return clippedWave, clippedShifts, medianShift, goodShifts

    def _record_order_shift_qc(self, order, shiftNm, shiftPx=None):
        """Append the ``SKY SHIFT O<n>`` QC (nm) and, when the signed dispersion is known, ``SKY SHIFT O<n> PX``."""
        from soxspipe.commonutils.toolkit import append_qc, utcnow_string

        reductionDate = utcnow_string()
        rows = [(f"SKY SHIFT O{int(order)}", round(shiftNm, 3), "nm", "Wavelength shift applied to the order")]
        if shiftPx is not None:
            rows.append(
                (
                    f"SKY SHIFT O{int(order)} PX",
                    round(shiftPx, 3),
                    "px",
                    "Same shift as detector motion along dispersion",
                )
            )
        for name, value, unit, comment in rows:
            self.qc = append_qc(
                self.qc,
                recipeName=self.recipeName,
                qcName=name,
                qcValue=value,
                qcComment=comment,
                obsDateUtc=self.dateObs,
                reductionDateUtc=reductionDate,
                qcUnit=unit,
                toHeader=True,
                qcOrder=int(order),
            )

    def _record_order_source_qc(self, order: "int | np.integer", source: shift_source) -> None:
        """Append the ``SKY SHIFT O<n> SRC`` QC: ``measured``, ``model`` or ``none``, with the reason as the comment."""
        from soxspipe.commonutils.toolkit import append_qc, utcnow_string

        self.qc = append_qc(
            self.qc,
            recipeName=self.recipeName,
            qcName=f"SKY SHIFT O{int(order)} SRC",
            qcValue=source.value,
            qcComment=source.comment,
            obsDateUtc=self.dateObs,
            reductionDateUtc=utcnow_string(),
            qcUnit=None,
            toHeader=True,
            qcOrder=int(order),
        )

    def _record_order_error_qc(self, order: "int | np.integer", error: shift_error) -> None:
        """Append the ``SKY SHIFT O<n> ERR`` QC (nm): the uncertainty of the order's applied sky shift (DY-2359).

        The QC table may already hold the error of the same order from an earlier extraction of the recipe (a nod
        position or cycle, an offset cycle). The larger of the two is kept, in one row, so a stack reports the largest
        error over its frames and cycles.
        """
        from soxspipe.commonutils.toolkit import append_qc, utcnow_string

        name = sky_shift_error_qc_name(order)
        valueNm = round(error.valueNm, SHIFT_ERROR_DECIMALS)
        if {"qc_name", "qc_value"} <= set(self.qc.columns):
            earlier = self.qc.loc[self.qc["qc_name"] == name, "qc_value"]
            valueNm = max([valueNm, *(float(value) for value in earlier)])
            self.qc = self.qc.loc[self.qc["qc_name"] != name]
        self.qc = append_qc(
            self.qc,
            recipeName=self.recipeName,
            qcName=name,
            qcValue=valueNm,
            qcComment=error.comment,
            obsDateUtc=self.dateObs,
            reductionDateUtc=utcnow_string(),
            qcUnit="nm",
            toHeader=True,
            qcOrder=int(order),
        )

    def _order_errors(
        self,
        arm: str,
        uniqueOrders: Sequence[Any],
        sources: Mapping[Any, shift_source],
        orderStats: Mapping[Any, dict[str, Any]],
        dispersions: Mapping[Any, float],
    ) -> dict[Any, shift_error]:
        """*the uncertainty of the sky shift of each order, from where its shift came from (DY-2359, DY-2307)*

        Only the SOXS VIS and NIR arms have these formulas. The NIR global fit does not come here (see
        ``_record_global_fit_errors``), but its per-order fallback does, and has no ``SKY FIT RMS PX``, so every NIR
        order has the ``untuned`` value. An order whose uncertainty cannot be found, because the arm has no ``untuned``
        value, gets no error and one warning names it.

        **Key Arguments:**

        - ``arm`` -- the arm of the instrument
        - ``uniqueOrders`` -- the orders that got a shift
        - ``sources`` -- ``{order: shift_source}``, the classification returned with the shifts
        - ``orderStats`` -- per measured order, its sky-line statistics; the VIS r order also holds its ``shiftError``
        - ``dispersions`` -- ``{order: signed dispersion (nm/px)}``

        **Return:**

        - ``errors`` -- ``{order: shift_error}``, empty for an arm with no error formulas
        """
        if not self._has_sky_shift_error_formulas(arm):
            return {}
        if self._is_soxs_vis(arm):
            found = {o: self._vis_order_error(o, sources[o], orderStats.get(o), dispersions) for o in uniqueOrders}
        else:
            found = dict.fromkeys(uniqueOrders, self._untuned_error(UNTUNED_KEY))
        return self._keep_found_errors(found, uniqueOrders)

    def _keep_found_errors(
        self, found: Mapping[Any, shift_error | None], orders: Sequence[Any]
    ) -> dict[Any, shift_error]:
        """Return the errors that were found, and warn once of the ``orders`` that have none (no ``untuned`` value)."""
        errors = {o: error for o, error in found.items() if error is not None}
        missing = [o for o in orders if o not in errors]
        if missing:
            self._warn_of_missing_untuned_value(UNTUNED_KEY, f"orders {', '.join(str(int(o)) for o in missing)}")
        return errors

    def _warn_of_missing_untuned_value(self, kind: str, affected: str) -> None:
        """Warn that the arm has no ``kind`` value in ``sky-shift-uncertainty-nm``, so ``affected`` get no error QC."""
        self.log.warning(
            f"The detector parameters have no `{kind}` value in `{UNCERTAINTY_KEY}`, "
            f"so these have no SKY SHIFT O<n> ERR QC: {affected}"
        )

    def _vis_order_error(
        self,
        order: Any,
        source: shift_source,
        stats: dict[str, Any] | None,
        dispersions: Mapping[Any, float],
    ) -> shift_error | None:
        """*the uncertainty of one VIS order's sky shift: its standard error, the model's rms or the untuned value*

        - ``measured``: the standard error of the median of the kept sky-line offsets
        - ``model``: the r order's own error (``_tune_vis_r_order``), or for u and g the leave-one-night-out rms of
          the transfer model times the dispersion
        - ``none``: the per-arm untuned value, as the shift is a placeholder; *None* if the arm has no such value

        **Key Arguments:**

        - ``order`` -- the order
        - ``source`` -- the ``shift_source`` of the order's applied shift
        - ``stats`` -- the order's sky-line statistics, or *None* if it was not measured
        - ``dispersions`` -- ``{order: signed dispersion (nm/px)}``

        **Return:**

        - ``error`` -- the order's ``shift_error``, or *None* when the arm has no ``untuned`` value for it

        **Raises:**

        - ``ValueError`` -- if a u or g order has a modelled shift but the arm has no ``ug-wavelength-transfer`` block.
          That cannot happen in a reduction, so unlike an absent ``untuned`` value it is not tolerated
        """
        from soxspipe.commonutils.ug_wavelength_transfer import load_ug_rms_px

        if source.value == SHIFT_SOURCE_MEASURED:
            return shift_error(median_standard_error_nm(stats["scatterNm"], stats["nLines"]), ERROR_MEASURED_COMMENT)
        if source.value == SHIFT_SOURCE_MODEL and stats is not None:
            return stats["shiftError"]
        if source.value == SHIFT_SOURCE_MODEL:
            rmsPx = load_ug_rms_px(self.detectorParams)
            if rmsPx is None:
                raise ValueError(f"order {order} has a modelled shift, but the arm has no ug-wavelength-transfer block")
            return shift_error(rmsPx[order] * abs(dispersions[order]), ERROR_UG_MODEL_COMMENT)
        return self._untuned_error(UNTUNED_KEY)

    def _untuned_error(self, kind: str) -> shift_error | None:
        """Return the arm's fixed uncertainty of an untuned order as a ``shift_error``, or *None* if it has none."""
        valueNm = uncertainty_of_untuned_order_nm(self.detectorParams, kind)
        return None if valueNm is None else shift_error(valueNm, UNTUNED_ERROR_COMMENTS[kind])

    def _record_global_fit_errors(self, orders: Sequence[int], result: "sky_refit_result") -> None:
        """*write the ``SKY SHIFT O<n> ERR`` QC of every order of a NIR global fit (DY-2360, DY-2307)*

        The formula is ``nir_shift_error_for``: the standard error of the offset of an ``own-offset`` order, and for
        every other order with a correction the rms of the fit that set its shift times the dispersion (``global``,
        and ``own-seed``, whose own measured shift is not given a standard error of its median). A velocity order
        (DY-2477) takes the scatter about the velocity alone (``velocity_fit_rms_px``), or ``SKY FIT RMS PX`` when that
        is not available. A velocity order with its own offset (``own-tilt-min-order``, DY-2502) adds the standard error
        of that offset in quadrature (``velocity rms + offset SE``); with no velocity rms it keeps ``SKY FIT RMS PX``
        alone. The other orders, and every order after a velocity-only fallback, take ``SKY FIT RMS PX``. An order with
        no correction has the ``untuned`` value.

        **Key Arguments:**

        - ``orders`` -- the orders, in the order the QCs are recorded
        - ``result`` -- the ``sky_refit_result`` of a fit that did not fall back
        """
        from soxspipe.commonutils.nir_sky_velocity import velocity_fit_rms_px

        velocityRmsPx = velocity_fit_rms_px(result)
        corrections = {o: result.corrections.get(int(o)) for o in orders}
        usesVelocityRms = {
            o: c is not None and c.velocity is not None and velocityRmsPx is not None for o, c in corrections.items()
        }
        found = {
            o: self._nir_correction_error(
                corrections[o], velocityRmsPx if usesVelocityRms[o] else result.rmsPx, usesVelocityRms[o]
            )
            for o in orders
        }
        for o, error in self._keep_found_errors(found, orders).items():
            self._record_order_error_qc(o, error)

    def _nir_correction_error(
        self, correction: "order_sky_correction | None", fitRmsPx: float, isVelocityRms: bool = False
    ) -> shift_error | None:
        """*the ``shift_error`` of one NIR order, from its correction and the rms of the fit that gave it*

        An ``own-offset`` order with no offset error, which the fit never gives, takes the fit rms like a ``global``
        order, and the log says so at debug level.

        **Key Arguments:**

        - ``correction`` -- the order's ``order_sky_correction``, or *None* if no shift was applied
        - ``fitRmsPx`` -- the rms (px) of the fit that set the correction: the velocity fit's for a velocity order, else
          ``SKY FIT RMS PX``
        - ``isVelocityRms`` -- whether ``fitRmsPx`` is the velocity fit's own scatter. Default *False*

        **Return:**

        - ``error`` -- the order's ``shift_error``, or *None* if it needs the ``untuned`` value and the arm has none
        """
        untunedNm = uncertainty_of_untuned_order_nm(self.detectorParams, UNTUNED_KEY)
        if correction is None:
            error = nir_shift_error_for(None, None, None, fitRmsPx, untunedNm)
        else:
            if correction.source == SOURCE_OWN_OFFSET and correction.offsetErrorPx is None:
                self.log.debug(f"order {correction.order}: own offset has no standard error, so the fit rms is used")
            error = nir_shift_error_for(
                correction.source,
                correction.offsetErrorPx,
                correction.geometry.dispersionNmPerPx,
                fitRmsPx,
                untunedNm,
                isVelocityRms,
            )
        return None if error is None else shift_error(error.valueNm, NIR_ERROR_COMMENTS[error.basis])

    def _record_untuned_error_qcs(
        self,
        extractedOrdersDF: "pd.DataFrame",
        arm: str,
        kind: str,
        modelErrors: Mapping[int, shift_error] | None = None,
    ) -> None:
        """*write the per-arm untuned uncertainty as the ``SKY SHIFT O<n> ERR`` QC of every order, for a SOXS VIS or NIR
        frame whose tuning was skipped (DY-2359, DY-2360)*

        The NIR arm has no ``attached-arc`` value, as none was measured (DY-2378), so a NIR frame with an attached arc
        takes the ``untuned`` value, and one info line says so (Dave, 2026-11-29). A VIS arm with no value for ``kind``
        has no error QCs and one warning.

        **Key Arguments:**

        - ``extractedOrdersDF`` -- a data-frame containing the extracted orders
        - ``arm`` -- the arm of the instrument
        - ``kind`` -- ``UNTUNED_KEY`` for tuning switched off, ``ATTACHED_ARC_KEY`` for an attached arc
        - ``modelErrors`` -- ``{order: shift_error}`` of the orders whose shift came from the flexure model, which take
          that error instead. Default *None*
        """
        import numpy as np

        if not self._has_sky_shift_error_formulas(arm):
            return
        orders = np.sort(extractedOrdersDF["order"].unique())
        error = self._untuned_error(kind)
        effectiveKind = kind
        if error is None and kind == ATTACHED_ARC_KEY and self._is_soxs_nir(arm):
            self.log.info(
                f"The NIR detector parameters have no `{kind}` value in `{UNCERTAINTY_KEY}`, "
                f"so the `{UNTUNED_KEY}` value is the SKY SHIFT O<n> ERR of every order"
            )
            effectiveKind = UNTUNED_KEY
            error = self._untuned_error(effectiveKind)
        errors = {int(o): (modelErrors or {}).get(int(o), error) for o in orders}
        missing = [o for o, found in errors.items() if found is None]
        if missing:
            affected = "every order" if len(missing) == len(errors) else f"orders {', '.join(map(str, missing))}"
            self._warn_of_missing_untuned_value(effectiveKind, affected)
        for o, found in errors.items():
            if found is not None:
                self._record_order_error_qc(o, found)

    def _record_line_snr_qc(self, order, lineSnr):
        """Append the ``SKY LINE SNR O<n>`` QC: the order's combined sky-line signal-to-noise (DY-1663)."""
        from soxspipe.commonutils.toolkit import append_qc, utcnow_string

        self.qc = append_qc(
            self.qc,
            recipeName=self.recipeName,
            qcName=f"SKY LINE SNR O{int(order)}",
            qcValue=round(lineSnr, 1),
            qcComment="Combined sky-line signal-to-noise",
            obsDateUtc=self.dateObs,
            reductionDateUtc=utcnow_string(),
            qcUnit=None,
            toHeader=True,
            qcOrder=int(order),
        )

    def _finalise_order_shifts(self, arm, uniqueOrders, shiftsNm, orderStats, dispersions):
        """*add the modelled shifts to the measured per-order shifts and record the sky-shift QCs*

        An order the sky lines could not shift takes the rotator-flexure shift first (DY-2486), then VIS u and g take
        the transfer model's. Its guards read the sky-line statistics of r and i, so they refuse an r or i shift that
        only the flexure model gave.

        **Key Arguments:**

        - ``arm`` -- the arm of the instrument
        - ``uniqueOrders`` -- the orders, in the order the shifts are returned
        - ``shiftsNm`` -- ``{order: measured wavelength shift (nm)}``
        - ``orderStats`` -- per measured order, the sky lines kept and their shift scatter (nm) in the last iteration
        - ``dispersions`` -- ``{order: signed dispersion (nm/px)}``, from ``_signed_order_dispersions``

        **Return:**

        - ``orderShifts`` -- a list of per-order wavelength shifts (nm), with the modelled orders' shifts in place
        - ``sources`` -- ``{order: shift_source}``, where each of those shifts came from (DY-2461)
        """
        from soxspipe.commonutils.rotator_flexure import FLEXURE_SHIFT_COMMENT
        from soxspipe.commonutils.ug_wavelength_transfer import nm_shift_to_detector_px

        sources = {o: orderStats.get(o, {}).get("shiftSource", NO_SKY_LINE_SHIFT_SOURCE) for o in uniqueOrders}
        refused = [o for o in uniqueOrders if sources[o].value == SHIFT_SOURCE_NONE]
        modelled = self._predicted_flexure_shifts(arm, refused, dispersions)
        for o in modelled:
            self.log.info(f"order {int(o)}: {sources[o].comment}; shifted by the rotator-flexure model")
        shiftsNm = {**shiftsNm, **{o: shift.shiftNm for o, shift in modelled.items()}}
        sources.update(dict.fromkeys(modelled, shift_source(SHIFT_SOURCE_MODEL, FLEXURE_SHIFT_COMMENT)))
        if arm.upper() == "VIS":
            shiftsNm, ugSources = self._apply_ug_transfer(shiftsNm, orderStats, dispersions)
            sources.update(ugSources)
        skyOrders = [o for o in uniqueOrders if o not in modelled]
        errors = {
            **self._order_errors(arm, skyOrders, sources, orderStats, dispersions),
            **self._flexure_errors(modelled),
        }
        for o in uniqueOrders:
            shiftPx = nm_shift_to_detector_px(shiftsNm[o], dispersions[o]) if o in dispersions else None
            self._record_order_shift_qc(o, shiftsNm[o], shiftPx)
            self._record_order_source_qc(o, sources[o])
            if o in errors:
                self._record_order_error_qc(o, errors[o])
            lineSnr = orderStats.get(o, {}).get("lineSnr")
            if lineSnr is not None:
                self._record_line_snr_qc(o, lineSnr)
        measured = self._measured_flexure_samples(arm, uniqueOrders, shiftsNm, sources, orderStats, dispersions)
        self._record_flexure_qcs(arm, measured)
        return [shiftsNm[o] for o in uniqueOrders], sources

    def _apply_ug_transfer(self, shiftsNm, orderStats, dispersions):
        """*predict the VIS u and g shifts from the r/i sky shifts and the rotator angles (DY-1608)*

        u and g have no usable sky lines. When the r and i shifts pass the guards and the science rotator angle is
        usable, their shifts come from the ``ug-wavelength-transfer`` model; otherwise they are left unshifted and
        the reason is logged. Arms without the model's coefficients are returned unchanged and get no QC.

        **Key Arguments:**

        - ``shiftsNm`` -- ``{order: measured wavelength shift (nm)}``
        - ``orderStats`` -- per measured order, ``{"nLines": int, "scatterNm": float, "lineSnr": float}``; an r order
          whose shift came from i also carries ``"transferred": True`` and passes its guards
        - ``dispersions`` -- ``{order: signed dispersion (nm/px)}``

        **Return:**

        - ``shiftsNm`` -- a new dictionary with the u/g shifts replaced when the model applies
        - ``sources`` -- ``{order: shift_source}`` of the u and g orders in ``shiftsNm``: ``model`` when the shift was
          predicted, ``none`` when it was left unshifted (DY-2461)
        """
        from soxspipe.commonutils import ug_wavelength_transfer as ug_transfer

        predicted = [o for o in ug_transfer.PREDICTED_ORDERS if o in shiftsNm]
        coeffs = ug_transfer.load_ug_transfer_coefficients(self.detectorParams)
        if coeffs is None:
            return shiftsNm, dict.fromkeys(predicted, shift_source(SHIFT_SOURCE_NONE, UG_NO_MODEL_COMMENT))

        statsPx = {
            o: {
                "nLines": orderStats[o]["nLines"],
                "lineSnr": orderStats[o].get("lineSnr"),
                "shiftPx": ug_transfer.nm_shift_to_detector_px(shiftsNm[o], dispersions[o]),
                "transferred": orderStats[o].get("transferred", False),
            }
            for o in ug_transfer.MEASURED_ORDERS
            if o in orderStats and o in dispersions
        }
        scienceAngle = ug_transfer.usable_rotator_angle(self.skySubtractedFrame.header, self.kw)
        reason = ug_transfer.ug_skip_reason(statsPx, scienceAngle)
        if reason is None:
            missing = [o for o in ug_transfer.PREDICTED_ORDERS if o in shiftsNm and o not in dispersions]
            if missing:
                reason = f"order {missing[0]}: no dispersion"
        if reason is not None:
            self.log.info(f"u/g orders left unshifted: {reason}")
            self._record_ug_source_qc("none", reason)
            return shiftsNm, dict.fromkeys(predicted, shift_source(SHIFT_SOURCE_NONE, UG_SKIPPED_COMMENT))

        calibrationAngle = ug_transfer.calibration_rotator_angle(self._dispersion_map_header() or {}, self.kw)
        predictedPx = ug_transfer.predict_ug_detector_shifts(
            statsPx[ug_transfer.VIS_R_ORDER]["shiftPx"],
            statsPx[ug_transfer.VIS_I_ORDER]["shiftPx"],
            scienceAngle,
            calibrationAngle,
            coeffs,
        )
        updated = dict(shiftsNm)
        for o in ug_transfer.PREDICTED_ORDERS:
            if o in updated:
                updated[o] = ug_transfer.detector_px_to_nm_shift(predictedPx[o], dispersions[o])
        self._record_ug_source_qc("model", "predicted from r/i shifts and ABSROT")
        return updated, dict.fromkeys(predicted, shift_source(SHIFT_SOURCE_MODEL, UG_MODEL_COMMENT))

    def _record_ug_source_qc(self, source, comment):
        """Append the ``UG SHIFT SOURCE`` QC: ``model`` or ``none``, with the reason as the comment."""
        self._record_shift_source_qc("UG SHIFT SOURCE", source, comment)

    def _record_shift_source_qc(self, qcName, source, comment):
        """Append a text QC naming where a VIS shift came from, with the reason as the comment."""
        from soxspipe.commonutils.toolkit import append_qc, utcnow_string

        self.qc = append_qc(
            self.qc,
            recipeName=self.recipeName,
            qcName=qcName,
            qcValue=source,
            qcComment=comment,
            obsDateUtc=self.dateObs,
            reductionDateUtc=utcnow_string(),
            qcUnit=None,
            toHeader=True,
        )

    def _signed_order_dispersions(self, extractedOrdersDF, orders):
        """*the signed dispersion d(wavelength)/d(pixel) of each order along the dispersion axis (nm/px)*

        The dispersion direction is ``axisB`` in dispersion-map pixel coordinates, the opposite of the raw-frame
        ``dispersion-axis`` detector parameter (NIR: ``y`` there, ``x`` in the map).

        ``pixelScaleNm`` is an absolute value, so the sign comes from the dispersion map: two wavelengths per order
        (the 25th and 75th percentiles of the order's wavelengths) are mapped to detector pixels on the slit centre.
        An order whose sample points fall off the detector, or map to one pixel, has no entry.

        **Key Arguments:**

        - ``extractedOrdersDF`` -- the extracted orders, with ``order`` and ``wavelengthMean`` columns
        - ``orders`` -- the orders to sample

        **Return:**

        - ``dispersions`` -- ``{order: signed dispersion (nm/px)}``
        """
        import numpy as np
        import pandas as pd

        from soxspipe.commonutils import dispersion_map_to_pixel_arrays

        rows = []
        for o in orders:
            wavelengths = extractedOrdersDF.loc[extractedOrdersDF["order"] == o, "wavelengthMean"]
            if wavelengths.empty:
                continue
            for w in wavelengths.quantile([0.25, 0.75]):
                rows.append({"order": o, "wavelength": float(w), "slit_position": 0.0})
        if not rows:
            return {}

        pixels = dispersion_map_to_pixel_arrays(
            log=self.log, dispersionMapPath=self.dispersionMap, orderPixelTable=pd.DataFrame(rows)
        )
        dispersions = {}
        for o, group in pixels.groupby("order"):
            if len(group) != 2:
                continue
            group = group.sort_values("wavelength")
            deltaPixel = float(group[f"fit_{self.axisB}"].iloc[1]) - float(group[f"fit_{self.axisB}"].iloc[0])
            deltaWavelength = float(group["wavelength"].iloc[1]) - float(group["wavelength"].iloc[0])
            if deltaPixel != 0 and deltaWavelength != 0 and np.isfinite(deltaWavelength / deltaPixel):
                dispersions[o] = deltaWavelength / deltaPixel
        return dispersions

    def _dispersion_map_header(self):
        """*the dispersion map's primary header (a copy of the multi-pinhole frame header), or None if unreadable*"""
        from astropy.io import fits

        if not self.dispersionMap:
            self.log.debug("there is no dispersion map to read the multi-pinhole header from")
            return None
        try:
            return fits.getheader(self.dispersionMap, 0)
        except (OSError, KeyError, ValueError, TypeError) as e:
            self.log.debug(f"could not read the multi-pinhole header from the dispersion map ({type(e).__name__}: {e})")
            return None

    @closes_its_figures
    def _plot_nir_sky_fit(self, result):
        """Two-panel debug plot of the NIR global sky-line fit: each line's offset (px) against wavelength, coloured
        by order, before and after the model, with the lines the fit clipped marked by crosses."""
        import matplotlib
        import matplotlib.pyplot as plt

        matplotlib.use("MacOSX")
        fig, (before, after) = plt.subplots(2, 1, figsize=(12, 8), dpi=180, sharex=True)
        lines = result.lines
        panels = (
            (before, lines["residualPx"], "before the fit"),
            (after, lines["residualPx"] - lines["modelPx"], "after the fit"),
        )
        for ax, offsets, label in panels:
            points = ax.scatter(lines["observedNm"], offsets, c=lines["order"], cmap="viridis", s=14)
            clipped = lines["clipped"].to_numpy()
            ax.scatter(lines.loc[clipped, "observedNm"], offsets[clipped], c="red", marker="x", s=30)
            ax.axhline(0, color="k", linestyle="--", linewidth=0.7)
            ax.set_ylabel(f"offset {label} (px)")
        fig.colorbar(points, ax=[before, after], label="order")
        after.set_xlabel("wavelength (nm)")
        fig.suptitle(f"NIR global sky-line fit: {result.nLines} lines kept, rms {result.rmsPx:0.3f} px")
        plt.show()
        plt.close(fig)

    @closes_its_figures
    def _plot_skyline_shift_diagnostic(
        self,
        shiftArray,
        skyValsOriginal,
        skyVals,
        peaks,
        objectVals,
        localSkylines,
        calibrationSkylines,
        matchedSkylinePixels,
        matchedShifts,
        clippedWave,
        clippedShifts,
        medianShift,
        order,
        wmin,
        wmax,
        pixelScaleMedian,
        shiftLabel,
        iteration,
        shiftUnits,
    ):
        """Three-panel diagnostic plot: sky spectrum with skyline markers, shift scatter, object spectrum."""
        import matplotlib
        import matplotlib.pyplot as plt

        from soxspipe.commonutils.toolkit import order_label

        matplotlib.use("MacOSX")
        fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(12, 9), dpi=180, gridspec_kw={"height_ratios": [2, 1, 2]})
        smoothColor = "tab:orange" if iteration == 0 else "tab:green"

        # SKY SPECTRUM WITH DETECTED PEAKS AND CATALOGUE SKYLINE POSITIONS
        # ax1.plot(shiftArray, skyValsOriginal, color="black", alpha=0.7, linewidth=0.7, label="skyFlux - original")
        ax1.plot(shiftArray, skyVals, color=smoothColor, linewidth=0.7, label="skyFlux - smoothed")
        for ww in localSkylines:
            ax1.axvline(ww, color="grey", alpha=0.25, linewidth=0.5)
        if len(localSkylines):
            ax1.plot([], [], color="grey", alpha=0.7, linewidth=0.8, label="skyline")
        for ww in calibrationSkylines:
            ax1.axvline(ww, color="blue", alpha=0.5, linewidth=0.6)
        if len(calibrationSkylines):
            ax1.plot([], [], color="blue", alpha=0.7, linewidth=0.8, label="calibration skyline")
        ax1.plot(shiftArray[peaks], skyVals[peaks], "x", color="red", label="skyFlux peaks")
        ax1.set_ylabel("sky flux ($e^{-}$)")
        ax1.legend(loc="best", fontsize=8)

        # MATCHED PEAK SHIFTS WITH SIGMA-CLIPPED OUTLIERS AND MEDIAN INDICATOR
        ax2.axhline(0, color="k", linestyle="--", linewidth=0.7)
        if matchedShifts:
            ax2.scatter(matchedSkylinePixels, matchedShifts, c="tab:green", s=30)
            ax2.scatter(clippedWave, clippedShifts, c="tab:red", s=30, marker="x")
            ax2.axhline(
                medianShift,
                color="tab:orange",
                linestyle=":",
                linewidth=0.8,
                label=f"median={medianShift:.3f} {shiftUnits} (catalogue - observed)",
            )
            ax2.legend(loc="best", fontsize=8)
        ax2.set_ylabel(f"shift ({shiftUnits})")
        ax2.set_xlim(ax1.get_xlim())

        # OBJECT SPECTRUM FOR REFERENCE
        ax3.plot(shiftArray, objectVals, color="tab:purple", linewidth=0.2, label="objectFlux")
        ax3.set_xlabel(shiftLabel)
        ax3.set_ylabel("object flux ($e^{-}$)")
        ax3.legend(loc="best", fontsize=8)
        ax3.set_xlim(ax1.get_xlim())

        if order == "all":
            fig.suptitle(
                f"\nGlobal skyline matching and shifting. WL {wmin:0.2f}-{wmax:0.2f}nm. Mean pixel {pixelScaleMedian:0.2f} nm."
            )
        else:
            fig.suptitle(
                f"\nOrder {order_label(order, self.arm)} skyline matching and shifting. "
                f"WL {wmin:0.2f}-{wmax:0.2f}nm. Mean pixel {pixelScaleMedian:0.2f} nm."
            )
        plt.show()
        plt.close(fig)

    @staticmethod
    def _orders_red_to_blue(extractedOrdersDF: "pd.DataFrame") -> list[int]:
        """*list the extracted orders from the reddest to the bluest, by their median wavelength*

        Orders whose median wavelength is NaN are left out.

        **Key Arguments:**

        - ``extractedOrdersDF`` -- the extraction table, with ``order`` and ``wavelengthMean`` columns

        **Return:**

        - ``orders`` -- the order numbers as integers, reddest first. Empty if the table has no usable order

        **Raises:**

        - ``ValueError`` -- if an order id is not a whole number
        """
        medianWavelengths = extractedOrdersDF.groupby("order")["wavelengthMean"].median().dropna()
        for order in medianWavelengths.index:
            if not float(order).is_integer():
                raise ValueError(f"Expected a whole-number order id in the extraction table, found {order!r}.")
        return [int(o) for o in medianWavelengths.sort_values(ascending=False, kind="stable").index]

    @staticmethod
    def _resample_grid(minWavelength, maxWavelength, ratio):
        """*build the merged-spectrum wavelength grid: multiples of the output step lying inside [min, max]*

        **Key Arguments:**

        - ``minWavelength`` -- the shortest extracted wavelength (nm)
        - ``maxWavelength`` -- the longest extracted wavelength (nm)
        - ``ratio`` -- the reciprocal of the output step size

        **Return:**

        - ``grid`` -- the wavelength grid (nm), first bin >= ``minWavelength`` and last bin <= ``maxWavelength``
        """
        import numpy as np

        firstIndex = int(np.ceil(minWavelength * ratio))
        lastIndex = int(np.floor(maxWavelength * ratio))
        # GUARD AGAINST FLOATING-POINT ROUNDING PUSHING AN END BIN OUTSIDE THE DATA
        if firstIndex / ratio < minWavelength:
            firstIndex += 1
        if lastIndex / ratio > maxWavelength:
            lastIndex -= 1
        if lastIndex < firstIndex:
            raise ValueError("No output wavelength bin lies inside the extracted wavelength range.")
        return np.arange(firstIndex, lastIndex + 1) / ratio

    @staticmethod
    def _order_joins(
        extractedOrdersDF: "pd.DataFrame", orderPairs: "list[tuple[int, int]]"
    ) -> "tuple[dict[str, float], dict[str, float]]":
        """*the join wavelength and the overlap of each pair of neighbouring orders*

        **Key Arguments:**

        - ``extractedOrdersDF`` -- the extraction table, with ``order`` and ``wavelengthMean`` columns
        - ``orderPairs`` -- the ``(red order, blue order)`` pairs

        **Return:**

        - ``orderJoins`` -- the midpoint of the overlap (nm) of each pair, keyed ``"<red>-<blue>"``. A pair with a gap
          between its orders has the midpoint of the gap
        - ``orderGaps`` -- the overlap of each pair (nm), negative for a gap
        """
        from soxspipe.commonutils.toolkit import order_join_key

        orderJoins = {}
        orderGaps = {}
        for red, blue in orderPairs:
            redMin = extractedOrdersDF.loc[extractedOrdersDF["order"] == red]["wavelengthMean"].min()
            blueMax = extractedOrdersDF.loc[extractedOrdersDF["order"] == blue]["wavelengthMean"].max()
            orderJoins[order_join_key(red, blue)] = (blueMax + redMin) / 2.0
            orderGaps[order_join_key(red, blue)] = blueMax - redMin
        return orderJoins, orderGaps

    def _level_corrected_orders(self, extractedOrdersDF: "pd.DataFrame") -> "pd.DataFrame":
        """*the orders to merge, with each order's counts scaled by its level factor (DY-2485) and curve (DY-2717)*

        A flux standard (``measureOrderLevels``) measures the ratio of each join and chains the factors from the
        reference order of the ``order-join-levels`` settings; ``joinRatios`` keeps the ratios for the response. It
        also keeps, in ``curveSamples``, the level-corrected samples of the arm's ``curve-orders`` over their overlaps,
        from which the response measures the curves. A science extraction applies ``orderLevelFactors``, then
        multiplies the curve orders by ``orderCurves``. The not-flattened extraction is never corrected.

        **Key Arguments:**

        - ``extractedOrdersDF`` -- the extraction table

        **Return:**

        - ``orders`` -- a corrected copy of the table, or the table itself when there is nothing to apply
        """
        from soxspipe.commonutils.order_blaze_curves import apply_order_curves, collect_curve_samples, read_curve_orders
        from soxspipe.commonutils.order_join_levels import correct_order_levels, read_order_level_settings

        if self.notFlattened:
            return extractedOrdersDF
        orderSequence = self._orders_red_to_blue(extractedOrdersDF)
        levelSettings = read_order_level_settings(self.settings, self.arm) if self.measureOrderLevels else None
        corrected, self.joinRatios = correct_order_levels(
            extractedOrdersDF,
            orderSequence,
            levelSettings,
            self.orderLevelFactors,
            self.log,
            arm=self.arm,
        )
        if self.measureOrderLevels:
            # THE SAMPLES ARE TAKEN BEFORE ANY CURVE IS APPLIED, SO A STANDARD THAT ALSO HAS A RESPONSE MEASURES AFRESH
            self.curveSamples = collect_curve_samples(
                corrected, orderSequence, read_curve_orders(self.settings, self.arm)
            )
        if self.orderCurves:
            corrected = apply_order_curves(corrected, self.orderCurves)
        return corrected

    def _uses_log_wavelength_grid(self) -> bool:
        """*whether the merge puts the spectrum on the fixed log-wavelength grid, which every SOXS arm does*

        **Return:**

        - ``usesGrid`` -- *True* for a SOXS extraction, *False* for any other instrument
        """
        return self.inst == SOXS_INSTRUMENT

    def _merge_on_log_grid(self, extractedOrdersDF: "pd.DataFrame") -> "tuple[pd.DataFrame, dict[str, float]]":
        """*merge the extracted orders onto the fixed log-wavelength grid of a SOXS arm (DY-2348)*

        The step of the grid is ``log-wavelength-step-kms`` of the arm per unbinned pixel, times the binning along the
        dispersion axis of the frame. Each order is cut at its join with the next order, the join snapped to a bin
        edge, and bins that an order covers only in part are dropped. A bin that no pixel overlaps, such as a bin in
        the gap between two orders, has flux 0, error 0 and SNR NaN: nothing is interpolated across it. The
        ``noDataBins`` attribute keeps the mask of these bins for the QUAL column (``QUAL_NO_DATA``, DY-2352); the
        merged spectrum has no column for it. The extracted-orders table is not changed.

        **Key Arguments:**

        - ``extractedOrdersDF`` -- a data-frame containing the extracted orders

        **Return:**

        - ``merged_orders`` -- the merged spectrum, with the quantity columns ``WAVE``, ``FLUX_COUNTS``,
          ``ERR_COUNTS`` (the square root of the variance, in electrons), ``SKY_COUNTS`` (if carried), ``SNR`` and, for
          the not-flattened spectrum, ``FLUX_DENSITY_COUNTS``, and last the robust boxcar ``FLUX_BOXCAR_COUNTS``
        - ``orderJoins`` -- the wavelength (nm) of each join after it was snapped to a bin edge, keyed
          ``"<red order>-<blue order>"``
        """
        import astropy.units as u
        import numpy as np
        import pandas as pd

        from soxspipe.commonutils.log_grid_merge import (
            BOXCAR_KEY,
            DENSITY_KEY,
            FLUX_KEY,
            SKY_KEY,
            merge_orders_on_log_grid,
        )
        from soxspipe.commonutils.log_wavelength_grid import grid_step_kms
        from soxspipe.commonutils.response_basis import dispersion_binning
        from soxspipe.commonutils.toolkit import order_join_key

        binning = dispersion_binning(self.skySubtractedFrame.header, self.arm, self.kw)
        stepKms = grid_step_kms(self.detectorParams, binning)

        orderSequence = self._orders_red_to_blue(extractedOrdersDF)
        if not orderSequence:
            raise ValueError("The 'wavelengthMean' column is empty or contains invalid values.")
        orderPairs = list(zip(orderSequence[:-1], orderSequence[1:], strict=True))
        unsnappedJoins, _ = self._order_joins(extractedOrdersDF, orderPairs)

        # DROP PIXELS WHOSE VARIANCE IS FAR ABOVE THEIR NEIGHBOURS' BEFORE RESAMPLING. THE ORDERS TABLE IS LEFT AS IT IS
        sortedOrdersDF = extractedOrdersDF.sort_values(["wavelengthMean"], ascending=[True], kind="stable")
        keepMask = self._variance_keep_mask(sortedOrdersDF["varianceSpectrum"].values)
        orders = self._log_grid_order_pixels(sortedOrdersDF, keepMask, orderSequence)

        merged = merge_orders_on_log_grid(
            orders,
            [unsnappedJoins[order_join_key(r, b)] for r, b in orderPairs],
            stepKms,
            flagShareThreshold=read_qual_weight_threshold(self.recipeSettings),
        )
        self.noDataBins = ~merged.hasData

        mergedOrders = pd.DataFrame()
        mergedOrders["WAVE"] = merged.wavelength * u.nm
        mergedOrders["FLUX_COUNTS"] = merged.values[FLUX_KEY].astype(np.float32) * u.electron
        # THE ERROR, NOT THE VARIANCE, SO THE COLUMN IS IN ELECTRONS (DY-2350)
        mergedOrders[ERR_COUNTS_COLUMN] = np.sqrt(merged.variance.astype(np.float32)) * u.electron
        if self.carrySkyCounts:
            # THE SKY IS RESAMPLED WITH THE SAME KEPT ROWS AND WEIGHTS AS THE FLUX. A RUN WITH NO SKY MODEL STAYS NAN
            sky = merged.values[SKY_KEY].astype(np.float32)
            if np.isnan(sortedOrdersDF["skyFlux"].values).all():
                sky = np.full_like(sky, np.nan)
            mergedOrders["SKY_COUNTS"] = sky * u.electron
        with np.errstate(divide="ignore", invalid="ignore"):
            snr = mergedOrders["FLUX_COUNTS"].values / mergedOrders[ERR_COUNTS_COLUMN].values
        mergedOrders["SNR"] = np.where(merged.hasData, snr, np.nan * snr.unit)
        mergedOrders[QUAL_COLUMN] = np.where(merged.hasData, merged.flags, QUAL_NO_DATA).astype(np.int32)
        if self.notFlattened:
            mergedOrders["FLUX_DENSITY_COUNTS"] = merged.values[DENSITY_KEY].astype(np.float32) * u.electron / u.nm
        # THE ROBUST BOXCAR SUM IS RESAMPLED WITH THE SAME WEIGHTS AS THE FLUX. IT HAS NO ERROR COLUMN, AND IT COMES
        # AFTER EVERY OLDER COLUMN SO THEY KEEP THEIR PLACES (DY-1339)
        mergedOrders[FLUX_BOXCAR_COUNTS_COLUMN] = merged.values[BOXCAR_KEY].astype(np.float32) * u.electron

        snappedJoins = {order_join_key(r, b): j for (r, b), j in zip(orderPairs, merged.joinWavelengths, strict=True)}
        return mergedOrders, snappedJoins

    def _log_grid_order_pixels(
        self, sortedOrdersDF: "pd.DataFrame", keepMask: "np.ndarray", orderSequence: "list[int]"
    ) -> "list[OrderPixels]":
        """*the pixels of each order, reddest first, as the inputs of the log-grid merge*

        **Key Arguments:**

        - ``sortedOrdersDF`` -- the extraction table sorted by wavelength
        - ``keepMask`` -- *True* for each row of the table to keep (see ``_variance_keep_mask``)
        - ``orderSequence`` -- the order numbers from the reddest to the bluest

        **Return:**

        - ``orders`` -- a list of ``OrderPixels``. The sky is carried if the extractor carries sky counts, and the flux
          density (electrons per nm) if the spectrum is the not-flattened one
        """
        import numpy as np

        from soxspipe.commonutils.log_grid_merge import BOXCAR_KEY, DENSITY_KEY, FLUX_KEY, SKY_KEY, OrderPixels

        orders = []
        for order in orderSequence:
            isOrder = (sortedOrdersDF["order"] == order).values
            rows = sortedOrdersDF.loc[isOrder]
            flux = rows["extractedFluxOptimal"].to_numpy(dtype=float)
            pixelScale = rows["pixelScaleNm"].to_numpy(dtype=float)
            values = {FLUX_KEY: flux, BOXCAR_KEY: rows["extractedFluxBoxcarRobust"].to_numpy(dtype=float)}
            if self.carrySkyCounts:
                values[SKY_KEY] = rows["skyFlux"].to_numpy(dtype=float)
            if self.notFlattened:
                with np.errstate(divide="ignore", invalid="ignore"):
                    values[DENSITY_KEY] = flux / pixelScale
            orders.append(
                OrderPixels(
                    wavelength=rows["wavelengthMean"].to_numpy(dtype=float),
                    pixelScale=pixelScale,
                    keep=keepMask[isOrder],
                    values=values,
                    variance=rows["varianceSpectrum"].to_numpy(dtype=float),
                    flags=self._slice_flags(rows),
                    flagShares=self._slice_flag_shares(rows),
                )
            )
        return orders

    @staticmethod
    def _slice_flags(rows: "pd.DataFrame") -> "np.ndarray | None":
        """*the quality bits of the slices of one order*

        **Key Arguments:**

        - ``rows`` -- the slices of the order, from the extraction table

        **Return:**

        - ``flags`` -- the integer bits of each slice, or *None* when the table has no ``qual`` column
        """
        import numpy as np

        if SLICE_QUAL_COLUMN not in rows.columns:
            return None
        return rows[SLICE_QUAL_COLUMN].to_numpy(dtype=np.int64)

    @staticmethod
    def _slice_flag_shares(rows: "pd.DataFrame") -> "dict[int, np.ndarray]":
        """*the share of the extraction weight that each thresholded quality bit has in the slices of one order*

        **Key Arguments:**

        - ``rows`` -- the slices of the order, from the extraction table

        **Return:**

        - ``flagShares`` -- the share of each slice, keyed by bit. Empty for a boxcar extraction, whose table has no
          share columns: its bits then come from any masked pixel
        """
        return {
            bit: rows[column].to_numpy(dtype=float)
            for bit, column in SLICE_SHARE_COLUMNS.items()
            if column in rows.columns
        }

    def merge_extracted_orders(self, extractedOrdersDF):
        """*merge the extracted order spectra in one continuous spectrum*

        SOXS spectra go onto the fixed log-wavelength grid of the arm (see ``_merge_on_log_grid``). Every other
        instrument keeps its linear grid and ``np.interp``.

        **Key Arguments:**

        - ``extractedOrdersDF`` -- a data-frame containing the extracted orders

        **Return:**

        - ``merged_orders`` -- the merged spectrum
        - ``orderJoins`` -- the wavelength (nm) of each order join, keyed ``"<red order>-<blue order>"``
        """

        self.log.debug("starting the ``merge_extracted_orders`` method")

        # CLEAR THE NO-DATA MASK OF ANY EARLIER MERGE; ONLY THE SOXS LOG-GRID MERGE SETS IT AGAIN
        self.noDataBins = None

        # THINGS TO TRY
        # - experiment with FluxConserving, Linear and Spline resampling
        # - need to dynamically define the ends of each order (possibly from order centre traces) and don't extract beyong these points
        # - set a S/N threshold, below which the data point is ignored
        # - run some kind of median smoothing to remove obvious spikes (with higher resolution than spectrograph)

        self.log.print("\n# MERGING ORDERS INTO SINGLE SPECTRUM")

        # ASTROPY HAS RESET LOGGING LEVEL -- FIX
        import logging

        import astropy.units as u
        import numpy as np
        import pandas as pd
        from astropy.nddata import VarianceUncertainty

        from soxspipe.commonutils.specutils_calls import spectrum1d_quietly
        from soxspipe.commonutils.toolkit import order_join_key, plot_merged_spectrum_qc

        logging.getLogger().setLevel(logging.INFO + 5)

        if self._uses_log_wavelength_grid():
            return self._merge_on_log_grid(extractedOrdersDF)

        kw = self.kw
        arm = self.arm

        # PARAMETERS FROM INPUT FILE
        # THIS IS THE STEP SIZE IN NM (0.06 nm IS SIMILAR TO XSHOOTER EXTRACTION)
        if self.arm.upper() == "NIR":
            stepWavelengthOrderMerge = 0.06
        elif self.arm.upper() == "UVB" or self.arm.upper() == "VIS":
            stepWavelengthOrderMerge = 0.02

        ratio = 1 / stepWavelengthOrderMerge
        order_list = []

        # JOIN NEIGHBOURS IN WAVELENGTH, WHATEVER THE ARM NUMBERS ITS ORDERS. EACH PAIR IS (RED ORDER, BLUE ORDER)
        orderSequence = self._orders_red_to_blue(extractedOrdersDF)
        orderPairs = list(zip(orderSequence[:-1], orderSequence[1:], strict=True))

        orderJoins, orderGaps = self._order_joins(extractedOrdersDF, orderPairs)

        # A FIX FOR THE UV XSHOOTER DATA (FLATS TAKEN WITH DIFFERENT LAMPS)
        # GET UNIQUE VALUES IN COLUMN
        if self.arm.upper() == "UVB":
            orderJoins[order_join_key(20, 21)] = 363.5

        stepRatio = 20

        for red, blue in orderPairs:
            thisKey = order_join_key(red, blue)
            gap = orderGaps[thisKey]
            if gap > stepWavelengthOrderMerge * stepRatio * 2.1:
                mask = (extractedOrdersDF["order"] == red) & (
                    extractedOrdersDF["wavelengthMean"] <= orderJoins[thisKey] - stepWavelengthOrderMerge * stepRatio
                )
                extractedOrdersDF = extractedOrdersDF.loc[~mask]
                mask = (extractedOrdersDF["order"] == blue) & (
                    extractedOrdersDF["wavelengthMean"] > orderJoins[thisKey] + stepWavelengthOrderMerge * stepRatio
                )
                extractedOrdersDF = extractedOrdersDF.loc[~mask]

        if self.arm.upper() == "UVB":
            # CLIP DICHROICH REGION
            mask = extractedOrdersDF["wavelengthMean"] > 556
            extractedOrdersDF = extractedOrdersDF.loc[~mask]

        # SORT BY COLUMN NAME
        extractedOrdersDF.sort_values(["wavelengthMean"], ascending=[True], inplace=True, kind="stable")

        # DROP PIXELS WHOSE VARIANCE IS FAR ABOVE THEIR NEIGHBOURS' BEFORE RESAMPLING. THE ORDERS TABLE IS LEFT AS IT IS
        keepMask = self._variance_keep_mask(extractedOrdersDF["varianceSpectrum"].values)
        keptWavelength = extractedOrdersDF["wavelengthMean"][keepMask]

        # DEFINE THE WAVELENGTH ARRAY
        # ENSURE THE COLUMN IS NOT EMPTY AND CONTAINS VALID NUMERIC VALUES
        if keptWavelength.notna().any():
            min_wavelength = np.min(keptWavelength)
            max_wavelength = np.max(keptWavelength)

            # ENSURE THE RANGE IS VALID
            if min_wavelength < max_wavelength and stepWavelengthOrderMerge > 0:
                # DEFINE THE WAVELENGTH ARRAY, ALIGNED TO STEP MULTIPLES AND INSIDE THE EXTRACTED RANGE
                wave_resample_grid = self._resample_grid(min_wavelength, max_wavelength, ratio)
            else:
                raise ValueError("Invalid range or step size for wavelength resampling.")
        else:
            raise ValueError("The 'wavelengthMean' column is empty or contains invalid values.")

        # ADD UNITS TO THE VARIOUS COLUMNS
        extractedOrdersDF["extractedFluxOptimal"] = extractedOrdersDF["extractedFluxOptimal"].values * u.electron
        extractedOrdersDF["extractedFluxBoxcar"] = extractedOrdersDF["extractedFluxBoxcar"].values * u.electron
        extractedOrdersDF["extractedFluxBoxcarRobust"] = (
            extractedOrdersDF["extractedFluxBoxcarRobust"].values * u.electron
        )
        extractedOrdersDF["pixelScaleNm"] = extractedOrdersDF["pixelScaleNm"].values * u.nm
        extractedOrdersDF["wavelengthMean"] = extractedOrdersDF["wavelengthMean"].values * u.nm

        flux_orig = extractedOrdersDF["extractedFluxOptimal"].values
        spectrum_orig = spectrum1d_quietly(
            flux=flux_orig,
            spectral_axis=extractedOrdersDF["wavelengthMean"].values,
            uncertainty=VarianceUncertainty(extractedOrdersDF["varianceSpectrum"].values),
            bin_specification="center",
        )

        if self.carrySkyCounts:
            sky_orig = extractedOrdersDF["skyFlux"].values * u.electron
            spectrumSky_orig = spectrum1d_quietly(
                flux=sky_orig,
                spectral_axis=extractedOrdersDF["wavelengthMean"].values,
                bin_specification="center",
            )

        # Fast linear resampling — np.interp is O(N log M) vs FluxConservingResampler's
        # O(N·M), and is accurate for output grids with similar resolution to the input.
        wave_in = spectrum_orig.spectral_axis.to_value(u.nm)[keepMask]
        flux_in = spectrum_orig.flux.to_value(u.electron)[keepMask]
        var_in = spectrum_orig.uncertainty.array[keepMask]

        # Deduplicate wavelengths that may overlap at order join boundaries
        _, unique_idx = np.unique(wave_in, return_index=True)
        flux_resampled = np.interp(
            wave_resample_grid,
            wave_in[unique_idx],
            flux_in[unique_idx],
            left=0.0,
            right=0.0,
        ).astype(np.float32)
        variance_resampled = np.interp(
            wave_resample_grid,
            wave_in[unique_idx],
            var_in[unique_idx],
            left=0.0,
            right=0.0,
        ).astype(np.float32)

        # flux_resampled = median_smooth(flux_resampled, width=3)
        merged_orders = pd.DataFrame()
        merged_orders["WAVE"] = wave_resample_grid * u.nm
        merged_orders["FLUX_COUNTS"] = flux_resampled * u.electron
        merged_orders["VARIANCE"] = variance_resampled * u.electron
        if self.carrySkyCounts:
            # THE SKY IS RESAMPLED WITH THE SAME KEPT ROWS, GRID AND INTERPOLATION AS THE FLUX
            sky_in = spectrumSky_orig.flux.to_value(u.electron)[keepMask]
            sky_resampled = np.interp(
                wave_resample_grid,
                wave_in[unique_idx],
                sky_in[unique_idx],
                left=0.0,
                right=0.0,
            ).astype(np.float32)
            merged_orders["SKY_COUNTS"] = sky_resampled * u.electron
        merged_orders["SNR"] = merged_orders["FLUX_COUNTS"].values / np.sqrt(merged_orders["VARIANCE"].values)

        # merged_orders = calculate_rolling_snr(dataframe=merged_orders, flux_column="FLUX_COUNTS", window_size=300)

        # THE MASTER FLAT KEEPS THE PIXEL SCALE, SO A FLAT-FIELDED SPECTRUM HAS ALREADY BEEN DIVIDED BY IT. DIVIDING
        # AGAIN WOULD COUNT THE DISPERSION TWICE, SO ONLY THE NOT-FLATTENED SPECTRUM (USED FOR THE EFFICIENCY) GETS THE
        # FLUX DENSITY COLUMN, AND ONLY IT PAYS FOR COMPUTING ONE
        if self.notFlattened:
            keptRowIdx = np.flatnonzero(keepMask)[unique_idx]
            merged_orders["FLUX_DENSITY_COUNTS"] = (
                self._add_and_resample_flux_density(
                    extractedOrdersDF, wave_in[unique_idx], keptRowIdx, wave_resample_grid
                )
                * u.electron
                / u.nm
            )

        if False:
            self.products, filePath = plot_merged_spectrum_qc(
                merged_orders=merged_orders,
                products=self.products,
                log=self.log,
                qcDir=self.qcDir,
                filenameTemplate=self.filenameTemplate,
                noddingSequence=self.noddingSequence,
                dateObs=self.dateObs,
                arm=self.arm,
                recipeName=self.recipeName,
                orderJoins=orderJoins,
                debug=self.debug,
            )

        return merged_orders, orderJoins

    def _variance_keep_mask(self, variance: "np.ndarray") -> "np.ndarray":
        """*flag the pixels the order merge keeps: those whose variance is not far above the local median (DY-2078)*

        The merge resamples by linear interpolation, so a pixel with a huge variance would carry its full flux into the
        merged spectrum. A pixel is dropped when its variance is above the recipe setting
        ``merge-variance-clip-factor`` times the median variance of the ``MERGE_VARIANCE_WINDOW`` pixels around it. The
        number dropped is logged. A pixel with no variance value, or in a stretch with no positive median variance, is
        kept.

        **Key Arguments:**

        - ``variance`` -- the variance of each pixel, sorted by wavelength

        **Return:**

        - ``keepMask`` -- boolean array, *True* for each pixel to keep

        **Raises:**

        - ``ValueError`` -- if the setting is not a number above 1
        """
        import numpy as np
        import pandas as pd

        factor = self.recipeSettings.get(MERGE_VARIANCE_CLIP_SETTING, MERGE_VARIANCE_CLIP_DEFAULT)
        if isinstance(factor, bool) or not isinstance(factor, (int, float)) or not factor > 1:
            raise ValueError(f"The `{MERGE_VARIANCE_CLIP_SETTING}` setting must be a number above 1, not {factor!r}")

        variance = pd.Series(np.asarray(variance, dtype=float))
        localMedian = variance.rolling(MERGE_VARIANCE_WINDOW, center=True, min_periods=1).median()
        isExtreme = ((localMedian > 0) & (variance > factor * localMedian)).values

        self.log.print(
            f"Dropped {int(isExtreme.sum())} of {len(variance)} pixels with a variance above {factor:g} times "
            "the local median variance, before resampling"
        )
        return ~isExtreme

    def _add_and_resample_flux_density(self, extractedOrdersDF, uniqueWave, uniqueIdx, waveGrid):
        """*add the flux density columns to the order rows and return the optimal one resampled onto the merge grid*

        The order rows gain the ``extractedFluxDensityOptimal``, ``extractedFluxDensityBoxcar`` and
        ``extractedFluxDensityBoxcarRobust`` columns: each extracted flux divided by the pixel size in wavelength.
        The columns are added in place, as they were before DY-1719, so the not-flattened ``_EXTRACTED_ORDERS``
        table keeps them unchanged when the merge works on the caller's frame.

        **Key Arguments:**

        - ``extractedOrdersDF`` -- the extracted orders, with flux and pixel-scale quantity columns
        - ``uniqueWave`` -- the distinct order wavelengths (nm) as plain values
        - ``uniqueIdx`` -- the row index of each of those wavelengths
        - ``waveGrid`` -- the merge grid (nm)

        **Return:**

        - ``fluxDensity`` -- the resampled flux density, as float32 values
        """
        import astropy.units as u
        import numpy as np

        pixelScale = extractedOrdersDF["pixelScaleNm"].values
        for method in ("Optimal", "Boxcar", "BoxcarRobust"):
            extractedOrdersDF[f"extractedFluxDensity{method}"] = (
                extractedOrdersDF[f"extractedFlux{method}"].values / pixelScale
            )
        fluxDensityIn = extractedOrdersDF["extractedFluxDensityOptimal"].values.to_value(u.electron / u.nm)
        return np.interp(waveGrid, uniqueWave, fluxDensityIn[uniqueIdx], left=0.0, right=0.0).astype(np.float32)

    def _pinhole_offset_labels(self):
        """*the legend labels for the science frame's obs-time and rotator-angle offsets from the multi-pinhole frame*

        The multi-pinhole header is read from the primary header of the dispersion map, which is a copy of the
        multi-pinhole frame header. If the map cannot be read there are no labels and the plot is still made.

        **Return:**

        - ``labels`` -- list of legend labels, or *None* if the dispersion map header cannot be read
        """
        from soxspipe.commonutils.slit_drift_qc import pinhole_offset_labels

        pinholeHeader = self._dispersion_map_header()
        if pinholeHeader is None:
            return None
        return pinhole_offset_labels(self.skySubtractedFrame.header, pinholeHeader, self.kw)

    def plot_slit_drift_qc(self, transformer):
        """*plot the object trace's slit position against wavelength, before rectification*

        Nothing is written for the not-flattened re-extraction.

        **Key Arguments:**

        - ``transformer`` -- the image transformer holding the per-order slit-centre fits

        **Usage:**

        ```python
        optimalExtractor.plot_slit_drift_qc(transformer=transformer)
        ```

        """
        self.log.debug("starting the ``plot_slit_drift_qc`` method")

        if self.notFlattened:
            return

        from soxspipe.commonutils.slit_drift_qc import (
            plot_slit_drift_qc,
            slit_drift_arcsec,
            slit_drift_series,
            slit_zero_crossings,
        )
        from soxspipe.commonutils.toolkit import append_product, utcnow_string

        series = slit_drift_series(
            transformer.orderPixelTable,
            transformer.uniqueOrders,
            transformer.orderSlitCentreCoeffs,
            transformer.wlMinMax,
            transformer.orderSlitCentreFallback,
        )
        driftArcsec = slit_drift_arcsec(series)
        crossings = slit_zero_crossings(series)
        filename = self.filenameTemplate.replace(".fits", f"_SLIT_DRIFT_QC_PLOT{self.noddingSequence}.pdf")
        filePath = f"{self.qcDir}/{filename}"
        plot_slit_drift_qc(
            series,
            transformer.globalSlitCentreArcsec,
            f"Slit position of the object trace before rectification ({self.arm.upper()})",
            filePath,
            driftArcsec=driftArcsec,
            zeroWavelength=crossings[0] if crossings else None,
            extraLabels=self._pinhole_offset_labels(),
        )
        self._record_slit_drift_qcs(driftArcsec, crossings)

        if not isinstance(self.products, bool):
            self.products = append_product(
                self.products,
                recipeName=self.recipeName,
                productLabel=f"SLIT_DRIFT_QC_PLOT{self.noddingSequence}",
                fileName=filename,
                filePath=filePath,
                productDesc="Slit position of the object trace vs wavelength before rectification",
                obsDateUtc=self.dateObs,
                reductionDateUtc=utcnow_string(),
                fileType="PDF",
                label="QC",
            )

        self.log.debug("completed the ``plot_slit_drift_qc`` method")

    def _record_slit_drift_qcs(self, driftArcsec, crossings):
        """*add the ``SLIT DRIFT`` and ``SLIT ZERO WLEN`` QCs*

        **Key Arguments:**

        - ``driftArcsec`` -- the slit-position drift in arcsec, or *None* if every order fell back to the mean
        - ``crossings`` -- the wavelengths (nm) where the trace crosses slit position 0, blue to red. Only the bluest
          is recorded
        """
        from soxspipe.commonutils.toolkit import append_qc, utcnow_string

        if driftArcsec is None:
            self.log.warning("Every order fell back to the mean slit position, so no SLIT DRIFT QC can be measured.")
        if len(crossings) > 1:
            others = ", ".join(f"{wavelength:0.1f} nm" for wavelength in crossings[1:])
            self.log.info(
                f"The object trace also crosses slit position 0 at {others}; "
                f"only the bluest crossing ({crossings[0]:0.1f} nm) is recorded."
            )
        if isinstance(self.qc, bool):
            return

        utcnow = utcnow_string()
        if driftArcsec is not None:
            self.qc = append_qc(
                self.qc,
                recipeName=self.recipeName,
                qcName="SLIT DRIFT",
                qcValue=round(driftArcsec, 3),
                qcComment="Slit position drift of the object trace, reddest minus bluest wavelength",
                obsDateUtc=self.dateObs,
                reductionDateUtc=utcnow,
                qcUnit="arcsec",
                toHeader=True,
            )
        if crossings:
            self.qc = append_qc(
                self.qc,
                recipeName=self.recipeName,
                qcName="SLIT ZERO WLEN",
                qcValue=round(crossings[0], 2),
                qcComment="Wavelength where the object trace crosses slit position 0",
                obsDateUtc=self.dateObs,
                reductionDateUtc=utcnow,
                qcUnit="nm",
                toHeader=True,
            )

    @closes_its_figures
    def plot_extracted_spectrum_qc(self, extractions):
        """*plot extracted spectrum QC plot*

        **Key Arguments:**

        - ``extractions`` -- dataframes hosting order extractions

        **Usage:**

        ```python
        optimalExtractor.plot_extracted_spectrum_qc(extractions)
        ```

        """
        from soxspipe.commonutils.toolkit import save_qc_plot

        self.log.debug("starting the ``plot_extracted_spectrum_qc`` method")

        from datetime import datetime

        # DO NOT PLOT IF PRODUCT TABLE HAS NOT BEEN PASSED
        # if isinstance(self.products, bool) and not self.products:
        #     return
        import matplotlib.pyplot as plt
        import numpy as np
        import pandas as pd
        from astropy.stats import sigma_clip, sigma_clipped_stats

        from soxspipe.commonutils.toolkit import add_notes_below_figure, order_label

        fig = plt.figure(figsize=(14, 12), constrained_layout=True, dpi=180)
        # THE FALLBACK SPECTRUM IS THE BOXCAR, SO ITS DUPLICATE PANEL GETS ALMOST NO HEIGHT AND IS REMOVED BELOW
        gs = fig.add_gridspec(4, 1, height_ratios=[1, 0.01, 1, 1] if self.traceFallback else None)
        toprow = fig.add_subplot(gs[0:1, :])
        secondrow = fig.add_subplot(gs[1:2, :], sharex=toprow)
        thirdrow = fig.add_subplot(gs[2:3, :], sharex=toprow)
        fourthrow = fig.add_subplot(gs[3:4, :], sharex=toprow)
        addedLegend = True
        addedErrorLegend = False

        allExtractions = pd.concat(extractions, ignore_index=True)

        # SIGMA-CLIP THE DATA TO FIND PLOT AXIS LIMITS
        arrayMask = sigma_clip(
            allExtractions["extractedFluxBoxcarRobust"],
            sigma_lower=30000,
            sigma_upper=5.0,
            maxiters=3,
            cenfunc="mean",
            stdfunc="std",
        )
        mean, median, std = sigma_clipped_stats(
            allExtractions["extractedFluxBoxcarRobust"],
            sigma=5.0,
            stdfunc="std",
            cenfunc="mean",
            maxiters=3,
        )
        maxFlux = arrayMask.max() + 0.5 * std

        for df in extractions:
            if not len(df["order"].values):
                continue
            orderLabel = order_label(df["order"].values[0], self.arm)

            extracted_wave_spectrum = df["wavelengthMean"]
            extracted_spectrum = df["extractedFluxOptimal"]
            extracted_spectrum_nonopt = df["extractedFluxBoxcarRobust"]
            extracted_variance_spectrum = df["varianceSpectrum"]
            extracted_sky_spectrum = df["skyFlux"]
            extracted_snr = df["snr"]

            try:
                if "PAE" in self.settings and self.settings["PAE"] and True:
                    line = toprow.plot(
                        extracted_wave_spectrum[10:-10],
                        extracted_spectrum[10:-10],
                        zorder=2,
                        linewidth=0.1,
                    )
                    secondrow.plot(
                        extracted_wave_spectrum[10:-10],
                        extracted_spectrum_nonopt[10:-10],
                        color=line[0].get_color(),
                        zorder=2,
                        linewidth=0.1,
                    )
                    thirdrow.plot(
                        extracted_wave_spectrum[10:-10],
                        extracted_snr[10:-10],
                        color=line[0].get_color(),
                        zorder=2,
                        linewidth=0.1,
                    )
                    fourthrow.plot(
                        extracted_wave_spectrum[10:-10],
                        extracted_sky_spectrum[10:-10],
                        color=line[0].get_color(),
                        zorder=2,
                        linewidth=0.1,
                    )
                    toprow.text(
                        extracted_wave_spectrum[10:-10].mean(),
                        extracted_spectrum[10:-10].mean() + 1.4 * extracted_spectrum[10:-10].std(),
                        orderLabel,
                        fontsize=10,
                        c=line[0].get_color(),
                        verticalalignment="bottom",
                    )

                else:
                    if addedLegend:
                        label_opt = (
                            "Robust Boxcar Extraction (no object trace)" if self.traceFallback else "Optimal Extraction"
                        )
                        label_nonopt = "Robust Boxcar Extraction"
                        label_snr = "SNR"
                        label_sky = "Sky Flux"
                    else:
                        label_opt = None
                        label_nonopt = None
                        label_snr = None
                        label_sky = None
                    line = toprow.plot(
                        extracted_wave_spectrum[10:-10],
                        extracted_spectrum[10:-10],
                        alpha=0.8,
                        zorder=2,
                        label=label_opt,
                        linewidth=0.5,
                    )
                    secondrow.plot(
                        extracted_wave_spectrum[10:-10],
                        extracted_spectrum_nonopt[10:-10],
                        color=line[0].get_color(),
                        alpha=0.8,
                        zorder=1,
                        label=label_nonopt,
                        linewidth=0.5,
                    )
                    thirdrow.plot(
                        extracted_wave_spectrum[10:-10],
                        extracted_snr[10:-10],
                        color=line[0].get_color(),
                        alpha=0.8,
                        zorder=2,
                        label=label_snr,
                        linewidth=0.5,
                    )
                    fourthrow.plot(
                        extracted_wave_spectrum[10:-10],
                        extracted_sky_spectrum[10:-10],
                        color=line[0].get_color(),
                        alpha=0.8,
                        zorder=2,
                        label=label_sky,
                        linewidth=0.5,
                    )
                    if extracted_spectrum[10:-10].mean() + 1.4 * extracted_spectrum[10:-10].std() < maxFlux:
                        toprow.text(
                            extracted_wave_spectrum[10:-10].mean(),
                            extracted_spectrum[10:-10].mean() + 1.4 * extracted_spectrum[10:-10].std(),
                            orderLabel,
                            fontsize=10,
                            c=line[0].get_color(),
                            verticalalignment="bottom",
                        )
                    addedLegend = False
                # THE 1-SIGMA ERROR, IN THE UNITS OF THE FLUX, AS A THIN BLACK LINE OVER THE COLOURED ORDERS (DY-1333)
                errorWave = extracted_wave_spectrum[10:-10]
                if len(errorWave):
                    errorVariance = extracted_variance_spectrum[10:-10].to_numpy(dtype=float)
                    # A NEGATIVE OR MISSING VARIANCE LEAVES A GAP, NOT A RUNTIME WARNING
                    errorVariance = np.where(errorVariance >= 0, errorVariance, np.nan)
                    toprow.plot(
                        errorWave,
                        np.sqrt(errorVariance),
                        color="black",
                        alpha=0.6,
                        zorder=3,
                        linewidth=0.3,
                        label=None if addedErrorLegend else EXTRACTION_ERROR_LABEL,
                        gid=EXTRACTION_ERROR_LABEL,
                    )
                    addedErrorLegend = True
            except (ValueError, IndexError, KeyError, TypeError):
                self.log.warning(f"Order skipped: {orderLabel}")

        if (
            self.skylinesDF is not None
            and not self.skylinesDF.empty
            and {"WAVELENGTH", "FLUX"}.issubset(self.skylinesDF.columns)
        ):
            xlim = fourthrow.get_xlim()
            for wavelength in self.skylinesDF["WAVELENGTH"].to_numpy():
                fourthrow.axvline(
                    wavelength,
                    ymin=0,
                    ymax=1,
                    color="grey",
                    alpha=0.2,
                    linewidth=0.5,
                    zorder=0,
                )
            fourthrow.set_xlim(xlim)

        toprow.set_title(f"Extracted Object Spectrum QC ({self.arm.upper()})", fontsize=11)
        toprow.set_ylabel("flux ($e^{-}$)", fontsize=10)
        secondrow.set_ylabel("boxcar flux ($e^{-}$)", fontsize=10)
        thirdrow.set_ylabel("SNR", fontsize=10)
        fourthrow.set_ylabel("sky flux ($e^{-}$)", fontsize=10)

        # toprow.set_yscale("log")
        # secondrow.set_yscale("log")
        fourthrow.set_xlabel("wavelength (nm)", fontsize=10)

        toprow.legend(fontsize=8, loc="best")
        secondrow.legend(fontsize=8, loc="best")
        thirdrow.legend(fontsize=8, loc="best")
        fourthrow.legend(fontsize=8, loc="best")

        toprow.set_ylim(-200, maxFlux)
        secondrow.set_ylim(-200, maxFlux)
        if self.traceFallback:
            secondrow.remove()
        # PRINT EVERY WARNING AND ERROR OF THE EXTRACTION UNDER THE PLOT
        add_notes_below_figure(fig, format_extraction_notes(self.extractionNotes))
        filename = self.filenameTemplate.replace(
            ".fits",
            f"_EXTRACTED_ORDERS_QC_PLOT{self.noddingSequence}{self.notFlattened}.pdf",
        )
        filePath = f"{self.qcDir}/{filename}"
        # plt.tight_layout()
        # import matplotlib

        # matplotlib.use("MacOSX")
        # plt.show()
        save_qc_plot(filePath)
        plt.close(fig)
        plt.close("all")

        utcnow = datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%S")

        if not self.notFlattened and not isinstance(self.products, bool):
            self.products = pd.concat(
                [
                    self.products,
                    pd.DataFrame(
                        [
                            {
                                "soxspipe_recipe": self.recipeName,
                                "product_label": f"EXTRACTED_ORDERS_QC_PLOT{self.noddingSequence}{self.notFlattened}",
                                "file_name": filename,
                                "file_type": "PDF",
                                "obs_date_utc": self.dateObs,
                                "reduction_date_utc": utcnow,
                                "product_desc": "QC plot of extracted source",
                                "file_path": filePath,
                                "label": "QC",
                            }
                        ]
                    ),
                ],
                ignore_index=True,
            )

        self.log.debug("completed the ``plot_extracted_spectrum_qc`` method")
        return


def _unchecked_slit_ends(checks: "Sequence[position_check]", transformer: "image_transformer") -> list[str]:
    """*describe the orders and nod positions that the slit-end margin check did not cover in full*

    **Key Arguments:**

    - ``checks`` -- the ``position_check`` of each order and nod position that was checked
    - ``transformer`` -- the image transformer, which holds every order and its fallback flag

    **Return:**

    - ``unchecked`` -- one description with its reason for each order on the fallback slit centre, each order with no
      extracted slice, and each position with fewer than ``MINIMUM_CHECKED_FRACTION`` of its slices checked
    """
    unchecked = []
    for order, isFallback in zip(transformer.uniqueOrders, transformer.orderSlitCentreFallback, strict=True):
        ofOrder = [check for check in checks if check.order == order]
        if isFallback:
            # THE FALLBACK IS A MEAN SLIT POSITION, NOT THE CENTRE OF THE OBJECT IN THIS ORDER
            unchecked.append(f"order {order} (fallback slit centre)")
            continue
        if not ofOrder:
            unchecked.append(f"order {order} (no extracted slice)")
        for check in ofOrder:
            if check.checkedFraction < MINIMUM_CHECKED_FRACTION:
                where = f" at nod position {check.position}" if check.position else ""
                unchecked.append(f"order {order}{where} ({check.checkedFraction:.0%} of the slices checked)")
    return unchecked


def _spilled_orders(extractions):
    """*find the orders where the object spills over the slit edge in more than ``SLIT_EDGE_ORDER_FRACTION`` of slices*

    **Key Arguments:**

    - ``extractions`` -- the list of per-order extraction data-frames, each with a ``slitEdgeTruncated`` column

    **Return:**

    - ``orders`` -- a list of ``(order, wavelength min, wavelength max, flagged fraction)`` for each flagged order
    """
    orders = []
    for e in extractions:
        if e.empty:
            continue
        fraction = float(e["slitEdgeTruncated"].mean())
        if fraction > SLIT_EDGE_ORDER_FRACTION:
            orders.append(
                (
                    int(e["order"].iloc[0]),
                    float(e["wavelengthMean"].min()),
                    float(e["wavelengthMean"].max()),
                    fraction,
                )
            )
    return orders


def extract_single_order(
    inputData,
    funclog,
    slitHalfLength,
    clippingSigma,
    clippingIterationLimit,
    axisA,
    axisB,
    hornePolyOrder=3,
    minimumProfileFraction=MINIMUM_PROFILE_FRACTION_DEFAULT,
    residualClippingSigma=RESIDUAL_CLIPPING_SIGMA_DEFAULT,
    debug=False,
    boxcarOnly=False,
):
    """
    *extract the object spectrum for a single order*

    **Key Arguments:**

    - ``inputData`` -- the order's cross-dispersion slices dataframe and rectified images
    - ``funclog`` -- logger
    - ``slitHalfLength`` -- half-length of the extraction aperture in detector pixels
    - ``clippingSigma`` -- sigma used to clip outliers when fitting the object profile
    - ``clippingIterationLimit`` -- iteration limit for the profile clipping
    - ``axisA`` -- the dispersion axis
    - ``axisB`` -- the cross-dispersion axis
    - ``hornePolyOrder`` -- order of the polynomial fitted to the object profile along the dispersion axis. Default *3*
    - ``minimumProfileFraction`` -- a slice whose unmasked pixels hold less than this fraction of the normalised object
      profile is dropped from the optimal extraction. Default ``MINIMUM_PROFILE_FRACTION_DEFAULT``
    - ``residualClippingSigma`` -- a pixel whose residual from the profile model passes this many standard deviations is
      left out of the optimal flux. Default ``RESIDUAL_CLIPPING_SIGMA_DEFAULT``
    - ``debug`` -- show the rectified images. Default *False*
    - ``boxcarOnly`` -- skip the object-profile fit and report the robust boxcar sum as the extracted spectrum. Used
      when no object trace was found. Default *False*

    **Return:**

    - ``orderExtraction`` -- the ``OrderExtraction`` of the order, or *None* when the order has no slice. Its
      ``extractions`` is the dataframe containing metadata for each cross-dispersion slice (single data-points in
      extracted spectrum), and its ``clipRejects`` is *None* for a boxcar-only extraction
    """
    # log.debug('starting the ``extract_single_order`` method')

    import numpy as np

    crossDispersionSlicesDF, orderRectifiedImages = inputData[0], inputData[1]

    # 1) SELECTING THE ORDER FROM THE ORDER PIXEL TABLE - THIS IS THE CONTINUUM OF THE OBJECT
    order = crossDispersionSlicesDF["order"].values[0]

    # SLICE SINGLE IMAGE INTO CROSS-DISPERSION SLICES
    crossDispersionSlicesDF, orderRectifiedImages = generate_masks(
        crossDispersionSlicesDF=crossDispersionSlicesDF, orderRectifiedImages=orderRectifiedImages
    )

    # RETURN IF NO SLICES WERE CREATED
    if not len(crossDispersionSlicesDF.index):
        return None

    if boxcarOnly:
        # NO OBJECT TRACE: NOTHING TO FIT A PROFILE TO, AND NO SLIT-EDGE SPILL TO MEASURE
        crossDispersionSlicesDF["slitEdgeTruncated"] = False
        extractions = compute_boxcar_extractions(
            crossDispersionSlicesDF=crossDispersionSlicesDF, orderRectifiedImages=orderRectifiedImages
        )
        clipRejects = None
    else:
        (extractions, clipRejects), capRows = _extract_optimal_order(
            crossDispersionSlicesDF=crossDispersionSlicesDF,
            orderRectifiedImages=orderRectifiedImages,
            slitHalfLength=slitHalfLength,
            clippingSigma=clippingSigma,
            clippingIterationLimit=clippingIterationLimit,
            hornePolyOrder=hornePolyOrder,
            axisB=axisB,
            order=order,
            debug=debug,
            minimumProfileFraction=minimumProfileFraction,
            residualClippingSigma=residualClippingSigma,
        )
        _log_profile_clip_cap(
            log=funclog,
            order=order,
            clippingIterationLimit=clippingIterationLimit,
            hornePolyOrder=hornePolyOrder,
            capRows=capRows,
        )

    if "skyFlux" not in extractions.columns:
        extractions["skyFlux"] = np.nan
    # THE SLIT EDGE CUT ADDS ITS BIT TO THE ONE THE MASKED PIXELS SET
    extractions[SLICE_QUAL_COLUMN] = extractions[SLICE_QUAL_COLUMN] | np.where(
        extractions["slitEdgeTruncated"], QUAL_SLIT_EDGE, 0
    )

    columns = [
        "order",
        "wavelengthMean",
        "pixelScaleNm",
        "varianceSpectrum",
        "snr",
        "extractedFluxOptimal",
        "extractedFluxBoxcar",
        "extractedFluxBoxcarRobust",
        "skyFlux",
        "slitEdgeTruncated",
        SLICE_QUAL_COLUMN,
    ]
    # A BOXCAR EXTRACTION HAS NO SHARES, SO THE MERGE KEEPS THE "ANY MASKED PIXEL" RULE FOR IT
    columns.extend(column for column in SLICE_SHARE_COLUMNS.values() if column in extractions.columns)
    return OrderExtraction(extractions[columns], clipRejects)


def _extract_optimal_order(
    crossDispersionSlicesDF,
    orderRectifiedImages,
    slitHalfLength,
    clippingSigma,
    clippingIterationLimit,
    hornePolyOrder,
    axisB,
    order,
    minimumProfileFraction=MINIMUM_PROFILE_FRACTION_DEFAULT,
    residualClippingSigma=RESIDUAL_CLIPPING_SIGMA_DEFAULT,
    debug=False,
):
    """*fit the object profile of one order and extract it optimally*

    **Return:**

    - ``orderExtraction`` -- the ``OrderExtraction`` of the order: the order's slices dataframe with the optimal and
      boxcar extraction columns added, and the pixels the residual clip rejected
    - ``capRows`` -- a ``profile_clip_cap_rows`` count of the slit rows that stopped at the profile clipping iteration
      limit while still clipping. The caller logs it; this function logs nothing
    """
    import matplotlib.pyplot as plt

    # 2) DETERMINING LOW-ORDER POLYNOMIALS FOR FITTING THE PROFILE ALONG THE WAVELENGTH AXIS - FITTING OF THE FRACTIONAL FLUX
    # ITERATE FIRST PIXEL IN EACH SLICE AND THEN MOVE TO NEXT
    crossDispersionSlicesDF, orderRectifiedImages, capRows = fit_object_profile(
        crossDispersionSlicesDF=crossDispersionSlicesDF,
        orderRectifiedImages=orderRectifiedImages,
        slitHalfLength=slitHalfLength,
        clippingSigma=clippingSigma,
        clippingIterationLimit=clippingIterationLimit,
        hornePolyOrder=hornePolyOrder,
        axisB=axisB,
        order=order,
        debug=debug,
        plt=plt,
    )

    # FLAG THE WAVELENGTH SLICES WHERE THE OBJECT IS CUT OFF BY THE SLIT EDGE
    # (MUST BE SET BEFORE THE SLICES ARE SORTED AND FILTERED)
    crossDispersionSlicesDF["slitEdgeTruncated"] = _slit_edge_truncated_columns(
        orderRectifiedImages["fluxRaw"], orderRectifiedImages["mask"], orderRectifiedImages["unsupported"]
    )

    # PLOT THE RECTIFIED IMAGES
    if debug:
        plot_rectified_images(orderRectifiedImages=orderRectifiedImages, order=order)

    orderExtraction = compute_extractions(
        crossDispersionSlicesDF=crossDispersionSlicesDF,
        orderRectifiedImages=orderRectifiedImages,
        order=order,
        minimumProfileFraction=minimumProfileFraction,
        residualClippingSigma=residualClippingSigma,
    )
    return orderExtraction, capRows


def _log_profile_clip_cap(
    log, order: int, clippingIterationLimit: int, hornePolyOrder: int, capRows: profile_clip_cap_rows
) -> None:
    """*log, once for the order, how many slit rows stopped at the profile clipping iteration limit*

    **Key Arguments:**

    - ``log`` -- logger
    - ``order`` -- the order number
    - ``clippingIterationLimit`` -- iteration limit for the profile clipping
    - ``hornePolyOrder`` -- order of the polynomial fitted to each slit row
    - ``capRows`` -- counts of slit rows that hit the limit while still clipping, as ``refitted`` and ``kept``, and of
      rows given a zero profile for too few points, as ``zeroed``

    Logs the ``zeroed`` count at debug level, and the other counts at info level when a row hit the limit.
    """
    if capRows.zeroed:
        log.debug(
            f"fit_object_profile: order {order}: {capRows.zeroed} slit rows had too few points for a degree-"
            f"{hornePolyOrder} fit and got a zero profile"
        )
    totalRows = capRows.refitted + capRows.kept
    if not totalRows:
        return
    log.info(
        f"fit_object_profile: order {order}: iteration limit of {clippingIterationLimit} reached with points still "
        f"being clipped in {totalRows} slit rows; {capRows.refitted} refitted to the surviving points, "
        f"{capRows.kept} kept their last fit because too few points survived"
    )


def read_minimum_profile_fraction(recipeSettings: Mapping) -> float:
    """*read the minimum unmasked profile fraction of an optimally extracted slice from the recipe settings*

    **Key Arguments:**

    - ``recipeSettings`` -- the recipe settings dictionary

    **Return:**

    - ``minimumProfileFraction`` -- the setting, or ``MINIMUM_PROFILE_FRACTION_DEFAULT`` when the key is absent

    **Raises:**

    - ``ValueError`` -- if the setting is not a number from 0 up to, but not including, 1

    **Usage:**

        minimumProfileFraction = read_minimum_profile_fraction(self.recipeSettings)
    """
    fraction = recipeSettings.get(MINIMUM_PROFILE_FRACTION_SETTING, MINIMUM_PROFILE_FRACTION_DEFAULT)
    if isinstance(fraction, bool) or not isinstance(fraction, (int, float)) or not 0 <= fraction < 1:
        raise ValueError(
            f"The `{MINIMUM_PROFILE_FRACTION_SETTING}` setting must be a number at least 0 and less than 1, "
            f"not {fraction!r}"
        )
    return float(fraction)


def read_residual_clipping_sigma(recipeSettings: Mapping) -> float:
    """*read the residual clipping threshold of the optimal extraction from the recipe settings*

    **Key Arguments:**

    - ``recipeSettings`` -- the recipe settings dictionary

    **Return:**

    - ``residualClippingSigma`` -- the setting, or ``RESIDUAL_CLIPPING_SIGMA_DEFAULT`` when the key is absent

    **Raises:**

    - ``ValueError`` -- if the setting is not a finite number above 0

    **Usage:**

        residualClippingSigma = read_residual_clipping_sigma(self.recipeSettings)
    """
    import math

    sigma = recipeSettings.get(RESIDUAL_CLIPPING_SIGMA_SETTING, RESIDUAL_CLIPPING_SIGMA_DEFAULT)
    if isinstance(sigma, bool) or not isinstance(sigma, (int, float)) or not math.isfinite(sigma) or sigma <= 0:
        raise ValueError(
            f"The `{RESIDUAL_CLIPPING_SIGMA_SETTING}` setting must be a finite number above 0, not {sigma!r}"
        )
    return float(sigma)


def read_qual_weight_threshold(recipeSettings: Mapping) -> float:
    """*read the share of the extraction weight that sets a masked or clip-rejected bit from the recipe settings*

    **Key Arguments:**

    - ``recipeSettings`` -- the recipe settings dictionary

    **Return:**

    - ``threshold`` -- the setting, or ``QUAL_WEIGHT_THRESHOLD_DEFAULT`` when the key is absent

    **Raises:**

    - ``ValueError`` -- if the setting is not a number from 0 up to, but not including, 1

    **Usage:**

        threshold = read_qual_weight_threshold(self.recipeSettings)
    """
    threshold = recipeSettings.get(QUAL_WEIGHT_THRESHOLD_SETTING, QUAL_WEIGHT_THRESHOLD_DEFAULT)
    if isinstance(threshold, bool) or not isinstance(threshold, (int, float)) or not 0 <= threshold < 1:
        raise ValueError(
            f"The `{QUAL_WEIGHT_THRESHOLD_SETTING}` setting must be a number at least 0 and less than 1, "
            f"not {threshold!r}"
        )
    return float(threshold)


def compute_extractions(
    crossDispersionSlicesDF: "pd.DataFrame",
    orderRectifiedImages: dict,
    order: int,
    minimumProfileFraction: float = MINIMUM_PROFILE_FRACTION_DEFAULT,
    residualClippingSigma: float = RESIDUAL_CLIPPING_SIGMA_DEFAULT,
) -> OrderExtraction:
    """*compute the optimal and boxcar extracted spectra of an order from its cross-dispersion slices*

    **Key Arguments:**

    - ``crossDispersionSlicesDF`` -- dataframe of the order's cross-dispersion slices. This dataframe is not modified
    - ``orderRectifiedImages`` -- the rectified images of the order, including the normalised ``objectProfile``.
      This dict is not modified
    - ``order`` -- the order number
    - ``minimumProfileFraction`` -- a slice whose unmasked pixels hold less than this fraction of the normalised object
      profile gets no optimal flux and is dropped (DY-2195). Default ``MINIMUM_PROFILE_FRACTION_DEFAULT``
    - ``residualClippingSigma`` -- a pixel whose residual from the profile model passes this many standard deviations is
      left out of the optimal flux, its variance and its SNR (DY-2221). The boxcar columns keep it. Default
      ``RESIDUAL_CLIPPING_SIGMA_DEFAULT``

    **Return:**

    - ``orderExtraction`` -- the ``OrderExtraction`` of the order. Its ``extractions`` is a filtered copy of the slices
      dataframe with the extracted columns added, sorted by wavelength. Its ``clipRejects`` is the boolean image of the
      pixels the residual clip rejected, on the rectified grid of the order, which the input mask did not already mask

    **Usage:**

        orderExtraction = compute_extractions(slices, orderRectifiedImages, order=12, minimumProfileFraction=0.05)
    """
    import numpy as np

    from soxspipe.commonutils.slit_mean_sky import SKY_LAYER, slit_mean_sky

    # WORK ON A COPY SO THE CALLER'S SLICES FRAME IS NEVER MODIFIED
    crossDispersionSlicesDF = crossDispersionSlicesDF.copy()

    # REJECT COSMIC RAYS AND DEVIANT PIXELS THAT SURVIVED THE PROFILE FIT (HORNE 86 STEP 8). ONLY THE OPTIMAL SUMS USE
    # THIS MASK; THE BOXCAR COLUMNS AND THE MEAN WAVELENGTH KEEP THE INPUT MASK
    optimalMask = _clip_residual_outliers(
        fluxRaw=orderRectifiedImages["fluxRaw"],
        objectProfile=orderRectifiedImages["objectProfile"],
        variance=orderRectifiedImages["variance"],
        mask=orderRectifiedImages["mask"],
        clippingSigma=residualClippingSigma,
    )

    # CALCULATE HORNE 86 NUMERATOR AND DENOMINATOR (EQU 8). MASKED OFF-SLIT PIXELS CAN HAVE ZERO OR NaN VARIANCE; THE
    # MASKED SUMS LEAVE THOSE PIXELS OUT, SO NUMPY'S DIVIDE WARNINGS ARE SILENCED AS IN `_clip_residual_outliers`
    with np.errstate(divide="ignore", invalid="ignore"):
        horneNumerator = np.ma.masked_array(
            orderRectifiedImages["fluxRaw"] * orderRectifiedImages["objectProfile"] / orderRectifiedImages["variance"],
            mask=optimalMask,
        )
        horneDenominator = np.ma.masked_array(
            np.power(orderRectifiedImages["objectProfile"], 2) / orderRectifiedImages["variance"],
            mask=optimalMask,
        )
    horneNumeratorSum = horneNumerator.T.sum(axis=1)
    horneDenominatorSum = horneDenominator.T.sum(axis=1)

    wavelengthMasked = np.ma.masked_array(orderRectifiedImages["wavelength"], mask=orderRectifiedImages["mask"])
    crossDispersionSlicesDF["wavelengthMean"] = np.ma.mean(wavelengthMasked.T, axis=1)

    # A SLICE WHOSE UNMASKED PIXELS HOLD ALMOST NONE OF THE PROFILE HAS TINY HORNE SUMS WITH A FINITE BUT MEANINGLESS
    # RATIO. GIVE IT NO OPTIMAL FLUX, SO THE CLEAN-UP BELOW DROPS IT (DY-2195). MEASURED AFTER THE RESIDUAL CLIP, SO A
    # SLICE THAT LOSES ITS CORE TO THE CLIP IS DROPPED TOO
    unmaskedProfileFraction = (
        np.ma.masked_array(orderRectifiedImages["objectProfile"], mask=optimalMask).T.sum(axis=1)
    ).filled(0.0)
    tooLittleProfile = unmaskedProfileFraction < minimumProfileFraction
    horneDenominatorSum = np.ma.masked_where(tooLittleProfile, horneDenominatorSum)

    # CALCULATE THE FINAL EXTRACTED SPECTRA
    crossDispersionSlicesDF["varianceSpectrum"] = 1 / horneDenominatorSum
    crossDispersionSlicesDF["extractedFluxOptimal"] = horneNumeratorSum / horneDenominatorSum
    crossDispersionSlicesDF["extractedFluxBoxcar"] = orderRectifiedImages["fluxRaw"].T.sum(axis=1)
    if SKY_LAYER in orderRectifiedImages:
        crossDispersionSlicesDF["skyFlux"] = slit_mean_sky(orderRectifiedImages)
    crossDispersionSlicesDF["extractedFluxBoxcarRobust"] = (
        np.ma.masked_array(orderRectifiedImages["fluxRaw"].T, mask=orderRectifiedImages["mask"].T)
        .sum(axis=1)
        .astype(float)
    )
    crossDispersionSlicesDF["snr"] = crossDispersionSlicesDF["extractedFluxOptimal"] / np.power(
        crossDispersionSlicesDF["varianceSpectrum"], 0.5
    )
    clipRejects = optimalMask & ~np.asarray(orderRectifiedImages["mask"], dtype=bool)
    sliceQuality = _slice_quality(
        mask=orderRectifiedImages["mask"],
        clipRejects=clipRejects,
        fluxRaw=orderRectifiedImages["fluxRaw"],
        objectProfile=orderRectifiedImages["objectProfile"],
        variance=orderRectifiedImages["variance"],
    )
    for column, values in sliceQuality.items():
        crossDispersionSlicesDF[column] = values

    return OrderExtraction(_sort_and_clean_extractions(crossDispersionSlicesDF), clipRejects)


def _clip_residual_outliers(
    fluxRaw: "np.ndarray",
    objectProfile: "np.ndarray",
    variance: "np.ndarray",
    mask: "np.ndarray",
    clippingSigma: float,
) -> "np.ndarray":
    """*mask the pixels whose residual from the optimal-extraction profile model is too large (Horne 1986 step 8)*

    Each pass computes the optimal flux f of every wavelength column from its unmasked pixels, then the residual
    (D - P.f)^2 / V of each unmasked pixel. In every column, the pixel with the largest residual is masked when the
    residual passes ``clippingSigma`` squared. The passes stop when no column has such a pixel, or after
    ``RESIDUAL_CLIP_MAX_PASSES`` passes. A column with a non-finite flux or residual is left as it is.

    **Key Arguments:**

    - ``fluxRaw`` -- the rectified sky-subtracted flux D (rows are slit positions, columns are wavelength)
    - ``objectProfile`` -- the normalised object profile P, same shape
    - ``variance`` -- the rectified variance V, same shape
    - ``mask`` -- the boolean input mask, True where a pixel is masked. It is not modified
    - ``clippingSigma`` -- the rejection threshold in standard deviations

    **Return:**

    - ``clippedMask`` -- a new boolean mask: the input mask plus the rejected pixels
    """
    import numpy as np

    clippedMask = np.array(mask, dtype=bool)
    threshold = clippingSigma**2
    columns = np.arange(fluxRaw.shape[1])
    with np.errstate(divide="ignore", invalid="ignore"):
        weights = objectProfile / variance
        for _ in range(RESIDUAL_CLIP_MAX_PASSES):
            numerator = np.where(clippedMask, 0.0, weights * fluxRaw).sum(axis=0)
            denominator = np.where(clippedMask, 0.0, weights * objectProfile).sum(axis=0)
            flux = numerator / denominator
            residual = (fluxRaw - objectProfile * flux) ** 2 / variance
            residual = np.where(clippedMask | ~np.isfinite(residual), -np.inf, residual)
            worstRow = np.argmax(residual, axis=0)
            isOutlier = residual[worstRow, columns] > threshold
            if not isOutlier.any():
                break
            clippedMask[worstRow[isOutlier], columns[isOutlier]] = True
    return clippedMask


def detector_clip_rejects(
    transformer: "image_transformer", orderClipRejects: "Sequence[np.ndarray | None]"
) -> "np.ndarray | None":
    """*the detector pixels the residual clip rejected, from the clip rejects of all the orders*

    The clip works on the rectified grid of each order, which is centred on the object. The 2D spectrum is rectified on
    another grid, so the rejects are mapped back to the detector pixels that make up the rejected cells.

    **Key Arguments:**

    - ``transformer`` -- the ``image_transformer`` that rectified the orders
    - ``orderClipRejects`` -- the ``clipRejects`` of the ``OrderExtraction`` of each order of the transformer, in its
      order. An entry is *None* for an order that gave no slice, and for a boxcar-only extraction, which has no clip

    **Return:**

    - ``detectorMask`` -- boolean image of the detector, *True* where the clip rejected a pixel, or *None* when no
      order has clip rejects

    **Usage:**

    ```python
    detectorMask = detector_clip_rejects(transformer, [orderExtraction.clipRejects for orderExtraction in extractions])
    ```
    """
    cellMasks = {
        int(order): clipRejects
        for order, clipRejects in zip(transformer.uniqueOrders, orderClipRejects, strict=True)
        if clipRejects is not None
    }
    return transformer.detector_mask_of_cells(cellMasks) if cellMasks else None


def compute_boxcar_extractions(crossDispersionSlicesDF, orderRectifiedImages):
    """*compute the robust boxcar spectrum of an order, reported in the optimal-extraction columns*

    The boxcar sums the unmasked rectified flux across the slit. It needs no object profile, so it is used when no
    object trace was found.

    **Key Arguments:**

    - ``crossDispersionSlicesDF`` -- dataframe of the order's cross-dispersion slices (with pixel scale)
    - ``orderRectifiedImages`` -- the rectified images of the order, including the final ``mask`` and ``variance``

    **Return:**

    - ``crossDispersionSlicesDF`` -- a filtered copy of the slices dataframe with the extracted columns added, sorted by
      wavelength. The input dataframe is not modified.
      ``extractedFluxOptimal`` is a copy of ``extractedFluxBoxcarRobust``, and ``varianceSpectrum`` is the sum of the
      variance over the same unmasked pixels
    """
    import numpy as np

    from soxspipe.commonutils.slit_mean_sky import SKY_LAYER, slit_mean_sky

    # WORK ON A COPY SO THE CALLER'S SLICES FRAME IS NEVER MODIFIED
    crossDispersionSlicesDF = crossDispersionSlicesDF.copy()
    mask = orderRectifiedImages["mask"]

    wavelengthMasked = np.ma.masked_array(orderRectifiedImages["wavelength"], mask=mask)
    crossDispersionSlicesDF["wavelengthMean"] = np.ma.mean(wavelengthMasked.T, axis=1).filled(np.nan)

    crossDispersionSlicesDF["extractedFluxBoxcar"] = orderRectifiedImages["fluxRaw"].T.sum(axis=1)
    if SKY_LAYER in orderRectifiedImages:
        crossDispersionSlicesDF["skyFlux"] = slit_mean_sky(orderRectifiedImages)
    crossDispersionSlicesDF["extractedFluxBoxcarRobust"] = (
        np.ma.masked_array(orderRectifiedImages["fluxRaw"].T, mask=mask.T).sum(axis=1).astype(float).filled(np.nan)
    )
    crossDispersionSlicesDF["varianceSpectrum"] = (
        np.ma.masked_array(orderRectifiedImages["variance"].T, mask=mask.T).sum(axis=1).astype(float).filled(np.nan)
    )
    crossDispersionSlicesDF["extractedFluxOptimal"] = crossDispersionSlicesDF["extractedFluxBoxcarRobust"].copy()
    crossDispersionSlicesDF["snr"] = crossDispersionSlicesDF["extractedFluxOptimal"] / np.sqrt(
        crossDispersionSlicesDF["varianceSpectrum"]
    )
    crossDispersionSlicesDF[SLICE_QUAL_COLUMN] = _masked_pixel_bits(mask, np.isfinite(orderRectifiedImages["fluxRaw"]))

    return _sort_and_clean_extractions(crossDispersionSlicesDF)


def _slice_quality(
    mask: "np.ndarray",
    clipRejects: "np.ndarray",
    fluxRaw: "np.ndarray",
    objectProfile: "np.ndarray",
    variance: "np.ndarray",
) -> "dict[str, np.ndarray]":
    """*the quality bits of each optimally extracted slice, and the share of its weight that each bit stands for*

    The input mask and the residual clip have separate bits, so a reader can tell a bad pixel from a clipped one. The
    merge tests the shares, not the bits (DY-2741). A pixel contributes to its slice when its flux is finite and its
    profile is finite and above 0.

    **Key Arguments:**

    - ``mask`` -- the boolean input mask (rows are slit positions, columns are slices), *True* for a masked pixel
    - ``clipRejects`` -- boolean array of the same shape, *True* for a pixel that only the residual clip rejected
    - ``fluxRaw`` -- the rectified sky-subtracted flux, same shape
    - ``objectProfile`` -- the normalised object profile, same shape
    - ``variance`` -- the rectified variance, same shape

    **Return:**

    - ``sliceQuality`` -- the values of each slice, keyed by the name of the column they go in
    """
    import numpy as np

    isContributor = np.isfinite(fluxRaw) & np.isfinite(objectProfile) & (objectProfile > 0)
    horneWeight = _contributor_horne_weights(objectProfile, variance, isContributor)
    return {
        SLICE_QUAL_COLUMN: _masked_pixel_bits(mask, isContributor)
        | _masked_pixel_bits(clipRejects, isContributor, QUAL_CLIP_REJECTED),
        SLICE_SHARE_COLUMNS[QUAL_MASKED_PIXEL]: _weight_share(mask, horneWeight),
        SLICE_SHARE_COLUMNS[QUAL_CLIP_REJECTED]: _weight_share(clipRejects, horneWeight),
    }


def _masked_pixel_bits(
    isFlagged: "np.ndarray", isContributor: "np.ndarray", bit: int = QUAL_MASKED_PIXEL
) -> "np.ndarray":
    """*the ``QUAL`` bit of each slice: set when a pixel that contributes to the slice is masked (or clip-rejected)*

    **Key Arguments:**

    - ``isFlagged`` -- boolean array (rows are slit positions, columns are slices), *True* for a masked pixel, or for a
      pixel the residual clip rejected when ``bit`` is ``QUAL_CLIP_REJECTED``
    - ``isContributor`` -- boolean array of the same shape, *True* for a pixel that contributes to its slice
    - ``bit`` -- the bit to set. Default ``QUAL_MASKED_PIXEL``

    **Return:**

    - ``bits`` -- the integer bits of each slice: ``bit`` or 0
    """
    import numpy as np

    return np.where((np.asarray(isFlagged, dtype=bool) & isContributor).any(axis=0), bit, 0).astype(np.int64)


def _contributor_horne_weights(
    objectProfile: "np.ndarray", variance: "np.ndarray", isContributor: "np.ndarray"
) -> "np.ndarray":
    """*the optimal-extraction weight, profile squared over variance, of every contributing pixel, masked or not*

    A masked pixel can have a variance that is zero, negative, not finite or too small to divide by. It takes the median
    of the usable variances of the contributing pixels of its slice, so it keeps a weight like that of its neighbours. A
    slice with no usable variance weights its pixels by the profile squared alone.

    **Key Arguments:**

    - ``objectProfile`` -- the normalised object profile (rows are slit positions, columns are slices)
    - ``variance`` -- the rectified variance, same shape
    - ``isContributor`` -- boolean array of the same shape, *True* for a pixel that contributes to its slice

    **Return:**

    - ``weights`` -- the weight of each pixel, finite everywhere, and 0 for a pixel that does not contribute
    """
    import numpy as np

    profileSquared = np.where(isContributor, objectProfile, 0.0) ** 2
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        hasFiniteWeight = np.isfinite(profileSquared / variance)
    isUsable = isContributor & np.isfinite(variance) & (variance > 0) & hasFiniteWeight
    usableVariance = np.ma.masked_array(variance, mask=~isUsable)
    sliceVariance = np.ma.median(usableVariance, axis=0).filled(1.0)
    filledVariance = np.where(isUsable, variance, sliceVariance[np.newaxis, :])
    return profileSquared / filledVariance


def _weight_share(isFlagged: "np.ndarray", horneWeight: "np.ndarray") -> "np.ndarray":
    """*the share of the extraction weight of each slice that its flagged pixels hold*

    **Key Arguments:**

    - ``isFlagged`` -- boolean array (rows are slit positions, columns are slices), *True* for an affected pixel
    - ``horneWeight`` -- the weight of each pixel, from ``_contributor_horne_weights``

    **Return:**

    - ``share`` -- the share of each slice, from 0 to 1. It is 0 for a slice that no pixel contributes to
    """
    import numpy as np

    total = horneWeight.sum(axis=0)
    flagged = np.where(np.asarray(isFlagged, dtype=bool), horneWeight, 0.0).sum(axis=0)
    return np.divide(flagged, total, out=np.zeros_like(total), where=total > 0)


def _sort_and_clean_extractions(crossDispersionSlicesDF):
    """*sort the extracted slices by wavelength and drop the unusable ones*

    **Key Arguments:**

    - ``crossDispersionSlicesDF`` -- the extracted slices. This dataframe is not modified

    **Return:**

    - ``crossDispersionSlicesDF`` -- a filtered copy, without zero-wavelength or incomplete slices
    """
    # SORT BY COLUMN NAME
    crossDispersionSlicesDF = crossDispersionSlicesDF.sort_values(["wavelengthMean"], ascending=[True], kind="stable")

    # REMOVE 0 WAVELENGTH (A LOCAL COPY, SO THE IN-PLACE dropna BELOW NEVER TARGETS A SLICE)
    crossDispersionSlicesDF = crossDispersionSlicesDF.loc[crossDispersionSlicesDF["wavelengthMean"] > 0].copy()

    crossDispersionSlicesDF.dropna(
        how="any",
        subset=[
            "pixelScaleNm",
            "wavelengthMean",
            "extractedFluxOptimal",
            "snr",
            "varianceSpectrum",
            "extractedFluxBoxcarRobust",
        ],
        inplace=True,
    )

    return crossDispersionSlicesDF


@closes_its_figures
def plot_rectified_images(orderRectifiedImages, order):
    """Plot available rectified order image layers for debug inspection."""

    import matplotlib.pyplot as plt
    from astropy.stats import sigma_clipped_stats

    if not isinstance(orderRectifiedImages, dict) or len(orderRectifiedImages) == 0:
        return

    import matplotlib

    matplotlib.use("MacOSX")

    for key, value in orderRectifiedImages.items():
        mean, median, std = sigma_clipped_stats(value, sigma=5.0, stdfunc="std", cenfunc="mean", maxiters=3)
        fig = plt.figure(
            num=None,
            figsize=(135, 1),
            dpi=None,
            facecolor=None,
            edgecolor=None,
            frameon=True,
        )
        fig.suptitle(f"{key} for Order {order}", fontsize=16)
        if "mask" in key.lower():
            plt.imshow(value, interpolation="none", aspect="auto", vmin=0, vmax=1, cmap="viridis")
        else:
            plt.imshow(
                value, interpolation="none", aspect="auto", vmin=mean - 2 * std, vmax=mean + 2 * std, cmap="viridis"
            )
        plt.show()

    return


def generate_masks(crossDispersionSlicesDF, orderRectifiedImages):
    """This function is used to create masks for the cross-dispersion slices and to calculate the pixel scale in wavelength space.

    **Key Arguments:**

    - ``crossDispersionSlicesDF`` -- the order dataframe
    - ``orderRectifiedImages`` -- the rectified images for the order

    **Return:**

    - ``crossDispersionSlicesDF`` -- dataframe containing metadata for each cross-dispersion slice (single data-points in extracted spectrum)
    - ``orderRectifiedImages`` -- the rectified images for the order with updated masks
    """

    import numpy as np
    from astropy.stats import sigma_clip

    # UNPACK RETIFIED ORDER IMAGES
    bpMask = orderRectifiedImages["bpMask"]
    fluxRaw = orderRectifiedImages["fluxRaw"]
    wavelength = orderRectifiedImages["wavelength"]

    # CALCULATE THE PIXEL SCALE BEFORE ANY CLIPPING OCCURS
    crossDispersionSlicesDF["pixelScaleNm"] = np.ma.mean(wavelength, axis=0)
    this = (
        crossDispersionSlicesDF["pixelScaleNm"].values[2:] - crossDispersionSlicesDF["pixelScaleNm"].values[:-2]
    ) / 2
    this = np.insert(this, 0, np.nan)
    this = np.append(this, np.nan)
    crossDispersionSlicesDF["pixelScaleNm"] = np.abs(this)

    # MASK THE NON-FINITE AND FLAGGED BAD PIXELS. COSMIC RAYS ARE REJECTED LATER BY THE RESIDUAL CLIP OF THE EXTRACTION
    fluxRawMask = _non_finite_or_bad_pixel_mask(fluxRaw, bpMask)

    # FAIL SAFE FOR BAD WAVELENGTH VALUES - SOME ODD WAVELENGTHS FROM DISPERSION SOLUTION CAN CAUSE PROBLEMS WITH PROFILE FITTING
    wlMask = wavelength.copy()
    wlMask[wlMask > 0] = 3
    wlMask[wlMask < 0.1] = 1
    wlMask[wlMask > 2] = 0
    wavelengthMasked = np.ma.array(wavelength, mask=wlMask)
    wavelengthMasked = sigma_clip(
        wavelengthMasked,
        sigma_lower=1,
        sigma_upper=1,
        maxiters=3,
        cenfunc="mean",
        stdfunc="std",
        axis=1,
    )

    orderRectifiedImages["mask"] = fluxRawMask | (wlMask.astype(bool))

    # IF THERE IS MORE THAN 1 PIXEL MASKED IN THE CROSS-DISPERSION DIRECTION, THEN FLAG THE ENTIRE COLUMN AS BAD
    fullColumnMaskFlags = np.sum(orderRectifiedImages["mask"], axis=1)
    # fullColumnMaskFlags = fullColumnMaskFlags > 1
    # orderRectifiedImages["mask"][fullColumnMaskFlags] = True
    crossDispersionSlicesDF["mask"] = [x for x in orderRectifiedImages["mask"].T]

    return crossDispersionSlicesDF, orderRectifiedImages


def fit_object_profile(
    crossDispersionSlicesDF,
    orderRectifiedImages,
    slitHalfLength,
    clippingSigma,
    clippingIterationLimit,
    hornePolyOrder,
    axisB,
    order,
    debug,
    plt,
):
    """*fit the object profile of one order along the dispersion axis, row by row*

    **Key Arguments:**

    - ``crossDispersionSlicesDF`` -- the order's cross-dispersion slices dataframe. Gains an ``objectProfile`` column
    - ``orderRectifiedImages`` -- the order's rectified images. Gains the ``objectProfile`` and ``unsupported`` layers
    - ``slitHalfLength`` -- half-length of the extraction aperture in detector pixels
    - ``clippingSigma`` -- sigma used to clip outliers when fitting the object profile
    - ``clippingIterationLimit`` -- iteration limit for the profile clipping
    - ``hornePolyOrder`` -- order of the polynomial fitted to each slit row along the dispersion axis
    - ``axisB`` -- the cross-dispersion axis
    - ``order`` -- the order number
    - ``debug`` -- plot each row's fit. Default *False*
    - ``plt`` -- matplotlib pyplot module

    **Return:**

    - ``crossDispersionSlicesDF`` -- the slices dataframe with the object profile added
    - ``orderRectifiedImages`` -- the rectified images with the object profile added
    - ``capRows`` -- a ``profile_clip_cap_rows`` count of the slit rows that stopped at ``clippingIterationLimit`` while
      still clipping: ``refitted`` to the surviving points, or ``kept`` at their last fit because too few points
      survived. Its ``zeroed`` count is the slit rows that held no more points than ``hornePolyOrder`` at the first
      fit and got a zero profile, and a row that falls to that limit on a later pass keeps its last valid fit. The
      function itself logs nothing, since a message per row would fire thousands of times
    """
    import numpy as np
    from astropy.stats import sigma_clip

    crossSlitProfiles = []
    # SLIT ROWS THAT STOPPED AT THE CLIPPING ITERATION LIMIT WHILE STILL CLIPPING
    refittedRows = 0
    keptRows = 0
    # SLIT ROWS WITH TOO FEW POINTS FOR THE POLYNOMIAL ORDER AT THE FIRST FIT, GIVEN A ZERO PROFILE
    zeroedRows = 0

    shape = orderRectifiedImages["fluxRaw"].shape
    ww = shape[1]
    ss = shape[0]

    fluxRawMasked = np.ma.masked_array(orderRectifiedImages["fluxRaw"], mask=orderRectifiedImages["mask"])
    # RETURN THE SUM OF THE ARRAY ELEMENTS OVER THE GIVEN AXIS. MASKED ELEMENTS ARE SET TO 0 INTERNALLY.
    fluxRawMaskedSum = fluxRawMasked.sum(axis=0)

    ## THIS IS THE NORMALISED FLUX USED FOR FITTING THE DISPERSION PROFILES - THIS IS THE FRACTIONAL FLUX IN HORNE 1986 PAPER
    fluxRawNormalisedMasked = fluxRawMasked / fluxRawMaskedSum[np.newaxis, :]

    dispersionAxisPixelsOrignal = range(0, ww)

    # DETERMINE LOW-ORDER POLYNOMIALS FOR FITTING THE PROFILE ALONG THE WAVELENGTH AXIS
    for slitPixelIndex in range(0, ss):
        iteration = 0
        clipped_count = 1

        fractions = fluxRawNormalisedMasked[slitPixelIndex, :]
        dispersionAxisPixels = np.ma.masked_array(range(0, ww), mask=fractions.mask)

        mask = orderRectifiedImages["mask"][slitPixelIndex, :]

        # fractions MAY STILL CONTAIN BAD-PIXEL/CRHs SO DROP PIXELS MASKED IN STEP 1 ABOVE
        a = [fractions, dispersionAxisPixels]
        fractions, dispersionAxisPixels = [np.ma.compressed(np.ma.masked_array(i, mask)) for i in a]

        coeff = []

        # STOP AT THE ITERATION LIMIT, OR AS SOON AS A PASS CLIPS NOTHING (A FURTHER PASS WOULD REPEAT THE SAME FIT)
        isFitCutShort = False
        while (iteration < clippingIterationLimit) and (clipped_count > 0):
            # A ROW WITH NO MORE POINTS THAN THE POLYNOMIAL ORDER CANNOT BE FITTED. ON THE FIRST PASS IT GETS A ZERO
            # PROFILE; ON A LATER PASS IT KEEPS THE LAST VALID COEFFICIENTS
            if len(dispersionAxisPixels) <= hornePolyOrder:
                # ROWS WITH ZERO USABLE POINTS ARE NOT COUNTED: FULLY MASKED OR OFF-ORDER ROWS ARE ROUTINE
                if iteration == 0 and len(dispersionAxisPixels):
                    zeroedRows += 1
                isFitCutShort = True
                break
            # FIT A POLYNOMIAL TO THE FRACTIONAL FLUXES
            coeff = np.polyfit(dispersionAxisPixels, fractions, deg=hornePolyOrder)
            residuals = fractions - np.polyval(coeff, dispersionAxisPixels)
            passCount = len(fractions)

            # REMOVE REMAINING OUTLIERS
            masked_residuals = sigma_clip(
                residuals,
                sigma_lower=clippingSigma,
                sigma_upper=clippingSigma,
                maxiters=1,
                cenfunc="mean",
                stdfunc="std",
            )
            # REDUCE ARRAYS TO NON-MASKED VALUES
            a = [fractions, dispersionAxisPixels]
            fractions, dispersionAxisPixels = [
                np.ma.compressed(np.ma.masked_array(i, masked_residuals.mask)) for i in a
            ]
            clipped_count = passCount - len(fractions)
            iteration = iteration + 1

        # A CAP EXIT WITH POINTS STILL BEING CLIPPED LEAVES COEFFICIENTS THAT INCLUDE THE POINTS JUST REJECTED.
        # REFIT ONLY WHEN THE SURVIVORS CONSTRAIN EVERY COEFFICIENT; OTHERWISE KEEP THE LAST FIT
        if len(coeff) and clipped_count > 0 and not isFitCutShort:
            if len(dispersionAxisPixels) > hornePolyOrder:
                coeff = np.polyfit(dispersionAxisPixels, fractions, deg=hornePolyOrder)
                refittedRows += 1
            else:
                keptRows += 1

        # GENERATE THE FINAL FITTING PROFILE FOR THIS SLIT POSITION
        if len(coeff):
            profile = np.polyval(coeff, dispersionAxisPixelsOrignal)
            profile[profile < 0] = 0
        else:
            profile = np.zeros_like(dispersionAxisPixelsOrignal)
        crossSlitProfiles.append(profile)

        if debug:
            import matplotlib
            import matplotlib.pyplot as plt

            matplotlib.use("MacOSX")
            plt.scatter(dispersionAxisPixels, fractions, alpha=0.2)
            plt.plot(dispersionAxisPixelsOrignal, profile, color="red")
            plt.title(f"Fitted Profile for Order {order}")
            plt.ylim([-1, 1])
            plt.show()

    crossSlitProfiles = np.array(crossSlitProfiles)
    transposedProfiles = crossSlitProfiles.tolist()
    crossDispersionProfile = np.array([np.array(t) for t in transposedProfiles])

    # OFF-ORDER PIXELS (NON-FINITE FLUX) CANNOT HOLD OBJECT FLUX, BUT THEIR EXTRAPOLATED
    # ROW POLYNOMIALS WOULD TAKE PROFILE WEIGHT FROM THE ON-ORDER ROWS.
    # ISOLATED MASKED PIXELS (CRHs, BAD PIXELS) IN WELL-SAMPLED ROWS KEEP THEIR WEIGHT
    # SO HORNE CORRECTS FOR THEIR MISSING FLUX. MASKED PIXELS IN ROWS WITH SPARSE LOCAL
    # SUPPORT (E.G. OBJECT ON THE SLIT EDGE) GET NO WEIGHT: THEIR ROW POLYNOMIAL IS AN
    # UNCONSTRAINED EXTRAPOLATION THAT WOULD INFLATE THE FLUX RESCALING.
    # THIS ASSUMES ON-ORDER BAD PIXELS ARRIVE FINITE AND FLAGGED IN THE MASK, NOT AS NaN
    unsupported = _unsupported_pixel_mask(orderRectifiedImages["fluxRaw"], orderRectifiedImages["mask"])
    crossDispersionProfile[unsupported] = 0
    orderRectifiedImages["unsupported"] = unsupported

    crossDispersionProfileSums = np.array([x.sum() for x in crossDispersionProfile.T])
    # A COLUMN WITH NO ON-ORDER WEIGHT NORMALISES TO NaN AND IS DROPPED BY compute_extractions
    with np.errstate(divide="ignore", invalid="ignore"):
        orderRectifiedImages["objectProfile"] = crossDispersionProfile / crossDispersionProfileSums[np.newaxis :]
    crossDispersionSlicesDF["objectProfile"] = [x for x in orderRectifiedImages["objectProfile"].T]

    return crossDispersionSlicesDF, orderRectifiedImages, profile_clip_cap_rows(refittedRows, keptRows, zeroedRows)


def _unsupported_pixel_mask(fluxRaw, mask):
    """*flag pixels that cannot hold object flux or whose row profile is an unconstrained extrapolation*

    **Key Arguments:**

    - ``fluxRaw`` -- the rectified flux array (rows are slit positions, columns are wavelength). Off-order pixels
      are non-finite
    - ``mask`` -- the boolean bad-pixel mask, True where a pixel is masked

    **Return:**

    - ``unsupported`` -- boolean array, True where the pixel is non-finite or is masked in a slit row with sparse
      local usable pixels
    """
    import numpy as np
    from scipy.ndimage import uniform_filter1d

    isFinite = np.isfinite(fluxRaw)
    usable = ~mask & isFinite
    # FRACTION OF USABLE PIXELS IN A WINDOW ALONG THE DISPERSION AXIS, MEASURED IN EACH SLIT ROW
    localSupport = uniform_filter1d(usable.astype(float), size=PROFILE_SUPPORT_WINDOW, axis=1, mode="nearest")
    return ~isFinite | (mask & (localSupport < PROFILE_MIN_LOCAL_SUPPORT))


def _slit_edge_truncated_columns(fluxRaw, mask, unsupported):
    """*flag wavelength columns where the object is cut off by the slit edge*

    A column is truncated when the unsupported rows touch the top or bottom of the window and the nearest supported
    row still holds a large share of the column's peak flux, i.e. the object continues beyond the usable slit.

    **Key Arguments:**

    - ``fluxRaw`` -- the rectified flux array (rows are slit positions, columns are wavelength)
    - ``mask`` -- the boolean bad-pixel mask, True where a pixel is masked
    - ``unsupported`` -- boolean array from ``_unsupported_pixel_mask``

    **Return:**

    - ``truncated`` -- boolean array with one value per wavelength column
    """
    import numpy as np

    rowCount = fluxRaw.shape[0]
    columnIndex = np.arange(fluxRaw.shape[1])
    usable = ~mask & np.isfinite(fluxRaw)
    usableFlux = np.where(usable, fluxRaw, np.nan)
    peak = np.max(np.where(usable, fluxRaw, -np.inf), axis=0)

    # NEAREST ROW WITH USABLE FLUX TO THE TOP AND BOTTOM EDGES OF THE WINDOW (AN ISOLATED MASKED
    # PIXEL IN A WELL-SAMPLED ROW IS SUPPORTED BUT HAS NO FLUX TO COMPARE, SO LOOK PAST IT)
    supported = usable & ~unsupported
    hasSupport = supported.any(axis=0)
    firstSupported = np.argmax(supported, axis=0)
    lastSupported = rowCount - 1 - np.argmax(supported[::-1], axis=0)

    threshold = SLIT_EDGE_PEAK_FRACTION * peak
    with np.errstate(invalid="ignore"):
        topSpill = unsupported[0] & (usableFlux[firstSupported, columnIndex] >= threshold)
        bottomSpill = unsupported[-1] & (usableFlux[lastSupported, columnIndex] >= threshold)
    return hasSupport & (peak > 0) & (topSpill | bottomSpill)


def read_slit_end_margin_arcsec(recipeSettings: Mapping) -> float | None:
    """*read the margin (arcsec) that a flux standard's object must keep from a usable slit end*

    **Key Arguments:**

    - ``recipeSettings`` -- the recipe settings dictionary, with the arm's values merged in

    **Return:**

    - ``marginArcsec`` -- the setting, or *None* when the key is absent or *null*, which switches the check off

    **Raises:**

    - ``ValueError`` -- if the setting is not a finite number above 0

    **Usage:**

    ```python
    marginArcsec = read_slit_end_margin_arcsec(self.recipeSettings)
    ```
    """
    import math

    margin = recipeSettings.get(SLIT_END_MARGIN_SETTING)
    if margin is None:
        return None
    if isinstance(margin, bool) or not isinstance(margin, (int, float)) or not math.isfinite(margin) or margin <= 0:
        raise ValueError(
            f"The `{SLIT_END_MARGIN_SETTING}` setting must be null or a finite number above 0, not {margin!r}"
        )
    return float(margin)


def _non_finite_or_bad_pixel_mask(fluxRaw, bpMask):
    """*mask the non-finite pixels and every pixel flagged in the bad-pixel mask*

    Cosmic rays are not clipped here. The residual clip in ``compute_extractions`` rejects them.

    **Key Arguments:**

    - ``fluxRaw`` -- the rectified order flux (rows are slit positions, columns are wavelength)
    - ``bpMask`` -- the rectified bad-pixel mask, nonzero where a pixel is flagged. It is not modified

    **Return:**

    - ``mask`` -- a new boolean array, True where the flux is NaN or infinite or the pixel is flagged
    """
    import numpy as np

    return ~np.isfinite(fluxRaw) | (bpMask != 0)
