"""
*Combine the order-merged extractions of the nod positions or cycles of a recipe into one spectrum*

Author
: David Young

Date Created
: November 23, 2026
"""

from __future__ import annotations

import math
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils import keyword_lookup
from soxspipe.commonutils.barycentric_correction import with_soxs_velocity_cards
from soxspipe.commonutils.instrument_identifier import SOXS_INSTRUMENT, settings_instrument
from soxspipe.commonutils.log_wavelength_grid import grid_index, grid_step_kms, grid_wavelength
from soxspipe.commonutils.on_target_frames import without_pointing
from soxspipe.commonutils.qual_bits import QUAL_COLUMN, QUAL_NO_DATA, QUAL_STACK_REJECTED, no_data_mask
from soxspipe.commonutils.response_basis import dispersion_binning
from soxspipe.commonutils.spectrum_ascii import write_angstrom_ascii
from soxspipe.commonutils.spectrum_columns import (
    error_counts,
    require_error_column,
    variance_counts,
)
from soxspipe.commonutils.spectrum_names import SPECTRUM_ASCII_LABEL, SPECTRUM_SUFFIX, SPECTRUM_TABLE_LABEL
from soxspipe.commonutils.toolkit import utcnow_string
from soxspipe.commonutils.wavelength_keywords import with_merged_spectrum_cards

from .rectified_2d_output import rectified_2d_output

if TYPE_CHECKING:
    import numpy as np
    import pandas as pd

# UP TO THIS MANY SPECTRA, THE MEDIAN IS THE MEAN, SO ITS VARIANCE IS SUM(VAR) / N**2
MEDIAN_IS_MEAN_MAX_SPECTRA = 2

# THE FAILURE OF A STANDARD STAR WITH NO OBJECT TRACE, WHERE ONLY A BOXCAR COULD BE EXTRACTED
NO_TRACE_STANDARD_MESSAGE = (
    "No object trace was found in the standard-star frame, so no response curve was made. "
    "The spectrum is a robust boxcar extraction; check the pointing and conditions."
)
# THE FAILURE OF A STANDARD STAR WHOSE OBJECT SPILLS OVER THE SLIT EDGE, SO ITS RESPONSE CURVE IS WRONG (DY-802)
SLIT_EDGE_STANDARD_MESSAGE = (
    "The standard star spills over the slit edge, so this recipe and its response curve are flagged "
    "as failed and will not be used to flux-calibrate other frames."
)
# THE FAILURE OF A STANDARD STAR WHOSE OBJECT COMES WITHIN THE SLIT-END MARGIN OF A USABLE SLIT END (DY-2509). THE
# MARGIN ALLOWS FOR THE SLIT IMAGE MOVING ALONG THE SLIT WITH THE ROTATOR, WHICH THE ROTATOR-0 FLAT AND 2D MAP DO NOT
# SHOW
NEAR_SLIT_EDGE_STANDARD_MESSAGE = (
    "The centre of the standard star is within the slit-end margin of a usable slit end. The slit image moves with "
    "the rotator, so the slit end of the rotator-0 flat can lie under the star. The margin is the "
    "`slit-end-margin-arcsec` setting. This recipe and its response curve are flagged as failed and will not be used "
    "to flux-calibrate other frames."
)
# THE QC NAMES THAT THE SLIT-EDGE FAILURES ARE STORED UNDER, SO `error_message` NAMES THE CHECK THAT FAILED THE RECIPE
SLIT_EDGE_QC_MESSAGE = f"N ORDERS SLIT EDGE: {SLIT_EDGE_STANDARD_MESSAGE}"
NEAR_SLIT_EDGE_QC_MESSAGE = f"N ORDERS NEAR SLIT EDGE: {NEAR_SLIT_EDGE_STANDARD_MESSAGE}"
# THE LARGE-N VARIANCE OF THE MEDIAN OF GAUSSIAN SAMPLES IS THIS FACTOR TIMES THE VARIANCE OF THEIR MEAN
MEDIAN_VARIANCE_FACTOR = math.pi / 2
# X-SHOOTER, WHICH KEEPS LINEAR GRIDS, GROUPS THE BINS OF A STACK BY THEIR WAVELENGTH TO THIS MANY DECIMALS (NM)
LINEAR_GRID_GROUPING_DECIMALS = 4
# THE INPUT WAVELENGTHS OF A SOXS STACK ARE GRID POINTS ALREADY. ONE THAT IS FARTHER FROM ITS GRID POINT THAN THIS
# (RELATIVE) WAS MADE ON ANOTHER GRID, SUCH AS ONE WITH A DIFFERENT BINNING
GRID_POINT_TOLERANCE = 1.0e-6


def median_stack_variance(spectra: pd.DataFrame, groupKeys: np.ndarray) -> pd.Series:
    """*the variance of the per-bin median of a set of stacked spectra*

    A row contributes to its bin when it has a flux, as for the flux median, so N is counted per bin. For N <= 2 the
    median is the mean and the variance is sum(var) / N**2. For larger N it is (pi / 2) * mean(var) / N, the large-N
    variance of the median of Gaussian samples. The variance is NaN where no row contributes, or where a contributing
    row has no variance.

    **Key Arguments:**

    - ``spectra`` -- the concatenated spectra (dataframe) with ``FLUX_COUNTS`` and ``ERR_COUNTS`` (``VARIANCE`` for an
      X-Shooter spectrum)
    - ``groupKeys`` -- the key of the bin of each row of ``spectra``, in the order of its rows: the integer bin index on
      the log-wavelength grid for SOXS, the rounded wavelength for X-Shooter

    **Return:**

    - ``variance`` -- the variance of the median in each bin (series indexed by the group key, sorted ascending)

    **Usage:**

    ```python
    variance = median_stack_variance(mergedDataframe, groupKeys)
    ```
    """
    import numpy as np
    import pandas as pd

    # WORK ON PLAIN FLOAT ARRAYS IN FRESH SERIES. COPYING THE FRAME CONSOLIDATES ITS ASTROPY QUANTITY COLUMNS,
    # WHICH FAILS ON THEIR MIXED UNITS, AND CONCATENATED SPECTRA REPEAT INDEX LABELS, WHICH BREAKS ALIGNMENT
    flux = np.asarray(spectra["FLUX_COUNTS"].to_numpy(), dtype=np.float64)
    contributing = pd.Series(~np.isnan(flux))
    variance = pd.Series(variance_counts(spectra)).where(contributing)
    byBin = pd.Series(np.asarray(groupKeys))
    contributorCount = contributing.groupby(byBin).sum()
    hasMissingVariance = (contributing & variance.isna()).groupby(byBin).any()
    varianceSum = variance.groupby(byBin).sum(min_count=1).mask(hasMissingVariance)
    meanVariance = varianceSum / contributorCount**2
    medianVariance = MEDIAN_VARIANCE_FACTOR * (varianceSum / contributorCount) / contributorCount
    return meanVariance.where(contributorCount <= MEDIAN_IS_MEAN_MAX_SPECTRA, medianVariance)


class extraction_stacking(rectified_2d_output):
    """
    Mixin that gives a recipe `stack_extractions`, which combines per-position or per-cycle extractions.

    The nod recipe combines its cycles with it. The stare recipe, reducing a nodding SOF in stare mode, combines the
    extractions of the A and B stacks with it. The recipe supplies ``log``, ``recipeName``, ``productStem``,
    ``settings``, ``arm``, ``qc``, ``productDir``, ``masterHeaderFrame``, ``add_product`` and ``update_fits_keywords``.
    It may also set ``onTargetFrames``, the on-target frames of the product, which give the merged spectrum its
    frame-accounting cards (DY-2356). The rectified 2D spectrum of the final science spectrum comes from
    ``rectified_2d_output`` (DY-2367).
    """

    # THE ON-TARGET FRAMES THAT REACH THE PRODUCT BEING WRITTEN, OR None WHEN THE RECIPE HAS NOT BUILT THE LIST. AN
    # IMMUTABLE DEFAULT, REBOUND (NEVER MUTATED) AS FRAMES LEAVE THE LIST
    onTargetFrames = None

    # THE PATH TO THE DISP_TAB THE RECIPE REDUCED ITS FRAMES WITH, OR None WHEN IT HAS NOT FOUND ONE. IT GIVES THE
    # MERGED SPECTRUM ITS LAMRMS, LAMNLIN AND SPEC_ERR CARDS (DY-2358)
    dispMap = None

    # THE barycentric_correction APPLIED TO THE FINAL SCIENCE SPECTRUM, OR None WHEN NONE WAS (A STANDARD STAR,
    # X-SHOOTER, OR A SPECTRUM WITH NO TARGET POSITION). THE 2D SPECTRUM SCALES ITS WAVELENGTH AXIS BY ITS
    # ``wavelengthFactor`` (DY-2361)
    barycentricCorrection = None

    def _read_order_level_factors(self, responseFunctionPath: str | bool, arm: str) -> None:
        """*read the order-level factors and curves of the response the recipe located, for its science extractions*

        Sets ``self.orderLevelFactors`` (DY-2485, see ``order_join_levels.response_order_level_factors``) and
        ``self.orderCurves`` (DY-2717, see ``order_blaze_curves.response_order_curves``).

        **Key Arguments:**

        - ``responseFunctionPath`` -- the path to the response table, or *False* when the SOF has none
        - ``arm`` -- the arm the frames were taken with
        """
        from soxspipe.commonutils.order_blaze_curves import response_order_curves
        from soxspipe.commonutils.order_join_levels import response_order_level_factors

        self.orderLevelFactors = response_order_level_factors(responseFunctionPath, self.settings, arm, self.log)
        self.orderCurves = response_order_curves(responseFunctionPath, self.settings, arm, self.log)

    def _slit_end_margin_arcsec(self, buildsResponse: bool) -> float | None:
        """*the slit-end margin (arcsec) that an extraction must keep, or None when it keeps none (DY-2509)*

        Only the flat-fielded extraction of a flux standard that builds a response curve keeps a margin. A science
        extraction never does, whatever the recipe settings hold.

        **Key Arguments:**

        - ``buildsResponse`` -- True for the flat-fielded extraction of a standard star that builds a response curve

        **Return:**

        - ``marginArcsec`` -- the ``slit-end-margin-arcsec`` setting of the recipe and arm, or *None* when it is off,
          absent, or the extraction is not that of a response-building standard
        """
        from soxspipe.commonutils.horne_extraction import read_slit_end_margin_arcsec

        return read_slit_end_margin_arcsec(self.recipeSettings) if buildsResponse else None

    def _is_standard_star(self) -> bool:
        """*check whether the SOF is a standard star, whose SOF gives one response curve*

        Every recipe has ``generateReponseCurve`` from ``base_recipe``. A ``-std`` recipe name is a standard star too.

        **Return:**

        - ``isStandard`` -- True for a standard star
        """
        return bool(self.generateReponseCurve or "-std" in self.recipeName)

    def _is_science_spectrum(self) -> bool:
        """*whether the recipe's final spectrum is a SOXS science spectrum, which takes the barycentric correction*

        A standard star stays topocentric, because its response is the calibration (ADR 0001). So does X-Shooter, whose
        code paths do not change.

        **Return:**

        - ``isScience`` -- *True* for a SOXS object spectrum, *False* for a standard star or X-Shooter
        """
        return self._is_soxs() and not self._is_standard_star()

    def _barycentre_science_spectrum(self, spectrumPath: str | None = None, *, isFinal: bool = True) -> None:
        """*shift the wavelengths of the final science spectrum to the barycentric frame, after flux calibration*

        The flux calibration measures the response and the extinction on the observed wavelengths, so the shift is the
        last change to the spectrum. A standard star, X-Shooter, a spectrum that is not final, and a spectrum with no
        target position or time are left topocentric. The velocity that was applied is kept in
        ``barycentricCorrection`` for the 2D spectrum (DY-2361). Updates ``self.barycentricCorrection``.

        **Key Arguments:**

        - ``spectrumPath`` -- the path to the final merged spectrum. Default *None*, which is
          ``<SOF stem>_SPECTRUM.fits`` under the current filename template
        - ``isFinal`` -- *False* for a spectrum that is not the final one of its SOF, such as the ``_F<n>`` spectrum of
          one stare frame, which stays topocentric. Default *True*
        """
        from soxspipe.commonutils.barycentric_correction import apply_barycentric_correction

        self.barycentricCorrection = None
        if not isFinal or not self._is_science_spectrum():
            return
        if spectrumPath is None:
            spectrumPath = f"{self.productDir}/{self.filenameTemplate.replace('.fits', SPECTRUM_SUFFIX + '.fits')}"
        self.barycentricCorrection = apply_barycentric_correction(spectrumPath, self.onTargetFrames, self.log)

    def _merged_spectrum_header(self, header: Any = None) -> Any:
        """*the header of the merged spectrum: a frame header with the frame-accounting, target and wavelength cards*

        ``stack_extractions`` stamps ``masterHeaderFrame`` with every raw frame of the recipe, so the calibrated
        spectrum lists them all. The header of one input frame lists the raw frames of its own cycle only, or none. The
        cards go on a copy, because flux calibration and the response divide the counts by the exposure time of one
        frame, which is the ``EXPTIME`` of the master header. With no on-target list the copy has only its pointing
        ``RA`` and ``DEC`` removed. The wavelength-calibration and resolution cards are added either way (DY-2358). So
        is ``SPEC_SYE``, the largest ``SKY SHIFT O<n> ERR`` in the recipe's QC table (DY-2359).

        **Key Arguments:**

        - ``header`` -- the header to stamp. Default *None*, the header of ``masterHeaderFrame``

        **Return:**

        - ``header`` -- a stamped copy of the header, with the frame-accounting and target position cards when there is
          an on-target list, and ``SPEC_RES``, ``LAMRMS``, ``LAMNLIN``, ``SPEC_ERR`` and ``SPEC_SYE`` where they can be
          computed
        """
        kw = keyword_lookup(log=self.log, settings=self.settings).get
        return with_merged_spectrum_cards(
            self.masterHeaderFrame.header if header is None else header,
            self.onTargetFrames,
            self.dispMap,
            self.arm,
            kw,
            self.settings,
            self.log,
            self.qc,
        )

    def _is_soxs(self) -> bool:
        """*whether the recipe reduces SOXS data, whatever the case of the ``instrument`` setting*

        **Return:**

        - ``isSoxs`` -- *True* for SOXS, *False* for X-Shooter, which keeps its linear grids
        """
        return settings_instrument(self.settings) == SOXS_INSTRUMENT

    def _stack_grid_step_kms(self) -> float | None:
        """*the log-wavelength step of the grid the spectra to stack sit on (km/s), or *None* for X-Shooter*

        It is the step of the arm per unbinned pixel times the binning of the frames, as the merge used (DY-2348).

        **Return:**

        - ``stepKms`` -- the step per bin, or *None* when the instrument has no log-wavelength grid
        """
        if not self._is_soxs():
            return None
        kw = keyword_lookup(log=self.log, settings=self.settings).get
        binning = dispersion_binning(self.masterHeaderFrame.header, self.arm, kw)
        return grid_step_kms(self.detectorParams, binning)

    def _median_by_bin(self, mergedDataframe: pd.DataFrame) -> pd.DataFrame:
        """*the median of each column of the concatenated spectra in each bin, with the variance of that median*

        A SOXS bin is the integer index on the log-wavelength grid of the arm, and its ``WAVE`` is the grid wavelength
        of the index. An X-Shooter bin is the wavelength rounded to 4 decimals. The frame is not changed.

        **Key Arguments:**

        - ``mergedDataframe`` -- the concatenated spectra (dataframe) with ``WAVE`` as plain floats in nm, and a
          ``ERR_COUNTS`` (``VARIANCE`` for X-Shooter)

        **Return:**

        - ``medians`` -- one row per bin, sorted by wavelength, with ``WAVE`` and the median of every other column,
          except the error column, which is the error (SOXS) or variance (X-Shooter) of the median (see
          ``median_stack_variance``). A bin that no row contributes to holds 0 in every column but ``SNR``

        **Raises:**

        - ``ValueError`` -- if a SOXS wavelength is not on the log-wavelength grid of the stack, which happens when the
          spectra were merged with another binning than the one the stack reads
        """
        import numpy as np

        waves = mergedDataframe["WAVE"].to_numpy(dtype=float)
        stepKms = self._stack_grid_step_kms()
        if stepKms is None:
            groupKeys = np.round(waves, LINEAR_GRID_GROUPING_DECIMALS)
        else:
            groupKeys = grid_index(waves, stepKms)
            if not np.allclose(grid_wavelength(groupKeys, stepKms), waves, rtol=GRID_POINT_TOLERANCE, atol=0.0):
                raise ValueError(
                    f"The wavelengths to stack are not on the {stepKms:.3f} km/s log-wavelength grid the binning of "
                    "the master header gives, so the spectra were merged with another binning. Please check the "
                    "binning cards of the frames."
                )
        isNoData = no_data_mask(mergedDataframe)
        hasQual = QUAL_COLUMN in mergedDataframe.columns
        # A ROW CONTRIBUTES TO ITS BIN WHEN IT HAS DATA AND, FOR A SPECTRUM WITH A QUAL COLUMN, A FINITE FLUX. THIS ONE
        # MASK GIVES THE QUAL BITS, THE CONTRIBUTOR COUNT AND THE BINS THAT NO SPECTRUM CONTRIBUTES TO
        isContributing = ~isNoData
        if hasQual:
            isContributing &= np.isfinite(np.asarray(mergedDataframe["FLUX_COUNTS"].to_numpy(), dtype=np.float64))
        # A ROW WITH NO DATA HOLDS 0, WHICH WOULD PULL THE MEDIAN DOWN. IT STAYS OUT OF THE MEDIAN AND THE VARIANCE
        contributors = mergedDataframe.loc[~isNoData].drop(columns=[QUAL_COLUMN] if hasQual else [])
        contributorKeys = groupKeys[~isNoData]
        medians = contributors.groupby(by=contributorKeys).median()
        # EVERY BIN OF THE INPUT KEEPS ITS ROW. A BIN WITH NO CONTRIBUTOR HAS NO DATA IN ANY SPECTRUM
        binKeys = np.unique(groupKeys)
        medians = medians.reindex(binKeys)
        binPosition = np.searchsorted(binKeys, groupKeys)
        contributorCount = np.bincount(binPosition[isContributing], minlength=len(binKeys))
        hasNoContributor = contributorCount == 0
        zeroColumns = [name for name in medians.columns if name != "SNR"]
        medians.loc[hasNoContributor, zeroColumns] = 0.0
        if hasQual:
            medians.insert(
                list(mergedDataframe.columns).index(QUAL_COLUMN),
                QUAL_COLUMN,
                self._combined_qual(mergedDataframe, binPosition, isContributing, contributorCount),
            )
        medians = medians.reset_index(drop=True)
        medians["WAVE"] = binKeys if stepKms is None else grid_wavelength(binKeys, stepKms)
        # THE FLUX IS THE MEDIAN, BUT THE MEDIAN OF THE INPUT ERRORS IS THE ERROR OF ONE SPECTRUM, NOT OF THE STACK
        # KEEP THE EXTRACTION'S FLOAT32 ERROR COLUMN TYPE; INTEGER OR FLOAT64 INPUT GIVES FLOAT64
        isSoxs = self._is_soxs()
        errorName = require_error_column(mergedDataframe.columns, isSoxs)
        errorType = np.promote_types(np.asarray(mergedDataframe[errorName].to_numpy()).dtype, np.float32)
        stackVariance = median_stack_variance(contributors, contributorKeys).reindex(binKeys).to_numpy()
        stackVariance = np.where(hasNoContributor, 0.0, stackVariance).astype(errorType)
        # SOXS HOLDS THE ERROR (DY-2350): THE STACK IS COMBINED AS A VARIANCE, AND ITS ROOT IS WRITTEN
        medians[errorName] = np.sqrt(stackVariance) if isSoxs else stackVariance
        return medians

    @staticmethod
    def _combined_qual(
        mergedDataframe: pd.DataFrame,
        binPosition: np.ndarray,
        isContributing: np.ndarray,
        contributorCount: np.ndarray,
    ) -> np.ndarray:
        """*the ``QUAL`` bits of each bin of a stack*

        A bin takes every bit that a contributing row carries. A row contributes when it has data (no ``QUAL_NO_DATA``)
        and a finite flux, so a row with no data or a flux that is not finite passes none of its bits on. A bin that at
        least one row contributes to, but not every row, also has ``QUAL_STACK_REJECTED``: a stacked spectrum had a row
        there and left it out. A spectrum with no row in the bin is not rejected there, because each stacked spectrum
        has at most one row per bin (the merge writes one row per grid bin). A bin that no row contributes to has
        ``QUAL_NO_DATA`` alone.

        **Key Arguments:**

        - ``mergedDataframe`` -- the concatenated spectra, with a ``QUAL`` column
        - ``binPosition`` -- the position of the bin of each row in the sorted distinct bins
        - ``isContributing`` -- *True* for each row that contributes to its bin
        - ``contributorCount`` -- the number of contributing rows in each bin

        **Return:**

        - ``qual`` -- the integer bits of each bin
        """
        import numpy as np

        qual = np.asarray(mergedDataframe[QUAL_COLUMN], dtype=np.int64)
        combined = np.zeros(len(contributorCount), dtype=np.int64)
        np.bitwise_or.at(combined, binPosition[isContributing], qual[isContributing])
        rowCount = np.bincount(binPosition, minlength=len(contributorCount))
        combined[contributorCount < rowCount] |= QUAL_STACK_REJECTED
        combined[contributorCount == 0] = QUAL_NO_DATA
        return combined.astype(np.int32)

    def stack_extractions(self, dataFrameList, notFlattened=False, orderJoins=None):
        """*merge the extractions of the nodding cycles, or of the nod positions of a stare-mode nodding SOF*

        The spectra are grouped by bin and combined by their median, which is the mean for two spectra. A SOXS bin is
        its integer index on the log-wavelength grid of the arm, so no bin is split or merged by rounding, and the
        ``WAVE`` of the stack is the grid wavelength of the index (DY-2349). X-Shooter groups by the wavelength to 4
        decimals.

        **Key Arguments:**

        - ``dataFrameList`` -- a list of order-merged spectrum dataframes
        - ``notFlattened`` -- if True, the extraction was performed on non-flattened data and the products
          are written with a ``_NOTFLAT`` suffix. Default *False*
        - ``orderJoins`` -- the order joins the extraction reported. Default *None*

        **Return:**

        - ``stackedSpectrum`` -- the combined spectrum, as an astropy table
        - ``filePath`` -- the path the combined spectrum was written to

        **Usage:**

        ```python
        stackedSpectrum, filePath = soxs_nod.stack_extractions(
            [mergedSpectrumDF_A, mergedSpectrumDF_B], orderJoins=orderJoins)
        ```
        """
        self.log.debug("starting the ``stack_extractions`` method")

        import numpy as np
        import pandas as pd
        from astropy import units as u
        from astropy.table import Table

        from soxspipe.commonutils.fits_headers import set_header_card
        from soxspipe.commonutils.phase3 import PER_ARM_MODE, with_flux_calibration_cards, write_fits_table_to_disk
        from soxspipe.commonutils.specutils_calls import spectrum1d_quietly
        from soxspipe.commonutils.toolkit import (
            add_snr_efficiency_qcs,
        )

        postfix = "_NOTFLAT" if notFlattened else ""

        # AN EXTRACTION THAT FOUND NO OBJECT TRACE RETURNS NO SPECTRUM, AND WITH NONE TO STACK THERE IS NO PRODUCT
        if all(spectrum is None for spectrum in dataFrameList):
            where = (
                "in the offset frame of any cycle"
                if "offset" in self.recipeName
                else "in either nod position of any nodding cycle"
            )
            error = (
                f"No object trace was found {where}, so there is no extracted spectrum to stack. "
                "Please check that the object is in the slit and bright enough to be traced."
            )
            self.log.error(error)
            raise Exception(error)

        # MERGE THE PANDAS DATAFRAMES MERDGED_ORDERS_A AND MERGEDSPECTRUMDF_B INTO A SINGLE DATAFRAME, THEN
        # GROUP BY BIN AND TAKE THE MEDIAN OF EACH COLUMN

        merged_dataframe = pd.concat(dataFrameList)
        # PLAIN FLOATS IN NM. COPYING THE FRAME WOULD CONSOLIDATE ITS ASTROPY QUANTITY COLUMNS, WHICH FAILS ON THEIR
        # MIXED UNITS, SO THE CONCATENATED FRAME ITSELF TAKES THE FLOAT WAVELENGTHS
        merged_dataframe["WAVE"] = [float(x.value) for x in merged_dataframe["WAVE"]]
        groupedDataframe = self._median_by_bin(merged_dataframe)

        self.filenameTemplate = self.productStem + ".fits"

        # PREPARING THE HEADER
        kw = keyword_lookup(log=self.log, settings=self.settings).get

        # SELECTING HEADER A_MINUS_B (IS THIS THE SAME?)
        self.update_fits_keywords(frame=self.masterHeaderFrame)
        # THE NOT-FLATTENED SPECTRUM FEEDS THE RESPONSE ONLY, SO IT CARRIES NO FRAME ACCOUNTING
        # ITS HEADER IS THE MASTER HEADER WITHOUT THE POINTING RA AND DEC (DY-2357), BUT IT STILL HAS SPECSYS AND THE
        # VELOCITY CARDS, AS EVERY MERGED SPECTRUM DOES (RULE DY-2303, CODE DY-2361)
        if notFlattened:
            header = with_soxs_velocity_cards(
                without_pointing(self.masterHeaderFrame.header), self.onTargetFrames, self.settings, self.log
            )
        else:
            header = self._merged_spectrum_header()

        set_header_card(header, kw("PRO_TYPE"), "REDUCED")
        set_header_card(header, kw("PRO_CATG"), f"SCI_SLIT_FLUX_{self.arm}".upper())
        # THE STACK IS IN COUNTS. FLUX CALIBRATION REWRITES THE FILE WITH THE ABSOLUTE CARDS (DY-2357)
        header = with_flux_calibration_cards(header, isCalibrated=False)

        flux_orig = groupedDataframe["FLUX_COUNTS"].values * u.electron
        # THE RESULT IS UNUSED, BUT BUILDING IT VALIDATES THE GROUPED FLUX AND WAVELENGTH ARRAYS AGAINST EACH
        # OTHER AND RAISES WHEN THEY DISAGREE. DELETING IT WOULD REMOVE THAT CHECK.
        spectrum_orig = spectrum1d_quietly(  # noqa: F841
            flux=flux_orig,
            spectral_axis=groupedDataframe["WAVE"].values * u.nm,
            bin_specification="center",
        )

        with np.errstate(divide="ignore", invalid="ignore"):
            snr = groupedDataframe["FLUX_COUNTS"].values / error_counts(groupedDataframe)
        # A BIN WITH NO DATA HAS NO SNR, AS IN THE MERGE
        groupedDataframe["SNR"] = np.where(no_data_mask(groupedDataframe), np.nan, snr)

        # PREPARING THE HDU. WAVE IS A GRID POINT (SOXS) OR ROUNDED TO 4 DECIMALS (X-SHOOTER) BY THE GROUPING ABOVE.
        # ROUNDING IT TO 2 WOULD MOVE A LOG-GRID POINT BY UP TO HALF OF A BIN, SO ONLY THE LINEAR X-SHOOTER GRIDS KEEP
        # THE 2-DECIMAL WAVE (DY-2348). THE SOXS COUNTS KEEP THEIR FULL PRECISION AND ONLY SNR IS ROUNDED; X-SHOOTER
        # KEEPS ITS 3-DECIMAL COUNTS (DY-2350)
        roundingDecimals = [("SNR", 2)]
        if not self._is_soxs():
            roundingDecimals = [("WAVE", 2), ("FLUX_COUNTS", 3), *roundingDecimals, ("FLUX_DENSITY_COUNTS", 3)]
        for col, decimals in roundingDecimals:
            # ONLY A NOT-FLATTENED STACK HAS A FLUX DENSITY COLUMN (DY-1622)
            if col not in groupedDataframe.columns:
                continue
            # `decimals` IS BOUND IN A DEFAULT ARGUMENT SO THE LAMBDA CANNOT SEE A LATER LOOP VALUE. `.apply`
            # CALLS IT WITHIN THE SAME ITERATION, SO THIS CHANGES NOTHING; IT ONLY MAKES THAT EXPLICIT.
            groupedDataframe[col] = groupedDataframe[col].apply(lambda x, decimals=decimals: round(float(x), decimals))
        stackedSpectrum = Table.from_pandas(groupedDataframe, index=False)

        self.utcnow = utcnow_string()
        self.dateObs = header[kw("DATE_OBS")]

        self.qc = add_snr_efficiency_qcs(
            log=self.log,
            spectrumDF=groupedDataframe,
            qcTable=self.qc,
            orderJoins=orderJoins,
            recipeName=self.recipeName,
            dateObs=self.dateObs,
            arm=self.arm,
        )

        # WRITE PRODUCT TO DISK
        filename = self.filenameTemplate.replace(".fits", SPECTRUM_SUFFIX + postfix + ".fits")
        filePath = f"{self.productDir}/{filename}"

        write_fits_table_to_disk(
            log=self.log,
            settings=self.settings,
            header=header,
            tables=[stackedSpectrum],
            filePath=filePath,
            qc=self.qc,
            phase3=PER_ARM_MODE,
            extname="SPECTRUM",
        )

        self.add_product(
            productLabel=SPECTRUM_TABLE_LABEL,
            fileName=filename,
            filePath=filePath,
            productDesc="Table of the extracted, order-merged spectrum. All nodding cycles combined.",
            reductionDateUtc=self.utcnow,
            fileType="FITS",
            label="PROD",
        )

        # THE FLATTENED ASCII SPECTRUM IS WRITTEN AFTER FLUX CALIBRATION (SEE _write_ascii_spectrum). ONLY THE
        # NOT-FLATTENED STACK, WHICH IS NEVER FLUX CALIBRATED, GETS ITS ASCII FILE HERE
        if notFlattened:
            asciiFilename = filename.replace(".fits", ".txt")
            asciiFilePath = f"{self.productDir}/{asciiFilename}"
            write_angstrom_ascii(stackedSpectrum, asciiFilePath)
            self.add_product(
                productLabel=SPECTRUM_ASCII_LABEL,
                fileName=asciiFilename,
                filePath=asciiFilePath,
                productDesc="Ascii version of extracted source spectrum",
                reductionDateUtc=self.utcnow,
                fileType="TXT",
                label="PROD",
            )

        self.log.debug("completed the ``stack_extractions`` method")
        return stackedSpectrum, filePath


def combine_failures(current: bool | str, new: bool | str) -> bool | str:
    """*combine two failures of a recipe: a failure message wins over a bare* ``True``

    The first message wins over later ones, so the reason a recipe failed still reaches the database.

    **Key Arguments:**

    - ``current`` -- the combined failure so far: False, True or a message
    - ``new`` -- the next failure: False, True or a message

    **Return:**

    - ``failure`` -- the combined failure

    **Usage:**

    ```python
    forceFailure = combine_failures(forceFailure, frameFailure)
    ```
    """
    if isinstance(current, str):
        return current
    if isinstance(new, str):
        return new
    return current or new


def slit_edge_failure(
    log: Any, failure: bool | str, slitEdgeSpill: bool, nearSlitEdge: bool, nearSlitEdgeDetail: str = ""
) -> bool | str:
    """*combine the failure of a response curve with the slit-edge failures of a flux standard, and log each one*

    The result goes to ``clean_up(forceFail=...)``, which stores a message in ``error_message``. A slit-edge failure
    carries no flagged QC row, so its message, which names the QC, is the only record of why the recipe failed. When
    the response curve also failed with a message, the two are joined, so the stored message still names the slit-edge
    check (DY-2642).

    **Key Arguments:**

    - ``log`` -- logger. Each failed slit-edge check is logged as an error
    - ``failure`` -- the failure the response function reports: False, True or a message
    - ``slitEdgeSpill`` -- True when the object spills over the slit edge
    - ``nearSlitEdge`` -- True when the object is within the slit-end margin
    - ``nearSlitEdgeDetail`` -- where the object and the usable slit end are, added to the stored message of the margin
      check (see ``slit_end_margin.describe_near_slit_ends``). Default is an empty string, which adds nothing

    **Return:**

    - ``failure`` -- False when nothing failed, otherwise True or a message that names every failed check

    **Usage:**

    ```python
    forceFailure = slit_edge_failure(self.log, forceFailure, self.slitEdgeSpill, self.nearSlitEdge)
    ```
    """
    messages = []
    if slitEdgeSpill:
        log.error(SLIT_EDGE_STANDARD_MESSAGE)
        messages.append(SLIT_EDGE_QC_MESSAGE)
    if nearSlitEdge:
        log.error(NEAR_SLIT_EDGE_STANDARD_MESSAGE)
        messages.append(NEAR_SLIT_EDGE_QC_MESSAGE + (f" ({nearSlitEdgeDetail})" if nearSlitEdgeDetail else ""))
    slitEdgeFailure = "; ".join(messages) or False
    if isinstance(failure, str) and slitEdgeFailure:
        return f"{failure}; {slitEdgeFailure}"
    return combine_failures(failure, slitEdgeFailure)
