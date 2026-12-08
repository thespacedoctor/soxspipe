#!/usr/bin/env python
"""
*The recipe to generate a master dark frame*

Author
: David Young & Marco Landoni

Date Created
: January 27, 2020
"""

################# GLOBAL IMPORTS ####################

import os
import sys

from soxspipe.commonutils.distribution_qc import (
    HISTOGRAM_BINS,
    MASTER_SERIES_COLOUR,
    RAW_SERIES_COLOUR,
    STATS_TABLE_COLUMNS,
    STATS_TABLE_NOT_APPLICABLE,
    draw_distribution,
    finite_unmasked_pixels,
    format_statistic,
    histogram_bin_edges,
    require_pixels,
    save_distribution_plot,
)
from soxspipe.commonutils.toolkit import append_product, generic_quality_checks, utcnow_string

from .base_recipe import base_recipe

os.environ["TERM"] = "vt100"

# MOST BINS A HISTOGRAM IS WIDENED TO, SO A VERY HOT PIXEL CANNOT MAKE THE PLOT UNREADABLY LARGE
DARK_HISTOGRAM_MAX_BINS = 1000


def _cover_pixels(binEdges, *pixelSamples):
    """*widen histogram bin edges to hold every plotted pixel, keeping the bin width where the bin limit allows*

    The edges are returned unchanged if every pixel already lies inside them. A hot-pixel tail adds bins of the
    same width as the core bins, up to `DARK_HISTOGRAM_MAX_BINS`; past that limit the bins widen.

    **Key Arguments:**

    - ``binEdges`` -- the strictly increasing bin edges of the core of the distribution
    - ``pixelSamples`` -- the plotted pixel value arrays, each with at least one pixel

    **Return:**

    - ``binEdges`` -- evenly spaced edges that run from at most the lowest to at least the highest pixel
    """
    import numpy as np

    low = min(binEdges[0], *(float(np.min(pixels)) for pixels in pixelSamples))
    high = max(binEdges[-1], *(float(np.max(pixels)) for pixels in pixelSamples))
    if low == binEdges[0] and high == binEdges[-1]:
        return binEdges

    coreBinWidth = binEdges[1] - binEdges[0]
    binCount = int(np.clip(np.ceil((high - low) / coreBinWidth), HISTOGRAM_BINS, DARK_HISTOGRAM_MAX_BINS))
    return np.linspace(low, high, binCount + 1)


def dark_distribution_summary(
    rawPixels,
    frameRon,
    frameLevel,
    masterPixels,
    rawRon,
    masterRon,
    masterMedianFlux,
):
    """*summarise the raw and master dark pixel distributions for the QC plot*

    **Key Arguments:**

    - ``rawPixels`` -- the flux (e-) of the finite, unflagged pixels of the plotted raw frame, hot pixels included
    - ``frameRon`` -- the sigma-clipped standard deviation (e-) of the plotted raw frame
    - ``frameLevel`` -- the sigma-clipped mean flux level (e-) of the plotted raw frame, where the histogram is centred
    - ``masterPixels`` -- the flux (e-) of the unmasked master-dark pixels
    - ``rawRon`` -- the RAW RON QC value (e-). `None` if there were fewer than two raw frames
    - ``masterRon`` -- the MASTER RON QC value (e-)
    - ``masterMedianFlux`` -- the MDARK MEDIAN QC value (e-)

    **Return:**

    - ``summary`` -- dictionary with the keys `rawMean`, `rawMedian`, `masterMean`, `masterMedian`, `binEdges`
      and `statsTable`. The bin edges are the bias plot's (the frame level plus or minus five frame RONs), widened
      to hold every plotted pixel so the hot-pixel tail stays on the axes. `statsTable` is a dictionary with
      `columns` and `rows` (the plotted raw frame, the master dark, the RAW RON QC and the MDARK MEDIAN QC).
      Numbers are formatted to two decimal places. A QC that is not a pixel statistic of the plotted frame has a
      dash in the cells it does not fill

    Raises `ValueError` if either sample has no finite, unmasked pixels.

    **Usage:**

    ```python
    summary = dark_distribution_summary(rawPixels, frameRon, frameLevel, masterPixels, rawRon, masterRon, medianFlux)
    ```
    """
    import numpy as np

    require_pixels((("raw frame", rawPixels), ("master dark", masterPixels)), "dark")

    rawMean = float(np.mean(rawPixels))
    rawMedian = float(np.median(rawPixels))
    masterMean = float(np.mean(masterPixels))
    masterMedian = float(np.median(masterPixels))
    coreEdges = histogram_bin_edges(rawPixels, masterPixels, frameLevel, frameRon)
    notApplicable = STATS_TABLE_NOT_APPLICABLE

    statsTable = {
        "columns": list(STATS_TABLE_COLUMNS),
        "rows": [
            ["raw frame", format_statistic(rawMean), format_statistic(rawMedian), format_statistic(frameRon)],
            ["master dark", format_statistic(masterMean), format_statistic(masterMedian), format_statistic(masterRon)],
            ["RAW RON (QC)", notApplicable, notApplicable, format_statistic(rawRon)],
            ["MDARK MEDIAN (QC)", notApplicable, format_statistic(masterMedianFlux), notApplicable],
        ],
    }

    return {
        "rawMean": rawMean,
        "rawMedian": rawMedian,
        "masterMean": masterMean,
        "masterMedian": masterMedian,
        "binEdges": _cover_pixels(coreEdges, rawPixels, masterPixels),
        "statsTable": statsTable,
    }


def _draw_dark_distribution(ax, rawPixels, masterPixels, summary, arm, clipLimits, clipSigma):
    """*draw the raw and master dark histograms and statistics table onto `ax`, with the frame clipping limits marked*

    **Key Arguments:**

    - ``ax`` -- the matplotlib axes to draw on
    - ``rawPixels`` -- the plotted raw-frame pixel values (e-)
    - ``masterPixels`` -- the plotted master-dark pixel values (e-)
    - ``summary`` -- the dictionary returned by `dark_distribution_summary`
    - ``arm`` -- the arm name, used in the title
    - ``clipLimits`` -- the (lower, upper) flux limits (e-) the recipe clips each raw frame at. Pixels beyond them
      are masked and left out of the stack
    - ``clipSigma`` -- the clipping limit in standard deviations, used in the legend

    **Usage:**

    ```python
    fig, ax = plt.subplots()
    _draw_dark_distribution(ax, rawPixels, masterPixels, summary, "VIS", (lower, upper), 3)
    ```
    """
    series = (
        ("raw frame (earliest by MJD-OBS)", rawPixels, summary["rawMean"], summary["rawMedian"], RAW_SERIES_COLOUR),
        ("master dark", masterPixels, summary["masterMean"], summary["masterMedian"], MASTER_SERIES_COLOUR),
    )
    draw_distribution(
        ax,
        series,
        summary["binEdges"],
        summary["statsTable"],
        f"{arm} dark pixel-flux distribution (solid: mean, dotted: median)",
        limits=clipLimits,
        limitsLabel=f"frame clip limits ({clipSigma} sigma, masked beyond)",
    )


class soxs_mdark(base_recipe):
    """
    *The `soxs_mdark` recipe generates a master-dark frame used to remove flux attributed to the dark current from other frames.*

    **Key Arguments**

    - ``log`` -- logger
    - ``settings`` -- the settings dictionary
    - ``inputFrames`` -- input fits frames. Can be a directory, a set-of-files (SOF) file or a list of fits frame paths.
    - ``verbose`` -- verbose. True or False. Default *False*
    - ``overwrite`` -- overwrite the product file if it already exists. Default *False*
    - ``command`` -- the command called to run the recipe
    - ``debug`` -- debug mode. True or False. Default *False*
    - ``turnOffMP`` -- turn off multiprocessing. True or False. Default *False*. If True, multiprocessing will be turned off and the recipe will run in serial. This is useful for debugging.


    **Usage**

    ```python
    from soxspipe.recipes import soxs_mdark
    mdarkFrame = soxs_mdark(
        log=log,
        settings=settings,
        inputFrames=fileList,
        verbose=False,
        overwrite=False
    ).produce_product()
    ```
    """

    def __init__(
        self,
        log,
        settings=False,
        inputFrames=[],
        verbose=False,
        overwrite=False,
        command=False,
        debug=False,
        turnOffMP=False,
    ):
        # INHERIT INITIALISATION FROM  base_recipe
        super().__init__(
            log=log,
            settings=settings,
            inputFrames=inputFrames,
            overwrite=overwrite,
            recipeName="soxs-mdark",
            command=command,
            debug=debug,
            verbose=verbose,
            turnOffMP=turnOffMP,
        )
        self.log = log
        log.debug("instantiating a new 'soxs_mdark' object")
        self.inputFrames = inputFrames
        self.verbose = verbose
        # xt-self-arg-tmpx

        # INITIAL ACTIONS
        self._collect_input_frames()
        self._verify_and_announce_input_frames()
        self._sort_and_report_input_frames()

        # PREPARE THE FRAMES - CONVERT TO ELECTRONS, ADD UNCERTAINTY AND MASK
        # EXTENSIONS
        self.inputFrames = self.prepare_frames(save=self.settings["save-intermediate-products"])

        return

    def _collect_input_frames(self):
        """*convert the input files to a ccdproc image collection*

        Sets ``self.inputFrames`` and ``self.supplementaryInput``.
        """
        # CONVERT INPUT FILES TO A CCDPROC IMAGE COLLECTION (inputFrames >
        # imagefilecollection)
        from soxspipe.commonutils.set_of_files import set_of_files

        sof = set_of_files(
            log=self.log,
            settings=self.settings,
            inputFrames=self.inputFrames,
            ext=self.settings["data-extension"],
        )
        self.inputFrames, self.supplementaryInput = sof.get()

        return

    def _verify_and_announce_input_frames(self):
        """*verify the collected frames and report the result to the user*

        Sets ``self.imageType``, through ``verify_input_frames``.
        """
        # VERIFY THE FRAMES ARE THE ONES EXPECTED BY SOXS_MDARK - NO MORE, NO LESS.
        # PRINT SUMMARY OF FILES.
        self.log.print("# VERIFYING INPUT FRAMES")
        self.verify_input_frames()
        sys.stdout.flush()
        sys.stdout.write("\x1b[1A\x1b[2K")
        self.log.print("# VERIFYING INPUT FRAMES - ALL GOOD")

        return

    def _sort_and_report_input_frames(self):
        """*sort the image collection by observation date and, when verbose, print it*"""
        # SORT IMAGE COLLECTION
        self.inputFrames.sort(["MJD-OBS"])
        if self.verbose:
            self.log.print("# RAW INPUT FRAMES - SUMMARY")
            self.log.print(self.inputFrames.summary)
            self.log.print("\n")

        return

    def verify_input_frames(self):
        """*verify input frame match those required by the soxs_mdark recipe*

        If the fits files conform to the required input for the recipe, everything will pass silently; otherwise, an exception will be raised.
        """
        self.log.debug("starting the ``verify_input_frames`` method")

        kw = self.kw

        # BASIC VERIFICATION COMMON TO ALL RECIPES
        imageTypes, imageTech, imageCat = self._verify_input_frames_basics()

        error = False

        # MIXED INPUT IMAGE TYPES ARE BAD
        if not error:
            if len(imageTypes) > 1:
                imageTypes = " and ".join(imageTypes)
                error = "Input frames are a mix of %(imageTypes)s" % locals()
            # NON-BIAS INPUT IMAGE TYPES ARE BAD
            elif imageTypes[0] != "DARK":
                error = "Input frames not DARK frames"

        if not error:
            exptimes = self.inputFrames.values(keyword=kw("EXPTIME"), unique=True)
            # MIXED INPUT IMAGE TYPES ARE BAD
            if len(exptimes) > 1:
                exptimes = [str(e) for e in exptimes]
                exptimes = " and ".join(exptimes)
                error = "Input frames have differing exposure-times %(exptimes)s" % locals()

        if error:
            sys.stdout.flush()
            sys.stdout.write("\x1b[1A\x1b[2K")
            self.log.print("# VERIFYING INPUT FRAMES - **ERROR**\n")
            self.log.print(self.inputFrames.summary)
            self.log.print("")
            raise TypeError(error)

        self.imageType = imageTypes[0]
        self.log.debug("completed the ``verify_input_frames`` method")
        return

    def produce_product(self):
        """*generate a master dark frame*

        **Return:**

        - ``productPath`` -- the path to master dark frame
        """
        from soxspipe.commonutils.fits_headers import set_header_card

        self.log.debug("starting the ``produce_product`` method")

        kw = self.kw

        combined_dark_mean, masterMedianFluxLevel, meanFrameRon, masterRon, rawFrameSample = self._combine_dark_frames()

        rawRon, masterRon = self._record_dark_quality_checks(
            frame=combined_dark_mean,
            masterMedianFluxLevel=masterMedianFluxLevel,
            meanFrameRon=meanFrameRon,
            masterRon=masterRon,
        )

        self.update_fits_keywords(frame=combined_dark_mean)
        set_header_card(combined_dark_mean.header, kw("DATANCOM"), len(self.inputFrames.files))

        productPath = self._write_product(frame=combined_dark_mean, kw=kw)

        # PLOT BEFORE THE MDARK ROW SO THE MASTER DARK STAYS THE LAST PRODUCT
        self.plot_dark_distribution_qc(
            rawFrameSample=rawFrameSample,
            masterFrame=combined_dark_mean,
            rawRon=rawRon,
            masterRon=masterRon,
            masterMedianFluxLevel=masterMedianFluxLevel,
            productPath=productPath,
        )
        self._record_product(productPath)

        qcTable = self.report_output()
        self.clean_up()

        self.log.debug("completed the ``produce_product`` method")
        return productPath, qcTable

    def _combine_dark_frames(self):
        """*stack the raw dark frames into a single mean dark frame*

        **Return:**

        - ``combined_dark_mean`` -- the stacked master dark frame
        - ``masterMedianFluxLevel`` -- the median of the raw frames' mean flux levels
        - ``meanFrameRon`` -- the mean of the per-frame clipped standard deviations, which include fixed pattern noise
        - ``masterRon`` -- the read noise measured on the stacked frame
        - ``rawFrameSample`` -- the earliest raw frame (by MJD-OBS) for the QC plot, a dictionary with the keys
          `pixels` (flux of its finite, unflagged pixels, hot pixels included), `frameRon`, `frameLevel` (its
          sigma-clipped standard deviation and mean) and `clipLimits` (the flux limits it is clipped at)
        """
        import numpy as np

        from soxspipe.commonutils import toolkit

        # LIST OF CCDDATA OBJECTS
        ccds = [
            c
            for c in self.inputFrames.ccds(
                ccd_kwargs={
                    "hdu_uncertainty": "ERRS",
                    "hdu_mask": "QUAL",
                    "hdu_flags": "FLAGS",
                    "key_uncertainty_type": "UTYPE",
                }
            )
        ]

        # SAMPLE BEFORE subtract_mean_flux_level REPLACES THE BAD-PIXEL MASK WITH THE CLIP MASK AND SUBTRACTS THE LEVEL
        rawFrameSample = self._sample_raw_frame(ccds[0])

        meanFluxLevels, rons, noiseFrames = zip(*[self.subtract_mean_flux_level(c) for c in ccds])
        masterMeanFluxLevel = np.mean(meanFluxLevels)
        masterMedianFluxLevel = np.median(meanFluxLevels)
        meanFrameRon = np.mean(rons)
        rawFrameSample = {**rawFrameSample, "frameRon": float(rons[0]), "frameLevel": float(meanFluxLevels[0])}

        combined_noise = self.clip_and_stack(
            frames=list(noiseFrames),
            recipe="soxs_mdark",
            ignore_input_masks=False,
            post_stack_clipping=True,
        )

        maskedDataArray = np.ma.array(combined_noise.data, mask=combined_noise.mask)
        masterRon = np.std(maskedDataArray)

        # FILL MASKED PIXELS WITH 0
        combined_noise.data = (
            np.ma.array(combined_noise.data, mask=combined_noise.mask, fill_value=0).filled() + masterMeanFluxLevel
        )
        toolkit.frame_to_32(combined_noise)
        combined_dark_mean = combined_noise
        combined_dark_mean.mask = combined_noise.mask

        return combined_dark_mean, masterMedianFluxLevel, meanFrameRon, masterRon, rawFrameSample

    def _sample_raw_frame(self, rawFrame):
        """*sample a raw dark frame for the QC plot, keeping the hot pixels the frame clip masks*

        **Key Arguments:**

        - ``rawFrame`` -- the raw dark frame (CCDData object), before its mean flux level is subtracted

        **Return:**

        - ``rawFrameSample`` -- dictionary with the keys `pixels` (flux of the finite pixels the frame's bad-pixel
          mask does not flag) and `clipLimits` (the lower and upper flux the frame clip masks beyond)
        """
        import numpy as np

        badPixelMask = None if rawFrame.mask is None else np.array(rawFrame.mask, dtype=bool)
        _clipped, lower, upper = self.frame_sigma_clip(rawFrame.data)

        return {
            "pixels": finite_unmasked_pixels(rawFrame.data, badPixelMask),
            "clipLimits": (float(lower), float(upper)),
        }

    def _record_dark_quality_checks(self, frame, masterMedianFluxLevel, meanFrameRon, masterRon):
        """*measure the master dark's quality checks and add them to the QC table*

        **Key Arguments:**

        - ``frame`` -- the stacked master dark frame
        - ``masterMedianFluxLevel`` -- the median of the raw frames' mean flux levels
        - ``meanFrameRon`` -- the mean of the per-frame clipped standard deviations, used to fill the masked
          uncertainty if the raw read noise cannot be measured
        - ``masterRon`` -- the read noise measured on the stacked frame

        **Return:**

        - ``rawRon`` -- the RAW RON QC value (e-), or *None* if there were fewer than two raw frames
        - ``masterRon`` -- the MASTER RON QC value (e-)

        Sets ``self.qc``.
        """
        # ADD QUALITY CHECKS
        self.qc = generic_quality_checks(
            log=self.log,
            frame=frame,
            settings=self.settings,
            recipeName=self.recipeName,
            qcTable=self.qc,
        )

        self.qc_median_flux_level(
            frame=frame,
            frameType="MDARK",
            frameName="master dark",
            medianFlux=masterMedianFluxLevel,
        )

        rawRon, masterRon = self.qc_ron(
            frameType="MDARK",
            frameName="master dark",
            masterFrame=frame,
            masterRon=masterRon,
        )

        if rawRon is not None:
            self._cross_check_nir_dark_ron(rawRon, frame.header)

        # FILL THE MASKED UNCERTAINTY WITH THE MEASURED RAW RON, OR THE MEAN FRAME RON IF THERE WAS NO RAW PAIR
        self._fill_masked_uncertainty(frame, meanFrameRon if rawRon is None else rawRon)

        return rawRon, masterRon

    def _write_product(self, frame, kw):
        """*write the master dark to disk*

        **Key Arguments:**

        - ``frame`` -- the stacked master dark frame
        - ``kw`` -- the FITS keyword lookup, read before this method is called

        **Return:**

        - ``productPath`` -- the path the master dark frame was written to

        Sets ``self.dateObs``.
        """
        productPath = self._write(
            frame=frame,
            filedir=self.workspaceRootPath,
            filename=False,
            overwrite=True,
        )

        self.dateObs = frame.header[kw("DATE_OBS")]

        return productPath

    def _record_product(self, productPath):
        """*record the master dark in the products table*

        **Key Arguments:**

        - ``productPath`` -- the path the master dark frame was written to

        Sets ``self.products``.
        """
        self.products = append_product(
            self.products,
            recipeName=self.recipeName,
            productLabel="MDARK",
            fileName=os.path.basename(productPath),
            filePath=productPath,
            productDesc=f"{self.arm} Master dark frame",
            obsDateUtc=self.dateObs,
            reductionDateUtc=utcnow_string(),
            fileType="FITS",
            label="PROD",
        )

    def plot_dark_distribution_qc(
        self, rawFrameSample, masterFrame, rawRon, masterRon, masterMedianFluxLevel, productPath
    ):
        """*plot the raw and master dark pixel-flux distributions and register the plot as a QC product*

        **Key Arguments:**

        - ``rawFrameSample`` -- the earliest raw frame's `pixels`, `frameRon`, `frameLevel` and `clipLimits`
          (see `_combine_dark_frames`)
        - ``masterFrame`` -- the master dark frame
        - ``rawRon`` -- the RAW RON QC value, or *None* if it could not be measured
        - ``masterRon`` -- the MASTER RON QC value
        - ``masterMedianFluxLevel`` -- the MDARK MEDIAN QC value
        - ``productPath`` -- the path of the master dark product, used to name the plot

        **Return:**

        - ``filePath`` -- the path to the PDF plot

        Raises `ValueError` if the raw frame or the master dark has no finite, unmasked pixels.

        **Usage:**

        ```python
        filePath = self.plot_dark_distribution_qc(
            rawFrameSample, masterFrame, rawRon, masterRon, masterMedianFluxLevel, productPath
        )
        ```
        """
        self.log.debug("starting the ``plot_dark_distribution_qc`` method")

        masterPixels = finite_unmasked_pixels(masterFrame.data, masterFrame.mask)
        rawPixels = rawFrameSample["pixels"]

        summary = dark_distribution_summary(
            rawPixels=rawPixels,
            frameRon=rawFrameSample["frameRon"],
            frameLevel=rawFrameSample["frameLevel"],
            masterPixels=masterPixels,
            rawRon=rawRon,
            masterRon=masterRon,
            masterMedianFlux=masterMedianFluxLevel,
        )

        filename = os.path.basename(productPath).replace(".fits", "_DARK_DISTRIBUTION_QC_PLOT.pdf")
        filePath = os.path.join(self.qcDir, filename)

        save_distribution_plot(
            filePath,
            lambda ax: _draw_dark_distribution(
                ax,
                rawPixels,
                masterPixels,
                summary,
                self.arm,
                rawFrameSample["clipLimits"],
                self.recipeSettings["frame-clipping-sigma"],
            ),
        )

        self.add_product(
            productLabel="DARK_DISTRIBUTION_QC_PLOT",
            fileName=filename,
            filePath=filePath,
            productDesc=f"{self.arm} raw vs master dark pixel-flux distribution",
            reductionDateUtc=utcnow_string(),
            fileType="PDF",
            label="QC",
        )

        self.log.debug("completed the ``plot_dark_distribution_qc`` method")
        return filePath

    # USE THE TAB-TRIGGER BELOW FOR NEW METHOD
    # xt-class-method
