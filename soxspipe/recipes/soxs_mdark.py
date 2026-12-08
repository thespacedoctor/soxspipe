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

from soxspipe.commonutils.instrument_identifier import SOXS_INSTRUMENT, settings_instrument
from soxspipe.commonutils.toolkit import append_product, generic_quality_checks, utcnow_string

from .base_recipe import base_recipe

# SCALES A MEDIAN ABSOLUTE DEVIATION TO A GAUSSIAN STANDARD DEVIATION
MAD_TO_SIGMA = 1.4826

os.environ["TERM"] = "vt100"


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

        combined_dark_mean, masterMedianFluxLevel, meanFrameRon, masterRon = self._combine_dark_frames()

        self._record_dark_quality_checks(
            frame=combined_dark_mean,
            masterMedianFluxLevel=masterMedianFluxLevel,
            meanFrameRon=meanFrameRon,
            masterRon=masterRon,
        )

        self.update_fits_keywords(frame=combined_dark_mean)
        set_header_card(combined_dark_mean.header, kw("DATANCOM"), len(self.inputFrames.files))

        productPath = self._write_and_record_product(frame=combined_dark_mean, kw=kw)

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

        meanFluxLevels, rons, noiseFrames = zip(*[self.subtract_mean_flux_level(c) for c in ccds])
        masterMeanFluxLevel = np.mean(meanFluxLevels)
        masterMedianFluxLevel = np.median(meanFluxLevels)
        meanFrameRon = np.mean(rons)

        combined_noise = self.clip_and_stack(
            frames=list(noiseFrames),
            recipe="soxs_mdark",
            ignore_input_masks=False,
            post_stack_clipping=True,
        )

        masterRon = self._measure_master_ron(combined_noise)

        # FILL MASKED PIXELS WITH 0
        combined_noise.data = (
            np.ma.array(combined_noise.data, mask=combined_noise.mask, fill_value=0).filled() + masterMeanFluxLevel
        )
        toolkit.frame_to_32(combined_noise)
        combined_dark_mean = combined_noise
        combined_dark_mean.mask = combined_noise.mask

        return combined_dark_mean, masterMedianFluxLevel, meanFrameRon, masterRon

    def _measure_master_ron(self, combinedNoise):
        """*measure the read noise (e-) of the stacked, mean-subtracted dark frame*

        SOXS and the X-Shooter UVB and VIS arms use the standard deviation of the unmasked pixels. An X-Shooter NIR
        dark carries a smooth dark signal of about 200 e- across the frame, which that standard deviation would
        measure as noise (130 e- against a raw read noise of 14 e-), so X-Shooter NIR uses the MAD sigma of the
        differences between neighbouring pixels along a row, divided by the square root of two. The smooth signal
        cancels in the differences, and a pair with a masked pixel is left out.

        **Key Arguments:**

        - ``combinedNoise`` -- the stacked master dark frame, with its bad-pixel mask

        **Return:**

        - ``masterRon`` -- the read noise (e-) of the stacked frame, or ``numpy.ma.masked`` (no QC row) when an
          X-Shooter NIR frame has fewer than two unmasked neighbouring pairs, as the standard deviation of a fully
          masked frame gives
        """
        import numpy as np

        maskedDataArray = np.ma.array(combinedNoise.data, mask=combinedNoise.mask)
        if self.arm != "NIR" or settings_instrument(self.settings) == SOXS_INSTRUMENT:
            return np.std(maskedDataArray)

        differences = np.diff(maskedDataArray, axis=1).compressed()
        if differences.size < 2:
            return np.ma.masked
        madSigma = MAD_TO_SIGMA * np.median(np.abs(differences - np.median(differences)))
        return float(madSigma / np.sqrt(2))

    def _record_dark_quality_checks(self, frame, masterMedianFluxLevel, meanFrameRon, masterRon):
        """*measure the master dark's quality checks and add them to the QC table*

        **Key Arguments:**

        - ``frame`` -- the stacked master dark frame
        - ``masterMedianFluxLevel`` -- the median of the raw frames' mean flux levels
        - ``meanFrameRon`` -- the mean of the per-frame clipped standard deviations, used to fill the masked
          uncertainty if the raw read noise cannot be measured
        - ``masterRon`` -- the read noise measured on the stacked frame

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

        return

    def _write_and_record_product(self, frame, kw):
        """*write the master dark to disk and record it in the products table*

        **Key Arguments:**

        - ``frame`` -- the stacked master dark frame
        - ``kw`` -- the FITS keyword lookup, read before this method is called

        **Return:**

        - ``productPath`` -- the path the master dark frame was written to

        Sets ``self.dateObs`` and ``self.products``.
        """
        # WRITE TO DISK
        productPath = self._write(
            frame=frame,
            filedir=self.workspaceRootPath,
            filename=False,
            overwrite=True,
        )
        filename = os.path.basename(productPath)

        utcnow = utcnow_string()

        self.dateObs = frame.header[kw("DATE_OBS")]

        self.products = append_product(
            self.products,
            recipeName=self.recipeName,
            productLabel="MDARK",
            fileName=filename,
            filePath=productPath,
            productDesc=f"{self.arm} Master dark frame",
            obsDateUtc=self.dateObs,
            reductionDateUtc=utcnow,
            fileType="FITS",
            label="PROD",
        )

        return productPath

    # USE THE TAB-TRIGGER BELOW FOR NEW METHOD
    # xt-class-method
