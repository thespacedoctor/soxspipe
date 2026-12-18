#!/usr/bin/env python
"""
*Reduce SOXS/Xshooter data taken in offset mode*

Author
: David Young & Marco Landoni

Date Created
: February 27, 2024
"""

from __future__ import annotations

################# GLOBAL IMPORTS ####################
import os
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils.horne_extraction import SLIT_CENTRE_ARCSEC
from soxspipe.commonutils.offset_frames import (
    OFFSET_TECHNIQUES,
    SKY_TYPE,
    classify_offset_frames,
)
from soxspipe.commonutils.on_target_frames import frames_named, with_product_template_start
from soxspipe.commonutils.stack_counts import pool_stack_counts
from soxspipe.commonutils.terminal_lines import erase_previous_line
from soxspipe.commonutils.toolkit import (
    concat_tables,
    get_calibrations_path,
)

from .nod_object_check import has_any_trace, traced_positions
from .soxs_nod import soxs_nod

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

    import pandas as pd

    from soxspipe.commonutils.rectified_frame import RectifiedMergedSet

os.environ["TERM"] = "vt100"

# THE locationSetIndex OF THE STACKED ON/OFF PAIR. IT GIVES THE STACK TRACE AND EXTRACTION PRODUCT NAMES OF ITS OWN.
STACKED_LOCATION_SET = "STACK"

# TODO: WHEN COMBINING SPECTRA AT THE END, WE USE A SIMPLE SUM. IF WE USE SIGMA-CLIPPING FOLLOWED BY A MEAN
# COMBINE, WE CAN REMOVE CRHS FOR DATA SETS WITH MORE THAN 1 AB CYCLE.


@dataclass(frozen=True)
class StackedOffsetPair:
    """*what the stacked pass of an offset SOF hands to ``produce_product``*

    **Key Arguments:**

    - ``stackedSpectrum`` -- the stacked extraction
    - ``productPath`` -- the path to the stacked extraction
    - ``orderJoins`` -- the order joins of the extraction, or *None* when it found no object trace
    - ``forceFailure`` -- the response curve's failure flag, or *False* when no response was built
    - ``rectified`` -- the merged 2D counts of the ON-OFF frame at the joins of the stacked spectrum, or *None* when the
      recipe makes no 2D spectrum
    """

    stackedSpectrum: pd.DataFrame
    productPath: str
    orderJoins: Mapping[str, float] | None
    forceFailure: bool
    rectified: RectifiedMergedSet | None


class soxs_offset(soxs_nod):
    """
    *Reduce SOXS/Xshooter data taken in offset mode*

    **Key Arguments**

    - ``log`` -- logger
    - ``settings`` -- the settings dictionary
    - ``inputFrames`` -- input fits frames. Can be a directory, a set-of-files (SOF) file or a list of fits frame paths.
    - ``verbose`` -- verbose. True or False. Default *False*
    - ``overwrite`` -- overwrite the product file if it already exists. Default *False*
    - ``command`` -- the command called to run the recipe
    - ``debug`` -- generate debug plots. Default *False*
    - ``turnOffMP`` -- turn off multiprocessing. True or False. Default *False*. If True, multiprocessing will be turned off and the recipe will run in serial. This is useful for debugging.

    **Usage**

    ```python
    from soxspipe.recipes import soxs_offset
    productPath, qcTable = soxs_offset(
        log=log,
        settings=settings,
        inputFrames=fileList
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
        # INHERIT INITIALISATION FROM  BASE_RECIPE
        super().__init__(
            log=log,
            settings=settings,
            inputFrames=inputFrames,
            overwrite=overwrite,
            recipeName="soxs-offset",
            command=command,
            debug=debug,
            verbose=verbose,
            turnOffMP=turnOffMP,
        )
        self.log = log
        log.debug("instantiating a new 'soxs_offset' object")
        self.inputFrames = inputFrames
        self.verbose = verbose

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
        # CONVERT INPUT FILES TO A CCDPROC IMAGE COLLECTION (INPUTFRAMES >
        # IMAGEFILECOLLECTION)
        from soxspipe.commonutils.set_of_files import set_of_files

        sof = set_of_files(
            log=self.log,
            settings=self.settings,
            inputFrames=self.inputFrames,
            recipeName=self.recipeName,
            ext=self.settings["data-extension"],
        )
        self.inputFrames, self.supplementaryInput = sof.get()

        return

    def _verify_and_announce_input_frames(self):
        """*verify the collected frames and report the result to the user*

        Sets ``self.imageType``, through ``verify_input_frames``.
        """
        # VERIFY THE FRAMES ARE THE ONES EXPECTED BY SOXS_OFFSET - NO MORE, NO LESS.
        # PRINT SUMMARY OF FILES.
        self.log.print("\n# VERIFYING INPUT FRAMES")
        self.verify_input_frames()
        erase_previous_line()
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

    def produce_product(self):
        """*The code to generate the product of the soxs_offset recipe*

        **Return:**

        - ``productPath`` -- the path to the final product
        - ``qcTable`` -- the quality control table the recipe reports

        **Usage**

        ```python
        from soxspipe.recipes import soxs_offset
        recipe = soxs_offset(
            log=log,
            settings=settings,
            inputFrames=fileList
        )
        productPath, qcTable = recipe.produce_product()
        ```
        """
        self.log.debug("starting the ``produce_product`` method")

        from soxspipe.commonutils.toolkit import quicklook_image

        arm = self.arm
        kw = self.kw

        productPath = None

        allObjectFrames, allFilenames = self._read_offset_object_frames(kw)
        # THE ATTACHED-ARC TEST MEASURES THE ARC FROM THE FIRST START AND LAST END OF THE BLOCK (DY-1666)
        self.scienceHeaders = [frame.header.copy() for frame in allObjectFrames]
        # THE LIST HOLDS EVERY FRAME NOW, BECAUSE THE PRODUCT WRITES SCRUB THE HEADERS. ONLY THE ON FRAMES STAY IN IT
        self._build_on_target_frames(allFilenames)
        master_flat, orderTablePath, responseFunctionPath = self._read_calibration_inputs(kw, arm)

        quicklook_image(
            log=self.log,
            CCDObject=allObjectFrames[0],
            show=False,
            ext=False,
            stdWindow=3,
            title=False,
            surfacePlot=True,
            saveToPath=False,
        )

        # EACH TEMPLATE RUN IS CLASSIFIED ON ITS OWN. A FRAME THAT CANNOT BE CLASSIFIED FAILS THE SOF (DY-2354)
        allFrameON, allFrameOFF, allFrameONNames, allFrameOFFNames = classify_offset_frames(
            self.log, allObjectFrames, allFilenames, kw
        )
        # THE SPLIT HOLDS THE FRAMES NOW. DROPPING THIS LIST LETS THE ALIGNED FRAMES REPLACE THE ORIGINALS IN MEMORY
        del allObjectFrames
        # AN OFF FRAME IS AN INPUT OF THE PRODUCT, BUT ITS LIGHT IS SKY ONLY. IT DOES NOT NAME THE PRODUCT EITHER: THE
        # TEMPLATE START OF THE EARLIEST ON FRAME DOES (DY-2593)
        self.onTargetFrames = with_product_template_start(frames_named(self.onTargetCandidates, allFrameONNames))

        forceFailure = False
        shouldStack = self._should_align_and_stack()
        # THE ALIGNMENT REPLACES THE ON FRAMES OF THE STACKED PASS, SO THE INSPECTION PASS KEEPS THE ORIGINALS FIRST
        cycleFrames = self._copy_frames_for_cycle_pass(
            allFrameON, allFrameOFF, allFrameONNames, allFrameOFFNames, shouldStack
        )
        # A ROW LEFT BY AN EARLIER RUN WOULD DECIDE THE STATUS OF THIS SOF IF THIS RUN'S CYCLE PASS FAILS OR IS EMPTY
        self._delete_stale_cycle_qc_rows()
        if shouldStack:
            allFrameON = self._align_on_frames(allFrameON, allFrameOFF, allFrameONNames)
            stacked = self._reduce_stacked_offset_pair(
                allFrameON,
                allFrameOFF,
                orderTablePath=orderTablePath,
                master_flat=master_flat,
            )
            stackedSpectrum, productPath, orderJoins = stacked.stackedSpectrum, stacked.productPath, stacked.orderJoins
            forceFailure, rectified = stacked.forceFailure, stacked.rectified
        else:
            # NO 2D SPECTRUM FOR A RUN WITH NO STACK
            rectified = None
            stackedSpectrum, productPath, orderJoins = self._reduce_each_offset_cycle(
                allFrameON,
                allFrameOFF,
                allFrameONNames,
                allFrameOFFNames,
                orderTablePath=orderTablePath,
                master_flat=master_flat,
            )

        # CHECK IF FLUX CALIBRATION IS REQUESTED
        filePathFluxcal = None
        if responseFunctionPath:
            filePathFluxcal = self._flux_calibrate_stack(responseFunctionPath, stackedSpectrum, allFrameON)

        # THE SHIFT IS THE LAST CHANGE TO THE SPECTRUM, SO THE ASCII FILE AND THE PLOTS SHOW THE FINAL WAVELENGTHS
        self._barycentre_science_spectrum()
        self._write_ascii_spectrum(bool(filePathFluxcal))
        self._write_rectified_2d_products(rectified)
        self._report_unwritten_2d(isStacked=shouldStack)
        self._plot_stacked_spectrum_qcs(stackedSpectrum, orderJoins, filePathFluxcal)
        if filePathFluxcal:
            productPath = filePathFluxcal

        qcTable = self.report_output()
        if cycleFrames:
            qcTable = self._extract_each_cycle_as_well(cycleFrames, qcTable, orderTablePath, master_flat)
        self.clean_up(forceFail=forceFailure)

        self.log.debug("completed the ``produce_product`` method")

        return productPath, qcTable

    @staticmethod
    def _on_target_names(cycleFrames: tuple[Any, ...]) -> list[str]:
        """*the file names of the frames of the cycle pass that are on target: the ON frames*

        **Key Arguments:**

        - ``cycleFrames`` -- the ON frames, OFF frames and their file names

        **Return:**

        - ``names`` -- the file names of the ON frames
        """
        _, _, namesON, _ = cycleFrames
        return list(namesON)

    def _inspect_each_cycle(self, cycleFrames, orderTablePath, master_flat):
        """*extract, plot and report each ON-OFF cycle on its own, without flux calibration or a response curve*

        **Key Arguments:**

        - ``cycleFrames`` -- the ON frames, OFF frames and their file names
        - ``orderTablePath`` -- the path to the order table
        - ``master_flat`` -- the master flat, or False

        **Return:**

        - ``qcTable`` -- the QCs of the cycle pass
        """
        stackedSpectrum, _, orderJoins = self._reduce_each_offset_cycle(
            *cycleFrames, orderTablePath=orderTablePath, master_flat=master_flat
        )
        self._write_ascii_spectrum(False)
        self._plot_stacked_spectrum_qcs(stackedSpectrum, orderJoins, None)
        return self.report_output()

    def _boxcar_centres(self, framesA: Sequence[Any], framesB: Sequence[Any]) -> Mapping[str, float]:
        """*the slit position (arcsec) to centre the boxcar of an ON-OFF difference on: the slit centre*

        **Key Arguments:**

        - ``framesA`` -- the ON frames in the extraction
        - ``framesB`` -- the OFF frames in the extraction

        **Return:**

        - ``centres`` -- ``{"A": 0.0}``, because the one difference of an offset pair is extracted as the A position
        """
        return {"A": SLIT_CENTRE_ARCSEC}

    def _align_on_frames(self, allFrameON, allFrameOFF, allFrameONNames):
        """*align the ON frames to each other along the slit; the OFF frames are stacked without alignment*

        The ON list is changed in place: each original frame is replaced by its aligned frame as soon as that exists.
        Updates ``self.qc`` and ``self.products``.

        **Key Arguments:**

        - ``allFrameON`` -- the ON frames
        - ``allFrameOFF`` -- the OFF frames, which are subtracted from the ON frames to trace them
        - ``allFrameONNames`` -- the ON frames' file names

        **Return:**

        - ``allFrameON`` -- the aligned ON frames
        """
        from soxspipe.commonutils.slit_alignment import frame_group

        results = self._align_frame_groups([frame_group(allFrameON, allFrameOFF, allFrameONNames)])
        self._record_slit_alignment(
            results,
            obsDateUtc=allFrameON[0].header[self.kw("DATE_OBS")],
            hasShifts=len(allFrameON) > 1,
        )
        return allFrameON

    def _offset_frame_paths(self, kw, dprType):
        """*the paths of the input frames of one ``DPR TYPE`` taken with either offset template*

        **Key Arguments:**

        - ``kw`` -- the keyword lookup
        - ``dprType`` -- the ``DPR TYPE`` to select

        **Return:**

        - ``paths`` -- the frame paths, FixedSkyOffset frames first
        """
        paths = []
        for technique in OFFSET_TECHNIQUES:
            filters = {kw("DPR_TYPE"): dprType, kw("DPR_TECH"): technique}
            paths.extend(self.inputFrames.files_filtered(include_path=True, **filters))
        return paths

    def _read_offset_object_frames(self, kw):
        """*read the offset object frames and the sky frames with them*

        The frames are of either offset template. Sky frames (``DPR TYPE`` SKY) follow the object frames, so the first
        frame is always an object frame. Sets ``self.masterHeaderFrame``. An offset SOF holds no standard-star frames:
        SOXS and X-Shooter take no offset standards (DY-2729).

        **Key Arguments:**

        - ``kw`` -- the keyword lookup

        **Return:**

        - ``allObjectFrames`` -- the science and sky frames, as CCDData objects
        - ``allFilenames`` -- the frames' file names, with the ``_pre`` suffix removed
        """
        from astropy import units as u

        from soxspipe.commonutils.fits_headers import read_ccd

        # THE SKY FRAMES OF EITHER TEMPLATE FOLLOW THE OBJECT FRAMES
        paths = self._offset_frame_paths(kw, "OBJECT")

        allObjectFrames, allFilenames = [], []
        self.masterHeaderFrame = False
        for i in paths + (self._offset_frame_paths(kw, SKY_TYPE) if paths else []):
            singleFrame = read_ccd(
                i,
                hdu=0,
                unit=u.electron,
                hdu_uncertainty="ERRS",
                hdu_mask="QUAL",
                hdu_flags="FLAGS",
                key_uncertainty_type="UTYPE",
            )
            allObjectFrames.append(singleFrame)
            allFilenames.append(os.path.basename(i).replace("_pre.", "."))
            if not self.masterHeaderFrame:
                self.masterHeaderFrame = singleFrame.copy()

        return allObjectFrames, allFilenames

    def _read_calibration_inputs(self, kw, arm):
        """*read the master flat and locate the order table, dispersion maps and response table*

        Sets ``self.dispMap``, ``self.twoDMap`` and ``self.masterBias``.

        **Key Arguments:**

        - ``kw`` -- the keyword lookup
        - ``arm`` -- the arm the frames were taken with

        **Return:**

        - ``master_flat`` -- the master flat, or False when none was supplied
        - ``orderTablePath`` -- the path to the order table
        - ``responseFunctionPath`` -- the path to the response table, or False when none was supplied
        """
        from astropy import units as u

        from soxspipe.commonutils.fits_headers import read_ccd

        master_flat = False

        # UVB/VIS/NIR FLAT
        add_filters = {kw("PRO_CATG"): "MASTER_FLAT_" + arm}
        for i in self.inputFrames.files_filtered(include_path=True, **add_filters):
            master_flat = read_ccd(
                i,
                hdu=0,
                unit=u.electron,
                hdu_uncertainty="ERRS",
                hdu_mask="QUAL",
                hdu_flags="FLAGS",
                key_uncertainty_type="UTYPE",
            )

        self.masterBias = self._read_master_bias(kw, arm)

        # FIND THE ORDER TABLE
        filterDict = {kw("PRO_CATG"): f"ORDER_TAB_{arm}"}
        orderTablePath = self.inputFrames.filter(**filterDict).files_filtered(include_path=True)[0]

        # FIND THE 2D MAP TABLE
        filterDict = {kw("PRO_CATG"): f"DISP_TAB_{arm}"}
        self.dispMap = self.inputFrames.filter(**filterDict).files_filtered(include_path=True)[0]

        # FIND THE 2D MAP IMAGE
        self.twoDMap = self._locate_dispersion_image(kw, arm)

        # CHECK IF FLUX CALIBRATION IS REQUESTED. AN OLD-BASIS RESP FAILS HERE, NOT AFTER THE EXTRACTION
        responseFunctionPath = self._locate_response_product(kw, arm)

        self._read_order_level_factors(responseFunctionPath, arm)

        return master_flat, orderTablePath, responseFunctionPath

    def _reduce_each_offset_cycle(
        self, allFrameON, allFrameOFF, allFrameONNames, allFrameOFFNames, orderTablePath, master_flat
    ):
        """*extract each ON-OFF cycle on its own and stack the extractions*

        The nth ON frame and the nth OFF frame make one cycle. ``classify_offset_frames`` orders both lists so that
        they are from the same template run. When no cycle found an object trace, every cycle is extracted again as a
        robust boxcar at the slit centre (DY-2746).

        **Key Arguments:**

        - ``allFrameON`` -- the ON frames
        - ``allFrameOFF`` -- the OFF frames
        - ``allFrameONNames`` -- the ON frames' file names
        - ``allFrameOFFNames`` -- the OFF frames' file names
        - ``orderTablePath`` -- the path to the order table
        - ``master_flat`` -- the master flat, or False

        **Return:**

        - ``stackedSpectrum`` -- the stacked extraction
        - ``productPath`` -- the path to the stacked extraction
        - ``orderJoins`` -- the order joins of the last cycle that found an object trace, or of the last boxcar
        """
        from soxspipe.commonutils.toolkit import quicklook_image

        cycleSpectraA = []
        orderJoins = None
        sequenceCount = 1
        cycleRons = ()
        stateBefore = self._pass_state()
        masterFlat = master_flat if self.recipeSettings["use_flat"] and master_flat else False
        for frameON, frameOFF, frameONName, frameOFFName in zip(
            allFrameON, allFrameOFF, allFrameONNames, allFrameOFFNames, strict=False
        ):
            self.log.print(f"Processing ON-OFF Offset Sequence {sequenceCount}")
            if False:
                quicklook_image(
                    log=self.log,
                    CCDObject=frameON,
                    show=True,
                    ext=False,
                    stdWindow=1,
                    title=False,
                    surfacePlot=False,
                    saveToPath=False,
                )
                quicklook_image(
                    log=self.log,
                    CCDObject=frameOFF,
                    show=False,
                    ext=False,
                    stdWindow=1,
                    title=False,
                    surfacePlot=False,
                    saveToPath=False,
                )
                # SAVE FRAMEON AND FRAMEOFF TO DISK IN TEMPORARY FILE
                filenameON = self.sofName + f"_A_{sequenceCount}.fits"
                filenameOFF = self.sofName + f"_B_{sequenceCount}.fits"
                filePathON = f"{self.productDir}/{filenameON}"
                filePathOFF = f"{self.productDir}/{filenameOFF}"
                frameON.write(filePathON, overwrite=True, checksum=True)
                frameOFF.write(filePathOFF, overwrite=True, checksum=True)

            # THE RAW-FRAME FILTER MATCHES THE SOF FILE NAMES, NOT THE ARCFILE OF THE FRAME HEADERS
            rawFrames = [frameONName, frameOFFName]

            # INJECT KEYWORDS INTO HEADER
            self.update_fits_keywords(frame=frameON, rawFrames=rawFrames)
            self.update_fits_keywords(frame=frameOFF, rawFrames=rawFrames)
            cycleRons = (*cycleRons, self._difference_read_noise(frameON, frameOFF))

            # PROCESSING SINGLE SEQUENCE
            mergedSpectrumDF_A, _, cycleJoins = self.process_single_ab_nodding_cycle(
                aFrame=frameON,
                bFrame=frameOFF,
                locationSetIndex=sequenceCount,
                orderTablePath=orderTablePath,
                masterFlat=masterFlat,
            )
            # A CYCLE WITH NO OBJECT TRACE REPORTS NO ORDER JOINS, SO KEEP THE LATEST ONES AN EARLIER CYCLE FOUND
            if cycleJoins is not None:
                orderJoins = cycleJoins
            cycleSpectraA.append(mergedSpectrumDF_A)

            sequenceCount += 1
        positions = [(spectrum is not None, 1) for spectrum in cycleSpectraA]
        if has_any_trace(positions):
            for cycleIndex, (spectrum, name) in enumerate(zip(cycleSpectraA, allFrameONNames, strict=False), start=1):
                self._leave_untraced_frames_out((spectrum,), ([name],), (f"ON frame of cycle {cycleIndex}",))
        else:
            self._restore_pass_state(stateBefore)
            cycleSpectraA, _, orderJoins = self._extract_cycles_as_boxcars(
                list(zip(allFrameON, allFrameOFF, strict=False)), orderTablePath, masterFlat
            )
        # THE STACKED SPECTRUM IS BUILT FROM ALL THE CYCLES, SO IT CARRIES THEIR ROOT MEAN SQUARE READ NOISE
        self._record_cycle_read_noise(cycleRons)
        self._record_nod_object_detection(positions)
        stackedSpectrum, extractionPath = self.stack_extractions(
            cycleSpectraA,
            orderJoins=orderJoins,
        )
        productPath = extractionPath

        return stackedSpectrum, productPath, orderJoins

    def _reduce_stacked_offset_pair(
        self, allFrameON: Any, allFrameOFF: Any, orderTablePath: str, master_flat: Any
    ) -> StackedOffsetPair:
        """*stack the ON and OFF frames, extract the pair, and build a response curve when requested*

        When the pair has no object trace, it is extracted again as a robust boxcar at the slit centre (DY-2746).

        **Key Arguments:**

        - ``allFrameON`` -- the ON frames. A response curve uses their mean airmass
        - ``allFrameOFF`` -- the OFF frames, which hold only sky, so their airmass is not used
        - ``orderTablePath`` -- the path to the order table
        - ``master_flat`` -- the master flat, or False

        **Return:**

        - ``stacked`` -- the ``StackedOffsetPair``: the stacked extraction, the path to it, its order joins, the
          response curve's failure flag, and the merged 2D counts of the ON-OFF frame at the joins of the stacked
          spectrum
        """
        forceFailure = False

        # STACKING ON AND OFF FRAMES. THE ON FRAMES ARE ALREADY ALIGNED ALONG THE SLIT, THE OFF FRAMES ARE NOT
        aFrame, aCounts = self.clip_and_stack_with_counts(
            frames=allFrameON,
            recipe="soxs_offset",
            ignore_input_masks=False,
            post_stack_clipping=False,
        )

        bFrame, bCounts = self.clip_and_stack_with_counts(
            frames=allFrameOFF,
            recipe="soxs_offset",
            ignore_input_masks=False,
            post_stack_clipping=False,
        )
        stackCounts = pool_stack_counts([aCounts, bCounts])

        # INJECT KEYWORDS INTO HEADER
        self.update_fits_keywords(frame=aFrame)
        self.update_fits_keywords(frame=bFrame)

        masterFlat = master_flat if self.recipeSettings["use_flat"] and master_flat else False

        cycle = {
            "aFrame": aFrame,
            "bFrame": bFrame,
            "locationSetIndex": STACKED_LOCATION_SET,
            "orderTablePath": orderTablePath,
            "masterFlat": masterFlat,
        }
        stateBefore = self._pass_state()
        # THE 2D SPECTRUM IS THE ON-OFF FRAME OF THIS FIRST, FLAT-FIELDED PASS, OR OF THE BOXCAR PASS THAT REPLACES IT
        with self._rectifying_extractions(stackCounts) as keptExtractions:
            mergedSpectrumDF_A, _, orderJoins = self.process_single_ab_nodding_cycle(**cycle)
        positions = traced_positions((mergedSpectrumDF_A, False), (len(allFrameON), 0))
        if not has_any_trace(positions):
            self._restore_pass_state(stateBefore)
            with self._rectifying_extractions(stackCounts) as keptExtractions:
                mergedSpectrumDF_A, _, orderJoins = self.process_single_ab_nodding_cycle(
                    **cycle, boxcarCentres=self._boxcar_centres(allFrameON, allFrameOFF)
                )
        self._record_nod_object_detection(positions)
        rectified = self._merge_rectified(keptExtractions(), orderJoins)
        stackedSpectrum, extractionPath = self.stack_extractions(
            [
                mergedSpectrumDF_A,
            ],
            orderJoins=orderJoins,
        )
        productPath = extractionPath

        if self.generateReponseCurve and self.isBoxcarSpectrum:
            forceFailure = self._fail_standard_with_no_trace()
        elif self.generateReponseCurve:
            from soxspipe.commonutils import response_function
            from soxspipe.commonutils.sequence_airmass import (
                mean_airmass,
                one_frame_exposure_time,
                require_equal_exposure_times,
            )

            require_equal_exposure_times([frame.header for frame in allFrameON], self.kw)
            mergedSpectrumDF_A, _, orderJoins = self.process_single_ab_nodding_cycle(
                aFrame=aFrame,
                bFrame=bFrame,
                locationSetIndex=STACKED_LOCATION_SET,
                orderTablePath=orderTablePath,
                notFlattened=True,
                masterFlat=masterFlat,
            )
            stackedSpectrum_notflat, extractionPath_notflat = self.stack_extractions(
                [
                    mergedSpectrumDF_A,
                ],
                notFlattened=True,
                orderJoins=orderJoins,
            )
            # GETTING THE RESPONSE
            self.log.print("# CALCULATING RESPONSE FUNCTION\n")
            response = response_function(
                log=self.log,
                settings=self.settings,
                recipeName=self.recipeName,
                sofName=self.sofName,
                stdExtractionPath=extractionPath,
                qcTable=self.qc,
                productsTable=self.products,
                startNightDate=self.startNightDate,
                stdNotFlatExtractionPath=extractionPath_notflat,
                orderJoins=orderJoins,
                airmass=mean_airmass([frame.header for frame in allFrameON], self.kw, self.log),
                # THE MERGED SPECTRUM HOLDS THE SUMMED EXPOSURE TIME OF THE FRAMES, THE COUNTS ARE FOR ONE OF THEM
                exptime=one_frame_exposure_time([frame.header for frame in allFrameON], self.kw),
                standardHeaders=[frame.header for frame in allFrameON],
            )
            self.qc, self.products, forceFailure = response.get()

        return StackedOffsetPair(stackedSpectrum, productPath, orderJoins, forceFailure, rectified)

    def _flux_calibrate_stack(self, responseFunctionPath, stackedSpectrum, allFrameON):
        """*flux calibrate the stacked extraction and record its products*

        **Key Arguments:**

        - ``responseFunctionPath`` -- the path to the response table
        - ``stackedSpectrum`` -- the stacked extraction
        - ``allFrameON`` -- the ON frames, which must share one exposure time (DY-1714); the first one's header supplies
          it, and their mean airmass is used (the OFF frames hold only sky)

        **Return:**

        - ``filePathFluxcal`` -- the path to the flux-calibrated spectrum
        """

        calibrationRootPath = get_calibrations_path(log=self.log, settings=self.settings)
        from soxspipe.commonutils.flux_calibration import flux_calibration
        from soxspipe.commonutils.sequence_airmass import mean_airmass, require_equal_exposure_times

        self.log.print("# PERFORMING FLUX CALIBRATION\n")
        # EVERY ON EXPOSURE IS THE SAME LENGTH, SO THE FIRST FRAME'S HEADER AND EXPOSURE TIME STAND FOR THEM ALL
        require_equal_exposure_times([frame.header for frame in allFrameON], self.kw)
        fluxCalibrator = flux_calibration(
            log=self.log,
            responseFunction=responseFunctionPath,
            extractedSpectrum=stackedSpectrum,
            settings=self.settings,
            airmass=mean_airmass([frame.header for frame in allFrameON], self.kw, self.log),
            exptime=allFrameON[0].header.get(self.kw("EXPTIME")),
            extinctionPath=calibrationRootPath + "/" + self.detectorParams["extinction"],
            arm=self.arm,
            header=self._merged_spectrum_header(),
            recipeName=self.recipeName,
            startNightDate=self.startNightDate,
            sofName=self.sofName,
            debug=self.debug,
            qc=self.qc,
        )
        filePathFluxcal, products = fluxCalibrator.calibrate()
        self.products = concat_tables([self.products, products], ignore_index=True)
        self.rectifiedCalibrator = fluxCalibrator
        self.log.print("# FLUX CALIBRATION COMPLETED\n")

        return filePathFluxcal

    def _plot_stacked_spectrum_qcs(self, stackedSpectrum, orderJoins, filePathFluxcal):
        """*plot the merged-spectrum QC, and the flux-calibrated one when there is one*

        **Key Arguments:**

        - ``stackedSpectrum`` -- the stacked extraction
        - ``orderJoins`` -- the order joins
        - ``filePathFluxcal`` -- the path to the flux-calibrated spectrum, or None
        """
        from soxspipe.commonutils.toolkit import plot_merged_spectrum_qc

        self.products, filePath = plot_merged_spectrum_qc(
            merged_orders=stackedSpectrum,
            products=self.products,
            log=self.log,
            qcDir=self.qcDir,
            filenameTemplate=self.filenameTemplate,
            noddingSequence=False,
            dateObs=self.dateObs,
            arm=self.arm,
            recipeName=self.recipeName,
            orderJoins=orderJoins,
            debug=self.debug,
            fluxCalibrated=False,
            qcTable=self.qc,
            settings=self.settings,
            extractionNotes=list(self.extractionNotes),
            boxcarExtraction=self.isBoxcarSpectrum,
        )

        if filePathFluxcal:
            from astropy import units as u
            from astropy.table import Table

            from soxspipe.commonutils.spectrum_columns import calibrated_flux_column_name

            fluxcal_spec = Table.read(filePathFluxcal, format="fits")
            fluxcal_spec["WAVE"] = fluxcal_spec["WAVE"] * u.nm
            # THE PLOT DRAWS THE CALIBRATED FLUX FROM THE COUNTS COLUMN. THE TABLE CARRIES ITS OWN SNR
            fluxcal_spec["FLUX_COUNTS"] = fluxcal_spec[calibrated_flux_column_name(fluxcal_spec.colnames)]

            self.products, filePath = plot_merged_spectrum_qc(
                merged_orders=fluxcal_spec,
                products=self.products,
                log=self.log,
                qcDir=self.qcDir,
                filenameTemplate=self.filenameTemplate,
                noddingSequence=False,
                dateObs=self.dateObs,
                arm=self.arm,
                recipeName=self.recipeName,
                orderJoins=orderJoins,
                debug=self.debug,
                fluxCalibrated=True,
                qcTable=self.qc,
                settings=self.settings,
                extractionNotes=list(self.extractionNotes),
                rectified2dPath=self.rectified2dPath,
                boxcarExtraction=self.isBoxcarSpectrum,
            )

        return
