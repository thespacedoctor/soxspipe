#!/usr/bin/env python
"""
*Reduce SOXS/Xshooter data taken in nodding mode*

Author
: David Young & Marco Landoni

Date Created
: February 27, 2024
"""

from __future__ import annotations

################# GLOBAL IMPORTS ####################
import os
from collections.abc import Mapping, Sequence
from contextlib import closing
from dataclasses import dataclass
from types import MappingProxyType
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils.atomic_fits import write_hdulist_atomically
from soxspipe.commonutils.offset_frames import SKY_TYPE
from soxspipe.commonutils.on_target_frames import (
    build_on_target_frames,
    frames_named,
    without_untraced_positions,
)
from soxspipe.commonutils.rectified_frame import combine_shifted_counts
from soxspipe.commonutils.slit_end_margin import describe_near_slit_ends, object_position
from soxspipe.commonutils.spectrum_names import SPECTRUM_SUFFIX
from soxspipe.commonutils.stack_counts import pool_stack_counts
from soxspipe.commonutils.terminal_lines import erase_previous_line
from soxspipe.commonutils.toolkit import (
    concat_tables,
    generic_quality_checks,
    get_calibrations_path,
    spectroscopic_image_quality_checks,
    utcnow_string,
)

from .base_recipe import base_recipe
from .extraction_stacking import NO_TRACE_STANDARD_MESSAGE, extraction_stacking, slit_edge_failure
from .nod_2d_pair import NodPairAlignment, nod_2d_pair
from .nod_object_check import has_any_trace, nod_object_check, traced_positions

if TYPE_CHECKING:
    import pandas as pd

    from soxspipe.commonutils.rectified_frame import RectifiedMergedSet

os.environ["TERM"] = "vt100"

# TODO: WHEN COMBINING SPECTRA AT THE END, WE TAKE THE MEDIAN. IF WE USE SIGMA-CLIPPING FOLLOWED BY A MEAN
# COMBINE, WE CAN REMOVE CRHS FOR DATA SETS WITH MORE THAN 1 AB CYCLE.

# THE SUFFIX OF THE SOF NAME THE PER-CYCLE INSPECTION PASS OF A STANDARD STAR RUNS UNDER (--no-stack, DY-1723). EVERY
# PRODUCT AND QC NAME STARTS WITH THE SOF NAME, SO THIS KEEPS THE PASS'S PRODUCTS FROM OVERWRITING THE STACKED ONES
CYCLE_INSPECTION_SUFFIX = "_CYCLES"

# THE REJECTION OF A STANDARD-STAR FRAME IN AN OFFSET SOF: SOXS AND X-SHOOTER TAKE NO OFFSET STANDARDS (DY-2729)
OFFSET_STANDARD_REJECTION = (
    "Found a {dprType} file. soxspipe offset reduces only object frames, because SOXS and X-Shooter take no offset "
    "standards (DY-2500, DY-2729). Reduce a standard star with soxspipe stare or soxspipe nod."
)


@dataclass(frozen=True)
class StackedAbPair:
    """*what the stacked pass of a nodding SOF hands to ``produce_product``*

    **Key Arguments:**

    - ``stackedSpectrum`` -- the stacked extraction
    - ``orderJoins`` -- the order joins of the stacked extraction, or *None* when it found no object trace
    - ``forceFailure`` -- the response curve's failure flag, or *True* when the standard spills over the slit edge, or
      *False* when no response was built
    - ``rectified`` -- the merged 2D counts at the joins of the stacked spectrum, or *None* when the recipe makes no 2D
      spectrum
    """

    stackedSpectrum: pd.DataFrame
    orderJoins: Mapping[str, float] | None
    forceFailure: bool
    rectified: RectifiedMergedSet | None


def _offset_standard_frame_error(imageTypes: Sequence[str]) -> str | bool:
    """*the rejection message of the first standard-star frame of an offset SOF, or False when it has none*

    **Key Arguments:**

    - ``imageTypes`` -- the DPR TYPE value of each input frame

    **Return:**

    - ``error`` -- the rejection message, or False
    """
    for dprType in imageTypes:
        if str(dprType).split(",")[0] == "STD":
            return OFFSET_STANDARD_REJECTION.format(dprType=dprType)
    return False


class soxs_nod(nod_object_check, nod_2d_pair, extraction_stacking, base_recipe):
    """
    *Reduce SOXS/Xshooter data taken in nodding mode*

    **Key Arguments**

    - ``log`` -- logger
    - ``settings`` -- the settings dictionary
    - ``inputFrames`` -- input fits frames. Can be a directory, a set-of-files (SOF) file or a list of fits frame paths.
    - ``verbose`` -- verbose. True or False. Default *False*
    - ``overwrite`` -- overwrite the product file if it already exists. Default *False*
    - ``command`` -- the command called to run the recipe
    - ``debug`` -- generate debug plots. Default *False*
    - ``turnOffMP`` -- turn off multiprocessing. True or False. Default *False*. If True, multiprocessing will be turned off and the recipe will run in serial. This is useful for debugging.
    - ``recipeName`` -- the name of the recipe. Default "soxs-nod". This is used to retrieve the recipe settings from the settings dictionary and to name the product file (soxs_offset inherits soxs_nod)

    **Usage**

    ```python
    from soxspipe.recipes import soxs_nod
    productPath, qcTable = soxs_nod(
        log=log,
        settings=settings,
        inputFrames=fileList
    ).produce_product()
    ```
    """

    # EXTRACTION WARNINGS AND ERRORS FOR THE MERGED QC PLOTS.
    # AN IMMUTABLE DEFAULT, REBOUND (NEVER MUTATED) WHEN NOTES ARE ADDED
    extractionNotes = ()

    # THE ORDER-LEVEL JOIN RATIOS THAT THE FLAT-FIELDED EXTRACTIONS OF A STANDARD MEASURED SINCE THE LAST RESET, FOR ITS
    # RESPONSE PRODUCT (DY-2485). AN IMMUTABLE DEFAULT, REBOUND (NEVER MUTATED) WHEN AN EXTRACTION ADDS RATIOS
    orderJoinRatios = ()
    # THE CURVE SAMPLES THOSE EXTRACTIONS COLLECTED, RESET AND REBOUND WITH THE RATIOS (DY-2717)
    orderCurveSamples = ()

    # {(locationSetIndex, slot): FlatPassHandoff} OF THE FLATTENED EXTRACTIONS, READ BY THE NOT-FLATTENED PASS OF THE
    # SAME DIFFERENCE (DY-1680). AN IMMUTABLE DEFAULT, REBOUND (NEVER MUTATED) WHEN A FLAT EXTRACTION RUNS
    # THE FLAT PASS OF A PAIR ALWAYS RUNS FIRST, AND A NEW FLAT PASS REPLACES ITS KEY BEFORE ITS NOT-FLAT PASS READS IT
    flatPassHandoffs = MappingProxyType({})

    # TRUE ONCE A FLAT-FIELDED EXTRACTION REPORTS AN ORDER WHERE THE OBJECT SPILLS OVER THE SLIT EDGE (DY-2482). A
    # STANDARD STAR THAT SPILLS MAKES A WRONG RESPONSE CURVE, SO IT FAILS THE RECIPE
    slitEdgeSpill = False

    # TRUE ONCE A FLAT-FIELDED EXTRACTION OF A FLUX STANDARD REPORTS AN ORDER WHERE THE OBJECT IS WITHIN THE SLIT-END
    # MARGIN OF A USABLE SLIT END (DY-2509). IT FAILS THE RECIPE LIKE A SPILL
    nearSlitEdge = False
    # WHERE THAT STANDARD STAR AND THE USABLE SLIT END ARE, ONE DESCRIPTION FOR EACH EXTRACTION IT IS TOO CLOSE IN
    nearSlitEdgeDetails = ()

    # THE UVB/VIS MASTER BIAS THAT TAKES THE BIAS PEDESTAL OUT OF THE A AND B ERRORS, OR False (DY-1390)
    masterBias = False

    # THE HOST FEATURES FOUND IN THE A-B DIFFERENCES OF THE CURRENT PASS, OR None WHEN NO CHECK HAS RUN IN IT
    # (DY-2193). AN IMMUTABLE DEFAULT, REBOUND (NEVER MUTATED) WHEN A CHECK RUNS
    hostFeatures = None

    # A NODDING FRAME TAKES NO DARK, AS A-B REMOVES IT, SO A MASTER DARK IN A NIR NOD SOF DOES NOT SET THE READ NOISE
    # OR ADD TO THE SKY-FIT NOISE (DY-2335, DY-2341). THE STARE RECIPE KEEPS IT
    usesMasterDarkReadNoise: bool = False

    # A NOD AND AN OFFSET MEASURE NO SLIT ILLUMINATION, SO THE 2D SPECTRUM LINES ITS ORDERS UP ON THE OBJECT TRACE
    # (DY-2649). THE OFFSET RECIPE INHERITS IT
    slitOffsetsFromTraceOnly = True

    # EVERY FRAME OF THE SOF AS AN ENTRY, OFF FRAMES INCLUDED, OR None WHEN THE RECIPE HAS NOT BUILT THE LIST. THE
    # ON-TARGET LIST OF A PASS IS A SELECTION OF IT (DY-2356)
    onTargetCandidates = None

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
        recipeName="soxs-nod",
    ):
        # INHERIT INITIALISATION FROM  base_recipe
        super().__init__(
            log=log,
            settings=settings,
            inputFrames=inputFrames,
            overwrite=overwrite,
            recipeName=recipeName,
            command=command,
            debug=debug,
            verbose=verbose,
            turnOffMP=turnOffMP,
        )
        self.log = log
        log.debug("instansiating a new 'soxs_nod' object")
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
        # VERIFY THE FRAMES ARE THE ONES EXPECTED BY SOXS_NOD - NO MORE, NO LESS.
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

    def verify_input_frames(self):
        """*verify the input frame match those required by the soxs_nod recipe*

        If the fits files conform to the required input for the recipe, everything will pass silently; otherwise, an exception will be raised.
        """
        self.log.debug("starting the ``verify_input_frames`` method")

        error = False

        # BASIC VERIFICATION COMMON TO ALL RECIPES
        imageTypes, imageTech, imageCat = self._verify_input_frames_basics()
        arm = self.arm

        # AN OFFSET REDUCTION INHERITS THIS METHOD, SO NAME THE RECIPE ACTUALLY RUNNING
        isOffset = "offset" in self.recipeName
        recipe, frames = ("offset", "offset") if isOffset else ("nod", "nodding")

        # A NIR NOD SOF MAY CARRY A MASTER DARK, WHICH ONLY THE STARE MODE USES (DY-2194). AN OFFSET SOF CARRIES NONE,
        # BUT IT CARRIES THE SKY FRAMES OF THE OFFSET TEMPLATES (DY-2354), AND NO STANDARD FRAMES (DY-2729)
        allowedTypes = ["OBJECT", "LAMP,FLAT"]
        allowedTypes.extend([SKY_TYPE] if isOffset else ["STD,FLUX", "STD,TELLURIC", "DARK"])

        if isOffset:
            error = _offset_standard_frame_error(imageTypes)

        if not error:
            for i in imageTypes:
                if i not in allowedTypes:
                    error = (
                        f"Found a {i} file. Input frames for soxspipe {recipe} need to be an object/std {frames} "
                        f"frames, a dispersion map image (DISP_IMAGE_{arm}), a dispersion map table "
                        f"(DISP_TAB_{arm}), an order-location table (ORDER_TAB_{arm}) and a master-flat "
                        f"(MASTER_FLAT_{arm})."
                    )

        if not error:
            if isOffset:
                error = self._offset_input_frame_tech_error(imageTech, arm)
            else:
                error = self._nod_input_frame_tech_error(imageTech, imageTypes, arm)

        if not error:
            for i in [
                f"DISP_TAB_{self.arm}",
                f"ORDER_TAB_{self.arm}",
                f"DISP_IMAGE_{self.arm}",
            ]:
                if i not in imageCat:
                    error = (
                        f"Input frames for soxspipe {recipe} need to be an object/std {frames} frames, a dispersion "
                        f"map image (DISP_IMAGE_{arm}), a dispersion map table (DISP_TAB_{arm}), an order-location "
                        f"table (ORDER_TAB_{arm}) and a master-flat (MASTER_FLAT_{arm}). The sof file is missing a "
                        f"{i} frame."
                    )

        if error:
            erase_previous_line()
            self.log.print("# VERIFYING INPUT FRAMES - **ERROR**\n")
            self.log.print(self.inputFrames.summary)
            self.log.print("")
            raise TypeError(error)

        self.imageType = imageTypes[0]
        self.log.debug("completed the ``verify_input_frames`` method")
        return

    def _offset_input_frame_tech_error(self, imageTech: Sequence[str], arm: str) -> str | bool:
        """*report the first offset-mode technique the input frames should not carry*

        **Key Arguments:**

        - ``imageTech`` -- the DPR TECH value of each input frame
        - ``arm`` -- the arm the frames were taken with

        **Return:**

        - ``error`` -- the rejection message of the last offending frame, or False when every frame passes
        """
        error = False
        for i in imageTech:
            if i not in [
                "IMAGE",
                "ECHELLE,SLIT",
                "ECHELLE,MULTI-PINHOLE",
                "ECHELLE,SLIT,OFFSET",
                "ECHELLE,SLIT,GENOFFSET",
                "ECHELLE,SLIT,NODDING",
                "ECHELLE,SLIT,STARE",
            ]:
                error = (
                    f"Found a {i} file. Input frames for soxspipe offset need to be an object/std offset "
                    f"frames, a dispersion map image (DISP_IMAGE_{arm}), a dispersion map table "
                    f"(DISP_TAB_{arm}), an order-location table (ORDER_TAB_{arm}) and a master-flat "
                    f"(MASTER_FLAT_{arm})."
                )

        return error

    def _nod_input_frame_tech_error(self, imageTech, imageTypes, arm):
        """*report the first nodding-mode technique the input frames should not carry*

        **Key Arguments:**

        - ``imageTech`` -- the DPR TECH value of each input frame
        - ``imageTypes`` -- the DPR TYPE value of each input frame, in the same order
        - ``arm`` -- the arm the frames were taken with

        **Return:**

        - ``error`` -- the rejection message of the last offending frame, or False when every frame passes
        """
        error = False
        for i, ii in zip(imageTech, imageTypes, strict=False):
            if ii in ["STD,FLUX", "STD,TELLURIC"]:
                pass
            elif i not in [
                "IMAGE",
                "ECHELLE,SLIT",
                "ECHELLE,MULTI-PINHOLE",
                "ECHELLE,SLIT,NODDING",
                "ECHELLE,SLIT,STARE",
            ]:
                error = (
                    f"Found a {i} file. Input frames for soxspipe nod need to be an object/std nodding "
                    f"frames, a dispersion map image (DISP_IMAGE_{arm}), a dispersion map table "
                    f"(DISP_TAB_{arm}), an order-location table (ORDER_TAB_{arm}) and a master-flat "
                    f"(MASTER_FLAT_{arm})."
                )

        return error

    def produce_product(self):
        """*The code to generate the product of the soxs_nod recipe*

        **Return:**

        - ``productPath`` -- the path to the final product. Always None for this recipe.
        - ``qcTable`` -- the quality control table the recipe reports

        **Usage**

        ```python
        from soxspipe.recipes import soxs_nod
        recipe = soxs_nod(
            log=log,
            settings=settings,
            inputFrames=fileList
        )
        productPath, qcTable = recipe.produce_product()
        ```
        """
        self.log.debug("starting the ``produce_product`` method")

        from soxspipe.commonutils.toolkit import quicklook_image

        # A SPILL FROM AN EARLIER RUN OF THIS INSTANCE MUST NOT FAIL THIS ONE
        self.slitEdgeSpill = False
        self.nearSlitEdge = False
        self.nearSlitEdgeDetails = ()

        arm = self.arm
        kw = self.kw

        productPath = None

        allObjectFrames, allFilenames = self._read_nod_object_frames(kw)
        # THE ATTACHED-ARC TEST MEASURES THE ARC FROM THE FIRST START AND LAST END OF THE BLOCK (DY-1666)
        self.scienceHeaders = [frame.header.copy() for frame in allObjectFrames]
        # EVERY A AND B FRAME IS ON TARGET. THE LIST IS BUILT NOW, BECAUSE THE PRODUCT WRITES SCRUB THE HEADERS
        self._build_on_target_frames(allFilenames)
        master_flat, orderTablePath, responseFunctionPath = self._read_nod_calibration_inputs(kw, arm)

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

        (
            allFrameA,
            allFrameB,
            allFrameAOffsets,
            allFrameBOffsets,
            allFrameANames,
            allFrameBNames,
        ) = self._split_ab_frames(allObjectFrames, allFilenames, kw)
        # THE SPLIT HOLDS THE FRAMES NOW. DROPPING THIS LIST LETS THE ALIGNED FRAMES REPLACE THE ORIGINALS IN MEMORY
        del allObjectFrames
        self._check_ab_balance(allFrameA, allFrameB, allFrameAOffsets, allFrameBOffsets)

        forceFailure = False
        shouldStack = self._should_align_and_stack()
        # THE ALIGNMENT REPLACES THE FRAMES OF THE STACKED PASS, SO THE INSPECTION PASS KEEPS THE ORIGINALS FIRST
        cycleFrames = self._copy_frames_for_cycle_pass(
            allFrameA, allFrameB, allFrameANames, allFrameBNames, shouldStack
        )
        # A ROW LEFT BY AN EARLIER RUN WOULD DECIDE THE STATUS OF THIS SOF IF THIS RUN'S CYCLE PASS FAILS OR IS EMPTY
        self._delete_stale_cycle_qc_rows()
        if shouldStack:
            allFrameA, allFrameB, shiftAndAdd, pairAlignment = self._align_ab_frames(
                allFrameA, allFrameB, allFrameANames, allFrameBNames
            )
            stacked = self._reduce_stacked_ab_pair(
                allFrameA,
                allFrameB,
                orderTablePath=orderTablePath,
                master_flat=master_flat,
                shiftAndAdd=shiftAndAdd,
                frameNames=(allFrameANames, allFrameBNames),
                pairAlignment=pairAlignment,
            )
            stackedSpectrum, orderJoins = stacked.stackedSpectrum, stacked.orderJoins
            forceFailure, rectified = stacked.forceFailure, stacked.rectified
        else:
            # NO 2D SPECTRUM FOR A RUN WITH NO STACK
            rectified = None
            stackedSpectrum, orderJoins = self._reduce_each_nodding_cycle(
                allFrameA,
                allFrameB,
                allFrameANames,
                allFrameBNames,
                orderTablePath=orderTablePath,
                master_flat=master_flat,
            )

        # CHECK IF FLUX CALIBRATION IS REQUESTED
        filePathFluxcal = None
        if responseFunctionPath:
            filePathFluxcal = self._flux_calibrate_nod_stack(
                responseFunctionPath, stackedSpectrum, allFrameA, allFrameB
            )

        # THE SHIFT IS THE LAST CHANGE TO THE SPECTRUM, SO THE ASCII FILE AND THE PLOTS SHOW THE FINAL WAVELENGTHS
        self._barycentre_science_spectrum()
        self._write_ascii_spectrum(bool(filePathFluxcal))
        self._write_rectified_2d_products(rectified)
        self._report_unwritten_2d(isStacked=shouldStack)
        self._plot_nod_stacked_spectrum_qcs(stackedSpectrum, orderJoins, filePathFluxcal)

        qcTable = self.report_output()
        if cycleFrames:
            qcTable = self._extract_each_cycle_as_well(cycleFrames, qcTable, orderTablePath, master_flat)
        self.clean_up(forceFail=forceFailure)

        self.log.debug("completed the ``produce_product`` method")

        return productPath, qcTable

    def _build_on_target_frames(self, allFilenames: Sequence[str]) -> None:
        """*list the frames the recipe read, and take every one of them as on target*

        Sets ``self.onTargetCandidates`` and ``self.onTargetFrames``. A recipe with frames that are not on target
        narrows ``onTargetFrames`` afterwards.

        **Key Arguments:**

        - ``allFilenames`` -- the file names of the frames, in the order of ``self.scienceHeaders``
        """
        self.onTargetCandidates = build_on_target_frames(self.scienceHeaders, allFilenames, self.kw, self.arm, self.log)
        self.onTargetFrames = self.onTargetCandidates

    def _leave_untraced_frames_out(
        self, spectra: Sequence[Any], frameNames: Sequence[Sequence[str]], labels: Sequence[str]
    ) -> None:
        """*take the frames of a position that found no object trace out of the on-target list*

        A position with no trace is not in the merged spectrum. Only its frames leave, with a warning that names
        them (Dave, 2026-11-24). A spectrum of ``False`` means the pass made one extraction of the combined frame, so
        no position is left out. Updates ``self.onTargetFrames``.

        **Key Arguments:**

        - ``spectra`` -- the order-merged spectrum of each position, *None* for a position with no trace
        - ``frameNames`` -- the file names of the frames of each position, in the order of ``spectra``
        - ``labels`` -- what each position's frames are called in the warning, in the order of ``spectra``: for
          example ``A frame of cycle 2``
        """
        if self.onTargetFrames is None:
            return
        positions = [
            (spectrum is not None, names, label)
            for spectrum, names, label in zip(spectra, frameNames, labels, strict=True)
        ]
        self.onTargetFrames = without_untraced_positions(self.onTargetFrames, positions, self.log)

    def _should_align_and_stack(self):
        """*decide whether to align and stack the frames before extraction, or to extract each cycle on its own*

        The ``stack_before_extraction`` recipe setting decides, and defaults to True. A standard star is aligned
        and stacked whatever the setting says, so that its SOF still yields one response curve. The command-line
        option ``--no-stack`` overrides the setting: a science SOF is extracted cycle by cycle, and a standard is
        still stacked, without a warning, and then also extracted cycle by cycle (see
        `_extract_each_cycle_as_well`).

        **Return:**

        - ``shouldStack`` -- True to align the frames along the slit and stack them before extraction
        """
        isEnabled = bool(self.recipeSettings.get("stack_before_extraction", True))
        isOverridden = self._stacking_override_requested()
        if self._is_standard_star() and (isOverridden or not isEnabled):
            if not isOverridden:
                self.log.warning(
                    "stack_before_extraction is off, but a standard star is always aligned and stacked so that the "
                    "SOF still yields one response curve."
                )
            return True
        return isEnabled and not isOverridden

    def _copy_frames_for_cycle_pass(self, allFrameA, allFrameB, allFrameANames, allFrameBNames, shouldStack):
        """*keep the frames the per-cycle inspection pass of a stacked standard star will need*

        The alignment of the stacked pass replaces the entries of the frame lists with aligned frames. This keeps
        lists that still hold the original frames, without copying the frames themselves.

        A stacked standard star is also extracted cycle by cycle when the user asked for it with ``--no-stack`` and
        the SOF holds at least two cycles. One cycle gives the same extraction either way.

        **Key Arguments:**

        - ``allFrameA`` -- the A frames
        - ``allFrameB`` -- the B frames
        - ``allFrameANames`` -- the A frames' file names
        - ``allFrameBNames`` -- the B frames' file names
        - ``shouldStack`` -- True when the SOF is aligned and stacked

        **Return:**

        - ``cycleFrames`` -- the frame lists and the file names, or *None* when there is no inspection pass
        """
        if not (shouldStack and self._stacking_override_requested() and self._is_standard_star()):
            return None
        if len(allFrameA) < 2:
            return None
        # THE ALIGNMENT BUILDS NEW FRAMES AND LEAVES ITS SOURCES UNCHANGED, SO COPYING THE LISTS IS ENOUGH
        return list(allFrameA), list(allFrameB), list(allFrameANames), list(allFrameBNames)

    def _delete_stale_cycle_qc_rows(self):
        """*delete the ``<sof>_CYCLES.sof`` QC rows an earlier ``--no-stack`` run of this SOF wrote*

        Those rows decide the status of ``<sof>.sof`` when the QC ranges are applied again, so no run may leave them
        behind. They go before any pass runs, so a cycle pass that fails or finds nothing cannot leave an old row to
        decide the status.
        """
        if not getattr(self, "conn", None):
            return
        staleName = f"{self.sofName}{CYCLE_INSPECTION_SUFFIX}.sof"
        # THE CONNECTION IS AUTOCOMMIT, SO THE DELETE NEEDS NO COMMIT
        with closing(self.conn.cursor()) as cursor:
            cursor.execute("delete from quality_control where sof_name = ?", (staleName,))

    def _extract_each_cycle_as_well(self, cycleFrames, stackedQc, orderTablePath, master_flat):
        """*extract each cycle of a stacked standard star on its own, for inspection only (``--no-stack``)*

        The stacked pass has written the SOF-level products and the response curve. This pass builds no response.
        It runs under the SOF name with ``_CYCLES`` appended, so its products and QC rows sit beside the stacked
        ones and overwrite none of them. The names are restored afterwards, whatever happens. If this pass fails, the
        QC and product tables of the stacked pass are restored too. An exception in this pass is not caught: it
        aborts the run, as it does in the per-frame pass of a stare standard.

        **Key Arguments:**

        - ``cycleFrames`` -- the frames and file names from `_copy_frames_for_cycle_pass`
        - ``stackedQc`` -- the QC table the stacked pass reported
        - ``orderTablePath`` -- the path to the order table
        - ``master_flat`` -- the master flat, or False

        **Return:**

        - ``qcTable`` -- the QCs of the stacked pass and of the cycle pass. Also set as ``self.qc``
        """
        import pandas as pd

        sofName, filenameTemplate, extractionNotes = self.sofName, self.filenameTemplate, self.extractionNotes
        stackedTables, stackedList = (self.qc, self.products), self.onTargetFrames
        # THE STACKED PASS MAY HAVE LEFT FRAMES OUT. THIS PASS COUNTS ITS OWN CYCLES FROM THE FULL LIST
        if self.onTargetCandidates is not None:
            self.onTargetFrames = frames_named(self.onTargetCandidates, self._on_target_names(cycleFrames))
        templateStem, templateExtension = os.path.splitext(filenameTemplate)
        self.qc, self.products = self._empty_qc_and_product_tables(pd)
        self.extractionNotes = ()
        isDone = False
        try:
            self.sofName = f"{sofName}{CYCLE_INSPECTION_SUFFIX}"
            self.filenameTemplate = f"{templateStem}{CYCLE_INSPECTION_SUFFIX}{templateExtension}"
            self.log.print(f"\n# EXTRACTING EACH CYCLE ON ITS OWN ({self.sofName}), FOR INSPECTION")
            cycleQc = self._inspect_each_cycle(cycleFrames, orderTablePath, master_flat)
            isDone = True
        finally:
            self.sofName, self.filenameTemplate, self.extractionNotes = sofName, filenameTemplate, extractionNotes
            self.onTargetFrames = stackedList
            # A PASS THAT FAILED MUST NOT TAKE THE QCS AND PRODUCTS OF THE STACKED PASS WITH IT
            if not isDone:
                self.qc, self.products = stackedTables
        self.qc = self._concat_qc_tables([stackedQc, cycleQc])
        return self.qc

    @staticmethod
    def _on_target_names(cycleFrames: tuple[Any, ...]) -> list[str]:
        """*the file names of the frames of the cycle pass that are on target: every A and B frame*

        **Key Arguments:**

        - ``cycleFrames`` -- the A frames, B frames and their file names, from `_copy_frames_for_cycle_pass`

        **Return:**

        - ``names`` -- the file names of the A and B frames
        """
        _, _, namesA, namesB = cycleFrames
        return [*namesA, *namesB]

    def _inspect_each_cycle(self, cycleFrames, orderTablePath, master_flat):
        """*extract, plot and report each cycle on its own, without flux calibration or a response curve*

        **Key Arguments:**

        - ``cycleFrames`` -- the A frames, B frames and their file names
        - ``orderTablePath`` -- the path to the order table
        - ``master_flat`` -- the master flat, or False

        **Return:**

        - ``qcTable`` -- the QCs of the cycle pass
        """
        # WITH NO TRACE IN ANY CYCLE THE SPECTRUM IS A BOXCAR, AND A STANDARD FAILS ON `OBJECT DETECTED` (DY-2727)
        stackedSpectrum, orderJoins = self._reduce_each_nodding_cycle(
            *cycleFrames, orderTablePath=orderTablePath, master_flat=master_flat
        )
        self._write_ascii_spectrum(False)
        self._plot_nod_stacked_spectrum_qcs(stackedSpectrum, orderJoins, None)
        return self.report_output()

    def _write_ascii_spectrum(self, isFluxCalibrated):
        """*write the ASCII spectrum of this pass from its* ``_SPECTRUM`` *table*

        Updates ``self.products``. The table is the one `stack_extractions` wrote under the current filename
        template, so the ``_CYCLES`` inspection pass finds its own. A flux calibration replaces it with the calibrated
        table. A pass with no flux calibration (no response product, a standard star, or the ``_CYCLES`` pass) writes
        the ASCII spectrum in counts.

        **Key Arguments:**

        - ``isFluxCalibrated`` -- is the stacked table the flux-calibrated spectrum? It sets the product description
        """
        from soxspipe.commonutils.spectrum_ascii import write_ascii_spectrum_product

        spectrumPath = f"{self.productDir}/{self.filenameTemplate.replace('.fits', SPECTRUM_SUFFIX + '.fits')}"
        self.products = write_ascii_spectrum_product(
            spectrumPath, isFluxCalibrated, self.products, self.recipeName, self.dateObs
        )

    def _aligns_each_order(self):
        """*decide whether each order of a frame gets its own slit shift*

        Only SOXS VIS does. SOXS NIR and every X-Shooter arm get one shift per frame. See `aligns_each_order`.

        **Return:**

        - ``isPerOrder`` -- True for SOXS VIS
        """
        from soxspipe.commonutils.nod_frames import aligns_each_order

        return aligns_each_order(self.inst, self.arm)

    def _align_ab_frames(self, allFrameA, allFrameB, allFrameANames, allFrameBNames):
        """*align the A frames to each other and the B frames to each other along the slit*

        Each frame is traced on its cycle difference with its partner, so both groups are measured before either is
        resampled. The two lists are changed in place: each original frame is replaced by its aligned frame as soon
        as that exists. Updates ``self.qc`` and ``self.products``.

        The position of the object in the reference frame of each group is measured here too, even for a group of one
        frame. Their difference is the slit shift that puts the B-A difference onto the A-B difference.

        **Key Arguments:**

        - ``allFrameA`` -- the A frames
        - ``allFrameB`` -- the B frames
        - ``allFrameANames`` -- the A frames' file names
        - ``allFrameBNames`` -- the B frames' file names

        **Return:**

        - ``allFrameA`` -- the aligned A frames
        - ``allFrameB`` -- the aligned B frames
        - ``shiftAndAdd`` -- the ``shift_and_add_plan`` that combines the A-B and B-A differences, or *None* when the
          object position was not measured at both nod positions, or when the throw is shorter than the aperture
        - ``pairAlignment`` -- the ``NodPairAlignment``: the plan that was measured, also when the throw is too short,
          the map images, and the commanded throw
        """
        from soxspipe.commonutils.nod_frames import commanded_throw
        from soxspipe.commonutils.nod_shift_and_add import build_shift_and_add_plan, plan_clears_aperture
        from soxspipe.commonutils.slit_alignment import frame_group
        from soxspipe.commonutils.slit_coverage import frame_order_shifts

        results = self._align_frame_groups(
            [frame_group(allFrameA, allFrameB, allFrameANames), frame_group(allFrameB, allFrameA, allFrameBNames)],
            measureSingleFrames=True,
        )
        obsDateUtc = allFrameA[0].header[self.kw("DATE_OBS")]
        self._record_slit_alignment(results, obsDateUtc=obsDateUtc, hasShifts=len(allFrameA) > 1)
        shiftAndAdd = build_shift_and_add_plan(self.log, *results)
        mapImages = next((result.mapImages for result in results if result.mapImages is not None), None)
        pairAlignment = NodPairAlignment(
            shiftAndAdd,
            mapImages,
            commanded_throw(allFrameA, allFrameB, self.kw),
            (frame_order_shifts(results[0], allFrameANames), frame_order_shifts(results[1], allFrameBNames)),
        )
        if shiftAndAdd is not None and not plan_clears_aperture(
            self.log, shiftAndAdd, self._horne_aperture_pixels(allFrameA[0])
        ):
            shiftAndAdd = None
        self._record_nod_combination(shiftAndAdd, obsDateUtc)
        return allFrameA, allFrameB, shiftAndAdd, pairAlignment

    def _horne_aperture_pixels(self, frame):
        """*the full length of the Horne extraction aperture in binned pixels of a frame*

        **Key Arguments:**

        - ``frame`` -- a frame whose header gives the binning

        **Return:**

        - ``aperturePixels`` -- the aperture length, with the binning divided out as ``horne_extraction`` does
        """
        from soxspipe.commonutils.nod_shift_and_add import horne_aperture_pixels

        binx, biny = self._frame_binning(frame)
        return horne_aperture_pixels(
            self.recipeSettings["horne-extraction-slit-length"], self.detectorParams["dispersion-axis"], binx, biny
        )

    def _frame_binning(self, frame):
        """*the binning of a frame, or 1 by 1 when its header has no usable binning*

        **Key Arguments:**

        - ``frame`` -- a frame whose header gives the binning

        **Return:**

        - ``binning`` -- the ``(binx, biny)`` binning
        """
        try:
            return int(frame.header[self.kw("WIN_BINX")]), int(frame.header[self.kw("WIN_BINY")])
        except (KeyError, TypeError, ValueError) as e:
            self.log.debug(f"_frame_binning: no usable binning in the header, so 1 by 1 is used: {e}")
            return 1, 1

    def _check_host_contamination(self, difference):
        """*look for host emission at the opposite nod position of an A-B difference (DY-2193)*

        The features are added to ``self.hostFeatures``, which `_record_host_contamination` reads. The check is
        information only: when it cannot run, the log says why and the reduction goes on. An offset run has no
        opposite nod position, so it is not checked.

        **Key Arguments:**

        - ``difference`` -- the A-B difference before flat-fielding. The flat's fall-off at the slit edges would
          otherwise give false traces there
        """
        from soxspipe.commonutils.nod_host_contamination import DEFAULT_SIGMA_LIMIT, find_host_contamination
        from soxspipe.commonutils.slit_alignment import read_two_d_map_images
        from soxspipe.commonutils.toolkit import get_skylines_dataframe

        if "nod" not in self.recipeName:
            return
        # THE CHECK ONLY FLAGS THE PRODUCT, SO NO FAILURE OF IT MAY STOP THE REDUCTION
        try:
            features = find_host_contamination(
                difference,
                read_two_d_map_images(self.twoDMap, *self._frame_binning(difference), self.kw),
                self._horne_aperture_pixels(difference),
                sigmaLimit=float(self.recipeSettings.get("host-contamination-sigma", DEFAULT_SIGMA_LIMIT)),
                skylineWavelengthsNm=get_skylines_dataframe(self.log, self.settings, self.arm)["WAVELENGTH"].to_numpy(),
                log=self.log,
            )
        except Exception as e:
            self.log.warning(f"The check for host emission at the opposite nod position could not run: {e}")
            return
        self.hostFeatures = (*(self.hostFeatures or ()), *features)

    def _record_host_contamination(self, dateFrame):
        """*record the host features of the pass as a QC, and warn with their wavelengths when there are any*

        The QC is information only and has no acceptable range, so it never fails the recipe. Nothing is recorded
        when no check ran in the pass. ``self.hostFeatures`` is reset, so the next pass starts clean. Updates
        ``self.qc`` and ``self.extractionNotes``.

        **Key Arguments:**

        - ``dateFrame`` -- the frame whose observation date is recorded against the QC
        """
        from soxspipe.commonutils.extraction_notes import format_extraction_notes
        from soxspipe.commonutils.nod_host_contamination import host_contamination_message, merge_host_features

        if self.hostFeatures is None:
            return
        merged = merge_host_features(self.hostFeatures)
        self.hostFeatures = None
        self.add_qc(
            qcName="NOD HOST CONTAM",
            qcValue=len(merged),
            qcComment="Narrow features at the opposite nod position the object does not explain (host emission)",
            reductionDateUtc=utcnow_string(),
            qcUnit=None,
            toHeader=True,
            obsDateUtc=dateFrame.header[self.kw("DATE_OBS")],
        )
        message = host_contamination_message(merged)
        if message is None:
            return
        self.log.warning(message)
        notes = [note for note in format_extraction_notes([("WARNING", message)]) if note not in self.extractionNotes]
        self.extractionNotes = (*self.extractionNotes, *notes)

    def _record_nod_combination(self, shiftAndAdd, obsDateUtc):
        """*record in the QC table whether the nod pair was combined, and how many shifts were median-filled*

        Updates ``self.qc``.

        **Key Arguments:**

        - ``shiftAndAdd`` -- the ``shift_and_add_plan``, or *None* when the pair is extracted as two differences
        - ``obsDateUtc`` -- the observation date to record against the QCs
        """
        reductionDateUtc = utcnow_string()
        self.add_qc(
            qcName="NOD COMBINED",
            qcValue=int(shiftAndAdd is not None),
            qcComment="1 if the A-B and B-A differences were combined and extracted once, 0 if extracted separately",
            reductionDateUtc=reductionDateUtc,
            qcUnit=None,
            toHeader=True,
            obsDateUtc=obsDateUtc,
        )
        self.add_qc(
            qcName="NOD COMBINE FALLBACK NUM",
            qcValue=0 if shiftAndAdd is None else shiftAndAdd.fallbackCount,
            qcComment="Orders with a median-filled nod shift, as a nod position was unmeasured. 0 if NOD COMBINED is 0",
            reductionDateUtc=reductionDateUtc,
            qcUnit=None,
            toHeader=True,
            obsDateUtc=obsDateUtc,
        )

    def _align_frame_groups(self, groups, measureSingleFrames=False):
        """*align each group of frames along the slit, to the first of them in time*

        **Key Arguments:**

        - ``groups`` -- the ``frame_group`` objects to align. Their ``frames`` lists are changed in place
        - ``measureSingleFrames`` -- if True, a group of one frame has its trace position measured too. Default *False*

        **Return:**

        - ``results`` -- the ``slit_alignment_result`` of each group
        """
        from soxspipe.commonutils.slit_alignment import align_frame_groups_along_slit

        return align_frame_groups_along_slit(
            log=self.log,
            groups=groups,
            twoDMapPath=self.twoDMap,
            dispersionMap=self.dispMap,
            settings=self.settings,
            recipeSettings=self.recipeSettings,
            recipeName=self.recipeName,
            perOrder=self._aligns_each_order(),
            startNightDate=self.startNightDate,
            measureSingleFrames=measureSingleFrames,
        )

    def _record_slit_alignment(self, results, obsDateUtc, hasShifts):
        """*record the fallback count as a QC and the shifts as a QC plot product*

        ``self.dateObs`` is not set until the extractions are stacked, so the observation date is passed in.
        Updates ``self.qc`` and ``self.products``.

        **Key Arguments:**

        - ``results`` -- the ``slit_alignment_result`` of each group aligned
        - ``obsDateUtc`` -- the observation date to record against the QC and the product
        - ``hasShifts`` -- True when the groups held more than one frame, so there are shifts to plot
        """
        import pandas as pd

        from soxspipe.commonutils.slit_alignment_qc import plot_slit_alignment_qc

        reductionDateUtc = utcnow_string()
        self.add_qc(
            qcName="SLIT ALIGN FALLBACK NUM",
            qcValue=sum(result.fallbackCount for result in results),
            qcComment="Number of slit shifts taken from other orders or frames, as no object trace was found",
            reductionDateUtc=reductionDateUtc,
            qcUnit=None,
            toHeader=True,
            obsDateUtc=obsDateUtc,
        )
        if not hasShifts:
            return

        filename = self.sofName + "_SLIT_ALIGN_QC_PLOT.pdf"
        filePath = f"{self.qcDir}/{filename}"
        plot_slit_alignment_qc(
            shifts=pd.concat([result.shifts for result in results], ignore_index=True),
            title=f"Slit alignment ({self.arm.upper()})",
            filePath=filePath,
        )
        self.add_product(
            productLabel="SLIT_ALIGNMENT_QC_PLOT",
            fileName=filename,
            filePath=filePath,
            productDesc="Slit shift of each frame, or order of a frame, applied before stacking",
            reductionDateUtc=reductionDateUtc,
            fileType="PDF",
            label="QC",
            obsDateUtc=obsDateUtc,
        )

    def _read_nod_object_frames(self, kw):
        """*read the nodding science frames of the first frame type that has any*

        Sets ``self.masterHeaderFrame``. Flux-standard input also renames the recipe to its ``-std`` variant,
        re-reads ``self.recipeSettings`` and moves ``self.productDir`` to match.

        **Key Arguments:**

        - ``kw`` -- the keyword lookup

        **Return:**

        - ``allObjectFrames`` -- the science frames, as CCDData objects
        - ``allFilenames`` -- the frames' file names, with the ``_pre`` suffix removed
        """
        from astropy import units as u

        from soxspipe.commonutils.fits_headers import read_ccd

        # OBJECT/STANDARD FRAMES
        types = ["OBJECT", "STD,FLUX", "STD,TELLURIC"]
        allObjectFrames, allFilenames = [], []
        self.masterHeaderFrame = False
        for t in types:
            add_filters = {kw("DPR_TYPE"): t, kw("DPR_TECH"): "ECHELLE,SLIT,NODDING"}
            for i in self.inputFrames.files_filtered(include_path=True, **add_filters):
                if t == "STD,FLUX" and "-std" not in self.recipeName:
                    self.recipeName += "-std"
                    self.recipeSettings = self.get_recipe_settings()
                    self.productDir = self.productDir.replace("soxs-nod", "soxs-nod-std")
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
            if len(allObjectFrames):
                break

        return allObjectFrames, allFilenames

    def _read_nod_calibration_inputs(self, kw, arm):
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

    def _read_master_bias(self, kw, arm):
        """*read the UVB/VIS master bias the SOF names, so the bias pedestal can leave the A and B errors*

        NIR frames carry no bias pedestal, so a NIR reduction never looks for one.

        **Key Arguments:**

        - ``kw`` -- the keyword lookup
        - ``arm`` -- the arm the frames were taken with

        **Return:**

        - ``masterBias`` -- the master bias, or False on NIR or when the SOF names none
        """
        from astropy import units as u

        from soxspipe.commonutils.fits_headers import read_ccd

        if arm.upper() not in ("UVB", "VIS"):
            return False

        masterBias = False
        add_filters = {kw("PRO_CATG"): f"MASTER_BIAS_{arm}"}
        for i in self.inputFrames.files_filtered(include_path=True, **add_filters):
            masterBias = read_ccd(
                i,
                hdu=0,
                unit=u.electron,
                hdu_uncertainty="ERRS",
                hdu_mask="QUAL",
                hdu_flags="FLAGS",
                key_uncertainty_type="UTYPE",
            )

        if masterBias is False:
            self.log.warning(
                f"The sof file names no MASTER_BIAS_{arm} frame, so the {arm} difference-frame errors still count "
                "the bias pedestal as photon noise."
            )

        return masterBias

    def _split_ab_frames(self, allObjectFrames, allFilenames, kw):
        """*split the science frames into A and B frames by the sign of their cumulative nodding offset*

        See `split_ab_frames`.

        **Key Arguments:**

        - ``allObjectFrames`` -- the science frames
        - ``allFilenames`` -- the science frames' file names, in the same order
        - ``kw`` -- the keyword lookup

        **Return:**

        - ``allFrameA``, ``allFrameB``, ``allFrameAOffsets``, ``allFrameBOffsets``, ``allFrameANames``,
          ``allFrameBNames`` -- the A and B frames, their offsets and their file names
        """
        from soxspipe.commonutils.nod_frames import split_ab_frames

        return split_ab_frames(allObjectFrames, allFilenames, kw)

    def _check_ab_balance(self, allFrameA, allFrameB, allFrameAOffsets, allFrameBOffsets):
        """*refuse nodding frames that make no A-B pairs of one exposure time and announce the cycles to process*

        See `check_ab_exposure_times` and `check_ab_balance`.

        **Key Arguments:**

        - ``allFrameA`` -- the A frames
        - ``allFrameB`` -- the B frames
        - ``allFrameAOffsets`` -- the cumulative offsets of the A frames
        - ``allFrameBOffsets`` -- the cumulative offsets of the B frames

        **Return:**

        - ``uniqueOffsets`` -- the distinct A-frame offsets
        """
        from soxspipe.commonutils.nod_frames import check_ab_balance, check_ab_exposure_times

        check_ab_exposure_times(self.log, allFrameA, allFrameB, self.kw)
        return check_ab_balance(self.log, allFrameAOffsets, allFrameBOffsets)

    def _reduce_each_nodding_cycle(
        self, allFrameA, allFrameB, allFrameANames, allFrameBNames, orderTablePath, master_flat
    ):
        """*extract each AB cycle on its own and stack the extractions*

        Pairs the A frames and the B frames in order of observation date, each with its file name. When no cycle found
        an object trace, every cycle is extracted again as a robust boxcar at each nod position (DY-2746).

        **Key Arguments:**

        - ``allFrameA`` -- the A frames
        - ``allFrameB`` -- the B frames
        - ``allFrameANames`` -- the A frames' file names
        - ``allFrameBNames`` -- the B frames' file names
        - ``orderTablePath`` -- the path to the order table
        - ``master_flat`` -- the master flat, or False

        **Return:**

        - ``stackedSpectrum`` -- the stacked extraction
        - ``orderJoins`` -- the order joins of the last cycle that found an object trace, or of the last boxcar
        """
        from soxspipe.commonutils.toolkit import quicklook_image

        cycleSpectraA = []
        cycleSpectraB = []
        positions = ()
        stateBefore = self._pass_state()
        masterFlat = master_flat if self.recipeSettings["use_flat"] and master_flat else False
        orderJoins = None
        sequenceCount = 1
        cycleRons = ()
        # SORT FRAMEA AND FRAMEB LOOPING AT THEIR MJDOBS KEYWORD IN THE HEADER IN ORDER TO THE CLOSEST A AND B
        # FRAMES IN TIME
        allFrameA, allFrameANames = self._sorted_with_their_names(allFrameA, allFrameANames)
        allFrameB, allFrameBNames = self._sorted_with_their_names(allFrameB, allFrameBNames)

        for frameA, frameB, frameAName, frameBName in zip(
            allFrameA, allFrameB, allFrameANames, allFrameBNames, strict=False
        ):
            self.log.print(f"Processing AB Nodding Sequence {sequenceCount}")
            if False:
                import matplotlib

                matplotlib.use("MacOSX")
                quicklook_image(
                    log=self.log,
                    CCDObject=frameA,
                    show=True,
                    ext=False,
                    stdWindow=1,
                    title=False,
                    surfacePlot=False,
                    saveToPath=False,
                )
                quicklook_image(
                    log=self.log,
                    CCDObject=frameB,
                    show=False,
                    ext=False,
                    stdWindow=1,
                    title=False,
                    surfacePlot=False,
                    saveToPath=False,
                )
                # SAVE FRAMEA AND FRAMEB TO DISK IN TEMPORARY FILE
                filenameA = self.sofName + f"_A_{sequenceCount}.fits"
                filenameB = self.sofName + f"_B_{sequenceCount}.fits"
                filePathA = f"{self.productDir}/{filenameA}"
                filePathB = f"{self.productDir}/{filenameB}"
                frameA.write(filePathA, overwrite=True, checksum=True)
                frameB.write(filePathB, overwrite=True, checksum=True)

            # THE RAW-FRAME FILTER MATCHES THE SOF FILE NAMES, NOT THE ARCFILE OF THE FRAME HEADERS
            rawFrames = [frameAName, frameBName]

            # INJECT KEYWORDS INTO HEADER
            self.update_fits_keywords(frame=frameA, rawFrames=rawFrames)
            self.update_fits_keywords(frame=frameB, rawFrames=rawFrames)
            cycleRons = (*cycleRons, self._difference_read_noise(frameA, frameB))

            # PROCESSING SINGLE SEQUENCE
            mergedSpectrumDF_A, mergedSpectrumDF_B, cycleJoins = self.process_single_ab_nodding_cycle(
                aFrame=frameA,
                bFrame=frameB,
                locationSetIndex=sequenceCount,
                orderTablePath=orderTablePath,
                masterFlat=masterFlat,
            )
            # A CYCLE WITH NO OBJECT TRACE REPORTS NO ORDER JOINS, SO KEEP THE LATEST ONES AN EARLIER CYCLE FOUND
            if cycleJoins is not None:
                orderJoins = cycleJoins
            cycleSpectraA.append(mergedSpectrumDF_A)
            cycleSpectraB.append(mergedSpectrumDF_B)
            positions = (*positions, *traced_positions((mergedSpectrumDF_A, mergedSpectrumDF_B), (1, 1)))

            sequenceCount += 1
        if has_any_trace(positions):
            for cycleIndex, (spectra, names) in enumerate(
                zip(
                    zip(cycleSpectraA, cycleSpectraB, strict=True),
                    zip(allFrameANames, allFrameBNames, strict=False),
                    strict=True,
                ),
                start=1,
            ):
                self._leave_untraced_frames_out(
                    spectra,
                    [[name] for name in names],
                    (f"A frame of cycle {cycleIndex}", f"B frame of cycle {cycleIndex}"),
                )
        else:
            self._restore_pass_state(stateBefore)
            cycleSpectraA, cycleSpectraB, orderJoins = self._extract_cycles_as_boxcars(
                list(zip(allFrameA, allFrameB, strict=False)), orderTablePath, masterFlat
            )
        self._record_host_contamination(allFrameA[0])
        # THE STACKED SPECTRUM IS BUILT FROM ALL THE CYCLES, SO IT CARRIES THEIR ROOT MEAN SQUARE READ NOISE
        self._record_cycle_read_noise(cycleRons)
        self._record_nod_object_detection(positions)
        stackedSpectrum, extractionPath = self.stack_extractions(
            [*cycleSpectraA, *cycleSpectraB], orderJoins=orderJoins
        )

        return stackedSpectrum, orderJoins

    @staticmethod
    def _sorted_with_their_names(frames: Sequence[Any], names: Sequence[str]) -> tuple[list[Any], list[str]]:
        """*sort frames by observation time, and their file names with them*

        **Key Arguments:**

        - ``frames`` -- the frames
        - ``names`` -- the frames' file names, in the same order

        **Return:**

        - ``frames`` -- the frames, earliest first, as a new list
        - ``names`` -- their file names, in the same order, as a new list
        """
        order = sorted(range(len(frames)), key=lambda index: frames[index].header["MJD-OBS"])
        return [frames[index] for index in order], [names[index] for index in order]

    def _reduce_stacked_ab_pair(
        self,
        allFrameA: Sequence[Any],
        allFrameB: Sequence[Any],
        orderTablePath: str,
        master_flat: Any,
        shiftAndAdd: Any = None,
        frameNames: tuple[Sequence[str], Sequence[str]] = ((), ()),
        pairAlignment: NodPairAlignment | None = None,
    ) -> StackedAbPair:
        """*stack the A and B frames, extract the pair, and build a response curve when requested*

        With a ``shiftAndAdd`` plan, the B-A difference is shifted onto the A-B difference and the two are averaged,
        so each pass makes one extraction. Without one, each pass extracts the A-B and the B-A difference, and the 2D
        spectrum of a science nod is still made from their average when both have an object trace (DY-2786). When no
        extraction found an object trace, the pair is extracted again as a robust boxcar at each nod position, and a
        standard star builds no response curve and fails (DY-2746).

        **Key Arguments:**

        - ``allFrameA`` -- the A frames
        - ``allFrameB`` -- the B frames. A response curve uses the mean airmass of every A and B frame
        - ``orderTablePath`` -- the path to the order table
        - ``master_flat`` -- the master flat, or False
        - ``shiftAndAdd`` -- the ``shift_and_add_plan`` that combines the two differences, or *None*. Default *None*
        - ``frameNames`` -- the file names of the A frames and of the B frames, which identify them in the on-target
          list. Default ``((), ())`` leaves no frame out of it
        - ``pairAlignment`` -- the ``NodPairAlignment`` of the pair, which gives the 2D spectrum its shift when there is
          no ``shiftAndAdd`` plan. Default *None* makes that 2D spectrum from the A-B frame alone

        **Return:**

        - ``stacked`` -- the ``StackedAbPair``: the stacked extraction, the order joins of the B-A extraction (or of
          the A-B extraction when the B-A extraction found no object trace, or those of the one extraction with a
          ``shiftAndAdd`` plan), the response curve's failure flag (or the message of a standard with no trace), and
          the merged 2D counts of the A-B (or combined) frame, of the average of both frames, or of the B-A frame when
          only B has an object trace, at the joins of the stacked spectrum
        """
        forceFailure = False

        # STACKING A AND B SEQUENCES, WHICH ARE ALREADY ALIGNED ALONG THE SLIT
        aFrame, aCounts = self.clip_and_stack_with_counts(
            frames=allFrameA,
            recipe="soxs_nod",
            ignore_input_masks=False,
            post_stack_clipping=False,
        )

        bFrame, bCounts = self.clip_and_stack_with_counts(
            frames=allFrameB,
            recipe="soxs_nod",
            ignore_input_masks=False,
            post_stack_clipping=False,
        )
        pooledCounts = stackCounts = pool_stack_counts([aCounts, bCounts])
        # THE COMBINED FRAME IS THE MEAN OF THE A-B DIFFERENCE AND THE B-A DIFFERENCE SHIFTED ALONG THE SLIT. THEY HOLD
        # THE SAME FRAMES, SO THE FRAMES OF THE FRAME ARE THE COUNTS OF THE A-B HALF PLUS THE SHIFTED COUNTS
        if shiftAndAdd is not None:
            stackCounts = combine_shifted_counts(stackCounts, shiftAndAdd.orderShifts, shiftAndAdd.mapImages)

        # INJECT KEYWORDS INTO HEADER
        self.update_fits_keywords(frame=aFrame)
        self.update_fits_keywords(frame=bFrame)

        masterFlat = master_flat if self.recipeSettings["use_flat"] and master_flat else False

        # THE RESPONSE TAKES THE ORDER-LEVEL RATIOS OF THIS FLAT-FIELDED PASS ONLY (DY-2485)
        self.orderJoinRatios = ()
        self.orderCurveSamples = ()
        # THE 2D SPECTRUM IS THE A-B FRAME (OR THE COMBINED FRAME) OF THIS FIRST, FLAT-FIELDED PASS, OR THE B-A FRAME
        # WHEN ONLY B HAS A TRACE. A-B AND B-A HOLD THE SAME RAW FRAMES, SO THE POOLED COUNTS FIT BOTH. WHEN BOTH ARE
        # EXTRACTED ONE BY ONE, THE 2D SPECTRUM IS STILL MADE FROM THEIR AVERAGE, SO IT HOLDS THE FRAMES OF THE 1D
        # SPECTRUM (DY-2786). A STANDARD HAS NO 2D SPECTRUM, SO ITS POSITIONS ARE NOT HELD
        heldAlignment = pairAlignment if shiftAndAdd is None and self._rectified_2d_wanted() else None
        stateBefore = self._pass_state()
        with self._rectifying_extractions(stackCounts, heldAlignment) as keptExtractions:
            mergedSpectrumDF_A, mergedSpectrumDF_B, orderJoins = self.process_single_ab_nodding_cycle(
                aFrame=aFrame,
                bFrame=bFrame,
                locationSetIndex=1,
                orderTablePath=orderTablePath,
                masterFlat=masterFlat,
                shiftAndAdd=shiftAndAdd,
            )
            self._rectify_held_positions()
        positions = traced_positions((mergedSpectrumDF_A, mergedSpectrumDF_B), (len(allFrameA), len(allFrameB)))
        isTraced = has_any_trace(positions)
        if not isTraced:
            self._restore_pass_state(stateBefore)
            if shiftAndAdd is not None:
                self._replace_nod_combination(aFrame.header[self.kw("DATE_OBS")])
            mergedSpectrumDF_A, mergedSpectrumDF_B, orderJoins, keptExtractions = self._extract_stacks_as_boxcars(
                (aFrame, bFrame),
                self._boxcar_centres(
                    allFrameA, allFrameB, pairAlignment.frameShifts if pairAlignment is not None else ((), ())
                ),
                orderTablePath,
                masterFlat,
                pooledCounts,
                pairAlignment,
            )
        joinRatios = self.orderJoinRatios
        curveSamples = self.orderCurveSamples
        # THE ORDERS ARE CUT AT THE JOINS THE 1D STACK USES BELOW: THOSE OF THE B-A EXTRACTION, OR THE A-B ONE'S WHEN
        # THE B-A EXTRACTION FOUND NO TRACE. THE A-B EXTRACTION ALONE DOES NOT KNOW THEM
        rectified = self._merge_rectified(keptExtractions(), orderJoins)
        self._record_host_contamination(aFrame)
        self._leave_untraced_frames_out(
            (mergedSpectrumDF_A, mergedSpectrumDF_B), frameNames, ("stacked A frames", "stacked B frames")
        )
        self._record_nod_object_detection(positions)
        stackedSpectrum, extractionPath = self.stack_extractions(
            self._spectra_to_stack(mergedSpectrumDF_A, mergedSpectrumDF_B), orderJoins=orderJoins
        )

        if self.generateReponseCurve and not isTraced:
            forceFailure = self._fail_standard_with_no_trace()
        elif self.generateReponseCurve:
            from soxspipe.commonutils import response_function
            from soxspipe.commonutils.sequence_airmass import (
                mean_airmass,
                one_frame_exposure_time,
                require_equal_exposure_times,
            )

            require_equal_exposure_times([frame.header for frame in allFrameA + allFrameB], self.kw)
            mergedSpectrumDF_A, mergedSpectrumDF_B, orderJoins = self.process_single_ab_nodding_cycle(
                aFrame=aFrame,
                bFrame=bFrame,
                locationSetIndex=1,
                orderTablePath=orderTablePath,
                notFlattened=True,
                masterFlat=masterFlat,
                shiftAndAdd=shiftAndAdd,
            )
            stackedSpectrum_notflat, extractionPath_notflat = self.stack_extractions(
                self._spectra_to_stack(mergedSpectrumDF_A, mergedSpectrumDF_B),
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
                airmass=mean_airmass([frame.header for frame in allFrameA + allFrameB], self.kw, self.log),
                # THE MERGED SPECTRUM HOLDS THE SUMMED EXPOSURE TIME OF THE FRAMES, THE COUNTS ARE FOR ONE OF THEM
                exptime=one_frame_exposure_time([frame.header for frame in (*allFrameA, *allFrameB)], self.kw),
                standardHeaders=[frame.header for frame in (*allFrameA, *allFrameB)],
                orderJoinRatios=joinRatios,
                orderCurveSamples=curveSamples,
            )
            self.qc, self.products, forceFailure = response.get()
            forceFailure = slit_edge_failure(
                self.log, forceFailure, self.slitEdgeSpill, self.nearSlitEdge, "; ".join(self.nearSlitEdgeDetails)
            )

        return StackedAbPair(stackedSpectrum, orderJoins, forceFailure, rectified)

    def _replace_nod_combination(self, obsDateUtc: str) -> None:
        """*record that the nod positions were extracted one by one after all, because the combined frame has no trace*

        Updates ``self.qc``.

        **Key Arguments:**

        - ``obsDateUtc`` -- the observation date to record against the QCs
        """
        isCombination = self.qc["qc_name"].isin(["NOD COMBINED", "NOD COMBINE FALLBACK NUM"])
        self.qc = self.qc.loc[~isCombination]
        self._record_nod_combination(None, obsDateUtc)

    def _extract_stacks_as_boxcars(
        self,
        stacks: tuple[Any, Any],
        centres: Mapping[str, float],
        orderTablePath: str,
        masterFlat: Any,
        stackCounts: Any,
        pairAlignment: NodPairAlignment | None,
    ) -> tuple[Any, Any, Any, Any]:
        """*extract the A and the B stack as a robust boxcar each, when neither has an object trace (DY-2746)*

        The 2D spectrum is the average of the A-B and the shifted B-A difference, as it is for two traced positions. No
        shift was measured, so it is the distance between the two apertures, and the object is in both spectra at the
        same place.

        **Key Arguments:**

        - ``stacks`` -- the A stack and the B stack
        - ``centres`` -- the slit position (arcsec) of the aperture of each nod position, from ``_boxcar_centres``
        - ``orderTablePath`` -- the path to the order table
        - ``masterFlat`` -- the master flat, or False
        - ``stackCounts`` -- the pooled counts of the two stacks
        - ``pairAlignment`` -- the ``NodPairAlignment`` of the pair, which gives the 2D map images, or *None*

        **Return:**

        - ``spectrumA`` -- the order-merged boxcar spectrum of the A position
        - ``spectrumB`` -- the order-merged boxcar spectrum of the B position
        - ``orderJoins`` -- the order joins of the B-A extraction
        - ``keptExtractions`` -- the function that returns the rectified orders, from ``_rectifying_extractions``
        """
        from soxspipe.commonutils.nod_shift_and_add import shift_and_add_plan

        heldAlignment = None
        if pairAlignment is not None and self._rectified_2d_wanted():
            shift = centres["B"] - centres["A"]
            mapImages = pairAlignment.mapImages
            plan = None if mapImages is None else shift_and_add_plan(dict.fromkeys(mapImages.orders, shift), mapImages)
            heldAlignment = NodPairAlignment(plan, mapImages, abs(shift))
        with self._rectifying_extractions(stackCounts, heldAlignment) as keptExtractions:
            spectrumA, spectrumB, orderJoins = self.process_single_ab_nodding_cycle(
                aFrame=stacks[0],
                bFrame=stacks[1],
                locationSetIndex=1,
                orderTablePath=orderTablePath,
                masterFlat=masterFlat,
                boxcarCentres=centres,
            )
            self._rectify_held_positions()
        return spectrumA, spectrumB, orderJoins, keptExtractions

    @staticmethod
    def _spectra_to_stack(mergedSpectrumDF_A, mergedSpectrumDF_B):
        """*the extractions of one pass that go into the stack: both nod positions, or the one combined extraction*

        **Key Arguments:**

        - ``mergedSpectrumDF_A`` -- the order merged spectrum of nodding location A, or of the combined frame
        - ``mergedSpectrumDF_B`` -- the order merged spectrum of nodding location B, or False when the pass made one
          extraction

        **Return:**

        - ``spectra`` -- the list of spectra to stack
        """
        if mergedSpectrumDF_B is False:
            return [mergedSpectrumDF_A]
        return [mergedSpectrumDF_A, mergedSpectrumDF_B]

    def _flux_calibrate_nod_stack(self, responseFunctionPath, stackedSpectrum, allFrameA, allFrameB):
        """*flux calibrate the stacked extraction and record its products*

        **Key Arguments:**

        - ``responseFunctionPath`` -- the path to the response table
        - ``stackedSpectrum`` -- the stacked extraction
        - ``allFrameA`` -- the A frames; the first one's header supplies the exposure time
        - ``allFrameB`` -- the B frames. Every A and B frame must have the same exposure time (DY-1714). Both nod
          positions hold the object, so the mean airmass of every A and B frame is used

        **Return:**

        - ``filePathFluxcal`` -- the path to the flux-calibrated spectrum
        """

        calibrationRootPath = get_calibrations_path(log=self.log, settings=self.settings)
        from soxspipe.commonutils.flux_calibration import flux_calibration
        from soxspipe.commonutils.sequence_airmass import mean_airmass, require_equal_exposure_times

        self.log.print("# PERFORMING FLUX CALIBRATION\n")
        # EVERY EXPOSURE IS THE SAME LENGTH, SO THE FIRST FRAME'S HEADER AND EXPOSURE TIME STAND FOR THEM ALL
        require_equal_exposure_times([frame.header for frame in allFrameA + allFrameB], self.kw)
        fluxCalibrator = flux_calibration(
            log=self.log,
            responseFunction=responseFunctionPath,
            extractedSpectrum=stackedSpectrum,
            settings=self.settings,
            airmass=mean_airmass([frame.header for frame in allFrameA + allFrameB], self.kw, self.log),
            exptime=allFrameA[0].header.get(self.kw("EXPTIME")),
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

    def _plot_nod_stacked_spectrum_qcs(self, stackedSpectrum, orderJoins, filePathFluxcal):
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

    def process_single_ab_nodding_cycle(
        self,
        aFrame,
        bFrame,
        locationSetIndex,
        orderTablePath,
        notFlattened=False,
        masterFlat=False,
        shiftAndAdd=None,
        boxcarCentres=None,
    ):
        """*process a single AB nodding cycle*

        **Key Arguments:**

        - ``aFrame`` -- the frame taken at the A location. CCDData object.
        - ``bFrame`` -- the frame taken at the B location. CCDDate object.
        - ``locationSetIndex`` -- the cycle index (int), or the ``STACKED_LOCATION_SET`` label (str)
          that a stacked offset pair passes
        - ``orderTablePath`` -- path to the order table
        - ``notFlattened`` -- if True, the extraction is performed on non-flattened data. Default *False*
        - ``masterFlat`` -- path to the master flat frame. Default *False*
        - ``shiftAndAdd`` -- the ``shift_and_add_plan`` of a stacked nod pair, or *None*. With a plan, the B-A
          difference is shifted onto the A-B difference, the two are averaged, and that one frame is extracted,
          tagged as the A sequence. Default *None*, for one extraction of each difference
        - ``boxcarCentres`` -- the slit position (arcsec) of the object in the ``"A"`` and the ``"B"`` difference. With
          it, no object trace is looked for, and each difference is extracted as a robust boxcar there (DY-2746).
          Default *None*

        **Return:**

        - ``mergedSpectrumDF_A`` -- the order merged spectrum of nodding location A (dataframe), or of the combined
          frame when there is a ``shiftAndAdd`` plan
        - ``mergedSpectrumDF_B`` -- the order merged spectrum of nodding location B (dataframe), or False
          outside nodding mode or when there is a ``shiftAndAdd`` plan
        - ``orderJoins`` -- the order joins of the B-A extraction, or of the A-B extraction when the B-A
          extraction found no object trace (*None* if neither did). An offset run has the A-B extraction only, and a
          ``shiftAndAdd`` run the one extraction of the combined frame

        **Usage:**

        ```python
        mergedSpectrumDF_A, mergedSpectrumDF_B, orderJoins = soxs_nod.process_single_ab_nodding_cycle(
            aFrame=aFrame, bFrame=bFrame, locationSetIndex=1, orderTablePath=orderTablePath, masterFlat=masterFlat)
        ```
        """
        self.log.debug("starting the ``process_single_ab_nodding_cycle`` method")

        A_minus_B_notflattened, B_minus_A_notflattened = self._difference_cycle_frames(aFrame, bFrame)
        # THE PRODUCTS OF THIS CYCLE ARE BUILT FROM THE DIFFERENCE, SO THEY CARRY ITS READ NOISE
        self._record_science_read_noise_qc(A_minus_B_notflattened)

        self._write_cycle_difference_frames(
            A_minus_B_notflattened, B_minus_A_notflattened, locationSetIndex, notFlattened
        )

        self._run_cycle_quality_checks(A_minus_B_notflattened, orderTablePath)

        combinedNotFlattened = self._combine_unflattened_differences(
            A_minus_B_notflattened, B_minus_A_notflattened, shiftAndAdd, locationSetIndex, notFlattened
        )

        theseProducts = self._single_frame_products_table()

        A_minus_B, B_minus_A, aFrame, bFrame = self._detrend_cycle_frames(
            A_minus_B_notflattened,
            B_minus_A_notflattened,
            aFrame,
            bFrame,
            notFlattened=notFlattened,
            masterFlat=masterFlat,
            orderTablePath=orderTablePath,
        )

        if not notFlattened:
            self._check_host_contamination(A_minus_B_notflattened)

        combinedFrames = self._combined_cycle_frames(
            A_minus_B, B_minus_A, A_minus_B_notflattened, combinedNotFlattened, (aFrame, bFrame), shiftAndAdd
        )

        mergedSpectrumDF_A, mergedSpectrumDF_B, orderJoins, theseProducts = self._extract_cycle_spectra(
            A_minus_B,
            B_minus_A,
            A_minus_B_notflattened,
            B_minus_A_notflattened,
            aFrame,
            bFrame,
            theseProducts=theseProducts,
            locationSetIndex=locationSetIndex,
            notFlattened=notFlattened,
            combinedFrames=combinedFrames,
            orderShifts=None if shiftAndAdd is None else shiftAndAdd.orderShifts,
            boxcarCentres=boxcarCentres,
        )

        # THE `== True` COMPARISON IS THE OTHER HALF OF THE ASYMMETRY PINNED IN _single_frame_products_table, SO IT IS
        # NOT `if ...:`.
        if self.recipeSettings["save_single_frame_extractions"] == True:  # noqa: E712
            self.products = theseProducts

        self.log.debug("completed the ``process_single_ab_nodding_cycle`` method")
        return mergedSpectrumDF_A, mergedSpectrumDF_B, orderJoins

    def _single_frame_products_table(self):
        """*the products table the extractions add their single-frame products to, or False when they add none*

        **Return:**

        - ``theseProducts`` -- ``self.products``, or False when ``save_single_frame_extractions`` is False
        """
        # THIS `== False` AND THE `== True` AT THE SAVE IN process_single_ab_nodding_cycle ARE NOT COMPLEMENTARY,
        # AND THAT IS PINNED BEHAVIOUR.
        # test_save_single_frame_extractions_e712_comparison_controls_the_products_table WALKS SIX SETTING VALUES
        # AND SHOWS THAT A VALUE CAN SEND `False` TO THE EXTRACTOR HERE AND STILL HAVE ITS RESULT DROPPED THERE,
        # OR THE REVERSE. REWRITING EITHER AS `not ...` OR `if ...:` COLLAPSES ONE HALF OF THAT. SIM108 IS
        # SUPPRESSED WITH IT: THE TERNARY FORM PLUS THIS SUPPRESSION GOES PAST 120 CHARACTERS.
        if self.recipeSettings["save_single_frame_extractions"] == False:  # noqa: E712, SIM108
            theseProducts = False
        else:
            theseProducts = self.products
        return theseProducts

    def _difference_cycle_frames(self, aFrame, bFrame):
        """*subtract the two frames of the cycle from each other and reapply their headers*

        The B-A difference belongs to nodding mode only. An offset run never builds one, and never reads
        the False this returns in its place.

        The bias pedestal cancels in the difference, but the error of each frame still counts it as photon
        noise. When ``self.masterBias`` holds a master bias, the A and B errors are first rescaled to the
        photon noise of their bias-subtracted counts, as ``detrend`` does for a stare frame. The data are
        unchanged.

        **Key Arguments:**

        - ``aFrame`` -- the frame taken at the A location
        - ``bFrame`` -- the frame taken at the B location

        **Return:**

        - ``A_minus_B_notflattened`` -- the A-B difference, carrying the A header
        - ``B_minus_A_notflattened`` -- the B-A difference carrying the B header, or False outside nodding mode
        """
        from soxspipe.commonutils.fits_headers import set_header_card
        from soxspipe.commonutils.read_noise import SCIENCE_RON_CARD

        aOperand, bOperand = aFrame, bFrame
        if self.masterBias is not False:
            aOperand = self._remove_bias_pedestal_from_uncertainty(aFrame, self.masterBias)
            bOperand = self._remove_bias_pedestal_from_uncertainty(bFrame, self.masterBias)

        # SUBTRACTING A FROM B
        A_minus_B_notflattened = aOperand.subtract(bOperand)
        B_minus_A_notflattened = False
        if "nod" in self.recipeName:
            B_minus_A_notflattened = bOperand.subtract(aOperand)

        # REAPPLYING HEADERS. THE DIFFERENCE HAS THE READ NOISE OF BOTH FRAMES, ON A COPY SO THE FRAMES KEEP THEIR OWN
        hdr_A = aFrame.header
        hdr_B = bFrame.header
        differenceRon = self._difference_read_noise(aFrame, bFrame)
        if differenceRon is not None:
            hdr_A, hdr_B = hdr_A.copy(), hdr_B.copy()
            for header in (hdr_A, hdr_B):
                set_header_card(
                    header, SCIENCE_RON_CARD, differenceRon, "[e-] RON of the science frame, from its prescan"
                )
        A_minus_B_notflattened.header = hdr_A
        if "nod" in self.recipeName:
            B_minus_A_notflattened.header = hdr_B

        return A_minus_B_notflattened, B_minus_A_notflattened

    def _record_cycle_read_noise(self, cycleRons: Sequence[float | None]) -> None:
        """*record the root mean square of the read noises of the cycle differences as the ``SCI RON`` QC*

        **Key Arguments:**

        - ``cycleRons`` -- the read noise (e-) of the difference of each cycle, *None* for a cycle with no prescan value
        """
        from soxspipe.commonutils.read_noise import rms_read_noise

        measured = [ron for ron in cycleRons if ron is not None]
        if measured:
            self._set_science_read_noise_qc(rms_read_noise(measured))

    def _difference_read_noise(self, aFrame: Any, bFrame: Any) -> float | None:
        """*the read noise (e-) of the difference of two frames: the quadrature sum of their read noises*

        **Key Arguments:**

        - ``aFrame`` -- the frame taken at the A location (or the ON frame)
        - ``bFrame`` -- the frame taken at the B location (or the OFF frame)

        **Return:**

        - ``ron`` -- ``sqrt(rA**2 + rB**2)``. A frame with no prescan value counts at the read noise of the reduction.
          *None* when neither frame has one
        """
        import math

        if self._prescan_read_noise_of(aFrame) is None and self._prescan_read_noise_of(bFrame) is None:
            return None
        return math.hypot(self._frame_read_noise(aFrame), self._frame_read_noise(bFrame))

    def _combine_cycle_differences(self, abDifference, baDifference, shiftAndAdd):
        """*average the A-B difference with the B-A difference shifted onto it along the slit*

        **Key Arguments:**

        - ``abDifference`` -- the A-B difference
        - ``baDifference`` -- the B-A difference
        - ``shiftAndAdd`` -- the ``shift_and_add_plan`` of the pair

        **Return:**

        - ``combined`` -- the combined frame, carrying the A header
        """
        from soxspipe.commonutils.nod_shift_and_add import combine_nod_differences

        return combine_nod_differences(abDifference, baDifference, shiftAndAdd.orderShifts, shiftAndAdd.mapImages)

    def _combine_unflattened_differences(self, abDifference, baDifference, shiftAndAdd, locationSetIndex, notFlattened):
        """*combine the unflattened differences of a cycle, and in debug mode write the result*

        **Key Arguments:**

        - ``abDifference`` -- the unflattened A-B difference
        - ``baDifference`` -- the unflattened B-A difference
        - ``shiftAndAdd`` -- the ``shift_and_add_plan`` of the pair, or *None*
        - ``locationSetIndex`` -- the cycle index
        - ``notFlattened`` -- if True, the cycle is the unflattened repeat, which writes nothing

        **Return:**

        - ``combined`` -- the combined unflattened frame, or *None* when there is no plan
        """
        if shiftAndAdd is None:
            return None
        combined = self._combine_cycle_differences(abDifference, baDifference, shiftAndAdd)
        if not notFlattened:
            self._write_combined_difference_frame(combined, locationSetIndex)
        return combined

    def _combined_cycle_frames(
        self, abDifference, baDifference, abUnflattened, combinedUnflattened, abFrames, shiftAndAdd
    ):
        """*the frames to extract and to trace, and the sky frame, for a cycle with a plan*

        The sky frame is built as the science frame is, with the same slit shifts: the B frame, which at the A
        position holds sky only, averaged with the A frame shifted so that its sky at the B position lands on the A
        position. Both halves sample sky at the A position, where the object of the combined frame lies, so the
        arguments must not be swapped. The combined frame and its unflattened counterpart are one frame when the
        differences were not flat-fielded.

        **Key Arguments:**

        - ``abDifference`` -- the A-B difference to extract
        - ``baDifference`` -- the B-A difference to extract
        - ``abUnflattened`` -- the unflattened A-B difference
        - ``combinedUnflattened`` -- the combined unflattened frame, or *None* when there is no plan
        - ``abFrames`` -- the A frame and the B frame, flat-fielded as the differences are
        - ``shiftAndAdd`` -- the ``shift_and_add_plan`` of the pair, or *None*

        **Return:**

        - ``combinedFrames`` -- the combined frame, its unflattened counterpart and the sky frame, or *None* when
          there is no plan
        """
        if shiftAndAdd is None:
            return None
        aFrame, bFrame = abFrames
        skyFrame = self._combine_cycle_differences(bFrame, aFrame, shiftAndAdd)
        if abDifference is abUnflattened:
            return combinedUnflattened, combinedUnflattened, skyFrame
        combined = self._combine_cycle_differences(abDifference, baDifference, shiftAndAdd)
        return combined, combinedUnflattened, skyFrame

    def _write_combined_difference_frame(self, combined, locationSetIndex):
        """*in debug mode, write the combined difference frame and add it to the products*

        Updates ``self.products``.

        **Key Arguments:**

        - ``combined`` -- the combined frame
        - ``locationSetIndex`` -- the cycle index
        """
        if not self.debug:
            return
        filename = self.sofName + f"_AB_COMBINED_{locationSetIndex}.fits"
        filePath = f"{self.productDir}/{filename}"
        write_hdulist_atomically(combined.to_hdu(), filePath, overwrite=True, checksum=True)
        self.add_product(
            productLabel="AB_COMBINED",
            fileName=filename,
            filePath=filePath,
            productDesc="The A-B difference averaged with the B-A difference shifted onto it along the slit",
            reductionDateUtc=utcnow_string(),
            fileType="FITS",
            label="PROD",
            obsDateUtc=combined.header[self.kw("DATE_OBS")],
        )

    def _write_cycle_difference_frames(
        self, A_minus_B_notflattened, B_minus_A_notflattened, locationSetIndex, notFlattened
    ):
        """*announce the cycle and write its difference frames to the product directory*

        **Key Arguments:**

        - ``A_minus_B_notflattened`` -- the A-B difference
        - ``B_minus_A_notflattened`` -- the B-A difference, or False outside nodding mode
        - ``locationSetIndex`` -- the cycle index (int), or the ``STACKED_LOCATION_SET`` label (str)
          that a stacked offset pair passes
        - ``notFlattened`` -- if True, the cycle is the unflattened pass used to calculate efficiency
        """
        # WRITE IN A FITS FILE THE A-B AND B-A FRAMES
        extraText = " (not flattened this time - needed to calculate efficiency)" if notFlattened else ""
        if "nod" in self.recipeName:
            self.log.print(f"\n# PROCESSING AB NODDING CYCLE {locationSetIndex} {extraText}")
        else:
            self.log.print(f"\n# PROCESSING ON-OFF OFFSET CYCLE {locationSetIndex} {extraText}")
        if "nod" in self.recipeName:
            filename = self.sofName + f"_AB_{locationSetIndex}.fits"
            filePath = f"{self.productDir}/{filename}"
            write_hdulist_atomically(A_minus_B_notflattened.to_hdu(), filePath, overwrite=True, checksum=True)

            filename = self.sofName + f"_BA_{locationSetIndex}.fits"
            filePath = f"{self.productDir}/{filename}"
            write_hdulist_atomically(B_minus_A_notflattened.to_hdu(), filePath, overwrite=True, checksum=True)
        else:
            filename = self.sofName + f"_ONOFF_{locationSetIndex}.fits"
            filePath = f"{self.productDir}/{filename}"
            write_hdulist_atomically(A_minus_B_notflattened.to_hdu(), filePath, overwrite=True, checksum=True)

        if False:
            from soxspipe.commonutils.toolkit import quicklook_image

            quicklook_image(
                log=self.log,
                CCDObject=A_minus_B_notflattened,
                show=True,
                ext="data",
                stdWindow=3,
                title=False,
                surfacePlot=True,
                saveToPath=False,
            )
            if "nod" in self.recipeName:
                quicklook_image(
                    log=self.log,
                    CCDObject=B_minus_A_notflattened,
                    show=True,
                    ext="data",
                    stdWindow=3,
                    title=False,
                    surfacePlot=True,
                    saveToPath=False,
                )

        return

    def _run_cycle_quality_checks(self, A_minus_B_notflattened, orderTablePath):
        """*run the generic and spectroscopic quality checks over the cycle's A-B difference*

        Sets ``self.qc``.

        **Key Arguments:**

        - ``A_minus_B_notflattened`` -- the A-B difference
        - ``orderTablePath`` -- the path to the order table
        """
        # TODO: ADD THESE CHECKS .... LIKELY FOR EACH AB CYCLE INDEX
        if True:
            self.qc = generic_quality_checks(
                log=self.log,
                frame=A_minus_B_notflattened,
                settings=self.settings,
                recipeName=self.recipeName,
                qcTable=self.qc,
            )
            self.qc = spectroscopic_image_quality_checks(
                log=self.log,
                frame=A_minus_B_notflattened,
                settings=self.settings,
                recipeName=self.recipeName,
                qcTable=self.qc,
                orderTablePath=orderTablePath,
            )

        return

    def _detrend_cycle_frames(
        self,
        A_minus_B_notflattened,
        B_minus_A_notflattened,
        aFrame,
        bFrame,
        notFlattened,
        masterFlat,
        orderTablePath,
    ):
        """*flat-field the cycle's differences and its two input frames, when a master flat was supplied*

        **Key Arguments:**

        - ``A_minus_B_notflattened`` -- the A-B difference
        - ``B_minus_A_notflattened`` -- the B-A difference, or False outside nodding mode
        - ``aFrame`` -- the frame taken at the A location
        - ``bFrame`` -- the frame taken at the B location
        - ``notFlattened`` -- if True, no frame is flat-fielded
        - ``masterFlat`` -- the master flat, or False
        - ``orderTablePath`` -- the path to the order table

        **Return:**

        - ``A_minus_B`` -- the A-B difference, flat-fielded when a master flat was used
        - ``B_minus_A`` -- the B-A difference, or False outside nodding mode
        - ``aFrame`` -- the A frame, flat-fielded when a master flat was used
        - ``bFrame`` -- the B frame, flat-fielded when a master flat was used
        """
        B_minus_A = False

        # THE `== False` COMPARISON IS DELIBERATE.
        # test_not_flattened_e712_comparison_controls_whether_detrend_runs PINS THAT `notFlattened=None`
        # SKIPS DETRENDING, WHICH `not notFlattened` WOULD REVERSE.
        if not isinstance(masterFlat, bool) and notFlattened == False:  # noqa: E712
            A_minus_B = self.detrend(
                inputFrame=A_minus_B_notflattened,
                master_bias=False,
                dark=False,
                master_flat=masterFlat,
                order_table=orderTablePath,
            )
            if "nod" in self.recipeName:
                B_minus_A = self.detrend(
                    inputFrame=B_minus_A_notflattened,
                    master_bias=False,
                    dark=False,
                    master_flat=masterFlat,
                    order_table=orderTablePath,
                )
            bFrame = self.detrend(
                inputFrame=bFrame,
                master_bias=False,
                dark=False,
                master_flat=masterFlat,
                order_table=orderTablePath,
            )
            aFrame = self.detrend(
                inputFrame=aFrame,
                master_bias=False,
                dark=False,
                master_flat=masterFlat,
                order_table=orderTablePath,
            )

        else:
            A_minus_B = A_minus_B_notflattened
            if "nod" in self.recipeName:
                B_minus_A = B_minus_A_notflattened

        return A_minus_B, B_minus_A, aFrame, bFrame

    def _extract_cycle_spectra(
        self,
        A_minus_B,
        B_minus_A,
        A_minus_B_notflattened,
        B_minus_A_notflattened,
        aFrame,
        bFrame,
        theseProducts,
        locationSetIndex,
        notFlattened,
        combinedFrames=None,
        orderShifts=None,
        boxcarCentres=None,
    ):
        """*optimally extract the cycle's difference frames*

        Sets ``self.qc``. An offset run extracts the A-B difference only. With ``combinedFrames``, the one combined
        frame is extracted in place of both differences.

        **Key Arguments:**

        - ``A_minus_B`` -- the A-B difference to extract
        - ``B_minus_A`` -- the B-A difference to extract, or False outside nodding mode
        - ``A_minus_B_notflattened`` -- the unflattened A-B difference
        - ``B_minus_A_notflattened`` -- the unflattened B-A difference, or False outside nodding mode
        - ``aFrame`` -- the frame taken at the A location
        - ``bFrame`` -- the frame taken at the B location
        - ``theseProducts`` -- the products table to add the single-frame extractions to, or False
        - ``locationSetIndex`` -- the cycle index (int), or the ``STACKED_LOCATION_SET`` label (str)
          that a stacked offset pair passes
        - ``notFlattened`` -- if True, the extraction is performed on non-flattened data
        - ``combinedFrames`` -- the combined frame, its unflattened counterpart and the sky frame, or *None* to
          extract the differences on their own. Default *None*
        - ``orderShifts`` -- ``{order: slit position (arcsec) of the object at B minus that at A}`` of the combined
          frame, or *None* without one. Default *None*
        - ``boxcarCentres`` -- the slit position (arcsec) of the boxcar of the ``"A"`` and the ``"B"`` difference, or
          *None* to extract on the object trace. Default *None*

        **Return:**

        - ``mergedSpectrumDF_A`` -- the order merged spectrum of nodding location A (dataframe), or of the combined
          frame
        - ``mergedSpectrumDF_B`` -- the order merged spectrum of nodding location B (dataframe), or False
        - ``orderJoins`` -- the order joins of the B-A extraction, or of the A-B extraction when the B-A
          extraction found no object trace (*None* if neither did). An offset run has the A-B extraction only
        - ``theseProducts`` -- the products table the extractions returned
        """
        # EXTRACT THE A MINUS B FRAME, OR THE COMBINED FRAME WHICH CARRIES THE A HEADER TOO
        skySubtractedFrame, unflattenedFrame, skyFrame = combinedFrames or (A_minus_B, A_minus_B_notflattened, bFrame)
        # THE COMBINED FRAME HOLDS THE OBJECT OF BOTH POSITIONS AT A. B IS CHECKED AGAINST THE SLIT ENDS WHERE IT WAS
        # OBSERVED, WHICH THE B-A DIFFERENCE STILL SHOWS (DY-2739)
        boxcarCentres = boxcarCentres or {}
        positions = [object_position("A", A_minus_B.mask)]
        if combinedFrames is not None and orderShifts is not None:
            positions.append(object_position("B", B_minus_A.mask, orderShifts))
        theseProducts, mergedSpectrumDF_A, orderJoins = self._extract_difference(
            skySubtractedFrame,
            unflattenedFrame,
            skyFrame,
            theseProducts,
            (locationSetIndex, "A"),
            notFlattened,
            objectPositions=positions if "nod" in self.recipeName else None,
            boxcarCentre=boxcarCentres.get("A"),
        )
        if combinedFrames is not None or "nod" not in self.recipeName:
            return mergedSpectrumDF_A, False, orderJoins, theseProducts

        # EXTRACT THE B MINUS A FRAME
        theseProducts, mergedSpectrumDF_B, orderJoinsB = self._extract_difference(
            B_minus_A,
            B_minus_A_notflattened,
            aFrame,
            theseProducts,
            (locationSetIndex, "B"),
            notFlattened,
            objectPositions=[object_position("B", B_minus_A.mask)],
            boxcarCentre=boxcarCentres.get("B"),
        )
        # AN EXTRACTION WITH NO OBJECT TRACE REPORTS NO ORDER JOINS, SO IT MUST NOT ERASE THOSE OF THE OTHER
        # POSITION
        if orderJoinsB is not None:
            orderJoins = orderJoinsB

        return mergedSpectrumDF_A, mergedSpectrumDF_B, orderJoins, theseProducts

    def _extract_difference(
        self,
        skySubtractedFrame,
        unflattenedFrame,
        subtractedFrame,
        theseProducts,
        extractionKey,
        notFlattened,
        objectPositions=None,
        boxcarCentre=None,
    ):
        """*optimally extract one difference frame*

        Sets ``self.qc``, ``self.extractionNotes``, ``self.orderJoinRatios`` (DY-2485) and ``self.orderCurveSamples``
        (DY-2717). With no products table (``theseProducts`` False), the extraction still writes its per-order
        ``_EXTRACTED_ORDERS`` table, and its row is added to ``self.products`` (DY-2718). A flattened extraction
        stores its ``FlatPassHandoff`` in ``self.flatPassHandoffs`` under ``extractionKey``; the not-flattened
        extraction with the same key reads it, so it applies the flattened sky shifts instead of tuning its own
        (DY-1680).

        **Key Arguments:**

        - ``skySubtractedFrame`` -- the difference frame to extract
        - ``unflattenedFrame`` -- the same difference without flat-fielding, on which the object trace is found
        - ``subtractedFrame`` -- the frame that was subtracted, whose flux gives the sky spectrum
        - ``theseProducts`` -- the products table to add the extraction to, or False
        - ``extractionKey`` -- ``(locationSetIndex, slot)``: the cycle index (int) or the ``STACKED_LOCATION_SET``
          label (str), and ``"A"`` for the A-B difference (or the combined frame) or ``"B"`` for the B-A difference
        - ``notFlattened`` -- if True, the extraction is performed on non-flattened data
        - ``objectPositions`` -- the ``object_position`` of each nod position in the frame, which the slit-end margin
          check tests and names, or *None* for the object trace alone. Default *None*
        - ``boxcarCentre`` -- the slit position (arcsec) of a robust boxcar extraction that looks for no object trace,
          or *None* to extract on the trace. Default *None*

        **Return:**

        - ``theseProducts`` -- the products table the extraction returned
        - ``mergedSpectrumDF`` -- the order merged spectrum (dataframe), or *None* when no object trace was found
        - ``orderJoins`` -- the order joins (*None* when no object trace was found)
        """
        import pandas as pd

        from soxspipe.commonutils import horne_extraction

        locationSetIndex = extractionKey[0]
        optimalExtractor = horne_extraction(
            log=self.log,
            skySubtractedFrame=skySubtractedFrame,
            unflattenedFrame=unflattenedFrame,
            subtractedFrame=subtractedFrame,
            twoDMapPath=self.twoDMap,
            settings=self.settings,
            recipeName=self.recipeName,
            recipeSettings=self.recipeSettings,
            qcTable=self.qc,
            productsTable=theseProducts,
            dispersionMap=self.dispMap,
            sofName=self.sofName,
            locationSetIndex=locationSetIndex,
            startNightDate=self.startNightDate,
            debug=self.debug,
            notFlattened=notFlattened,
            turnOffMP=self.turnOffMP,
            scienceHeaders=self.scienceHeaders,
            flatPass=self.flatPassHandoffs.get(extractionKey) if notFlattened else None,
            # THE "SKY" OF A NOD OR OFFSET DIFFERENCE IS THE OTHER NOD FRAME, SO THERE IS NO SKY MODEL TO CARRY
            carrySkyCounts=False,
            readNoise=self._extraction_read_noise(skySubtractedFrame),
            # A STANDARD'S FLAT-FIELDED EXTRACTIONS MEASURE THE ORDER LEVELS; A SPECTRUM WITH A RESPONSE APPLIES THEM.
            # EACH NOD POSITION (A-B, B-A) CORRECTS ITS OWN MERGE WITH THE FACTORS IT MEASURED ITSELF, WHILE THE
            # RESPONSE STORES THE INVERSE-VARIANCE COMBINATION OF THE RATIOS OF ALL THE POSITIONS
            # (combine_join_ratios), WHICH IS WHAT SCIENCE FRAMES APPLY
            measureOrderLevels=bool(self.generateReponseCurve and not notFlattened),
            orderLevelFactors=self.orderLevelFactors,
            orderCurves=self.orderCurves,
            slitEndMarginArcsec=self._slit_end_margin_arcsec(bool(self.generateReponseCurve and not notFlattened)),
            objectPositions=objectPositions,
            # THE DIFFERENCE MIXES THE A AND B FRAMES, SO THE SATURATED PIXELS OF EVERY RAW FRAME ARE COUNTED (DY-2721)
            saturatedMask=None if notFlattened else self._saturated_mask(),
            # THE PER-ORDER TABLE IS WRITTEN EVEN WITH NO SINGLE-FRAME PRODUCTS, AS STARE WRITES IT (DY-2718)
            writeOrdersTable=True,
            # ONLY THE SECOND PASS OF A FRAME WITH NO TRACE ASKS FOR THE BOXCAR
            **(
                {}
                if boxcarCentre is None
                else {"noTraceFallback": True, "noTraceCentreArcsec": boxcarCentre, "isKnownUntraced": True}
            ),
        )
        self.qc, theseProducts, mergedSpectrumDF, orderJoins, _ = optimalExtractor.extract()
        if optimalExtractor.ordersTableProduct is not None:
            self.products = pd.concat([self.products, optimalExtractor.ordersTableProduct], ignore_index=True)
        if not notFlattened:
            self._record_saturated_pixels_qc()
            self.orderJoinRatios = (*self.orderJoinRatios, *optimalExtractor.joinRatios)
            self.orderCurveSamples = (*self.orderCurveSamples, *optimalExtractor.curveSamples)
        # THE FLAT-FIELDED FRAMES OF A STACKED PAIR GIVE THE 2D SPECTRUM. A POSITION WITH NO TRACE IS NOT IN THE 1D
        # SPECTRUM, SO IT IS NOT KEPT (DY-2778)
        if not notFlattened and mergedSpectrumDF is not None:
            self._keep_nod_position(optimalExtractor, skySubtractedFrame)
        if not notFlattened:
            self.flatPassHandoffs = MappingProxyType(
                {**self.flatPassHandoffs, extractionKey: optimalExtractor.flatPassHandoff}
            )
        self._collect_extraction_notes(optimalExtractor, notFlattened)
        if not notFlattened and optimalExtractor.slitEdgeOrders:
            self.slitEdgeSpill = True
        if not notFlattened and optimalExtractor.nearSlitEdgeOrders:
            self.nearSlitEdge = True
            self.nearSlitEdgeDetails = (
                *self.nearSlitEdgeDetails,
                describe_near_slit_ends(optimalExtractor.nearSlitEdgeOrders),
            )
        return theseProducts, mergedSpectrumDF, orderJoins

    def _fail_standard_with_no_trace(self) -> str:
        """*log that a standard with no object trace gets no response curve, and print it on the merged QC plots*

        A boxcar is not a standard-star spectrum to fit a response curve to. Updates ``self.extractionNotes``.

        **Return:**

        - ``forceFailure`` -- the message the recipe fails with
        """
        from soxspipe.commonutils.extraction_notes import format_extraction_notes

        self.log.error(NO_TRACE_STANDARD_MESSAGE)
        self.extractionNotes = (
            *self.extractionNotes,
            *format_extraction_notes([("ERROR", NO_TRACE_STANDARD_MESSAGE)]),
        )
        return NO_TRACE_STANDARD_MESSAGE

    def _collect_extraction_notes(self, extractor, notFlattened):
        """*add an extractor's warnings and errors to the notes printed on the merged QC plots*

        The notes are tagged with the extractor's nodding sequence (e.g. ``A1``) and de-duplicated in first-seen
        order. The ``_NOTFLAT`` re-extraction is skipped: its spectrum feeds the response curve and is never
        plotted on the merged QC plots, and its own per-order plot already carries its notes.

        Sets ``self.extractionNotes``.

        **Key Arguments:**

        - ``extractor`` -- the extractor that has just run
        - ``notFlattened`` -- if True, the extraction was performed on non-flattened data and nothing is collected
        """
        from soxspipe.commonutils.extraction_notes import format_extraction_notes

        if notFlattened:
            return

        tag = extractor.noddingSequence.removeprefix("_")
        newNotes = [
            note
            for note in format_extraction_notes(extractor.extractionNotes, tag=tag)
            if note not in self.extractionNotes
        ]
        self.extractionNotes = (*self.extractionNotes, *newNotes)
