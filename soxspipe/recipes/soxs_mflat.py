#!/usr/bin/env python
"""
*generate a single normalised master flat-field frame*

Author
: David Young & Marco Landoni

Date Created
: September 16, 2020
"""

#
import os
from dataclasses import dataclass
from types import MappingProxyType
from typing import Any

from soxspipe.commonutils import detect_order_edges, subtract_background
from soxspipe.commonutils.instrument_identifier import SOXS_INSTRUMENT
from soxspipe.commonutils.master_qual import (
    MASTER_QUAL_DTYPE,
    flat_master_qual,
    flat_stack_qual,
    label_unexplained,
    read_reason_bits,
)
from soxspipe.commonutils.qual_bits import bad_pixels
from soxspipe.commonutils.terminal_lines import erase_previous_line
from soxspipe.commonutils.toolkit import (
    append_product,
    append_qc,
    concat_tables,
    generic_quality_checks,
    quicklook_image,
    require_unbinned_order_centres,
    spectroscopic_image_quality_checks,
    unpack_order_table,
    utcnow_string,
)
from soxspipe.commonutils.unusable_flat_pixels import unusable_flat_pixel_mask
from soxspipe.commonutils.workspace_paths import expand_workspace_root

from .base_recipe import base_recipe

os.environ["TERM"] = "vt100"

# NIR IMAGE TYPES ACCEPTED AS LAMP-ON FLATS, AND THE TYPE LAMP-OFF FLATS CAN ARRIVE AS
NIR_FLAT_LAMP_TYPES = ("LAMP,FLAT", "FLAT,LAMP")
NIR_LAMP_OFF_TYPE = "DARK"

# IN-ORDER PIXELS BELOW THIS FRACTION OF THEIR ORDER-ROW MEDIAN ARE PARTLY ILLUMINATED ORDER-EDGE PIXELS
# (OVERRIDE WITH THE ORDER-EDGE-MIN-FLAT-FRACTION SETTING)
ORDER_EDGE_MIN_FLAT_FRACTION = 0.5
# FEWEST USABLE PIXELS AN ORDER-ROW SEGMENT NEEDS FOR ITS MEDIAN TO BE TRUSTED
ORDER_EDGE_MIN_SEGMENT_PIXELS = 3

# THE TWO LAMPS STITCHED INTO THE UV MASTER FLAT, AND THE NAMES ERROR MESSAGES USE FOR THEM
D_LAMP_TAG = "_DLAMP"
QTH_LAMP_TAG = "_QLAMP"
STITCH_LAMP_NAMES = {D_LAMP_TAG: "D-lamp", QTH_LAMP_TAG: "QTH-lamp"}


@dataclass(frozen=True)
class lamp_products:
    """
    *the products one flat lamp contributes to a master-flat reduction*

    **Key Arguments**

    - ``orderTablePath`` -- path to the order locations table detected on this lamp's flat
    - ``masterFlat`` -- this lamp's master flat frame (CCDData)
    - ``orderEdgeMask`` -- boolean array of this lamp's partly illuminated order-edge pixels, or *None* if masking
      recorded none
    - ``qual`` -- int32 ``QUAL`` reason bits of this lamp's master flat (DY-1322), or *None* if masking recorded none
    """

    orderTablePath: str
    masterFlat: Any
    orderEdgeMask: Any = None
    qual: Any = None


class soxs_mflat(base_recipe):
    """
    *generate a single normalised master flat-field frame*

    **Key Arguments**

    - ``log`` -- logger
    - ``settings`` -- the settings dictionary
    - ``inputFrames`` -- input fits frames. Can be a directory, a set-of-files (SOF) file or a list of fits frame paths.
    - ``verbose`` -- verbose. True or False. Default *False*
    - ``overwrite`` -- overwrite the product file if it already exists. Default *False*
    - ``command`` -- the command called to run the recipe
    - ``debug`` -- generate debug plots. Default *False*
    - ``turnOffMP`` -- turn off multiprocessing. True or False. Default *False*. If True, multiprocessing will be
      turned off and the recipe will run in serial. This is useful for debugging.


    **Usage**

    ```python
    from soxspipe.recipes import soxs_mflat
    recipe = soxs_mflat(
        log=log,
        settings=settings,
        inputFrames=fileList
    )
    productPath, qcTable = recipe.produce_product()
    ```
    """

    # THE PARTLY ILLUMINATED ORDER-EDGE PIXELS THE LAST MASKING ADDED TO THE MASTER-FLAT MASK (NONE UNTIL MASKING RUNS)
    orderEdgeOnlyMask = None
    # THE QUAL REASON BITS OF THE LAST MASKED MASTER FLAT (DY-1322). NONE UNTIL MASKING RUNS
    masterQual = None
    # THE BAD-PIXEL MAP OF THE PREPARED FLAT FRAMES AND THE REASON BITS OF THE MASTER BIAS AND DARK THEY ARE DETRENDED
    # WITH. NONE UNTIL THE FRAMES ARE CALIBRATED
    detectorBadPixels = None
    upstreamQual = None
    # EACH REDUCED LAMP'S PRODUCTS, KEYED BY LAMP TAG. EMPTY AND READ-ONLY UNTIL produce_product REBUILDS IT
    lampProducts = MappingProxyType({})
    # THE SATURATED IN-ORDER PIXEL COUNT OF EACH VIS INPUT LAMP FLAT, AND THE NUMBER OF FLATS DROPPED FOR SATURATION
    # (DY-2749). EMPTY UNTIL THE FLATS ARE CHECKED
    saturatedFlatCounts = ()
    droppedFlatCount = 0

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
            recipeName="soxs-mflat",
            command=command,
            debug=debug,
            verbose=verbose,
            turnOffMP=turnOffMP,
        )
        self.log = log
        log.debug("instantiating a new 'soxs_mflat' object")
        self.inputFrames = inputFrames
        self.verbose = verbose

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
            ext=self.settings["data-extension"],
        )
        self.inputFrames, self.supplementaryInput = sof.get()

        return

    def _verify_and_announce_input_frames(self):
        """*verify the collected frames and report the result to the user*

        Sets ``self.imageType``, through ``verify_input_frames``.
        """
        # VERIFY THE FRAMES ARE THE ONES EXPECTED BY SOXS_MFLAT - NO MORE, NO LESS.
        # PRINT SUMMARY OF FILES.
        self.log.print("\n# VERIFYING INPUT FRAMES")
        self.verify_input_frames()
        erase_previous_line()
        self.log.print("# VERIFYING INPUT FRAMES - ALL GOOD")

        return

    def _sort_and_report_input_frames(self):
        """*sort the image collection by observation date and, when verbose, print it*"""
        # SORT IMAGE COLLECTION BY MJD
        self.inputFrames.sort(["MJD-OBS"])
        if self.verbose:
            self.log.print("# RAW INPUT FRAMES - SUMMARY")
            self.log.print(self.inputFrames.summary)
            self.log.print("\n")

        return

    def verify_input_frames(self):
        """*verify the input frames match those required by the soxs_mflat recipe*

        If the fits files conform to required input for the recipe everything will pass silently, otherwise an exception
        will be raised.
        """
        self.log.debug("starting the ``verify_input_frames`` method")

        kw = self.kw

        error = False

        # BASIC VERIFICATION COMMON TO ALL RECIPES
        imageTypes, imageTech, imageCat = self._verify_input_frames_basics()

        if self.arm == "NIR":
            error = self._nir_input_frame_error(imageTypes, imageTech)
        else:
            error = self._uvb_vis_input_frame_error(imageTypes, imageCat)

        # UV-VIS NEEDS BOTH D AND Q-LAMPS
        hasEitherLamp = "LAMP,QFLAT" in imageTypes or "LAMP,DFLAT" in imageTypes
        if not error and self.inst != SOXS_INSTRUMENT and hasEitherLamp:
            if "LAMP,QFLAT" in imageTypes and "LAMP,DFLAT" in imageTypes:
                pass
            else:
                for i in imageTypes:
                    if "LAMP" in i:
                        error = f'Only "{i}" image types found. Please include both D2 and QTH lamp flats'

        # LOOK FOR ORDER TABLE
        if not error:
            arm = self.arm
            if f"ORDER_TAB_{arm}" not in imageCat:
                error = f"Need an order centre for {arm} - none found with the input files"

        # CHECK EXPTIME
        if not error:
            lamps = ["LAMP,FLAT", "LAMP,DFLAT", "LAMP,QFLAT", "DOME,FLAT"]
            for l in lamps:
                filterDict = {kw("DPR_TYPE"): l, kw("DPR_TECH"): "ECHELLE,SLIT"}
                flatCollection = self.inputFrames.filter(**filterDict)
                if len(flatCollection.files):
                    exptime = flatCollection.values(keyword=kw("EXPTIME"), unique=True)
                    if len(exptime) > 1:
                        error = f"Input {l} frames for soxspipe mflat need to have a unique exptime"

        if error:
            erase_previous_line()
            self.log.print("# VERIFYING INPUT FRAMES - **ERROR**\n")
            self.log.print(self.inputFrames.summary)
            self.log.print("")
            raise TypeError(error)

        self.imageType = imageTypes[0]
        self.log.debug("completed the ``verify_input_frames`` method")
        return

    def _nir_input_frame_error(self, imageTypes, imageTech):
        """*check the NIR input frame types and techniques against those the recipe accepts*

        **Key Arguments:**

        - ``imageTypes`` -- the image types of the input frames
        - ``imageTech`` -- the observing techniques of the input frames

        **Return:**

        - ``error`` -- the error message for the last failed check, or False when every check passes
        """
        error = False

        # MIXED INPUT IMAGE TYPES ARE BAD, UNLESS A FLAT-LAMP TYPE IS PAIRED WITH LAMP-OFF DARK FRAMES
        if len(imageTypes) > 1:
            lampTypes = [i for i in imageTypes if i in NIR_FLAT_LAMP_TYPES]
            others = [i for i in imageTypes if i not in NIR_FLAT_LAMP_TYPES]
            if not lampTypes or any(i != NIR_LAMP_OFF_TYPE for i in others):
                error = f"Input frames are a mix of {' and '.join(imageTypes)}"

        if not error and not any(i in NIR_FLAT_LAMP_TYPES for i in imageTypes):
            error = "Input frames for soxspipe mflat need to be flat-lamp on and lamp off frames for NIR"

        if not error:
            for i in imageTech:
                if i not in ["ECHELLE,SLIT", "IMAGE"]:
                    error = (
                        "Input frames for soxspipe mflat need to be flat-lamp on and lamp off frames for NIR. "
                        f"You have provided {i}"
                    )

        if not error:
            for i in ["ECHELLE,SLIT", "IMAGE"]:
                if i not in imageTech:
                    error = (
                        "Input frames for soxspipe mflat need to be flat-lamp on and lamp off frames for NIR. "
                        f"You have are missing TECH={i}"
                    )

        return error

    def _uvb_vis_input_frame_error(self, imageTypes, imageCat):
        """*check the UVB/VIS input frame types and catalogues against those the recipe requires*

        **Key Arguments:**

        - ``imageTypes`` -- the image types of the input frames
        - ``imageCat`` -- the product categories of the input frames

        **Return:**

        - ``error`` -- the error message for the last failed check, or False when every check passes
        """
        error = False

        if not error:
            for i in imageTypes:
                if i not in [
                    "LAMP,FLAT",
                    "LAMP,QFLAT",
                    "LAMP,DFLAT",
                    "FLAT,LAMP",
                    "DOME,FLAT",
                ]:
                    error = (
                        "Input frames for soxspipe mflat need to be flat-lamp frames,a master-bias frame, "
                        "an order-locations tables and possibly a master dark for UVB/VIS"
                    )

        if not error:
            for i in [f"MASTER_BIAS_{self.arm}", f"ORDER_TAB_{self.arm}"]:
                if i not in imageCat:
                    error = (
                        "Input frames for soxspipe mflat need to be flat-lamp frames,a master-bias frame, "
                        "an order-locations tables and possibly a master dark for UVB/VIS"
                    )

        if not error:
            found = False
            for i in [
                "LAMP,FLAT",
                "LAMP,QFLAT",
                "LAMP,DFLAT",
                "FLAT,LAMP",
                "DOME,FLAT",
            ]:
                if i in imageTypes:
                    found = True
            if not found:
                error = (
                    "Input frames for soxspipe mflat need to be flat-lamp frames,a master-bias frame, "
                    "an order-locations tables and possibly a master dark for UVB/VIS"
                )

        return error

    # THE LAMP LOOP LEFT IN PLACE CARRIES STATE ACROSS ITERATIONS (ORDER TABLE PATH, MEDIAN FLUXES), SO IT STAYS WHOLE
    def produce_product(self):  # noqa: PLR0915
        """*generate the master flat frames updated order location table (with egde detection)*

        **Return:**

        - ``productPath`` -- the path to the master flat frame
        - ``qcTable`` -- the QC table reported for the recipe
        """
        self.log.debug("starting the ``produce_product`` method")

        import pandas as pd

        productPath = None
        arm = self.arm
        kw = self.kw

        outDir = expand_workspace_root(self.settings["workspace-root-dir"])

        # A SECOND RUN STARTS THE SATURATED-FLAT COUNTS AGAIN (DY-2749)
        self.saturatedFlatCounts = ()
        self.droppedFlatCount = 0

        # CALIBRATE THE FRAMES BY SUBTRACTING BIAS AND/OR DARK
        calibratedFlats, dcalibratedFlats, qcalibratedFlats, domecalibratedFlats = self.calibrate_frame_set()

        calibratedFlatSet = [
            calibratedFlats,
            dcalibratedFlats,
            qcalibratedFlats,
            domecalibratedFlats,
        ]
        flatKeywords = [
            "LAMP,ORDERDEF",
            "LAMP,DORDERDEF",
            "LAMP,QORDERDEF",
            "LAMP,QORDERDEF",
        ]
        lampTag = ["", D_LAMP_TAG, QTH_LAMP_TAG, "_DOME"]
        filelists = [
            self.calibratedFlatFiles,
            self.dFlatFiles,
            self.qFlatFiles,
            self.domeFlatFiles,
        ]
        # EACH REDUCED LAMP'S PRODUCTS, KEYED BY LAMP TAG. A SKIPPED LAMP HAS NO ENTRY, SO IT SHIFTS NO OTHER LAMP
        self.lampProducts = {}
        medianOrderFluxDFExists = False

        qcTable = self.qc

        for cf, fk, tag, files in zip(calibratedFlatSet, flatKeywords, lampTag, filelists):
            if len(cf) == 0:
                continue

            if tag and self.inst != SOXS_INSTRUMENT:
                filterDict = {kw("PRO_CATG"): f"ORDER_TAB_{arm}", kw("OBJECT"): fk}
            else:
                filterDict = {kw("PRO_CATG"): f"ORDER_TAB_{arm}"}

            orderTablePaths = self.inputFrames.filter(**filterDict).files_filtered(include_path=True)
            if len(orderTablePaths) == 0:
                # A LAMP MUST BE NORMALISED AGAINST ITS OWN ORDER TABLE, NEVER THE PREVIOUS LAMP'S
                lampLabel = tag.replace("_", "") if tag else "lamp"
                raise FileNotFoundError(
                    f"The mflat recipe needs an order-locations table to reduce the {lampLabel} flat frames, "
                    f"none found matching {filterDict}"
                )

            orderTablePath = orderTablePaths[0]
            thisPath = orderTablePath

            cf, files = self._drop_saturated_flats(cf, files, orderTablePath)

            combined_normalised_flat = self._normalise_and_stack_lamp_flats(cf, orderTablePath, tag, frameNames=files)

            self.update_fits_keywords(frame=combined_normalised_flat, rawFrames=files)

            qcTable, orderTablePath = self._detect_lamp_order_edges(combined_normalised_flat, orderTablePath, tag)

            self.dateObs = combined_normalised_flat.header[self.kw("DATE_OBS")]

            # UNPACK THE ORDER TABLE
            orderTableMeta, orderTablePixels, orderMetaTable = unpack_order_table(
                log=self.log, orderTablePath=orderTablePath
            )

            writeQC = tag not in (D_LAMP_TAG, QTH_LAMP_TAG)

            if self.recipeSettings["subtract_background"]:
                backgroundFrame, combined_normalised_flat = self._subtract_lamp_background(
                    combined_normalised_flat, orderTablePath, tag, outDir
                )

            mflat, medianOrderFluxDF = self.mask_low_sens_pixels(
                frame=combined_normalised_flat,
                orderTablePath=orderTablePath,
                returnMedianOrderFlux=True,
                writeQC=writeQC,
            )

            self.lampProducts = {
                **self.lampProducts,
                tag: lamp_products(
                    orderTablePath=orderTablePath,
                    masterFlat=mflat,
                    orderEdgeMask=None if self.orderEdgeOnlyMask is None else self.orderEdgeOnlyMask.copy(),
                    qual=self.masterQual,
                ),
            }

            self._write_lamp_master_flat(mflat, outDir, qual=self.masterQual)

            if tag:
                medianOrderFluxDF.rename(columns={"medianFlux": tag}, inplace=True)

            if tag and not medianOrderFluxDFExists:
                medianOrderFluxDFExists = True
                medianOrderFluxDFFirst = medianOrderFluxDF.copy()
            elif tag:
                medianOrderFluxDF = pd.merge(medianOrderFluxDFFirst, medianOrderFluxDF)

        # UV-STITCHING NEEDS BOTH LAMPS AND BOTH OF THEIR MEDIAN ORDER FLUX COLUMNS. THE LOOP ABOVE MERGES EACH TAGGED
        # LAMP'S FLUXES WITH THE FIRST TAGGED LAMP'S ONLY (medianOrderFluxDFFirst), SO A LATER DOME SET DROPS THE _QLAMP
        # COLUMN AND THE STITCH IS SKIPPED EVEN WITH BOTH LAMPS PRESENT. THE COLUMN CHECK KEEPS THAT AS FOUND (DY-947)
        stitchLampTags = {D_LAMP_TAG, QTH_LAMP_TAG}
        canStitchUvFlats = stitchLampTags.issubset(self.lampProducts) and stitchLampTags.issubset(
            medianOrderFluxDF.columns
        )
        if canStitchUvFlats:
            mflat = self.stitch_uv_mflats(medianOrderFluxDF, orderTablePath=thisPath)
        else:
            self.qc = concat_tables([self.qc, qcTable], ignore_index=True)

        quicklook_image(
            log=self.log,
            CCDObject=combined_normalised_flat,
            show=False,
            ext=None,
            surfacePlot=True,
            title="Final master flat frame",
        )

        self.update_fits_keywords(frame=mflat)

        # WRITE MFLAT TO FILE
        productPath = self._write(mflat, outDir, overwrite=True, qual=self.masterQual)

        utcnow = utcnow_string()
        basename = os.path.basename(productPath)
        self.products = append_product(
            self.products,
            recipeName=self.recipeName,
            productLabel="MFLAT",
            fileName=basename,
            filePath=productPath,
            productDesc=f"{self.arm} master spectroscopic flat frame",
            obsDateUtc=self.dateObs,
            reductionDateUtc=utcnow,
            fileType="FITS",
            label="PROD",
        )

        # ADD QUALITY CHECKS
        self.qc = generic_quality_checks(
            log=self.log,
            frame=mflat,
            settings=self.settings,
            recipeName=self.recipeName,
            qcTable=self.qc,
            excludeMask=self._order_edge_exclude_mask(mflat),
        )
        self.qc = spectroscopic_image_quality_checks(
            log=self.log,
            frame=mflat,
            settings=self.settings,
            recipeName=self.recipeName,
            qcTable=self.qc,
            orderTablePath=orderTablePath,
        )
        # INFORMATION ONLY: N SATURATED PIXELS NEVER FAILS THE RECIPE (DY-2721). SOXS VIS FLATS WITH TOO MANY SATURATED
        # IN-ORDER PIXELS ARE DROPPED BEFORE THE STACK INSTEAD (DY-2749)
        self._record_saturated_pixels_qc()
        self._record_saturated_flat_qcs()

        qcTable = self.report_output()
        self.clean_up()

        self.log.debug("completed the ``produce_product`` method")
        return productPath, qcTable

    def _drop_saturated_flats(self, flats, frameNames, orderTablePath):
        """*leave the saturated flats of a SOXS VIS lamp out of the stack, and fail when too few are left (DY-2749)*

        A flat is saturated when more than ``SATURATED_FLAT_PIXEL_LIMIT`` of its in-order pixels were saturated in the
        raw frame. Each dropped flat is logged by name with its count. The counts feed the saturated-flat QCs. Other
        arms and instruments are returned unchanged.

        **Key Arguments:**

        - ``flats`` -- the calibrated flat frames of one lamp
        - ``frameNames`` -- the SOF filenames of ``flats``, in the same order
        - ``orderTablePath`` -- path to the order table of the lamp

        **Return:**

        - ``keptFlats`` -- the flats to stack
        - ``keptNames`` -- their filenames

        **Raise:**

        - ``ValueError`` -- when flats were dropped and fewer than ``SOXS_MIN_FLATS`` are left
        """
        from soxspipe.commonutils.group_minimum_frames import SOXS_MIN_FLATS
        from soxspipe.commonutils.saturated_flats import (
            SATURATED_FLAT_PIXEL_LIMIT,
            select_unsaturated_flats,
            too_few_flats_message,
        )
        from soxspipe.commonutils.saturation import checks_saturated_flats

        if not flats or not checks_saturated_flats(self.inst, self.arm):
            return flats, frameNames

        counts = self._saturated_in_order_counts(flats, orderTablePath)
        keptIndices, droppedIndices = select_unsaturated_flats(counts)

        self.saturatedFlatCounts = (*self.saturatedFlatCounts, *counts)
        self.droppedFlatCount += len(droppedIndices)
        for index in droppedIndices:
            self.log.warning(
                f"{frameNames[index]} is left out of the master flat: it has {counts[index]} saturated in-order "
                f"pixels (more than {SATURATED_FLAT_PIXEL_LIMIT})"
            )

        message = too_few_flats_message(len(droppedIndices), len(flats), SOXS_MIN_FLATS)
        if message:
            raise ValueError(message)

        return [flats[i] for i in keptIndices], [frameNames[i] for i in keptIndices]

    def _half_order_width(self):
        """*half the slit length, in binned pixels across the orders: the half width of the in-order window*

        **Return:**

        - ``halfWidth`` -- whole pixels
        """
        halfWidthUnbinned = self.detectorParams["slit_length"] / 2 / self.detectorParams["slit-step-arcsec"]
        crossOrderBinning = self.binx if self.axisA == "x" else self.biny
        return int(round(halfWidthUnbinned / crossOrderBinning))

    def _saturated_in_order_counts(self, flats, orderTablePath):
        """*the number of saturated in-order raw pixels of each flat, from the saturation records of the recipe*

        A flat with no record counts 0. A record with no mask, or with a mask of another shape, counts all its
        saturated pixels, so the count never falls short. The order table is read only when a flat has a saturated
        pixel.

        **Key Arguments:**

        - ``flats`` -- the calibrated flat frames of one lamp
        - ``orderTablePath`` -- path to the order table of the lamp

        **Return:**

        - ``counts`` -- one saturated in-order pixel count per flat
        """
        from soxspipe.commonutils.saturated_flats import frame_record, in_order_saturated_count

        records = [frame_record(self.saturatedFrames, flat.header.get(self.kw("MJDOBS"))) for flat in flats]
        if not any(record is not None and record.pixelCount for record in records):
            return [0] * len(flats)

        self._read_binning_ratios(flats, orderTablePath, self.kw)
        outsideOrders = self._order_window_mask(flats[0].data.shape, orderTablePath, self._half_order_width())
        counts = []
        for record in records:
            if record is None:
                self.log.warning("A flat frame has no saturation record, so it counts no saturated pixels")
                counts.append(0)
            elif record.mask is None or record.mask.shape != outsideOrders.shape:
                counts.append(record.pixelCount)
            else:
                counts.append(in_order_saturated_count(record.mask, outsideOrders))
        return counts

    def _record_saturated_flat_qcs(self):
        """*add the QCs of the saturated-flat rule: the flats dropped and the median saturated in-order count*

        Adds nothing when no flat was checked (any arm but SOXS VIS).
        """
        import numpy as np

        from soxspipe.commonutils.saturated_flats import (
            SATURATED_FLATS_QC,
            SATURATED_FLATS_QC_COMMENT,
            SATURATED_ORDER_PIXELS_QC,
            SATURATED_ORDER_PIXELS_QC_COMMENT,
        )

        if not self.saturatedFlatCounts:
            return
        utcnow = utcnow_string()
        self.add_qc(
            qcName=SATURATED_FLATS_QC,
            # A FLOAT KEEPS THE qc_value COLUMN NUMERIC
            qcValue=float(self.droppedFlatCount),
            qcComment=SATURATED_FLATS_QC_COMMENT,
            reductionDateUtc=utcnow,
            qcUnit="frame",
            toHeader=True,
        )
        self.add_qc(
            qcName=SATURATED_ORDER_PIXELS_QC,
            qcValue=float(np.median(self.saturatedFlatCounts)),
            qcComment=SATURATED_ORDER_PIXELS_QC_COMMENT,
            reductionDateUtc=utcnow,
            qcUnit="pixel",
            toHeader=True,
        )

    def _order_edge_exclude_mask(self, mflat):
        """*return the edge-only mask to leave out of the cold-pixel count, or None if it does not fit the master flat*

        **Key Arguments:**

        - ``mflat`` -- the master flat frame the QC is measured on

        **Return:**

        - ``excludeMask`` -- the edge-only mask of the last masking, or *None* when masking never ran or the mask
          does not have the shape of the master-flat mask
        """
        if self.orderEdgeOnlyMask is None:
            return None
        if self.orderEdgeOnlyMask.shape != mflat.mask.shape:
            self.log.warning(
                f"The order-edge mask has shape {self.orderEdgeOnlyMask.shape} but the master flat mask has shape "
                f"{mflat.mask.shape}; order-edge pixels will be counted in the cold-pixel QC"
            )
            return None
        return self.orderEdgeOnlyMask

    def _normalise_and_stack_lamp_flats(self, cf, orderTablePath, tag, frameNames=None):
        """*normalise and stack one lamp's flats, then renormalise against that first-pass stack and stack again*

        **Key Arguments:**

        - ``cf`` -- the calibrated flat frames of this lamp
        - ``orderTablePath`` -- path to the order table used to normalise the frames
        - ``tag`` -- the lamp tag, used in plot titles
        - ``frameNames`` -- the SOF filenames of ``cf``, in the same order, used to name a failing frame in a
          normalisation error. Default *None*

        **Return:**

        - ``combined_normalised_flat`` -- the stack of the re-normalised flat frames
        """
        # DETERMINE THE MEDIAN EXPOSURE FOR EACH FLAT FRAME AND NORMALISE THE
        # FLUX TO THAT LEVEL
        normalisedFlats = self.normalise_flats(cf, orderTablePath=orderTablePath, lamp=tag, frameNames=frameNames)

        quicklook_image(
            log=self.log,
            CCDObject=normalisedFlats[0],
            stdWindow=6,
            show=False,
            ext=None,
            surfacePlot=True,
            title=f"Single normalised flat frame {tag}",
        )
        # STACK THE NORMALISED FLAT FRAMES
        combined_normalised_flat = self.clip_and_stack(
            frames=normalisedFlats,
            recipe="soxs_mflat",
            ignore_input_masks=False,
            post_stack_clipping=False,
        )
        quicklook_image(
            log=self.log,
            CCDObject=combined_normalised_flat,
            stdWindow=6,
            show=False,
            ext=None,
            surfacePlot=True,
            title=f"Combined normalised flat frames {tag}",
        )

        # DIVIDE THROUGH BY FIRST-PASS MASTER FRAME TO REMOVE CROSS-PLANE
        # ILLUMINATION VARIATIONS
        # DETERMINE THE MEDIAN EXPOSURE FOR EACH FLAT FRAME AND NORMALISE THE
        # FLUX TO THAT LEVEL (AGAIN!)
        self.log.print("\n# DIVIDING EACH ORIGINAL FLAT FRAME BY FIRST PASS MASTER FLAT")

        normalisedFlats = self.normalise_flats(
            cf,
            orderTablePath=orderTablePath,
            firstPassMasterFlat=combined_normalised_flat,
            lamp=tag,
            frameNames=frameNames,
        )

        quicklook_image(
            log=self.log,
            CCDObject=normalisedFlats[0],
            show=False,
            ext=None,
            surfacePlot=True,
            title=f"Single re-normalised flat frame {tag}",
        )

        # STACK THE RE-NORMALISED FLAT FRAMES
        combined_normalised_flat = self.clip_and_stack(
            frames=normalisedFlats,
            recipe="soxs_mflat",
            ignore_input_masks=False,
            post_stack_clipping=False,
        )

        quicklook_image(
            log=self.log,
            CCDObject=combined_normalised_flat,
            show=False,
            ext=None,
            surfacePlot=True,
            title=f"Recombined normalised flat frames {tag}",
        )

        return combined_normalised_flat

    def _detect_lamp_order_edges(self, combined_normalised_flat, orderTablePath, tag):
        """*detect the order edges on one lamp's combined flat and record the updated order locations table*

        Sets ``self.products``.

        **Key Arguments:**

        - ``combined_normalised_flat`` -- the combined normalised flat frame of this lamp
        - ``orderTablePath`` -- path to the order centre table
        - ``tag`` -- the lamp tag

        **Return:**

        - ``qcTable`` -- the QC table returned by the edge detection
        - ``orderTablePath`` -- path to the order locations table the edge detection wrote
        """
        # DETECT THE ORDER EDGES AND UPDATE THE ORDER LOCATIONS TABLE
        edges = detect_order_edges(
            log=self.log,
            flatFrame=combined_normalised_flat,
            orderCentreTable=orderTablePath,
            settings=self.settings,
            recipeSettings=self.recipeSettings,
            qcTable=self.qc,
            productsTable=self.products,
            tag=tag,
            sofName=self.sofName,
            binx=self.binRatioX,
            biny=self.binRatioY,
            lampTag=tag,
            startNightDate=self.startNightDate,
        )
        self.products, qcTable, _ = edges.get()

        mask = self.products["product_label"] == f"ORDER_LOC{tag}"
        orderTablePath = self.products.loc[mask]["file_path"].values[0]

        return qcTable, orderTablePath

    def _subtract_lamp_background(self, combined_normalised_flat, orderTablePath, tag, outDir):
        """*remove the scattered background light from one lamp's combined flat and write the background image*

        Sets ``self.products``.

        **Key Arguments:**

        - ``combined_normalised_flat`` -- the combined normalised flat frame of this lamp
        - ``orderTablePath`` -- path to the order locations table
        - ``tag`` -- the lamp tag
        - ``outDir`` -- the directory the background image is written to

        **Return:**

        - ``backgroundFrame`` -- the modelled background light image
        - ``combined_normalised_flat`` -- the combined flat frame with the background removed
        """
        import copy

        background = subtract_background(
            log=self.log,
            frame=combined_normalised_flat,
            sofName=self.sofName,
            recipeName=self.recipeName,
            orderTable=orderTablePath,
            settings=self.settings,
            productsTable=self.products,
            qcTable=self.qc,
            lamp=tag,
            startNightDate=self.startNightDate,
            fitAcrossOrders=True,
        )
        backgroundFrame, combined_normalised_flat, self.products = background.subtract()

        quicklook_image(
            log=self.log,
            CCDObject=backgroundFrame,
            show=False,
            ext="data",
            stdWindow=3,
            title="Background Light",
            surfacePlot=True,
        )

        utcnow = utcnow_string()

        backgroundFrame.header = copy.deepcopy(combined_normalised_flat.header)
        backgroundQCImage = self.sofName + "_BKGROUND.fits"
        filepath = self._write(backgroundFrame, outDir, filename=backgroundQCImage, overwrite=True)
        # filepath = os.path.abspath(filepath)
        self.products = append_product(
            self.products,
            recipeName=self.recipeName,
            productLabel="BKGROUND",
            fileName=backgroundQCImage,
            filePath=filepath,
            productDesc="modelled scatter background light image (removed from master flat)",
            obsDateUtc=self.dateObs,
            reductionDateUtc=utcnow,
            fileType="FITS",
            label="QC",
        )

        return backgroundFrame, combined_normalised_flat

    def _write_lamp_master_flat(self, mflat, outDir, qual=None):
        """*write one lamp's master flat to file*

        The per-lamp master flat is an intermediate, not a product, so it gets no row in ``self.products``. A later
        write of the final master flat may overwrite it.

        **Key Arguments:**

        - ``mflat`` -- the master flat frame of this lamp
        - ``outDir`` -- the directory the frame is written to
        - ``qual`` -- the int32 ``QUAL`` reason bits of this lamp's master flat. Default *None*: a boolean ``QUAL``

        **Return:**

        - ``productPath`` -- the path the master flat was written to
        """
        # WRITE MFLAT TO FILE
        return self._write(mflat.copy(), outDir, filename=self.sofName + ".fits", overwrite=True, qual=qual)

    def calibrate_frame_set(self):
        """*given all of the input data calibrate the frames by subtracting bias and/or dark*

        **Return:**

        - ``calibratedFlats`` -- the calibrated flat frames
        - ``dcalibratedFlats`` -- the calibrated D-lamp flat frames
        - ``qcalibratedFlats`` -- the calibrated QTH-lamp flat frames
        - ``domecalibratedFlats`` -- the calibrated dome flat frames
        """
        self.log.debug("starting the ``calibrate_frame_set`` method")

        kw = self.kw

        bias = self._find_master_bias(kw)

        darkCollection = self._find_dark_collection(kw)

        # FIND THE FLAT FRAMES
        if self.arm.upper() == "NIR" or (self.inst != SOXS_INSTRUMENT and self.arm.upper() == "VIS"):
            filter_list = [
                {kw("DPR_TYPE"): "FLAT,LAMP", kw("DPR_TECH"): "ECHELLE,SLIT"},
                {kw("DPR_TYPE"): "LAMP,FLAT", kw("DPR_TECH"): "ECHELLE,SLIT"},
            ]
            for add_filters in filter_list:
                flatCollection = self.inputFrames.filter(**add_filters)
                if len(flatCollection.files) > 0:
                    break
        else:
            filterDict = {kw("DPR_TYPE"): "JUNK_DO_NOT_MATCH"}
            flatCollection = self.inputFrames.filter(**filterDict)

        if self.inst == SOXS_INSTRUMENT:
            filterDict = {kw("LAMP2"): "Deut_Lamp", kw("DPR_TECH"): "ECHELLE,SLIT"}
            dflatCollection = self.inputFrames.filter(**filterDict)
            filterDict = {kw("LAMP1"): "Qth_Lamp", kw("DPR_TECH"): "ECHELLE,SLIT"}
            qflatCollection = self.inputFrames.filter(**filterDict)
        else:
            filterDict = {kw("DPR_TYPE"): "LAMP,DFLAT", kw("DPR_TECH"): "ECHELLE,SLIT"}
            dflatCollection = self.inputFrames.filter(**filterDict)
            filterDict = {kw("DPR_TYPE"): "LAMP,QFLAT", kw("DPR_TECH"): "ECHELLE,SLIT"}
            qflatCollection = self.inputFrames.filter(**filterDict)

        # DOME FLATS ARE A SOXS FRAME TYPE; THE SAME LOOKUP SIMPLY FINDS NOTHING FOR X-SHOOTER
        filterDict = {kw("DPR_TYPE"): "DOME,FLAT", kw("DPR_TECH"): "ECHELLE,SLIT"}
        domeflatCollection = self.inputFrames.filter(**filterDict)

        if (
            len(flatCollection.files) == 0
            and len(dflatCollection.files) == 0
            and len(qflatCollection.files) == 0
            and len(domeflatCollection.files) == 0
        ):
            raise FileNotFoundError("The mflat recipe needs flat-frames as input, none found")

        self.calibratedFlatFiles = flatCollection.files

        self.calibratedFlatFiles = []
        self.calibratedFlatFiles[:] = [os.path.basename(l).replace("_pre", "") for l in flatCollection.files]
        self.dFlatFiles = []
        self.dFlatFiles[:] = [os.path.basename(l).replace("_pre", "") for l in dflatCollection.files]
        self.qFlatFiles = []
        self.qFlatFiles[:] = [os.path.basename(l).replace("_pre", "") for l in qflatCollection.files]
        self.domeFlatFiles = []
        self.domeFlatFiles[:] = [os.path.basename(l).replace("_pre", "") for l in domeflatCollection.files]

        # LIST OF CCDDATA OBJECTS
        flats = [
            c
            for c in flatCollection.ccds(
                ccd_kwargs={
                    "hdu_uncertainty": "ERRS",
                    "hdu_mask": "QUAL",
                    "hdu_flags": "FLAGS",
                    "key_uncertainty_type": "UTYPE",
                }
            )
        ]
        dflats = [
            c
            for c in dflatCollection.ccds(
                ccd_kwargs={
                    "hdu_uncertainty": "ERRS",
                    "hdu_mask": "QUAL",
                    "hdu_flags": "FLAGS",
                    "key_uncertainty_type": "UTYPE",
                }
            )
        ]
        qflats = [
            c
            for c in qflatCollection.ccds(
                ccd_kwargs={
                    "hdu_uncertainty": "ERRS",
                    "hdu_mask": "QUAL",
                    "hdu_flags": "FLAGS",
                    "key_uncertainty_type": "UTYPE",
                }
            )
        ]
        domeflats = list(
            domeflatCollection.ccds(
                ccd_kwargs={
                    "hdu_uncertainty": "ERRS",
                    "hdu_mask": "QUAL",
                    "hdu_flags": "FLAGS",
                    "key_uncertainty_type": "UTYPE",
                }
            )
        )

        self._record_mask_reasons(flats + dflats + qflats + domeflats, kw)

        calibratedFlats, dcalibratedFlats, qcalibratedFlats, domecalibratedFlats = self._detrend_flat_sets(
            flats, dflats, qflats, domeflats, bias, darkCollection, kw
        )

        self.log.debug("completed the ``calibrate_frame_set`` method")
        return calibratedFlats, dcalibratedFlats, qcalibratedFlats, domecalibratedFlats

    def _record_mask_reasons(self, preparedFlats, kw):
        """*record the masks the master-flat QUAL bits are built from, before the flats are detrended (DY-1322)*

        Sets ``self.detectorBadPixels`` (the mask of the first prepared flat, its bad-pixel map) and
        ``self.upstreamQual`` (the bitwise OR of the reason bits of every master bias and master dark in the input).

        **Key Arguments:**

        - ``preparedFlats`` -- the prepared flat frames, not yet detrended
        - ``kw`` -- the keyword lookup
        """
        import numpy as np

        firstFlat = preparedFlats[0]
        self.detectorBadPixels = None if firstFlat.mask is None else np.array(firstFlat.mask, dtype=bool)
        self.upstreamQual = self._upstream_master_qual(kw, firstFlat.data.shape)

    def _upstream_master_qual(self, kw, shape):
        """*the bitwise OR of the QUAL reason bits of every master bias and master dark in the input frames*

        **Key Arguments:**

        - ``kw`` -- the keyword lookup
        - ``shape`` -- the shape of the flat frames

        **Return:**

        - ``upstreamQual`` -- int32 image, 0 where no master records a reason (an older boolean master records none)
        """
        import numpy as np

        upstreamQual = np.zeros(shape, dtype=MASTER_QUAL_DTYPE)
        for category in ("MASTER_BIAS", "MASTER_DARK"):
            masters = self.inputFrames.filter(**{kw("PRO_CATG"): f"{category}_{self.arm.upper()}"})
            if len(masters.files) == 0:
                continue
            for path in masters.files_filtered(include_path=True):
                upstreamQual |= read_reason_bits(self.log, path, shape)
        return upstreamQual

    def _find_master_bias(self, kw):
        """*find the master bias frame among the input frames*

        **Key Arguments:**

        - ``kw`` -- the keyword lookup

        **Return:**

        - ``bias`` -- the master bias frame, or None when there is none
        """
        # FIND THE BIAS FRAMES
        filterDict = {kw("PRO_CATG"): f"MASTER_BIAS_{self.arm.upper()}"}
        biasCollection = self.inputFrames.filter(**filterDict)
        # LIST OF CCDDATA OBJECTS
        biases = list(
            biasCollection.ccds(
                ccd_kwargs={
                    "hdu_uncertainty": "ERRS",
                    "hdu_mask": "QUAL",
                    "hdu_flags": "FLAGS",
                    "key_uncertainty_type": "UTYPE",
                }
            )
        )

        if len(biasCollection.files) == 0:
            bias = None
            biasCollection = None
        else:
            bias = biases[0]

        return bias

    def _find_dark_collection(self, kw):
        """*find the frames to use as darks: master darks, then lamp-off frames, then raw darks*

        **Key Arguments:**

        - ``kw`` -- the keyword lookup

        **Return:**

        - ``darkCollection`` -- the collection of dark frames, or None when there are none
        """
        # FIND THE DARK FRAMES
        filterDict = {kw("PRO_CATG"): f"MASTER_DARK_{self.arm.upper()}"}
        darkCollection = self.inputFrames.filter(**filterDict)

        if len(darkCollection.files) == 0:
            if self.inst == SOXS_INSTRUMENT:
                filterDict = {kw("DPR_TYPE"): "FLAT,LAMP", kw("DPR_TECH"): "IMAGE"}
            else:
                filterDict = {kw("DPR_TYPE"): "LAMP,FLAT", kw("DPR_TECH"): "IMAGE"}
            darkCollection = self.inputFrames.filter(**filterDict)

        # FINAL ATTEMPT -- FIND RAW DARK
        if len(darkCollection.files) == 0:
            filterDict = {kw("DPR_TYPE"): "DARK", kw("DPR_TECH"): "IMAGE"}
            darkCollection = self.inputFrames.filter(**filterDict)
            if len(darkCollection.files) == 0:
                darkCollection = None

        return darkCollection

    def _detrend_flat_sets(self, flats, dflats, qflats, domeflats, bias, darkCollection, kw):
        """*subtract the master bias, or the dark nearest in time, from each set of flat frames*

        **Key Arguments:**

        - ``flats`` -- the flat frames
        - ``dflats`` -- the D-lamp flat frames
        - ``qflats`` -- the QTH-lamp flat frames
        - ``domeflats`` -- the dome flat frames
        - ``bias`` -- the master bias frame, or None
        - ``darkCollection`` -- the collection of dark frames, or None
        - ``kw`` -- the keyword lookup

        **Return:**

        - ``calibratedFlats`` -- the calibrated flat frames
        - ``dcalibratedFlats`` -- the calibrated D-lamp flat frames
        - ``qcalibratedFlats`` -- the calibrated QTH-lamp flat frames
        - ``domecalibratedFlats`` -- the calibrated dome flat frames
        """
        # IF NO DARK FRAMES EXIST - JUST A MASTER BIAS. SUBTRACT BIAS.
        calibratedFlats = []
        dcalibratedFlats = []
        qcalibratedFlats = []
        domecalibratedFlats = []
        if not darkCollection and bias:
            self.log.print("\n# SUBTRACTING MASTER BIAS FROM FRAMES")
            for flat in flats:
                calibratedFlats.append(self.detrend(inputFrame=flat, master_bias=bias, dark=None))
            for flat in dflats:
                dcalibratedFlats.append(self.detrend(inputFrame=flat, master_bias=bias, dark=None))
            for flat in qflats:
                qcalibratedFlats.append(self.detrend(inputFrame=flat, master_bias=bias, dark=None))
            for flat in domeflats:
                domecalibratedFlats.append(self.detrend(inputFrame=flat, master_bias=bias, dark=None))

        # IF DARKS EXIST - FIND CLOSEST IN TIME TO FLAT-FRAME. SUBTRACT BIAS
        # AND/OR DARK
        if darkCollection:
            darkMjds = [h[kw("MJDOBS")] for h in darkCollection.headers()]
            darks = list(
                darkCollection.ccds(
                    ccd_kwargs={
                        "hdu_uncertainty": "ERRS",
                        "hdu_mask": "QUAL",
                        "hdu_flags": "FLAGS",
                        "key_uncertainty_type": "UTYPE",
                    }
                )
            )
            self.log.print("\n# SUBTRACTING MASTER DARK/OFF-LAMP FROM FRAMES")
            flatSets = (
                (flats, calibratedFlats),
                (dflats, dcalibratedFlats),
                (qflats, qcalibratedFlats),
                (domeflats, domecalibratedFlats),
            )
            for inputFlats, outputFlats in flatSets:
                for flat in inputFlats:
                    _, matchIndex = nearest_neighbour(flat.header[kw("MJDOBS")], darkMjds)
                    dark = darks[matchIndex]
                    outputFlats.append(self.detrend(inputFrame=flat, master_bias=bias, dark=dark))

        return calibratedFlats, dcalibratedFlats, qcalibratedFlats, domecalibratedFlats

    def normalise_flats(self, inputFlats, orderTablePath, firstPassMasterFlat=False, lamp="", frameNames=None):
        """*determine the median exposure for each flat frame and normalise the flux to that level*

        **Key Arguments:**

        - ``inputFlats`` -- the input flat field frames
        - ``orderTablePath`` -- path to the order table
        - ``firstPassMasterFlat`` -- the first pass of the master flat. Default *False*
        - ``lamp`` -- a lamp tag for QL plots. Default *""*
        - ``frameNames`` -- the SOF filenames of ``inputFlats``, in the same order, used to name a failing frame
          in a normalisation error. Default *None*

        **Return:**

        - ``normalisedFrames`` -- the normalised flat-field frames (CCDData array)
        """
        self.log.debug("starting the ``normalise_flats`` method")

        kw = self.kw

        if frameNames is not None and len(frameNames) != len(inputFlats):
            raise ValueError(
                f"soxs_mflat normalise_flats: got {len(frameNames)} frame names for {len(inputFlats)} flat "
                "frames; the names must match the frames one to one."
            )

        self._read_binning_ratios(inputFlats, orderTablePath, kw)

        window = int(self.recipeSettings["centre-order-window"] / 2)

        mask = self._order_centre_mask(inputFlats, orderTablePath, window)

        if self.debug:
            this = inputFlats[0].copy()
            this.mask = mask

            quicklook_image(
                log=self.log,
                CCDObject=this,
                stdWindow=6,
                show=False,
                ext=None,
                surfacePlot=True,
                title=f"Example input flat frame with order centre mask applied {lamp}",
            )

        if not firstPassMasterFlat:
            normalisedFrames = self._normalise_flats_first_pass(inputFlats, mask, frameNames)
        else:
            normalisedFrames = self._normalise_flats_second_pass(inputFlats, mask, firstPassMasterFlat, frameNames)

        # PLOT ONE OF THE NORMALISED FRAMES TO CHECK
        quicklook_image(
            log=self.log,
            CCDObject=normalisedFrames[0],
            show=False,
            ext=None,
            surfacePlot=False,
            title=f"Single normalised flat frame {lamp}",
        )

        self.log.debug("completed the ``normalise_flats`` method")
        return normalisedFrames

    def _read_binning_ratios(self, inputFlats, orderTablePath, kw):
        """*read the binning of the flat frames and of the order table, and the ratio between them*

        Sets ``self.binx``, ``self.biny``, ``self.binRatioX`` and ``self.binRatioY``.

        **Key Arguments:**

        - ``inputFlats`` -- the input flat field frames
        - ``orderTablePath`` -- path to the order table
        - ``kw`` -- the keyword lookup

        **Raise:**

        - ``ValueError`` -- if the order table records a binning other than 1
        """
        from astropy.io import fits

        try:
            self.binx = inputFlats[0].header[kw("WIN_BINX")]
            self.biny = inputFlats[0].header[kw("WIN_BINY")]
        except KeyError as e:
            self.log.debug(f"normalise_flats: `self.binx = inputFlats[0].header[kw('WIN_BI...` failed, continuing: {e}")
            if self.arm.lower() == "nir":
                self.binx = 1
                self.biny = 1

        # GRAB HEADER FROM ORDER LOCATION .. WHAT IS BINNING?
        with fits.open(orderTablePath, memmap=True) as hdul:
            header = hdul[0].header
        try:
            dpBinx = header[kw("WIN_BINX")]
            dpBiny = header[kw("WIN_BINY")]
        except KeyError as e:
            self.log.debug(f"normalise_flats: `dpBinx = header[kw('WIN_BINX')]` failed, continuing: {e}")
            dpBinx = 1
            dpBiny = 1

        # A BINNED ORDER-CENTRE TABLE IS NOT SUPPORTED, AND GIVES A FLAT/TABLE RATIO BELOW 1 ON AN UNBINNED FLAT
        require_unbinned_order_centres(int(dpBinx), int(dpBiny), orderTablePath, "table")

        self.binRatioX = self.binx / dpBinx
        self.binRatioY = self.biny / dpBiny

        return

    def _order_centre_mask(self, inputFlats, orderTablePath, window):
        """*build a mask that leaves only a window around each order centre, combined with the bad-pixel mask*

        **Key Arguments:**

        - ``inputFlats`` -- the input flat field frames
        - ``orderTablePath`` -- path to the order table
        - ``window`` -- the half-width of the unmasked window around each order centre, in pixels

        **Return:**

        - ``mask`` -- boolean mask, True where a pixel is excluded
        """
        import numpy as np

        mask = self._order_window_mask(inputFlats[0].data.shape, orderTablePath, window)
        # COMBINE MASK WITH THE BAD PIXEL MASK
        return np.logical_or(mask, inputFlats[0].mask)

    def _order_window_mask(self, shape, orderTablePath, window):
        """*build a mask that leaves only a window around each order centre*

        **Key Arguments:**

        - ``shape`` -- the shape of the flat frames
        - ``orderTablePath`` -- path to the order table
        - ``window`` -- the half-width of the unmasked window around each order centre, in pixels

        **Return:**

        - ``mask`` -- boolean mask, True where a pixel is outside every window
        """
        import numpy as np

        # UNPACK THE ORDER TABLE & CREATE ORDER CENTRE MASK
        orderTableMeta, orderTablePixels, orderMetaTable = unpack_order_table(
            log=self.log, orderTablePath=orderTablePath, binx=self.binx, biny=self.biny
        )
        mask = np.ones((shape[0], shape[1]), dtype=bool)
        axisAcoords = orderTablePixels[f"{self.axisA}coord_centre"].values
        axisBcoords = orderTablePixels[f"{self.axisB}coord"].values
        axisAcoords = axisAcoords.astype(int)
        # UPDATE THE MASK
        if self.axisA == "x":
            for x, y in zip(axisAcoords, axisBcoords, strict=True):
                x_start = max(0, x - window)
                x_end = min(mask.shape[1], x + window)
                if 0 <= y < mask.shape[0] and x_start < x_end:
                    mask[y, x_start:x_end] = 0
        else:
            for y, x in zip(axisAcoords, axisBcoords, strict=True):
                y_start = max(0, y - window)
                y_end = min(mask.shape[0], y + window)
                if 0 <= x < mask.shape[1] and y_start < y_end:
                    mask[y_start:y_end, x] = 0
        return mask

    def _flat_frame_name(self, frame, frameIndex, frameNames=None):
        """*resolve a human-readable name for a flat frame, for use in error messages*

        Mirrors the ARCFILE/ORIGFILE fallback pattern already used in
        `soxs_offset.py` (~line 499) and `soxs_nod.py` (~line 623), but tries
        the given name first, unlike those two, which try the header first.
        The given name is the local SOF filename, which is what a person
        debugging will search for; the archive name (ARCFILE/ORIGFILE) can
        differ from it.

        **Key Arguments:**

        - ``frame`` -- the flat frame to name
        - ``frameIndex`` -- the 1-based position of the frame in the input set
        - ``frameNames`` -- the SOF filenames of the input flats, in the same order, or *None*. Default *None*

        **Return:**

        - ``name`` -- the resolved frame name, or *None* if no name is available

        A candidate is treated as absent, and the fallback continues, when it
        is *None* or a string that is empty or contains only whitespace. A
        header lookup that raises (for example an unusual header type without
        a working ``.get``) is also treated as absent, so this naming helper
        never masks the caller's own error with an unrelated exception.
        """

        def _usable(candidate):
            if candidate is None:
                return None
            if isinstance(candidate, str) and not candidate.strip():
                return None
            return candidate

        if frameNames is not None:
            givenName = _usable(frameNames[frameIndex - 1])
            if givenName is not None:
                return givenName

        arcfile = _usable(self._header_value(frame, "ARCFILE"))
        if arcfile is not None:
            return arcfile

        origfile = _usable(self._header_value(frame, "ORIGFILE"))
        if origfile is not None:
            return origfile

        return None

    @staticmethod
    def _header_value(frame, keyword):
        """*safely look up a FITS header keyword, tolerating an unusable header*

        **Key Arguments:**

        - ``frame`` -- the frame whose header to query
        - ``keyword`` -- the header keyword to look up

        **Return:**

        - ``value`` -- the header value, or *None* if the keyword is absent or the header lookup itself fails
        """
        try:
            return frame.header.get(keyword)
        except Exception:
            # THIS LOOKUP IS PURE BEST-EFFORT: NAMING AN ERROR MESSAGE MUST NEVER ITSELF RAISE
            # AND MASK THE CALLER'S OWN, MORE IMPORTANT, ERROR
            return None

    def _no_usable_centre_pixels_message(self, frameIndex, frameCount, passName, frameName=None):
        """*build the error message for a flat frame that has no usable order-centre pixel left*

        **Key Arguments:**

        - ``frameIndex`` -- the 1-based position of the frame in the input set
        - ``frameCount`` -- the number of frames in the input set
        - ``passName`` -- the normalisation pass the frame failed in ("first pass" or "second pass")
        - ``frameName`` -- the resolved name of the failing frame, or *None* to identify it by position only.
          Default *None*

        **Return:**

        - ``message`` -- the error message
        """
        if frameName:
            identity = f"{frameName} (frame {frameIndex} of {frameCount}, {passName})"
        else:
            identity = f"{frameIndex} of {frameCount} ({passName})"

        return (
            f"soxs_mflat normalise_flats: no usable order-centre pixels in flat frame {identity}. Every "
            "order-centre pixel of this frame is either excluded by the order-centre mask or holds an invalid "
            "(NaN) value, so its normalisation level cannot be measured. Check that the order table is not "
            "empty, that it matches the arm and binning of these flat frames, that the order traces are not "
            "fully covered by the bad-pixel mask, and that the frame's own data is not all invalid."
        )

    def _normalise_flats_first_pass(self, inputFlats, mask, frameNames=None):
        """*normalise each flat frame to the sigma-clipped mean of its unmasked pixels, and record the ORDEXP QCs*

        Sets ``self.qc``.

        **Key Arguments:**

        - ``inputFlats`` -- the input flat field frames
        - ``mask`` -- boolean mask, True where a pixel is excluded
        - ``frameNames`` -- the SOF filenames of ``inputFlats``, in the same order, used to name a failing frame
          in the error message. Default *None*

        **Return:**

        - ``normalisedFrames`` -- the normalised flat-field frames (CCDData array)
        """
        import numpy as np
        from astropy.stats import sigma_clipped_stats

        normalisedFrames = []
        self.log.print("\n# NORMALISING FLAT FRAMES TO THEIR MEAN EXPOSURE LEVEL - FIRST PASS")
        ORDEXP10list = []
        ORDEXP50list = []
        ORDEXP90list = []

        frameCount = len(inputFlats)

        for frameIndex, frame in enumerate(inputFlats, start=1):
            nrows = frame.data.shape[0]
            chunk_size = 256  # TUNE TO BALANCE MEMORY VS OVERHEAD
            sample_chunks = []
            rng = np.random.default_rng(seed=42)

            for row_start in range(0, nrows, chunk_size):
                row_end = min(row_start + chunk_size, nrows)
                chunk_data = frame.data[row_start:row_end].copy()
                chunk_mask = mask[row_start:row_end]
                chunk_data[chunk_mask] = np.nan
                valid = chunk_data.ravel()
                valid = valid[~np.isnan(valid)]
                if valid.size:
                    # # SUBSAMPLE TO CAP MEMORY: KEEP AT MOST 1000 VALUES PER CHUNK
                    if valid.size > 10000:
                        valid = rng.choice(valid, size=10000, replace=False)
                    sample_chunks.append(valid)
                del chunk_data, chunk_mask, valid

            if not sample_chunks:
                frameName = self._flat_frame_name(frame, frameIndex, frameNames)
                raise ValueError(self._no_usable_centre_pixels_message(frameIndex, frameCount, "first pass", frameName))

            all_valid = np.concatenate(sample_chunks)
            del sample_chunks

            ORDEXP10list.append(np.percentile(all_valid, 10))
            ORDEXP50list.append(np.percentile(all_valid, 50))
            ORDEXP90list.append(np.percentile(all_valid, 90))

            mean, median, std = sigma_clipped_stats(
                all_valid,
                sigma=25.0,
                stdfunc="mad_std",
                cenfunc="median",
                maxiters=3,
            )
            norm_level = mean
            del all_valid

            # DIVIDE IN-PLACE TO AVOID ALLOCATING A FULL CCDDATA COPY
            nframe = frame.copy()
            nframe.data /= norm_level
            if nframe.uncertainty is not None:
                nframe.uncertainty.array /= norm_level
            normalisedFrames.append(nframe)
        ORDEXP10 = np.median(ORDEXP10list)
        ORDEXP50 = np.median(ORDEXP50list)
        ORDEXP90 = np.median(ORDEXP90list)

        # if ORDEXP50 < 100:
        #     raise ValueError("FLUX IN THE INPUT FLAT FRAMES IS TOO LOW TO PROCEED. PLEASE CHECK THE RAW FRAMES")

        utcnow = utcnow_string()

        self.qc = append_qc(
            self.qc,
            recipeName=self.recipeName,
            qcName="ORDEXP10",
            qcValue=round(float(ORDEXP10), 3),
            qcComment="[e-] in-order flux P10, median of frames",
            obsDateUtc=self.dateObs,
            reductionDateUtc=utcnow,
            qcUnit="electrons",
            toHeader=True,
        )
        self.qc = append_qc(
            self.qc,
            recipeName=self.recipeName,
            qcName="ORDEXP50",
            qcValue=round(float(ORDEXP50), 3),
            qcComment="[e-] in-order flux P50, median of frames",
            obsDateUtc=self.dateObs,
            reductionDateUtc=utcnow,
            qcUnit="electrons",
            toHeader=True,
        )
        self.qc = append_qc(
            self.qc,
            recipeName=self.recipeName,
            qcName="ORDEXP90",
            qcValue=round(float(ORDEXP90), 3),
            qcComment="[e-] in-order flux P90, median of frames",
            obsDateUtc=self.dateObs,
            reductionDateUtc=utcnow,
            qcUnit="electrons",
            toHeader=True,
        )

        return normalisedFrames

    @staticmethod
    def _ratio_to_usable_flat(frameData, flatData):
        """*divide frame data by the master flat, leaving NaN where the flat is unusable*

        **Key Arguments:**

        - ``frameData`` -- the frame data, or a chunk of it
        - ``flatData`` -- the master-flat data, with the same shape as ``frameData``

        **Return:**

        - ``ratio`` -- ``frameData / flatData``, NaN where the flat is unusable: below float32 epsilon (zero and
          negative included) or not finite (DY-2279, DY-2440)
        """
        import numpy as np

        usable = ~unusable_flat_pixel_mask(flatData)
        ratio = np.full(frameData.shape, np.nan, dtype=np.result_type(frameData.dtype, flatData.dtype, np.float32))
        np.divide(frameData, flatData, out=ratio, where=usable)
        return ratio

    def _normalise_flats_second_pass(self, inputFlats, mask, firstPassMasterFlat, frameNames=None):
        """*normalise each flat frame, divided by the first-pass master flat, to its sigma-clipped unmasked mean*

        **Key Arguments:**

        - ``inputFlats`` -- the input flat field frames
        - ``mask`` -- boolean mask, True where a pixel is excluded
        - ``firstPassMasterFlat`` -- the first pass of the master flat
        - ``frameNames`` -- the SOF filenames of ``inputFlats``, in the same order, used to name a failing frame
          in the error message. Default *None*

        **Return:**

        - ``normalisedFrames`` -- the normalised flat-field frames (CCDData array)
        """
        import numpy as np
        from astropy.stats import sigma_clipped_stats

        self.log.print("\n# NORMALISING FLAT FRAMES TO THEIR MEAN EXPOSURE LEVEL - SECOND PASS")

        # PROCESS FRAMES ONE-BY-ONE TO REDUCE PEAK MEMORY USAGE
        normalisedFrames = []
        chunk_size = 256  # ROWS PER CHUNK - TUNE TO BALANCE MEMORY VS OVERHEAD

        frameCount = len(inputFlats)

        for frameIndex, frame in enumerate(inputFlats, start=1):
            nrows = frame.data.shape[0]
            # COMPUTE MEDIAN OF (FRAME / FIRSTPASSMASTERFLAT) IN CHUNKS
            # TO AVOID ALLOCATING A FULL-SIZE INTERMEDIATE ARRAY
            rng = np.random.default_rng(seed=56)
            chunk_vals = []
            for row_start in range(0, nrows, chunk_size):
                row_end = min(row_start + chunk_size, nrows)
                chunk_data = self._ratio_to_usable_flat(
                    frame.data[row_start:row_end], firstPassMasterFlat.data[row_start:row_end]
                )
                chunk_nan_mask = np.isnan(chunk_data)
                chunk_combined_mask = mask[row_start:row_end] | chunk_nan_mask
                valid = chunk_data[~chunk_combined_mask]
                if valid.size:
                    if valid.size > 10000:
                        valid = rng.choice(valid, size=10000, replace=False)
                    chunk_vals.append(valid)
                del chunk_data, chunk_nan_mask, chunk_combined_mask, valid

            if not chunk_vals:
                frameName = self._flat_frame_name(frame, frameIndex, frameNames)
                raise ValueError(
                    self._no_usable_centre_pixels_message(frameIndex, frameCount, "second pass", frameName)
                )

            all_valid = np.concatenate(chunk_vals)
            mean, median, std = sigma_clipped_stats(
                all_valid,
                sigma=25.0,
                stdfunc="mad_std",
                cenfunc="median",
                maxiters=3,
            )
            norm_level = mean
            del all_valid, chunk_vals

            # DIVIDE IN-PLACE TO AVOID ALLOCATING A FULL CCDDATA COPY
            nframe = frame.copy()
            nframe.data /= norm_level
            if nframe.uncertainty is not None:
                nframe.uncertainty.array /= norm_level
            normalisedFrames.append(nframe)
            del norm_level

        return normalisedFrames

    # NOT SPLIT IN DY-119: ITS MEDIAN-FLUX LOCALS ARE BOUND ONLY WHEN returnMedianOrderFlux IS TRUE
    def mask_low_sens_pixels(  # noqa: PLR0915
        self, frame, orderTablePath, returnMedianOrderFlux=False, writeQC=True, inheritedQual=None
    ):
        """*add low-sensitivity pixels to bad-pixel mask*

        Sets ``self.masterQual``, the int32 ``QUAL`` reason bits of the masked frame (DY-1322).

        **Key Arguments:**

        - ``frame`` -- the frame to work on
        - ``orderTablePath`` -- path to the order table
        - ``returnMedianOrderFlux`` -- return a table of the median order fluxes. Default *False*.
        - ``writeQC`` -- add the QCs to the QC table?
        - ``inheritedQual`` -- the reason bits of the pixels the frame already masks (a stitched flat carries its
          lamps' bits). Default *None*: the bits come from the bad-pixel map and the upstream masters

        **Return:**

        - ``frame`` -- with BPM updated with low-sensitivity pixels
        - ``medianOrderFluxDF`` -- data-frame of the median order fluxes (if ``returnMedianOrderFlux`` is True)
        """
        self.log.debug("starting the ``mask_low_sens_pixels`` method")

        import numpy as np
        import numpy.ma as ma
        import pandas as pd
        from astropy.stats import sigma_clip

        self.log.print("\n# CLIPPING LOW-SENSITIVITY PIXELS AND SETTING INTER-ORDER AREA TO UNITY")

        # UNPACK THE ORDER TABLE
        orderTableMeta, orderTablePixels, orderMetaTable = unpack_order_table(
            log=self.log,
            orderTablePath=orderTablePath,
            binx=self.binx,
            biny=self.biny,
            prebinned=True,
        )

        # BAD PIXEL COUNT AT START
        originalBPM = np.copy(frame.mask)

        interOrderMask = np.ones_like(frame.data)
        orderSegments = []
        orders = orderTablePixels["order"].values
        axisAcoords_up = orderTablePixels[f"{self.axisA}coord_edgeup"].values.round().astype(int)
        axisAcoords_low = orderTablePixels[f"{self.axisA}coord_edgelow"].values.round().astype(int)
        axisBcoords = orderTablePixels[f"{self.axisB}coord"].values
        uniqueOrders = orderTablePixels["order"].unique()

        # CALCULATE AND RETURN MEDIAN FLUXES FOR ORDERS
        if returnMedianOrderFlux:
            orderFluxes = {}
            bAxisMiddles = {}
            for o in orders:
                orderFluxes[o] = []
            for o in uniqueOrders:
                filteredDf = orderTablePixels.loc[(orderTablePixels["order"] == o)]
                bAxisMiddles[o] = int(filteredDf[f"{self.axisB}coord"].mean())
            medianFlux = []

        # UPDATE THE MASK TO ALLOW INTER-ORDER PIXELS
        for u, l, b, o in zip(axisAcoords_up, axisAcoords_low, axisBcoords, orders):
            if l < 0:
                l = 0
            if u < 0:
                u = 0
            orderSegments.append((b, l, u))
            if self.axisA == "x":
                interOrderMask[b, l:u] = 0
                if returnMedianOrderFlux and b > bAxisMiddles[o] - 3 and b < bAxisMiddles[o] + 3:
                    orderFluxes[o] = np.append(
                        orderFluxes[o],
                        self._valid_order_flux_samples(frame, b, l, u),
                    )
            else:
                interOrderMask[l:u, b] = 0
                if returnMedianOrderFlux and b > bAxisMiddles[o] - 3 and b < bAxisMiddles[o] + 3:
                    orderFluxes[o] = np.append(
                        orderFluxes[o],
                        self._valid_order_flux_samples(frame, b, l, u),
                    )

        # GET UNIQUE VALUES IN COLUMN
        if returnMedianOrderFlux:
            for o in uniqueOrders:
                if not len(orderFluxes[o]):
                    raise ValueError(f"Cannot calculate median flux for order {o}: no valid sampled pixels")
                medianFlux.append(np.median(orderFluxes[o]))

        # CONVERT TO BOOLEAN MASK AND MERGE WITH BPM
        interOrderMask = ma.make_mask(interOrderMask)
        frame.mask = (interOrderMask == 1) | bad_pixels(frame.mask)

        # PLOT MASKED FRAMES TO CHECK
        quicklook_image(
            log=self.log,
            CCDObject=frame,
            show=False,
            ext=None,
            surfacePlot=True,
            title="Masking inter-order pixels",
        )

        beforeMask = np.copy(frame.mask)

        # SIGMA-CLIP THE LOW-SENSITIVITY PIXELS
        frameClipped = sigma_clip(
            frame,
            sigma_lower=self.recipeSettings["low-sensitivity-clipping-sigma"],
            sigma_upper=2000,
            maxiters=5,
            cenfunc="median",
            stdfunc="mad_std",
        )

        lowSensitivityPixelMask = (frameClipped.mask == 1) & ~bad_pixels(beforeMask)
        lowSensPixelCount = lowSensitivityPixelMask.sum()

        # LOW-FLAT ORDER-EDGE PIXELS ARE MASKED BUT NOT COUNTED AS LOW-SENSITIVITY PIXELS
        orderEdgePixelMask = self._order_edge_pixel_mask(frame, orderSegments, originalBPM)
        orderEdgeOnlyMask = orderEdgePixelMask & ~lowSensitivityPixelMask & ~bad_pixels(originalBPM)
        orderEdgePixelCount = orderEdgeOnlyMask.sum()
        self.orderEdgeOnlyMask = orderEdgeOnlyMask

        if writeQC:
            utcnow = utcnow_string()
            self.qc = append_qc(
                self.qc,
                recipeName=self.recipeName,
                qcName="N LOW SENS",
                qcValue=int(lowSensPixelCount),
                qcComment="Number of low-sensitivity pixels found in master flat",
                obsDateUtc=self.dateObs,
                reductionDateUtc=utcnow,
                qcUnit="pixels",
            )
            self.qc = append_qc(
                self.qc,
                recipeName=self.recipeName,
                qcName="N ORDER EDGE",
                qcValue=int(orderEdgePixelCount),
                qcComment="Number of partly illuminated order-edge pixels masked in master flat",
                obsDateUtc=self.dateObs,
                reductionDateUtc=utcnow,
                qcUnit="pixels",
            )
            self.log.print(f"        {lowSensPixelCount} low-sensitivity pixels added to bad-pixel mask")
            self.log.print(f"        {orderEdgePixelCount} order-edge pixels added to bad-pixel mask")

        frame.mask = (lowSensitivityPixelMask == 1) | bad_pixels(originalBPM) | orderEdgePixelMask
        stackQual = (
            inheritedQual
            if inheritedQual is not None
            else flat_stack_qual(originalBPM, self.detectorBadPixels, self.upstreamQual)
        )
        self.masterQual = flat_master_qual(
            frame.mask, frame.data, originalBPM, stackQual, lowSensitivityPixelMask, orderEdgePixelMask
        )

        # SET INTRA-ORDER TO 1 OR ZERO
        if False:
            frame.data[interOrderMask] = 0
        elif False:
            frame.data[interOrderMask] = 1

        # PLOT MASKED FRAMES TO CHECK
        quicklook_image(
            log=self.log,
            CCDObject=frame,
            show=False,
            ext=None,
            surfacePlot=True,
            title="Low Sensitivity pixels masked and inter-order pixel set to 1",
        )

        self.log.debug("completed the ``mask_low_sens_pixels`` method")

        if returnMedianOrderFlux:
            medianOrderFluxDF = {"order": uniqueOrders, "medianFlux": medianFlux}
            medianOrderFluxDF = pd.DataFrame(medianOrderFluxDF)
            return frame, medianOrderFluxDF

        return frame

    def _order_edge_pixel_mask(self, frame, orderSegments, badPixelMask):
        """*mask in-order pixels that are low relative to their order-row segment*

        This is a relative-low-flat rule aimed at partly illuminated order-edge pixels. It also catches any
        in-order pixel whose flat value is below ``order-edge-min-flat-fraction`` times the median of its
        order-row segment. The median uses only finite pixels that are not already in the bad-pixel mask. A
        fraction of zero (or less) turns the rule off and a blank setting uses the default.

        **Key Arguments:**

        - ``frame`` -- the master flat frame (not modified)
        - ``orderSegments`` -- ``(b, lower, upper)`` tuples: the span ``lower:upper`` along ``axisA`` at
          coordinate ``b`` along ``axisB``
        - ``badPixelMask`` -- pixels that are already masked

        **Return:**

        - ``edgeMask`` -- boolean array, True for the pixels to mask
        """
        import numpy as np

        minFraction = self.recipeSettings.get("order-edge-min-flat-fraction")
        if minFraction is None:
            minFraction = ORDER_EDGE_MIN_FLAT_FRACTION
        edgeMask = np.zeros(frame.data.shape, dtype=bool)
        if minFraction <= 0:
            return edgeMask

        badPixelMask = np.asarray(badPixelMask, dtype=bool)

        for b, lowerBound, upperBound in orderSegments:
            span = slice(lowerBound, upperBound)
            segment = (b, span) if self.axisA == "x" else (span, b)
            flat = frame.data[segment]
            isUsable = np.isfinite(flat) & ~badPixelMask[segment]
            if isUsable.sum() < ORDER_EDGE_MIN_SEGMENT_PIXELS:
                continue
            segmentMedian = np.median(flat[isUsable])
            if not segmentMedian > 0:
                continue
            edgeMask[segment] |= isUsable & (flat < minFraction * segmentMedian)

        return edgeMask

    def _valid_order_flux_samples(self, frame, b, lowerBound, upperBound):
        """Return the unmasked flux samples for one order-table row."""
        import numpy as np

        if self.axisA == "x":
            samples = frame.data[b, lowerBound:upperBound]
            sampleMask = None if frame.mask is None else frame.mask[b, lowerBound:upperBound]
        else:
            samples = frame.data[lowerBound:upperBound, b]
            sampleMask = None if frame.mask is None else frame.mask[lowerBound:upperBound, b]

        if sampleMask is None:
            return samples
        return samples[~np.asarray(sampleMask, dtype=bool)]

    def stitch_uv_mflats(self, medianOrderFluxDF, orderTablePath):
        """*return a master UV-VIS flat frame after slicing and stitch the UV-VIS D-Lamp and QTH-Lamp flat frames*

        **Key Arguments:**

        - ``medianOrderFluxDF`` -- data frame containing median order fluxes for D and QTH frames
        - ``orderTablePath`` -- the original order table paths from order-centre tracing

        **Return:**

        - ``stitchedFlat`` -- the stitch D and QTH-Lamp master flat frame

        **Usage:**

        ```python
        mflat = self.stitch_uv_mflats(medianOrderFluxDF, orderTablePath=orderTablePath)
        ```
        """
        self.log.debug("starting the ``stitch_uv_mflats`` method")

        import numpy as np

        from soxspipe.commonutils.fits_headers import set_header_card

        kw = self.kw

        dLamp = self._stitch_lamp(D_LAMP_TAG)
        qLamp = self._stitch_lamp(QTH_LAMP_TAG)

        medianOrderFluxDF["_QLAMP_PREVIOUS"] = np.insert(medianOrderFluxDF["_QLAMP"].values[:-1], 0, 999)
        medianOrderFluxDF["scale"] = medianOrderFluxDF["_DLAMP"] / medianOrderFluxDF["_QLAMP_PREVIOUS"]
        medianOrderFluxDF["closest"] = abs(1 - medianOrderFluxDF["scale"])
        medianOrderFluxDF = medianOrderFluxDF.loc[(medianOrderFluxDF["closest"] == medianOrderFluxDF["closest"].min())]

        DQscale = medianOrderFluxDF["scale"].values[0]
        orderFlip = medianOrderFluxDF["order"].values[0]

        # SCALE D FRAME TO QTH FRAME
        if self.recipeSettings["scale-d2-to-qth"]:
            dmflatScaled = dLamp.masterFlat.divide(DQscale)
            from soxspipe.commonutils.toolkit import quicklook_image

            quicklook_image(
                log=self.log,
                CCDObject=dmflatScaled,
                show=False,
                ext=False,
                stdWindow=9,
                surfacePlot=True,
                title="D Flat scaled to Q-Flat",
            )
        else:
            dmflatScaled = dLamp.masterFlat

        # UNPACK THE ORDER TABLE
        orderTableMeta, orderTablePixels, orderMetaTable = unpack_order_table(
            log=self.log,
            orderTablePath=dLamp.orderTablePath,
            extend=3000,
            binx=self.binx,
            biny=self.biny,
        )

        # FIND THE LINE USED TO SLICE AND STITCH THE 2 FRAMES TOGETHER
        filteredDf = orderTablePixels.loc[(orderTablePixels["order"] == orderFlip)]
        axisAStitchCoords = filteredDf[f"{self.axisA}coord_edgeup"].values.astype(int) + 4
        axisBStitchCoords = filteredDf[f"{self.axisB}coord"].values
        stitchedFlat = qLamp.masterFlat.copy()

        # STITCH FLAT FRAMES AND COMBINED NORMALISED FRAMES (NEEDED FOR BEST ORDER EDGE DETECTION) TOGETHER
        if self.axisA == "x":
            for x, y in zip(axisAStitchCoords, axisBStitchCoords, strict=False):
                if y < stitchedFlat.data.shape[0] and x < stitchedFlat.data.shape[1]:
                    stitchedFlat.data[y, :x] = dmflatScaled.data[y, :x]
                    stitchedFlat.mask[y, :x] = dmflatScaled.mask[y, :x]
                    stitchedFlat.uncertainty.array[y, :x] = dmflatScaled.uncertainty.array[y, :x]
        else:
            for y, x in zip(axisAStitchCoords, axisBStitchCoords, strict=False):
                stitchedFlat.data[y, x:] = dmflatScaled.data[y, x:]
                stitchedFlat.mask[y, x:] = dmflatScaled.mask[y, x:]
                stitchedFlat.uncertainty.array[y, x:] = dmflatScaled.uncertainty.array[y, x:]

        stitchedEdgeMask = self._stitch_order_edge_masks(
            dLamp, qLamp, axisAStitchCoords, axisBStitchCoords, stitchedFlat.mask.shape
        )
        stitchedQual = self._stitch_d_lamp_side(
            self._lamp_qual(dLamp), self._lamp_qual(qLamp), axisAStitchCoords, axisBStitchCoords
        )

        set_header_card(
            stitchedFlat.header,
            kw("DPR_TYPE"),
            stitchedFlat.header[kw("DPR_TYPE")].replace(",D", ",").replace(",Q", ","),
        )

        from soxspipe.commonutils.toolkit import quicklook_image

        quicklook_image(
            log=self.log,
            CCDObject=stitchedFlat,
            show=False,
            ext=False,
            stdWindow=9,
            title=False,
            surfacePlot=True,
        )

        # DETECT THE ORDER EDGES AND UPDATE THE ORDER LOCATIONS TABLE
        edges = detect_order_edges(
            log=self.log,
            flatFrame=stitchedFlat,
            orderCentreTable=orderTablePath,
            settings=self.settings,
            recipeSettings=self.recipeSettings,
            qcTable=self.qc,
            productsTable=self.products,
            tag="",
            sofName=self.sofName,
            binx=self.binRatioX,
            biny=self.binRatioY,
            startNightDate=self.startNightDate,
        )
        self.products, self.qc, orderDetectionCounts = edges.get()
        # FILTER DATA FRAME
        # FIRST CREATE THE MASK
        mask = self.products["product_label"] == "ORDER_LOC"
        orderTablePath = self.products.loc[mask]["file_path"].values[0]

        stitchedFlat = self.mask_low_sens_pixels(
            frame=stitchedFlat, orderTablePath=orderTablePath, inheritedQual=stitchedQual
        )

        # THE FINAL MASKING TREATS THE STITCHED LAMP EDGE FLAGS AS BAD PIXELS, SO ADD THEM BACK TO THE EDGE-ONLY MASK.
        # THE LAMP EDGE FLAGS SIT IN beforeMask, SO THEY CAN NEVER BE COUNTED AS LOW-SENSITIVITY IN THE FINAL PASS
        if self.orderEdgeOnlyMask is not None:
            stitchedEdgeMask = stitchedEdgeMask | self.orderEdgeOnlyMask
        self.orderEdgeOnlyMask = stitchedEdgeMask
        self._set_order_edge_qc_count(int(stitchedEdgeMask.sum()))

        from soxspipe.commonutils.toolkit import quicklook_image

        quicklook_image(
            log=self.log,
            CCDObject=stitchedFlat,
            show=False,
            ext=False,
            stdWindow=3,
            title=False,
            surfacePlot=True,
        )

        self.log.debug("completed the ``stitch_uv_mflats`` method")
        return stitchedFlat

    def _stitch_lamp(self, tag):
        """*return the products of one of the two lamps stitched into the UV master flat*

        **Key Arguments:**

        - ``tag`` -- the lamp tag, ``D_LAMP_TAG`` or ``QTH_LAMP_TAG``

        **Return:**

        - ``lamp`` -- the lamp's ``lamp_products``

        Raises ``ValueError`` naming the lamp if it has no master flat and order table.
        """
        lamp = self.lampProducts.get(tag)
        if lamp is None:
            raise ValueError(
                f"The mflat recipe cannot stitch the UV master flat: the {STITCH_LAMP_NAMES[tag]} has no master flat "
                "and order table"
            )
        return lamp

    def _set_order_edge_qc_count(self, count):
        """*overwrite the value of the last ``N ORDER EDGE`` QC row, if there is one*

        **Key Arguments:**

        - ``count`` -- the number of order-edge pixels excluded from the cold-pixel count
        """
        if "qc_name" not in self.qc:
            return
        edgeRows = self.qc.index[self.qc["qc_name"] == "N ORDER EDGE"]
        if len(edgeRows) == 0:
            return
        qc = self.qc.copy()
        # A FLOAT COLUMN WOULD TURN THE COUNT BACK INTO A FLOAT
        qc["qc_value"] = qc["qc_value"].astype(object)
        qc.loc[edgeRows[-1], "qc_value"] = int(count)
        self.qc = qc

    def _stitch_order_edge_masks(self, dLamp, qLamp, axisAStitchCoords, axisBStitchCoords, shape):
        """*stitch the D and QTH lamp edge-only masks along the line used to stitch the master flats*

        **Key Arguments:**

        - ``dLamp`` -- the D lamp's ``lamp_products``
        - ``qLamp`` -- the QTH lamp's ``lamp_products``
        - ``axisAStitchCoords`` -- the stitch position along the dispersion axis for each row
        - ``axisBStitchCoords`` -- the row (or column) each stitch position belongs to
        - ``shape`` -- the shape of the stitched master flat

        **Return:**

        - ``stitchedEdgeMask`` -- boolean array, the Q-lamp edge flags with the D-lamp flags on the D-lamp side of the
          stitch line (before it when ``axisA`` is x, from it onward when ``axisA`` is y), as in the flat stitch
        """
        import numpy as np

        noEdges = np.zeros(shape, dtype=bool)
        dEdgeMask = dLamp.orderEdgeMask if dLamp.orderEdgeMask is not None else noEdges
        qEdgeMask = qLamp.orderEdgeMask if qLamp.orderEdgeMask is not None else noEdges
        return self._stitch_d_lamp_side(dEdgeMask, qEdgeMask, axisAStitchCoords, axisBStitchCoords)

    def _stitch_d_lamp_side(self, dImage, qImage, axisAStitchCoords, axisBStitchCoords):
        """*a copy of the QTH-lamp image with the D-lamp image on the D-lamp side of the stitch line*

        **Key Arguments:**

        - ``dImage`` -- the D-lamp image
        - ``qImage`` -- the QTH-lamp image, of the same shape
        - ``axisAStitchCoords`` -- the stitch position along the dispersion axis for each row
        - ``axisBStitchCoords`` -- the row (or column) each stitch position belongs to

        **Return:**

        - ``stitched`` -- the stitched image: the D-lamp values before the stitch position when ``axisA`` is x, from
          it onward when ``axisA`` is y, as in the flat stitch
        """
        stitched = qImage.copy()
        shape = stitched.shape

        # SAME SLICES AS THE FLAT, MASK AND UNCERTAINTY STITCH IN stitch_uv_mflats
        if self.axisA == "x":
            for x, y in zip(axisAStitchCoords, axisBStitchCoords, strict=False):
                if y < shape[0] and x < shape[1]:
                    stitched[y, :x] = dImage[y, :x]
        else:
            for y, x in zip(axisAStitchCoords, axisBStitchCoords, strict=False):
                stitched[y, x:] = dImage[y, x:]

        return stitched

    @staticmethod
    def _lamp_qual(lamp):
        """*the QUAL reason bits of a lamp's master flat*

        **Key Arguments:**

        - ``lamp`` -- the lamp's ``lamp_products``

        **Return:**

        - ``qual`` -- the lamp's int32 reason bits. A lamp that recorded none gets the hot- or cold-pixel bit on each
          masked pixel (``label_unexplained``), so the stitched bits stay non-zero exactly where the stitched mask is
        """
        import numpy as np

        if lamp.qual is not None:
            return lamp.qual
        flat = lamp.masterFlat
        return label_unexplained(np.zeros(flat.data.shape, dtype=MASTER_QUAL_DTYPE), flat.data, flat.mask)

    def find_uvb_overlap_order_and_scale(self, dcalibratedFlats, qcalibratedFlats):
        """*find uvb order where both lamps produce a similar flux. This is the order at which the 2 lamp flats will be
        scaled and stitched together*

        **Key Arguments:**

        - ``dcalibratedFlats`` -- D2 lamp calibration flats
        - ``qcalibratedFlats`` -- the QTH lamp calibration flats.

        **Return:**

        - ``orderFlip`` -- the order number where the lamp fluxes are similar

        **Usage:**

        ```python
        overlapOrder = self.find_uvb_overlap_order_and_scale(
            dcalibratedFlats=dcalibratedFlats, qcalibratedFlats=qcalibratedFlats
        )
        ```
        """
        self.log.debug("starting the ``find_uvb_overlap_order_and_scale`` method")

        import pandas as pd

        # USE THIS METHOD TO FIND THE MEAN FLUX PER ORDER FOR BOTH LAMPS
        filterDict = {
            self.kw("PRO_CATG"): f"ORDER_TAB_{self.arm}",
            self.kw("OBJECT"): "LAMP,DORDERDEF",
        }
        orderTablePaths = self.inputFrames.filter(**filterDict).files_filtered(include_path=True)
        if len(orderTablePaths) == 1:
            orderTablePath = orderTablePaths[0]
        normalisedFlats, DorderMeanFluxes = self.normalise_flats(dcalibratedFlats, orderTablePath=orderTablePath)
        DorderMeanFluxes.rename(columns={"90_perc": "D2"}, inplace=True)

        filterDict = {
            self.kw("PRO_CATG"): f"ORDER_TAB_{self.arm}",
            self.kw("OBJECT"): "LAMP,QORDERDEF",
        }
        orderTablePaths = self.inputFrames.filter(**filterDict).files_filtered(include_path=True)
        if len(orderTablePaths) == 1:
            orderTablePath = orderTablePaths[0]
        normalisedFlats, QorderMeanFluxes = self.normalise_flats(qcalibratedFlats, orderTablePath=orderTablePath)
        QorderMeanFluxes.rename(columns={"90_perc": "QTH"}, inplace=True)

        # MERGE MEAN ORDER FLUX DATAFRAMES FOR BOTH LAMPS
        bothOrderMeanFluxes = pd.merge(DorderMeanFluxes, QorderMeanFluxes, on=["order"])

        # NOW FIND THE ORDER FOR WHICH THE FLUXES ARE MOST SIMILAR IN BOTH LAMPS
        mask = bothOrderMeanFluxes["QTH"] == bothOrderMeanFluxes["D2"]
        bothOrderMeanFluxes["scale"] = bothOrderMeanFluxes["D2"] / bothOrderMeanFluxes["QTH"]
        bothOrderMeanFluxes["best_frame"] = bothOrderMeanFluxes.idxmax(axis=1)

        from tabulate import tabulate

        print(tabulate(bothOrderMeanFluxes, headers="keys", tablefmt="pretty"))

        mask = bothOrderMeanFluxes["best_frame"] == "QTH"
        orderFlip = bothOrderMeanFluxes.loc[mask]
        # THIS IS THE ORDER THAT WE USE TO RESCALE ONE FLAT TO ANOTHER
        orderFlip = orderFlip["order"].max() + 1

        print(f"THE D2 and QTH FRAMES ARE FOUND TO OVERLAP AT ORDER {orderFlip}")

        self.log.debug("completed the ``find_uvb_overlap_order_and_scale`` method")
        return orderFlip

    # USE THE TAB-TRIGGER BELOW FOR NEW METHOD
    # xt-class-method


def nearest_neighbour(singleValue, listOfValues):
    """*find the value in a list closest to a given value*

    **Key Arguments:**

    - ``singleValue`` -- the value to match
    - ``listOfValues`` -- the values to search

    **Return:**

    - ``matchValue`` -- the closest value in ``listOfValues``
    - ``minIndex`` -- the index of that value in ``listOfValues``

    **Usage:**

    ```python
    matchValue, matchIndex = nearest_neighbour(18.0, [10.0, 20.0])
    ```
    """
    import numpy as np

    arrayOfValues = np.asarray(listOfValues)
    dist = np.square(arrayOfValues - singleValue)
    minDist = np.amin(dist)
    minIndex = np.where(dist == minDist)[0][0]
    matchValue = listOfValues[minIndex]
    return matchValue, minIndex


def print_memory_usage(pprint=False, message=""):
    """*print the resident memory of the current process*

    **Key Arguments:**

    - ``pprint`` -- print the memory usage. Default *False*
    - ``message`` -- a message printed after the memory usage. Default *""*

    **Usage:**

    ```python
    print_memory_usage(pprint=True, message="after normalising the flats")
    ```
    """
    if pprint:
        import humanize
        import psutil

        process = psutil.Process()
        print(humanize.naturalsize(process.memory_info().rss), message)
