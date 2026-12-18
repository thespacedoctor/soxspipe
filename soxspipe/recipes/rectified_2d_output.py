"""
*Rectify the extraction of a science recipe, and write its 2D spectrum once the 1D spectrum is final*

A science recipe makes the 2D spectrum in three steps, because the 1D spectrum changes after the extraction:

1. Right after the extraction, ``_rectify_extraction`` rectifies the extracted frame on the full slit. The rectified
   orders are small (slit rows by columns of each order), so the recipe keeps them while it frees its frames. They
   are not merged yet: the orders are cut at the joins of the final 1D spectrum, which come from the stack of the
   extractions.
2. When the 1D spectrum is stacked, ``_merge_rectified`` merges the orders at exactly the joins the stack used.
3. After flux calibration and the barycentric correction, ``_write_rectified_2d_products`` calibrates the merged
   counts with the factors the 1D calibration used, scales the wavelength axis by the velocity the 1D spectrum took,
   and writes the files beside the merged spectrum. ``_report_unwritten_2d`` then warns about each missing file, and
   deletes the one an earlier run left in its place.

Every recipe hands the rectified orders and then the merged counts from step to step as values. The stare recipe puts
the orders on the ``stack_extraction`` it already passes along. The nod and offset recipes extract inside several calls
that return the 1D spectra only, so a request (``_rectifying_extractions``) collects the rectified orders of the A-B or
ON-OFF extraction, and the recipe merges them where it knows the joins and passes the merged counts to step 3. A nod
with an object trace in the B position only keeps the B-A extraction, so its 1D and 2D spectra hold the same frames
(DY-2778). A nod that extracts A-B and B-A one by one keeps their average (``nod_2d_pair``, DY-2786). One frame is
rectified in every case, so one set of slit offsets places both nod positions (DY-2649).

Only the final science spectrum gets a 2D file: a standard star, X-Shooter, a ``--no-stack`` run and the frame of a
stare ``_F<n>`` product have none.

Author
: David Young

Date Created
: December 1, 2026
"""

from __future__ import annotations

from contextlib import contextmanager
from dataclasses import dataclass, replace
from typing import TYPE_CHECKING, Any, Protocol

from soxspipe.commonutils.spectrum_names import rectified_2d_file_name, rectified_2d_label, rectified_2d_pro_catg
from soxspipe.commonutils.unwritten_products import delete_earlier_products

if TYPE_CHECKING:
    import logging
    from collections.abc import Callable, Iterator, Mapping, Sequence

    import numpy as np
    import pandas as pd
    from astropy.nddata import CCDData

    from soxspipe.commonutils.barycentric_correction import barycentric_correction
    from soxspipe.commonutils.image_transformer import image_transformer
    from soxspipe.commonutils.nir_sky_refit import order_sky_correction
    from soxspipe.commonutils.order_blaze_curves import order_curve
    from soxspipe.commonutils.rectified_frame import RectifiedCalibration, RectifiedExtraction, RectifiedMergedSet
    from soxspipe.commonutils.rectified_spectrum import RectifiedOrder
    from soxspipe.commonutils.slit_illumination_offsets import resolved_offset
    from soxspipe.commonutils.stack_counts import StackCounts
    from soxspipe.commonutils.telluric_correction import telluric_correction

    from .nod_2d_pair import HeldPosition, NodPairAlignment


class extractor_geometry(Protocol):
    """What the 2D spectrum reads from the ``horne_extraction`` that extracted the frame."""

    # THE OBJECT TRACE. AFTER THE EXTRACTION IT ALSO HOLDS THE ``wavelength`` AND ``slit_position`` OF EACH SAMPLE,
    # WHICH THE TRACE-CENTRED TRANSFORMER OF THE EXTRACTION READ FROM THE 2D MAP
    orderPixelTable: pd.DataFrame | None
    twoDMapPath: str
    dispersionMap: str
    skyShiftsNm: Mapping[int | str, float] | None
    skyCorrections: Mapping[int, order_sky_correction] | None
    telluricCorrection: telluric_correction | None
    clipRejectMask: np.ndarray | None


class rectifying_host(Protocol):
    """What the 2D mixin reads from its recipe: a ``base_recipe`` with the ``extraction_stacking`` mixin."""

    log: logging.Logger
    settings: dict[str, Any]
    arm: str
    kw: Callable[[str], str]
    detectorParams: dict[str, Any]
    productDir: str
    filenameTemplate: str
    barycentricCorrection: barycentric_correction | None
    orderLevelFactors: Mapping[int, float] | None
    orderCurves: Mapping[int, order_curve] | None
    rectified2dPath: str | None
    rectified2dKinds: tuple[bool, ...]
    written2dKinds: tuple[bool, ...]
    unwrittenProducts: tuple[str, ...]
    slitIlluminationResolved: Mapping[int, resolved_offset] | None
    slitOffsetsFromTraceOnly: bool
    qc: pd.DataFrame
    recipeName: str
    workspaceRootPath: str
    currentSession: str | None
    dateObs: str

    def _is_science_spectrum(self) -> bool: ...

    def _stacking_override_requested(self) -> bool: ...

    def _rectified_2d_wanted(self) -> bool: ...

    def add_product(self, **product: Any) -> None: ...


def _rectify_frames(
    transformer: image_transformer,
    frame: CCDData,
    unsubtractedFrame: CCDData | None,
    stackCounts: StackCounts | None,
    clipRejects: np.ndarray | None,
) -> tuple[dict[int, RectifiedOrder], dict[int, RectifiedOrder] | None]:
    """*rectify the sky-subtracted frame and the frame before sky subtraction, each once*

    **Key Arguments:**

    - ``transformer`` -- the full-slit transformer of the extraction
    - ``frame`` -- the sky-subtracted frame
    - ``unsubtractedFrame`` -- the frame before sky subtraction, or *None* for a recipe that writes no such file. When
      it is ``frame`` itself it is not rectified a second time
    - ``stackCounts`` -- the counts of the stack, or *None* for a frame that is not a stack
    - ``clipRejects`` -- the detector pixels the residual clip of the extraction rejected, or *None*. Both frames take
      them, because the extraction left the same pixels out of both

    **Return:**

    - ``skySubtracted`` -- the rectified orders of ``frame``
    - ``noSkySub`` -- the rectified orders of ``unsubtractedFrame``, or *None*
    """
    from soxspipe.commonutils.rectified_frame import rectify_orders

    skySubtracted = rectify_orders(transformer, frame, stackCounts, clipRejects)
    if unsubtractedFrame is None:
        return skySubtracted, None
    if unsubtractedFrame is frame:
        return skySubtracted, skySubtracted
    return skySubtracted, rectify_orders(transformer, unsubtractedFrame, stackCounts, clipRejects)


@dataclass(frozen=True)
class RectifyRequest:
    """*a request for the 2D spectrum of one flat-fielded extraction made while it is open*

    The extraction is the A-B (or ON-OFF) one, or the B-A one when only the B position of a nod has an object trace.
    With a ``pairAlignment``, it is the average of both positions when both have a trace (DY-2786).

    **Key Arguments:**

    - ``stackCounts`` -- the frames the clips of the extracted frame removed and the frames that contributed at each
      pixel, or *None* when the frame is not a stack
    - ``extraction`` -- the rectified orders of the extraction, set when it has been made. Default *None*
    - ``pairAlignment`` -- the ``NodPairAlignment`` of a nod whose two positions are extracted one by one. Default
      *None*, for a request that takes the first extraction made
    - ``heldPositions`` -- the positions with a trace that wait for ``_rectify_held_positions``. Default ``()``
    """

    stackCounts: StackCounts | None
    extraction: RectifiedExtraction | None = None
    pairAlignment: NodPairAlignment | None = None
    heldPositions: tuple[HeldPosition, ...] = ()


class rectified_2d_output:
    """
    Mixin that gives a recipe the 2D spectrum of its final science spectrum.

    The recipe is a ``base_recipe`` with the ``extraction_stacking`` mixin, which supply what ``rectifying_host``
    lists.
    """

    # THE ``flux_calibration`` THAT CALIBRATED THE 1D SPECTRUM, OR None WHEN IT DID NOT RUN. THE 2D SPECTRUM IS
    # CALIBRATED WITH THE SAME FACTORS
    rectifiedCalibrator = None
    # THE OPEN REQUEST FOR THE NEXT FLAT-FIELDED EXTRACTION, OR None
    _rectify_request = None
    # {ORDER: LEVEL FACTOR} OF THE RESPONSE PRODUCT, WHICH A SCIENCE EXTRACTION APPLIES BEFORE THE 1D ORDER MERGE AND
    # THE SKY-SUBTRACTED 2D MERGE, OR None WHEN THERE IS NONE (DY-2485)
    orderLevelFactors = None
    # {ORDER: order_curve} OF THE RESPONSE PRODUCT, APPLIED WITH THE LEVEL FACTORS, OR None WHEN THERE IS NONE (DY-2717)
    orderCurves = None
    # THE PATH OF THE SKY-SUBTRACTED 2D FILE THE LAST WRITE RECORDED, OR None WHEN IT WROTE NONE. THE QC PLOT DRAWS IT.
    # THE PATH IS RECORDED, NEVER FOUND ON DISK, SO A FILE OF AN EARLIER RUN IS NOT PICKED UP
    rectified2dPath = None
    # THE 2D FILES THE RECIPE MUST WRITE, WHICH ARE THE ONES A JOIN NEEDS: True FOR THE SKY-SUBTRACTED ONE, False FOR
    # THE ONE BEFORE SKY SUBTRACTION
    rectified2dKinds: tuple[bool, ...] = (True,)
    # THE KINDS THE LAST WRITE RECORDED
    written2dKinds: tuple[bool, ...] = ()
    # {ORDER: resolved_offset} OF THE SLIT-ILLUMINATION MEASUREMENT OF THE FRAME BEING EXTRACTED, OR None WHEN THE
    # RECIPE MEASURED NONE. ONLY THE STARE RECIPE MEASURES IT (DY-2646)
    slitIlluminationResolved = None
    # True FOR A RECIPE THAT NEVER MEASURES THE SLIT ILLUMINATION (NOD AND OFFSET), WHOSE 2D BUILD TAKES THE SLIT OFFSET
    # OF EVERY ORDER FROM THE OBJECT TRACE (DY-2649). A STARE WITH THE MEASUREMENT SWITCHED OFF SHIFTS NO ORDER
    slitOffsetsFromTraceOnly = False

    def _rectified_slit_offsets(self: rectifying_host, traceTable: pd.DataFrame) -> dict[int, float] | None:
        """*the slit offset of each order, by which the 2D build shifts that order along the slit*

        Each order takes its slit-illumination offset (DY-2647). An order whose offset could be neither measured nor
        borrowed (source ``none``) takes an offset measured from the object trace, relative to its neighbours, when
        the trace places it (source ``trace``, DY-2711). An order with neither is not shifted, and a recipe log
        message says so (DY-2657). The nod and offset recipes measure no slit illumination, so every order takes its
        offset from the trace, and one warning names the orders it could not place (DY-2649).

        Each SOXS order gets an ``ORD<n> 2D SLIT SRC`` QC naming the source the 2D build used. Only a SOXS frame is
        shifted: X-Shooter behaviour is unchanged (DY-123).

        **Key Arguments:**

        - ``traceTable`` -- the object trace of the extraction, with the columns ``order``, ``wavelength`` and
          ``slit_position``. A table without them (the boxcar fallback) gives no trace offset

        **Return:**

        - ``offsets`` -- ``{order: offset}`` in arcsec, or *None* when the frame is not SOXS, or when a stare frame has
          no measurement
        """
        from soxspipe.commonutils.instrument_identifier import SOXS_INSTRUMENT
        from soxspipe.commonutils.log_levels import RECIPE_LOG_LEVEL
        from soxspipe.commonutils.slit_illumination_offsets import (
            NO_OFFSET,
            SOURCE_NONE,
            SOURCE_TRACE,
            applied_offsets,
        )
        from soxspipe.commonutils.trace_slit_offsets import trace_fallback_offsets

        resolved = self.slitIlluminationResolved
        if resolved is None and self.slitOffsetsFromTraceOnly:
            resolved = {int(order): NO_OFFSET for order in traceTable["order"].unique()}
        if resolved is None or self.settings.get("instrument", SOXS_INSTRUMENT) != SOXS_INSTRUMENT:
            return None
        filled = trace_fallback_offsets(self.log, resolved, traceTable)
        for order, entry in sorted(filled.items()):
            if entry.source == SOURCE_TRACE:
                self.log.info(
                    f"order {order}: there is no slit-illumination offset, so the rectified 2D spectrum shifts this "
                    f"order by {entry.offset:+.3f} arcsec, measured from the object trace at its order joins"
                )
            elif entry.source == SOURCE_NONE and not self.slitOffsetsFromTraceOnly:
                self.log.log(
                    RECIPE_LOG_LEVEL,
                    f"order {order}: there is no slit-illumination offset or usable object trace, so the rectified "
                    "2D spectrum places this order with no slit shift and its trace may not line up with the "
                    "neighbouring orders",
                )
        if self.slitOffsetsFromTraceOnly:
            self._warn_untraced_orders(filled)
        self._record_2d_slit_source_qcs(filled)
        return applied_offsets(filled)

    def _warn_untraced_orders(self: rectifying_host, filled: Mapping[int, resolved_offset]) -> None:
        """*warn, once for the frame, about the orders that the object trace could not place on the slit*

        **Key Arguments:**

        - ``filled`` -- ``{order: resolved_offset}``, with the offsets of the object trace applied
        """
        from soxspipe.commonutils.slit_illumination_offsets import SOURCE_NONE

        untraced = sorted(order for order, entry in filled.items() if entry.source == SOURCE_NONE)
        if not untraced:
            return
        self.log.warning(
            f"orders {', '.join(str(order) for order in untraced)}: the object trace is too faint or too scattered to "
            "measure a slit offset, or no neighbouring order with a usable trace overlaps it in wavelength, so the "
            "rectified 2D spectrum places these orders uncorrected, and the object may jump along the slit at their "
            "order joins"
        )

    def _record_2d_slit_source_qcs(self: rectifying_host, filled: Mapping[int, resolved_offset]) -> None:
        """*add an ``ORD<n> 2D SLIT SRC`` QC for each order: the source of the slit offset the 2D build used*

        **Key Arguments:**

        - ``filled`` -- ``{order: resolved_offset}``, with the ``trace`` fallback applied
        """
        from soxspipe.commonutils.toolkit import append_qc, utcnow_string

        utcnow = utcnow_string()
        for order, entry in sorted(filled.items()):
            self.qc = append_qc(
                self.qc,
                recipeName=self.recipeName,
                qcName=f"ORD{order} 2D SLIT SRC",
                qcValue=entry.source,
                qcComment=f"2D slit offset source of order {order}",
                obsDateUtc=self.dateObs,
                reductionDateUtc=utcnow,
                qcUnit=None,
                toHeader=True,
            )

    def _rectified_2d_wanted(self: rectifying_host) -> bool:
        """*whether the recipe makes a 2D spectrum: a SOXS science spectrum, with no ``--no-stack`` request*

        **Return:**

        - ``isWanted`` -- *True* when the recipe rectifies its extraction and writes a 2D spectrum
        """
        return bool(self._is_science_spectrum() and not self._stacking_override_requested())

    def _rectify_extraction(
        self: rectifying_host,
        extractor: extractor_geometry,
        frame: CCDData,
        stackCounts: StackCounts | None = None,
        unsubtractedFrame: CCDData | None = None,
    ) -> RectifiedExtraction | None:
        """*rectify the extracted frame on the full slit, with the sky shifts and slit offsets of the extraction*

        **Key Arguments:**

        - ``extractor`` -- the ``horne_extraction`` that has just extracted ``frame``
        - ``frame`` -- the flat-fielded, sky-subtracted frame that was extracted
        - ``stackCounts`` -- the frames the clip removed and the frames that contributed at each pixel. Default *None*,
          for a frame that is not a stack
        - ``unsubtractedFrame`` -- the same frame before sky subtraction, for the ``_2D_NOSKYSUB`` file. Default *None*
          writes none. When it is ``frame`` itself, which happens when no sky was subtracted, it is rectified once

        **Return:**

        - ``extraction`` -- the rectified orders, or *None* when the recipe makes no 2D spectrum or the extraction
          found no object trace

        **Usage:**

        ```python
        kept = self._rectify_extraction(optimalExtractor, skySubtractedFrame, stackCounts, unsubtractedFrame)
        ```
        """
        from soxspipe.commonutils.log_wavelength_grid import grid_step_kms
        from soxspipe.commonutils.rectified_frame import RectifiedExtraction, build_full_slit_transformer
        from soxspipe.commonutils.response_basis import dispersion_binning

        if not self._rectified_2d_wanted():
            return None
        if extractor.orderPixelTable is None:
            self.log.info("The extraction found no object trace, so there is no rectified 2D spectrum.")
            return None
        stepKms = grid_step_kms(self.detectorParams, dispersion_binning(frame.header, self.arm, self.kw))
        transformer = build_full_slit_transformer(
            self.log,
            self.settings,
            extractor.orderPixelTable,
            extractor.twoDMapPath,
            extractor.dispersionMap,
            frame,
            extractor.skyShiftsNm,
            extractor.skyCorrections,
            slitOffsetsArcsec=self._rectified_slit_offsets(extractor.orderPixelTable),
            telluricCorrection=extractor.telluricCorrection,
        )
        skySubtracted, noSkySub = _rectify_frames(
            transformer, frame, unsubtractedFrame, stackCounts, extractor.clipRejectMask
        )
        return RectifiedExtraction(skySubtracted, noSkySub, stepKms, transformer.slitGridStepArcsec)

    def _merge_rectified(
        self: rectifying_host, extractions: Sequence[RectifiedExtraction], orderJoins: Mapping[str, float] | None
    ) -> RectifiedMergedSet | None:
        """*merge the rectified orders at the joins of the final 1D spectrum*

        Joins that do not chain the rectified orders leave a warning and no 2D spectrum. The sky-subtracted orders
        take the order-level factors of the response, as the 1D spectrum does (DY-2485).

        **Key Arguments:**

        - ``extractions`` -- the rectified orders of each stack that is in the 1D spectrum. Empty when the recipe kept
          none
        - ``orderJoins`` -- the joins the 1D stack used, or *None* when the extraction found no object trace

        **Return:**

        - ``merged`` -- the merged counts, or *None* when there is nothing to merge
        """
        from soxspipe.commonutils.rectified_frame import merge_extractions

        if not extractions:
            return None
        if orderJoins is None:
            self.log.info("The 1D spectrum has no order joins, so there is no rectified 2D spectrum.")
            return None
        try:
            return merge_extractions(
                extractions, orderJoins, orderFactors=self.orderLevelFactors, orderCurves=self.orderCurves
            )
        except ValueError as error:
            self.log.warning(f"No rectified 2D spectrum was made: {error}")
            return None

    @contextmanager
    def _rectifying_extractions(
        self, stackCounts: StackCounts | None, pairAlignment: NodPairAlignment | None = None
    ) -> Iterator[Callable[[], tuple[RectifiedExtraction, ...]]]:
        """*ask for the 2D spectrum of one flat-fielded extraction made inside the block*

        The recipe chooses the extraction: A-B or ON-OFF, or B-A when only the B position of a nod has an object trace.

        **Key Arguments:**

        - ``stackCounts`` -- the frames the clips of the extracted frame removed and the frames that contributed at each
          pixel, or *None* when the frame is not a stack
        - ``pairAlignment`` -- the ``NodPairAlignment`` of a nod whose two positions are extracted one by one, so that
          the request holds both. Default *None*

        **Return:**

        - ``kept`` -- a function that returns the rectified orders of the extraction once the block has ended: one
          extraction, or none when the extraction was not rectified

        **Raises:**

        - ``RuntimeError`` -- if a request is already open, or if ``kept`` is called before the block has ended

        **Usage:**

        ```python
        with self._rectifying_extractions(stackCounts) as kept:
            spectra = self.process_single_ab_nodding_cycle(...)
        rectified = self._merge_rectified(kept(), orderJoins)
        ```
        """
        if self._rectify_request is not None:
            raise RuntimeError("A request for the 2D spectrum is already open: requests do not nest.")
        self._rectify_request = RectifyRequest(stackCounts, pairAlignment=pairAlignment)
        closed: RectifyRequest | None = None

        def kept() -> tuple[RectifiedExtraction, ...]:
            if closed is None:
                raise RuntimeError(
                    "The request for the 2D spectrum is still open: ask for its extraction after the block."
                )
            return () if closed.extraction is None else (closed.extraction,)

        try:
            yield kept
        finally:
            closed, self._rectify_request = self._rectify_request, None

    def _has_kept_extraction(self) -> bool:
        """*whether the open request already holds an extraction*

        **Return:**

        - ``hasKept`` -- *True* when a request is open and its extraction has been made
        """
        return self._rectify_request is not None and self._rectify_request.extraction is not None

    def _keep_requested_extraction(self, extractor: extractor_geometry, frame: CCDData) -> None:
        """*keep the rectified orders of an extraction on the open request, if there is one*

        **Key Arguments:**

        - ``extractor`` -- the ``horne_extraction`` that has just extracted ``frame``
        - ``frame`` -- the flat-fielded frame that was extracted

        **Raises:**

        - ``RuntimeError`` -- if the request already holds an extraction: a request is for one frame
        """
        request = self._rectify_request
        if request is None:
            return
        if request.extraction is not None:
            raise RuntimeError("A second extraction was kept on one request for the 2D spectrum.")
        self._rectify_request = replace(
            request, extraction=self._rectify_extraction(extractor, frame, request.stackCounts)
        )

    def _write_rectified_2d_products(self: rectifying_host, merged: RectifiedMergedSet | None) -> None:
        """*calibrate the merged 2D counts, write them beside the merged spectrum and record them as products*

        Call it after the barycentric correction, because the file takes the velocity of the 1D spectrum. The header
        of the 2D file starts from that of the merged spectrum on disk. Forgets the calibrator, so the next pass starts
        clean. Updates ``self.products`` and sets ``self.rectified2dPath`` to the path of the sky-subtracted file, or to
        *None* when nothing is written.

        **Key Arguments:**

        - ``merged`` -- the merged counts of the SOF, or *None* when there are none

        **Raises:**

        - ``RuntimeError`` -- if a request for the 2D spectrum is still open
        """
        self.rectified2dPath = None
        self.written2dKinds = ()
        if self._rectify_request is not None:
            raise RuntimeError("The 2D spectrum was written inside an open request: write it after the extractions.")
        calibrator, self.rectifiedCalibrator = self.rectifiedCalibrator, None
        if merged is None:
            return
        calibration = None if calibrator is None else calibrator.rectified_calibration()
        for isSkySubtracted in (True, False):
            if isSkySubtracted or merged.noSkySub is not None:
                self._write_rectified_2d_file(isSkySubtracted, merged, calibration)
                self.written2dKinds = (*self.written2dKinds, isSkySubtracted)

    def _report_unwritten_2d(self: rectifying_host, *, isStacked: bool = True) -> None:
        """*delete the old copy of each 2D file this run did not write, and warn when the file was due*

        Call it after ``_write_rectified_2d_products``, for a final spectrum whose 1D file was written. Each file of
        ``rectified2dKinds`` counts on its own. An old copy of a science SOF is deleted whether or not the file was
        due, so a join never takes a 2D spectrum of an earlier run with the new 1D spectrum. Sets
        ``self.unwrittenProducts`` to the names of the missing files that were due. No file is due from a standard
        star, X-Shooter or a run that stacks nothing. The 1D spectrum is good, so the recipe does not fail (DY-2778).

        **Key Arguments:**

        - ``isStacked`` -- *False* for a run that stacks nothing, which makes no 2D spectrum. Default *True*

        **Usage:**

        ```python
        self._write_rectified_2d_products(rectified)
        self._report_unwritten_2d(isStacked=shouldStack)
        ```
        """
        self.unwrittenProducts = ()
        if not self._is_science_spectrum():
            return
        stem = self.filenameTemplate.removesuffix(".fits")
        missing = tuple(
            rectified_2d_file_name(stem, kind) for kind in self.rectified2dKinds if kind not in self.written2dKinds
        )
        delete_earlier_products(
            [f"{self.productDir}/{name}" for name in missing], self.workspaceRootPath, self.currentSession, self.log
        )
        self.unwrittenProducts = missing if isStacked and self._rectified_2d_wanted() else ()
        if self.unwrittenProducts:
            self.log.warning(
                "The 1D spectrum was written, but not every rectified 2D spectrum. Missing: "
                f"{', '.join(self.unwrittenProducts)}. The `soxs-join` recipe needs it to make a Phase 3 product."
            )

    def _write_rectified_2d_file(
        self: rectifying_host,
        isSkySubtracted: bool,
        merged: RectifiedMergedSet,
        calibration: RectifiedCalibration | None,
    ) -> None:
        """*calibrate one merged frame of a set, write it as a 2D file and record it as a product*

        **Key Arguments:**

        - ``isSkySubtracted`` -- *True* for the sky-subtracted frame, *False* for the frame before sky subtraction,
          which the set must have
        - ``merged`` -- the merged set, which gives the counts of the frame, the grid step and the slit step
        - ``calibration`` -- what the 1D flux calibration used, or *None* for a run with no response
        """
        from astropy.io import fits

        from soxspipe.commonutils.fits_headers import set_header_card
        from soxspipe.commonutils.rectified_frame import calibrate_rectified
        from soxspipe.commonutils.rectified_spectrum_file import write_rectified_spectrum
        from soxspipe.commonutils.spectrum_names import SPECTRUM_SUFFIX
        from soxspipe.commonutils.toolkit import utcnow_string

        stem = self.filenameTemplate.removesuffix(".fits")
        header = fits.getheader(f"{self.productDir}/{stem}{SPECTRUM_SUFFIX}.fits", 0)
        set_header_card(
            header, self.kw("PRO_CATG"), rectified_2d_pro_catg(self.arm, isSkySubtracted), "Product category"
        )
        fileName = rectified_2d_file_name(stem, isSkySubtracted)
        filePath = f"{self.productDir}/{fileName}"
        counts = merged.skySubtracted if isSkySubtracted else merged.noSkySub
        spectrum = calibrate_rectified(counts, calibration, self.log)
        write_rectified_spectrum(
            spectrum, header, filePath, merged.stepKms, merged.slitStepArcsec, self.barycentricCorrection
        )
        if isSkySubtracted:
            self.rectified2dPath = filePath
        kind = "" if isSkySubtracted else " before sky subtraction"
        self.add_product(
            productLabel=rectified_2d_label(isSkySubtracted),
            fileName=fileName,
            filePath=filePath,
            productDesc=f"Rectified 2D spectrum{kind}: FLUX, ERR and QUAL images on a log-wavelength by slit grid",
            reductionDateUtc=utcnow_string(),
            fileType="FITS",
            label="PROD",
        )
