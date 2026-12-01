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
   and writes the files beside the merged spectrum.

The stare recipe passes the rectified orders on the ``stack_extraction`` it already hands from step to step. The
nod and offset recipes extract inside several calls that return the 1D spectra only, so a request
(``_rectifying_extractions``) collects the rectified orders of the A-B or ON-OFF extraction, and the recipe merges
them where it knows the joins.

Only the final science spectrum gets a 2D file: a standard star, X-Shooter, a ``--no-stack`` run and the frame of a
stare ``_F<n>`` product have none.

Author
: David Young

Date Created
: December 1, 2026
"""

from __future__ import annotations

from contextlib import contextmanager
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any, Protocol

from soxspipe.commonutils.spectrum_names import rectified_2d_file_name, rectified_2d_label, rectified_2d_pro_catg

if TYPE_CHECKING:
    import logging
    from collections.abc import Callable, Iterator, Mapping, Sequence

    import numpy as np
    import pandas as pd
    from astropy.nddata import CCDData

    from soxspipe.commonutils.barycentric_correction import barycentric_correction
    from soxspipe.commonutils.flux_calibration import flux_calibration
    from soxspipe.commonutils.rectified_frame import RectifiedExtraction, RectifiedMergedSet


class extractor_geometry(Protocol):
    """What the 2D spectrum reads from the ``horne_extraction`` that extracted the frame."""

    orderPixelTable: pd.DataFrame | None
    twoDMapPath: str
    dispersionMap: str
    skyShiftsNm: Mapping[int | str, float] | None
    skyCorrections: Mapping[int, Any] | None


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

    def _is_science_spectrum(self) -> bool: ...

    def _stacking_override_requested(self) -> bool: ...

    def add_product(self, **product: Any) -> None: ...


@dataclass
class RectifyRequest:
    """*a request for the 2D spectrum of the flat-fielded A-B (or ON-OFF) extraction made while it is open*

    **Key Arguments:**

    - ``clippedFraction`` -- the fraction of the contributing frames the clips of the extracted frame removed, or
      *None* when no stack did
    - ``extraction`` -- the rectified orders of the extraction, set when it has been made. Default *None*
    """

    clippedFraction: np.ndarray | None
    extraction: RectifiedExtraction | None = None


class rectified_2d_output:
    """
    Mixin that gives a recipe the 2D spectrum of its final science spectrum.

    The recipe is a ``base_recipe`` with the ``extraction_stacking`` mixin, which supply what ``rectifying_host``
    lists.
    """

    # THE MERGED 2D COUNTS THE NOD AND OFFSET RECIPES HAND FROM THEIR STACKED PAIR TO THE END OF ``produce_product``,
    # WHICH CANNOT RETURN THEM, OR None. THE STARE RECIPE PASSES THEM EXPLICITLY
    rectifiedMerged = None
    # THE ``flux_calibration`` THAT CALIBRATED THE 1D SPECTRUM, OR None WHEN IT DID NOT RUN. THE 2D SPECTRUM IS
    # CALIBRATED WITH THE SAME FACTORS
    rectifiedCalibrator = None
    # THE OPEN REQUEST FOR THE NEXT FLAT-FIELDED EXTRACTION, OR None
    _rectify_request = None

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
        clippedFraction: np.ndarray | None = None,
        unsubtractedFrame: CCDData | None = None,
    ) -> RectifiedExtraction | None:
        """*rectify the extracted frame on the full slit, with the sky shifts of the extraction*

        **Key Arguments:**

        - ``extractor`` -- the ``horne_extraction`` that has just extracted ``frame``
        - ``frame`` -- the flat-fielded, sky-subtracted frame that was extracted
        - ``clippedFraction`` -- the fraction of the contributing frames the clip removed at each pixel. Default *None*
        - ``unsubtractedFrame`` -- the same frame before sky subtraction, for the ``_2D_NOSKYSUB`` file. Default *None*
          writes none. When it is ``frame`` itself, which happens when no sky was subtracted, it is rectified once

        **Return:**

        - ``extraction`` -- the rectified orders, or *None* when the recipe makes no 2D spectrum or the extraction
          found no object trace

        **Usage:**

        ```python
        kept = self._rectify_extraction(optimalExtractor, skySubtractedFrame, clippedFraction, unsubtractedFrame)
        ```
        """
        from soxspipe.commonutils.log_wavelength_grid import grid_step_kms
        from soxspipe.commonutils.rectified_frame import (
            RectifiedExtraction,
            build_full_slit_transformer,
            rectify_orders,
        )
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
        )
        skySubtracted = rectify_orders(transformer, frame, clippedFraction)
        if unsubtractedFrame is None:
            noSkySub = None
        elif unsubtractedFrame is frame:
            noSkySub = skySubtracted
        else:
            noSkySub = rectify_orders(transformer, unsubtractedFrame, clippedFraction)
        return RectifiedExtraction(skySubtracted, noSkySub, stepKms, transformer.slitGridStepArcsec)

    def _merge_rectified(
        self: rectifying_host, extractions: Sequence[RectifiedExtraction], orderJoins: Mapping[str, float] | None
    ) -> RectifiedMergedSet | None:
        """*merge the rectified orders at the joins of the final 1D spectrum*

        Joins that do not chain the rectified orders leave a warning and no 2D spectrum.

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
            return merge_extractions(extractions, orderJoins)
        except ValueError as error:
            self.log.warning(f"No rectified 2D spectrum was made: {error}")
            return None

    @contextmanager
    def _rectifying_extractions(self, clippedFraction: np.ndarray | None) -> Iterator[RectifyRequest]:
        """*ask for the 2D spectrum of the flat-fielded A-B (or ON-OFF) extraction made inside the block*

        **Key Arguments:**

        - ``clippedFraction`` -- the fraction of the contributing frames the clips of the extracted frame removed, or
          *None* when no stack did

        **Return:**

        - ``request`` -- the ``RectifyRequest``. Its ``extraction`` holds the rectified orders when the block ends

        **Raises:**

        - ``RuntimeError`` -- if a request is already open

        **Usage:**

        ```python
        with self._rectifying_extractions(clippedFraction) as request:
            spectra = self.process_single_ab_nodding_cycle(...)
        ```
        """
        if self._rectify_request is not None:
            raise RuntimeError("A request for the 2D spectrum is already open: requests do not nest.")
        request = RectifyRequest(clippedFraction)
        self._rectify_request = request
        try:
            yield request
        finally:
            self._rectify_request = None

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
        request.extraction = self._rectify_extraction(extractor, frame, request.clippedFraction)

    def _merge_requested_rectified(self, request: RectifyRequest, orderJoins: Mapping[str, float] | None) -> None:
        """*merge the extraction of a closed request at the joins of the 1D stack, for ``produce_product`` to write*

        Sets ``self.rectifiedMerged``.

        **Key Arguments:**

        - ``request`` -- the request that was open around the extractions
        - ``orderJoins`` -- the joins the 1D stack returned
        """
        kept = [] if request.extraction is None else [request.extraction]
        self.rectifiedMerged = self._merge_rectified(kept, orderJoins)

    def _take_rectified_merged(self) -> RectifiedMergedSet | None:
        """*the merged counts the stacked pair kept, which are forgotten once taken*

        **Return:**

        - ``merged`` -- the merged counts, or *None* when the recipe kept none
        """
        merged, self.rectifiedMerged = self.rectifiedMerged, None
        return merged

    def _note_rectified_calibration(self, fluxCalibrator: flux_calibration) -> None:
        """*remember the flux calibration of the 1D spectrum, so the 2D spectrum is calibrated with the same*

        **Key Arguments:**

        - ``fluxCalibrator`` -- the ``flux_calibration`` that has just calibrated the 1D spectrum
        """
        self.rectifiedCalibrator = fluxCalibrator

    def _write_rectified_2d_products(self: rectifying_host, merged: RectifiedMergedSet | None) -> None:
        """*calibrate the merged 2D counts, write them beside the merged spectrum and record them as products*

        Call it after the barycentric correction, because the file takes the velocity of the 1D spectrum. The header
        of the 2D file starts from that of the merged spectrum on disk. Forgets the calibrator, so the next pass starts
        clean. Updates ``self.products``.

        **Key Arguments:**

        - ``merged`` -- the merged counts of the SOF, or *None* when there are none

        **Raises:**

        - ``RuntimeError`` -- if a request for the 2D spectrum is still open
        """
        from astropy.io import fits

        from soxspipe.commonutils.fits_headers import set_header_card
        from soxspipe.commonutils.rectified_frame import calibrate_rectified
        from soxspipe.commonutils.rectified_spectrum_file import write_rectified_spectrum
        from soxspipe.commonutils.spectrum_names import SPECTRUM_SUFFIX
        from soxspipe.commonutils.toolkit import utcnow_string

        if self._rectify_request is not None:
            raise RuntimeError("The 2D spectrum was written inside an open request: write it after the extractions.")
        calibrator, self.rectifiedCalibrator = self.rectifiedCalibrator, None
        if merged is None:
            return
        calibration = None if calibrator is None else calibrator.rectified_calibration()
        stem = self.filenameTemplate.removesuffix(".fits")
        spectrumPath = f"{self.productDir}/{stem}{SPECTRUM_SUFFIX}.fits"
        kinds = ((True, merged.skySubtracted), (False, merged.noSkySub))
        for isSkySubtracted, counts in kinds:
            if counts is None:
                continue
            header = fits.getheader(spectrumPath, 0)
            set_header_card(
                header, self.kw("PRO_CATG"), rectified_2d_pro_catg(self.arm, isSkySubtracted), "Product category"
            )
            fileName = rectified_2d_file_name(stem, isSkySubtracted)
            filePath = f"{self.productDir}/{fileName}"
            spectrum = calibrate_rectified(counts, calibration, self.log)
            write_rectified_spectrum(
                spectrum, header, filePath, merged.stepKms, merged.slitStepArcsec, self.barycentricCorrection
            )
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
