"""
*Keep the rectified 2D spectrum of an extraction and write it once the 1D spectrum is final*

A science recipe makes the 2D spectrum in two steps, because the 1D spectrum changes after the extraction:

1. Right after the extraction, ``_stash_rectified_2d`` rectifies the extracted frame on the full slit and merges its
   orders at the joins of the 1D merge. The merged array holds counts, so it needs no response. It is small (slit rows
   by wavelength bins), so the recipe keeps it while the frames go.
2. After flux calibration and the barycentric correction, ``_write_rectified_2d_products`` calibrates the merged array
   with the factors the 1D calibration used, scales the wavelength axis by the velocity the 1D spectrum took, and
   writes the file beside the merged spectrum.

Only the final science spectrum gets a 2D file: a standard star, X-Shooter, a frame of a ``--no-stack`` run and a
frame that is not stacked have none.

Author
: David Young

Date Created
: December 1, 2026
"""

from __future__ import annotations

from contextlib import contextmanager
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils.spectrum_names import rectified_2d_file_name, rectified_2d_label, rectified_2d_pro_catg

if TYPE_CHECKING:
    from collections.abc import Iterator

    import numpy as np
    from astropy.nddata import CCDData

    from soxspipe.commonutils.rectified_spectrum import RectifiedMerged


@dataclass(frozen=True)
class RectifiedStash:
    """*the merged counts of the extracted frames, waiting for the 1D spectrum to be final*

    **Key Arguments:**

    - ``merged`` -- the ``RectifiedMerged`` array of each frame, keyed by whether it is the sky-subtracted frame
      (*True*) or the frame before sky subtraction (*False*)
    - ``stepKms`` -- the step of the log-wavelength grid in km/s per bin
    - ``slitStepArcsec`` -- the width of a slit row in arcsec
    """

    merged: dict[bool, RectifiedMerged]
    stepKms: float
    slitStepArcsec: float


@dataclass(frozen=True)
class RectifyRequest:
    """*the stack-rejection map of the next flat-fielded extraction, which the recipe wants a 2D spectrum of*"""

    stackRejected: np.ndarray | None


class rectified_2d_output:
    """
    Mixin that gives a recipe the 2D spectrum of its final science spectrum.

    The recipe supplies ``log``, ``settings``, ``arm``, ``kw``, ``detectorParams``, ``productDir``,
    ``filenameTemplate``, ``add_product``, ``barycentricCorrection``, ``_is_science_spectrum`` and
    ``_stacking_override_requested``.
    """

    # THE MERGED COUNTS OF THE LAST EXTRACTION, OR None WHEN THE RECIPE KEPT NONE
    rectifiedStash = None
    # WHAT THE 1D FLUX CALIBRATION USED, OR None WHEN IT DID NOT RUN. THE 2D SPECTRUM IS CALIBRATED WITH THE SAME
    rectifiedCalibration = None
    # THE 2D SPECTRUM THE NEXT FLAT-FIELDED EXTRACTION IS WANTED FOR, OR None. THE NOD AND OFFSET RECIPES EXTRACT IN A
    # LAYER OF CALLS WITH NO ROOM FOR THE STACK-REJECTION MAP, SO THE STACKED PAIR SETS IT AROUND THEM
    _rectify_request = None

    def _rectified_2d_wanted(self) -> bool:
        """*whether the recipe makes a 2D spectrum: a SOXS science spectrum, with no ``--no-stack`` request*

        **Return:**

        - ``isWanted`` -- *True* when the recipe keeps and writes a 2D spectrum
        """
        return bool(self._is_science_spectrum() and not self._stacking_override_requested())

    @contextmanager
    def _rectifying_extractions(self, stackRejected: np.ndarray | None) -> Iterator[None]:
        """*ask for the 2D spectrum of the flat-fielded extractions made inside the block*

        **Key Arguments:**

        - ``stackRejected`` -- boolean image of the pixels where the stacks of the extracted frame rejected a frame, or
          *None* when no stack did

        **Return:**

        - ``context`` -- the context manager. It closes the request when the block ends, or fails

        **Usage:**

        ```python
        with self._rectifying_extractions(stackRejected):
            extractions = self.process_single_ab_nodding_cycle(...)
        ```
        """
        self._rectify_request = RectifyRequest(stackRejected)
        try:
            yield
        finally:
            self._rectify_request = None

    def _stash_requested_rectified_2d(self, extractor: Any, frame: CCDData, orderJoins: Any) -> None:
        """*keep the 2D spectrum of an extraction when the stacked pair asked for it (``_rectifying_extractions``)*

        **Key Arguments:**

        - ``extractor`` -- the ``horne_extraction`` that has just extracted ``frame``
        - ``frame`` -- the flat-fielded frame that was extracted
        - ``orderJoins`` -- the order joins the extraction returned
        """
        request = self._rectify_request
        if request is not None:
            self._stash_rectified_2d(extractor, frame, orderJoins, request.stackRejected)

    def _stash_rectified_2d(
        self,
        extractor: Any,
        frame: CCDData,
        orderJoins: Any,
        stackRejected: np.ndarray | None = None,
        unsubtractedFrame: CCDData | None = None,
    ) -> None:
        """*rectify the extracted frame on the full slit and keep its merged counts for the 2D file*

        The transformer takes the sky shifts the extraction applied to its wavelengths, and the merge takes the joins of
        the 1D merge, so the 2D and 1D spectra are cut at the same wavelengths. Joins that do not chain the rectified
        orders leave a warning and no 2D spectrum. Sets ``self.rectifiedStash`` (``_write_rectified_2d_products``
        writes it) and clears ``self.rectifiedCalibration``.

        **Key Arguments:**

        - ``extractor`` -- the ``horne_extraction`` that has just extracted ``frame``
        - ``frame`` -- the flat-fielded, sky-subtracted frame that was extracted
        - ``orderJoins`` -- the order joins the extraction returned, or *None* when it found no trace
        - ``stackRejected`` -- boolean image of the pixels where the stack of ``frame`` rejected a frame. Default *None*
        - ``unsubtractedFrame`` -- the same frame before sky subtraction, for the ``_2D_NOSKYSUB`` file. Default *None*
          writes none
        """
        from soxspipe.commonutils.log_wavelength_grid import grid_step_kms
        from soxspipe.commonutils.rectified_frame import build_full_slit_transformer, rectify_frame
        from soxspipe.commonutils.response_basis import dispersion_binning

        self.rectifiedStash = None
        self.rectifiedCalibration = None
        if not self._rectified_2d_wanted():
            return
        if orderJoins is None or extractor.orderPixelTable is None:
            self.log.info("The extraction found no object trace, so there is no rectified 2D spectrum.")
            return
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
        frames = {True: frame} if unsubtractedFrame is None else {True: frame, False: unsubtractedFrame}
        try:
            merged = {
                isSkySubtracted: rectify_frame(transformer, kept, orderJoins, stepKms, stackRejected)
                for isSkySubtracted, kept in frames.items()
            }
        except ValueError as error:
            self.log.warning(f"No rectified 2D spectrum was made: {error}")
            return
        self.rectifiedStash = RectifiedStash(merged, stepKms, transformer.slitGridStepArcsec)

    def _note_rectified_calibration(self, fluxCalibrator: Any) -> None:
        """*remember what the 1D flux calibration used, so the 2D spectrum is calibrated with the same*

        **Key Arguments:**

        - ``fluxCalibrator`` -- the ``flux_calibration`` that has just calibrated the 1D spectrum
        """
        from soxspipe.commonutils.rectified_frame import RectifiedCalibration
        from soxspipe.commonutils.response_basis import dispersion_binning

        if self.rectifiedStash is None:
            return
        self.rectifiedCalibration = RectifiedCalibration(
            responseFunction=fluxCalibrator.responseFunction,
            extinctionPath=fluxCalibrator.extinctionPath,
            airmass=fluxCalibrator.airmass,
            exposureTime=fluxCalibrator.exptime,
            arm=fluxCalibrator.arm,
            binning=dispersion_binning(fluxCalibrator.header, fluxCalibrator.arm, fluxCalibrator.kw),
        )

    def _write_rectified_2d_products(self) -> None:
        """*calibrate the kept 2D spectra, write them beside the merged spectrum and record them as products*

        Call it after the barycentric correction, because the file takes the velocity of the 1D spectrum. The header
        of the 2D file starts from that of the merged spectrum on disk. Clears what the recipe kept, so the next pass
        starts clean. Updates ``self.products``.
        """
        from astropy.io import fits

        from soxspipe.commonutils.fits_headers import set_header_card
        from soxspipe.commonutils.rectified_frame import calibrate_rectified
        from soxspipe.commonutils.rectified_spectrum_file import write_rectified_spectrum
        from soxspipe.commonutils.spectrum_names import SPECTRUM_SUFFIX
        from soxspipe.commonutils.toolkit import utcnow_string

        stash, calibration = self.rectifiedStash, self.rectifiedCalibration
        self.rectifiedStash = self.rectifiedCalibration = None
        if stash is None:
            return
        stem = self.filenameTemplate.removesuffix(".fits")
        spectrumPath = f"{self.productDir}/{stem}{SPECTRUM_SUFFIX}.fits"
        for isSkySubtracted, merged in stash.merged.items():
            header = fits.getheader(spectrumPath, 0)
            set_header_card(
                header, self.kw("PRO_CATG"), rectified_2d_pro_catg(self.arm, isSkySubtracted), "Product category"
            )
            fileName = rectified_2d_file_name(stem, isSkySubtracted)
            filePath = f"{self.productDir}/{fileName}"
            spectrum = calibrate_rectified(merged, calibration, self.log)
            write_rectified_spectrum(
                spectrum, header, filePath, stash.stepKms, stash.slitStepArcsec, self.barycentricCorrection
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
