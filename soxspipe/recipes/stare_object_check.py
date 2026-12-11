"""
*Leave the stare frames that hold no object out of the stack (DY-2446)*

Before the stare recipe stacks its object frames, it tests each one for an object on the slit (see
``soxspipe.commonutils.object_presence``). A frame whose object contrast is below the ``object-min-contrast`` recipe
setting is left out of the stack, with a warning that names it and gives its contrast. When no frame holds an object,
every frame is stacked as before and a warning says that no object was detected. The ``N FRAMES NO OBJECT`` and
``OBJECT DETECTED`` QCs record the result in the product header. The test never fails a science recipe. The
``soxs-stare-std`` settings give ``OBJECT DETECTED`` an acceptable range, so a standard with no object fails (DY-2720).

Author
: David Young

Date Created
: December 9, 2026
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils.object_presence import frame_presence, slit_profile_contrast, stacked_frame_mask
from soxspipe.commonutils.on_target_frames import frames_without
from soxspipe.commonutils.toolkit import twoD_disp_map_image_to_dataframe, utcnow_string

if TYPE_CHECKING:
    from .nod_stare_stacking import reduction_inputs

# THE RECIPE SETTING THAT HOLDS THE OBJECT-CONTRAST THRESHOLD, AND ITS VALUE WHEN A SESSION'S SETTINGS LACK IT
MIN_CONTRAST_SETTING = "object-min-contrast"
DEFAULT_MIN_CONTRAST = 8.0
# THE WIDTH OF THE SLIT-POSITION BINS OF THE CROSS-SLIT PROFILE (ARCSEC)
PROFILE_BIN_WIDTH_ARCSEC = 0.25
# THE LENGTH AT EACH SLIT END THE PROFILE LEAVES OUT (ARCSEC). THE SLIT ILLUMINATION FALLS OFF THERE, AND ON THE 4FGL
# J0427.8-6704 FRAMES ITS STRUCTURE REACHES ABOUT 1.5 ARCSEC IN (DY-2446)
SLIT_END_MARGIN_ARCSEC = 2.0


class stare_object_check:
    """*the object test of the stare recipe's frames before they are stacked*

    The recipe class that mixes this in provides ``log``, ``kw``, ``arm``, ``recipeSettings``, ``detectorParams``,
    ``objectFrameNames``, ``onTargetFrames``, ``reduceNodAsStare``, ``detrend``, ``_read_reduction_inputs`` and
    ``add_qc``.
    """

    def _leave_out_frames_with_no_object(
        self, frames: Sequence[Any], rawFrames: Sequence[str] | bool
    ) -> tuple[list[Any], Sequence[str] | bool]:
        """*test each frame for an object, and leave the frames with none out of the stack*

        Runs only on stare object and standard frames: not on the PAE flat-lamp fallback, and not on nodding frames
        reduced in stare mode. Updates ``self.qc`` and, when a frame is left out, ``self.onTargetFrames``.

        **Key Arguments:**

        - ``frames`` -- the object frames to stack
        - ``rawFrames`` -- the raw file names the product header lists, one per frame, or *False* for every frame of
          the SOF (then ``self.objectFrameNames`` names the frames)

        **Return:**

        - ``kept`` -- the frames to stack
        - ``keptRawFrames`` -- the raw file names the product header lists: ``rawFrames`` when no frame is left out,
          else the names of the kept frames
        """
        threshold = self.recipeSettings.get(MIN_CONTRAST_SETTING, DEFAULT_MIN_CONTRAST)
        # NODDING FRAMES REDUCED IN STARE MODE ARE ALIGNED AND COMBINED BY POSITION, SO THEY ARE NOT TESTED
        if self.reduceNodAsStare or not getattr(self, "readStareFrames", False) or threshold is None:
            return list(frames), rawFrames

        names = list(rawFrames) if rawFrames else list(self.objectFrameNames)
        inputs = self._read_reduction_inputs(self.kw, self.arm)
        presences = [
            self._frame_presence(frame, name, inputs, threshold) for frame, name in zip(frames, names, strict=True)
        ]
        self._report_object_presence(presences, threshold, frames[0].header)

        keptFrames, keptNames, emptyNames = [], [], set()
        for frame, presence, isKept in zip(frames, presences, stacked_frame_mask(presences), strict=True):
            if isKept:
                keptFrames.append(frame)
                keptNames.append(presence.name)
            else:
                emptyNames.add(presence.name)
        if not emptyNames:
            return keptFrames, rawFrames
        # `frames_without`, NOT `without_frames`: THE PER-FRAME WARNINGS ABOVE ALREADY NAME THESE FRAMES
        if self.onTargetFrames is not None:
            self.onTargetFrames = frames_without(self.onTargetFrames, sorted(emptyNames))
        return keptFrames, keptNames

    def _frame_presence(self, frame: Any, name: str, inputs: reduction_inputs, threshold: float) -> frame_presence:
        """*the object test of one frame*

        A frame whose contrast cannot be measured is kept.

        **Key Arguments:**

        - ``frame`` -- the prepared object frame
        - ``name`` -- its raw file name
        - ``inputs`` -- the ``reduction_inputs`` of the reduction
        - ``threshold`` -- the lowest object contrast of a frame that holds an object

        **Return:**

        - ``presence`` -- the ``frame_presence`` of the frame
        """
        contrast = self._object_contrast(frame, inputs)
        if math.isnan(contrast):
            self.log.warning(f"The object contrast of {name} could not be measured, so the frame is stacked.")
            return frame_presence(name, contrast, True)
        return frame_presence(name, contrast, contrast >= threshold)

    def _object_contrast(self, frame: Any, inputs: reduction_inputs) -> float:
        """*the object contrast of one frame, measured on the frame detrended without its background*

        **Key Arguments:**

        - ``frame`` -- the prepared object frame
        - ``inputs`` -- the ``reduction_inputs`` of the reduction

        **Return:**

        - ``contrast`` -- the object contrast, or NaN when it cannot be measured
        """
        calibrations = (inputs.masterBias, inputs.dark, inputs.masterFlat)
        # `detrend` NEEDS AT LEAST ONE CALIBRATION. EACH IS A FRAME OR False, AND A FRAME HAS NO TRUTH VALUE
        hasCalibration = any(calibration is not False for calibration in calibrations)
        detrended = (
            self.detrend(
                inputFrame=frame, master_bias=inputs.masterBias, dark=inputs.dark, master_flat=inputs.masterFlat
            )
            if hasCalibration
            else frame
        )
        slitLength = self.detectorParams["slit_length"]
        mapDF, _ = twoD_disp_map_image_to_dataframe(
            log=self.log,
            slit_length=slitLength,
            twoDMapPath=inputs.twoDMap,
            associatedFrame=detrended,
            kw=self.kw,
            removeMaskedPixels=True,
            dispAxis=self.detectorParams["dispersion-axis"],
        )
        return slit_profile_contrast(
            mapDF["flux"].to_numpy(),
            mapDF["slit_position"].to_numpy(),
            mapDF["order"].to_numpy(),
            slitLength,
            PROFILE_BIN_WIDTH_ARCSEC,
            SLIT_END_MARGIN_ARCSEC,
        )

    def _report_object_presence(
        self,
        presences: Sequence[frame_presence],
        threshold: float,
        header: Any,
    ) -> None:
        """*warn about the frames with no object, and record the result in the QC table*

        Updates ``self.qc``.

        **Key Arguments:**

        - ``presences`` -- the object test of each frame
        - ``threshold`` -- the lowest object contrast of a frame that holds an object
        - ``header`` -- the header of the first frame, which gives the observation date of the QCs
        """
        empty = [presence for presence in presences if not presence.hasObject]
        isObjectDetected = len(empty) < len(presences)
        for presence in empty:
            self.log.warning(_no_object_message(presence, threshold, isLeftOut=isObjectDetected))
        if not isObjectDetected:
            self.log.warning(
                f"No object was detected in any of the {len(presences)} frames, so all of them are stacked. The "
                "spectrum is probably sky only: check the pointing and the conditions."
            )
        for presence in presences:
            self.log.info(f"Object contrast of {presence.name}: {presence.contrast:0.1f}")

        reductionDateUtc = utcnow_string()
        obsDateUtc = header[self.kw("DATE_OBS")]
        self.add_qc(
            qcName="N FRAMES NO OBJECT",
            qcValue=len(empty),
            qcComment="Number of stare frames with no object detected; they are left out of the stack",
            reductionDateUtc=reductionDateUtc,
            qcUnit=None,
            toHeader=True,
            obsDateUtc=obsDateUtc,
        )
        self.add_qc(
            qcName="OBJECT DETECTED",
            qcValue=int(isObjectDetected),
            qcComment="1 if an object was detected in at least one stare frame, 0 if in none",
            reductionDateUtc=reductionDateUtc,
            qcUnit=None,
            toHeader=True,
            obsDateUtc=obsDateUtc,
        )


def _no_object_message(presence: frame_presence, threshold: float, isLeftOut: bool) -> str:
    """*the warning for one frame with no object*

    **Key Arguments:**

    - ``presence`` -- the object test of the frame
    - ``threshold`` -- the lowest object contrast of a frame that holds an object
    - ``isLeftOut`` -- True when the frame is left out of the stack

    **Return:**

    - ``message`` -- the warning text
    """
    message = (
        f"No object was detected in {presence.name} (object contrast {presence.contrast:0.1f}, below {threshold:g})"
    )
    return f"{message}, so it is left out of the stack." if isLeftOut else f"{message}."
