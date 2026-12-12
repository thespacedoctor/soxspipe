#!/usr/bin/env python
"""
*draw the PNG preview that goes with an ESO Phase 3 product, in the style of the flux-calibrated QC plot*

The preview is the first ancillary file of a Phase 3 product (DY-2299). It has the rows of the
``EXTRACTED_MERGED_FLUXCALIBRATED_QC_PLOT`` of the merged spectrum (DY-2742), so an archive user sees the picture the
pipeline QC shows: the spectrum with its smoothed flux, the telluric bands and the skylines, the sky-subtracted
rectified 2D frames, the signal-to-noise ratio and the sky. ``phase3_preview_panels`` draws the rows. The picture is
drawn from the ``phase3_spectrum`` projection of the product, the table that is written to the ``_ph3`` file, so a
single-arm and a joined product use the same code and the picture shows the values in the file. The figure is built
without ``pyplot`` and written through the ``Agg`` canvas, so no GUI backend is loaded, no global matplotlib state is
changed and no figure stays open after the call.

Author
: David Young

Date Created
: December 1, 2026
"""

from __future__ import annotations

import logging
from contextlib import nullcontext
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils.file_checksum import md5_of_file
from soxspipe.commonutils.join_sofs import NIR_ARM, VIS_ARM
from soxspipe.commonutils.phase3 import FLUXCAL_ABSOLUTE
from soxspipe.commonutils.phase3_preview_panels import (
    SKY_COLUMN,
    SNR_COLUMN,
    Preview2dError,
    as_preview_2d_error,
    draw_preview_rows,
    load_arm_images,
    load_skylines,
    skyline_arm_ranges,
)
from soxspipe.commonutils.qual_bits import QUAL_COLUMN, QUAL_NO_DATA
from soxspipe.commonutils.spectrum_columns import (
    BACKGROUND_COLUMN,
    ERR_COLUMN,
    EXPOSURE_COLUMN,
    FLUX_COLUMN,
    FLUX_COUNTS_COLUMN,
    WAVE_COLUMN,
)
from soxspipe.commonutils.spectrum_names import FAILED_SUFFIX, PHASE3_STEM_SUFFIX, preview_file_name

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence

    from astropy.io.fits import Header
    from matplotlib.figure import Figure
    from pandas import DataFrame

    from soxspipe.commonutils.phase3_rectified_files import rectified_source
    from soxspipe.commonutils.phase3_spectrum import phase3_spectrum

# THE CATEGORY OF THE PREVIEW IN THE ASSOCIATION CARDS OF THE PRODUCT (ASSOC1, DY-2299)
PREVIEW_CATEGORY = "ANCILLARY.PREVIEW"
# THE HEADER CARDS THE TITLE READS: THE TARGET, AND THE ARM OF A SINGLE-ARM PRODUCT (A JOINED PRODUCT HAS NO SEQ CARDS)
FLUXCAL_CARD = "FLUXCAL"
OBJECT_CARD = "OBJECT"
ARM_CARD = "ESO SEQ ARM"
JOINED_ARM_LABEL = "UV-VIS + NIR"
TITLE_SEPARATOR = " | "
# THE SIZE OF THE PICTURE IN INCHES AND ITS RESOLUTION, WHICH GIVE A 1400 BY 1000 PIXEL PNG, AS THE QC PLOT HAS
FIGURE_SIZE_INCHES = (14.0, 10.0)
FIGURE_DPI = 100
# THE ARMS OF A JOINED PRODUCT IN WAVELENGTH ORDER
JOINED_ARMS = (VIS_ARM, NIR_ARM)


@dataclass(frozen=True)
class curve_arrays:
    """*the arrays of the preview, with a NaN wherever the picture has a gap*

    **Key Arguments:**

    - ``wave`` -- the wavelength of each bin (nm)
    - ``flux`` -- ``FLUX``, NaN where the bin has no data
    - ``err`` -- ``ERR``, NaN where ``flux`` is NaN
    - ``isFlagged`` -- *True* where the bin has data and a ``QUAL`` bit other than the no-data bit
    - ``sky`` -- ``BGFLUX``, NaN where ``flux`` is NaN, or *None* when the product has no ``BGFLUX`` column
    """

    wave: Any
    flux: Any
    err: Any
    isFlagged: Any
    sky: Any = None


@dataclass(frozen=True)
class preview_file:
    """*the PNG preview that was written, and the values of its association cards in the Phase 3 product*

    **Key Arguments:**

    - ``path`` -- where the PNG was written
    - ``name`` -- the file name, for ``ASSON1``
    - ``category`` -- ``ANCILLARY.PREVIEW``, for ``ASSOC1``
    - ``md5`` -- the md5 sum of the file, for ``ASSOM1``
    """

    path: Path
    name: str
    category: str
    md5: str


def _is_calibrated(projection: phase3_spectrum) -> bool:
    """*read from the ``FLUXCAL`` card of the projection whether ``FLUX`` holds a physical flux or counts*"""
    return projection.card_value(FLUXCAL_CARD) == FLUXCAL_ABSOLUTE


def preview_curves(projection: phase3_spectrum) -> curve_arrays:
    """*the wavelength, flux and error of the preview, with a gap wherever the bin has nothing to show*

    A bin that has ``QUAL_NO_DATA`` or a flux or error that is not finite is a gap: the flux and error are NaN, so the
    line breaks there. The projection already holds 0 in such a bin, which would draw a false dip to zero. A bin with
    any other ``QUAL`` bit (masked pixel, slit edge, rejected frame) holds data, so it stays in the line and is
    reported in ``isFlagged``. ``BGFLUX`` has a gap in the same bins, and in any bin where it is not finite.

    **Key Arguments:**

    - ``projection`` -- the ``phase3_spectrum`` of the product

    **Return:**

    - ``curves`` -- the ``curve_arrays``

    **Usage:**

    ```python
    curves = preview_curves(projection)
    ```
    """
    import numpy as np

    row = projection.table
    wave = np.asarray(row[WAVE_COLUMN][0], dtype=np.float64)
    flux = np.asarray(row[FLUX_COLUMN][0], dtype=np.float64)
    err = np.asarray(row[ERR_COLUMN][0], dtype=np.float64)
    qual = np.asarray(row[QUAL_COLUMN][0], dtype=np.int64)
    isGap = ((qual & QUAL_NO_DATA) != 0) | ~np.isfinite(flux) | ~np.isfinite(err)
    sky = np.asarray(row[BACKGROUND_COLUMN][0], dtype=np.float64) if BACKGROUND_COLUMN in row.colnames else None
    isSkyGap = isGap if sky is None else isGap | ~np.isfinite(sky)
    return curve_arrays(
        wave=wave,
        flux=np.where(isGap, np.nan, flux),
        err=np.where(isGap, np.nan, err),
        isFlagged=(qual != 0) & ~isGap,
        sky=None if sky is None else np.where(isSkyGap, np.nan, sky),
    )


def preview_frame(curves: curve_arrays) -> DataFrame:
    """*the table the rows of the preview are drawn from: ``WAVE``, ``FLUX_COUNTS``, ``SNR`` and ``SKY``*

    The columns have the names that the helpers of the QC plot read. ``FLUX_COUNTS`` holds ``FLUX`` (counts when the
    product is not calibrated), ``SNR`` is ``FLUX / ERR`` and ``SKY`` is ``BGFLUX``, left out when the product has none.
    A gap of the curves, a bin with no error above 0, or a ratio that is not finite, is NaN, so a line breaks there.

    **Key Arguments:**

    - ``curves`` -- the ``curve_arrays`` of the product (see ``preview_curves``)

    **Return:**

    - ``frame`` -- the data frame

    **Usage:**

    ```python
    frame = preview_frame(preview_curves(projection))
    ```
    """
    import numpy as np
    import pandas as pd

    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        snr = np.where(curves.err > 0, curves.flux / curves.err, np.nan)
    snr = np.where(np.isfinite(snr), snr, np.nan)
    columns = {WAVE_COLUMN: curves.wave, FLUX_COUNTS_COLUMN: curves.flux, SNR_COLUMN: snr}
    if curves.sky is not None:
        columns[SKY_COLUMN] = curves.sky
    return pd.DataFrame(columns)


def _header_arm(header: Header) -> str:
    """*the ``ESO SEQ ARM`` of the header of a single-arm product*

    **Raises:**

    - ``ValueError`` -- if the header has no such card
    """
    arm = header.get(ARM_CARD)
    if not arm:
        raise ValueError(
            f"The header of a single-arm product needs a {ARM_CARD} card, so the preview can name the arm."
        )
    return str(arm)


def preview_title(projection: phase3_spectrum, header: Header) -> str:
    """*the title of the preview: the object, the arm and the flux calibration state of the product*

    The title reads ``<OBJECT> | <arm> | FLUXCAL <state>``, for example ``HD 12345 | NIR | FLUXCAL ABSOLUTE``. A joined
    product, the one with an ``EXPOSURE`` column, has the arm ``UV-VIS + NIR``; a single-arm product has the value of
    its ``ESO SEQ ARM`` card. The state is the ``FLUXCAL`` value of the projection.

    **Key Arguments:**

    - ``projection`` -- the ``phase3_spectrum`` of the product
    - ``header`` -- the primary header of the product, with ``OBJECT`` and, for a single-arm product, ``ESO SEQ ARM``

    **Return:**

    - ``title`` -- the title text

    **Raises:**

    - ``ValueError`` -- if the header lacks ``OBJECT``, or ``ESO SEQ ARM`` on a single-arm product

    **Usage:**

    ```python
    title = preview_title(projection, primaryHeader)
    ```
    """
    objectName = header.get(OBJECT_CARD)
    if not objectName:
        raise ValueError(f"The header has no {OBJECT_CARD} card, so the preview has no object to name.")
    arm = JOINED_ARM_LABEL if EXPOSURE_COLUMN in projection.table.colnames else _header_arm(header)
    return TITLE_SEPARATOR.join([str(objectName), arm, f"{FLUXCAL_CARD} {projection.card_value(FLUXCAL_CARD)}"])


def _arm_names(projection: phase3_spectrum, header: Header, rectified: Sequence[rectified_source]) -> tuple[str, ...]:
    """*the arms of the product: both for a joined product, and for a single-arm one the arm of its 2D files*

    A single-arm product has the arm of its 2D files when they all share one, so a header that spells the arm another
    way does not drop the 2D image and the skylines. With no 2D file, or files of more than one arm, the arm is the
    ``ESO SEQ ARM`` of the header.
    """
    if EXPOSURE_COLUMN in projection.table.colnames:
        return JOINED_ARMS
    sourceArms = {source.arm for source in rectified}
    return (sourceArms.pop(),) if len(sourceArms) == 1 else (_header_arm(header),)


def _drawn_figure(
    frame: DataFrame,
    images: Mapping[str, Any],
    skylines: DataFrame | None,
    waveRange: tuple[float, float],
    isCalibrated: bool,
    title: str,
    orderJoins: Sequence[float] = (),
    render: bool = False,
) -> Figure:
    """*a new figure with every row of the preview drawn on it (see ``draw_preview_rows``)*

    With ``render`` the figure is also rendered once. A failure to render a figure with 2D images is a
    ``Preview2dError``, and one of a figure with none is raised as it is. Only a figure with 2D images needs the render,
    and the one that replaces it (see ``preview_figure``). A render failure carries no mark of the artist that caused
    it, so a failure of a figure with 2D images is blamed on them, and the rebuild without them is the arbiter: a
    failure that is not theirs fails there too and is raised.
    """
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    figure = Figure(figsize=FIGURE_SIZE_INCHES, dpi=FIGURE_DPI, layout="constrained")
    canvas = FigureCanvasAgg(figure)
    draw_preview_rows(figure, frame, images, skylines, waveRange, isCalibrated, title, orderJoins)
    if render:
        # MATPLOTLIB DRAWS LAZILY, SO RENDER NOW AND A BAD ARTIST FAILS HERE, NOT WHEN THE FILE IS SAVED
        # A FIGURE WITH NO 2D IMAGES HAS NOTHING TO BLAME ON THEM, SO ITS ERROR IS RAISED AS IT IS
        hasImages = any(image is not None for image in images.values())
        with as_preview_2d_error("render the figure with its 2D images") if hasImages else nullcontext():
            canvas.draw()
    return figure


def preview_figure(
    projection: phase3_spectrum,
    header: Header,
    rectified: Sequence[rectified_source] = (),
    log: logging.Logger | None = None,
    settings: Mapping[str, Any] | None = None,
    orderJoins: Sequence[float] = (),
) -> Figure:
    """*draw the figure of the preview: the spectrum, the 2D images, the SNR and the sky, as the QC plot does*

    The rows share the wavelength range of the product (see ``phase3_preview_panels``). The 2D row is left out when no
    arm has a usable image, and the sky row when the product has no ``BGFLUX``. The spectrum row marks the order joins,
    and the rows mark the 30 brightest skylines. A legend below the last row names the lines, bands and marks, as the
    legend of the QC plot does.

    **Key Arguments:**

    - ``projection`` -- the ``phase3_spectrum`` of the product
    - ``header`` -- the primary header of the product, which gives the title (see ``preview_title``)
    - ``rectified`` -- the sky-subtracted 2D files of the arms of the product (see ``phase3_rectified_files``). Default
      *()*, for no 2D row
    - ``log`` -- logger. Default *None*, the logger of this module
    - ``settings`` -- the soxspipe settings dictionary, which finds the skylines. Default *None*, for no skylines
    - ``orderJoins`` -- the wavelength of each order join of the arms in nm. Default *()*, for no join marks, as for an
      arm that was reduced before the joins were saved

    **Return:**

    - ``figure`` -- the ``matplotlib.figure.Figure``, not registered with ``pyplot``

    **Raises:**

    - ``ValueError`` -- if no bin has a finite flux and error to draw, or the header lacks a card the title needs

    **Usage:**

    ```python
    figure = preview_figure(projection, primaryHeader, sources, log, settings)
    ```
    """
    import numpy as np

    title = preview_title(projection, header)
    curves = preview_curves(projection)
    if not np.isfinite(curves.flux).any():
        raise ValueError("The spectrum has no bin with a finite flux and error, so there is nothing to draw.")
    log = log or logging.getLogger(__name__)
    isCalibrated = _is_calibrated(projection)
    frame = preview_frame(curves)
    waveRange = (float(curves.wave[0]), float(curves.wave[-1]))
    arms = _arm_names(projection, header, rectified)

    images = load_arm_images(rectified, arms, frame, isCalibrated, log)
    skylines = load_skylines(log, settings, skyline_arm_ranges(images, waveRange))
    hasImages = any(image is not None for image in images.values())
    try:
        return _drawn_figure(frame, images, skylines, waveRange, isCalibrated, title, orderJoins, render=hasImages)
    except Preview2dError as error:
        # THE 2D IMAGES ONLY DECORATE THE PREVIEW: START AGAIN ON A NEW FIGURE WITHOUT THEM, SO NO HALF-DRAWN AXES STAY.
        # A FAILURE OF THE NEW FIGURE IS NOT ABOUT THE IMAGES, AND IS RAISED AS IT IS
        log.warning(f"The preview has no 2D spectrum row: {error}", exc_info=True)
        # dict.fromkeys(arms) HAS NO IMAGE FOR ANY ARM, SO EACH ARM GETS THE WHOLE RANGE; THE SKYLINES ARE CHOSEN AGAIN
        skylines = load_skylines(log, settings, skyline_arm_ranges(dict.fromkeys(arms), waveRange))
        return _drawn_figure(frame, {}, skylines, waveRange, isCalibrated, title, orderJoins, render=True)


def write_preview_png(
    projection: phase3_spectrum,
    ph3Path: Path | str,
    header: Header,
    rectified: Sequence[rectified_source] = (),
    log: logging.Logger | None = None,
    settings: Mapping[str, Any] | None = None,
    orderJoins: Sequence[float] = (),
) -> preview_file:
    """*write the PNG preview of a Phase 3 product beside it, and return the values of its association cards*

    The file is named ``<ph3 stem>_preview.png`` and replaces one that is already there. The projection serves single
    arm and joined products alike: it holds the table that is written to the product, so no file is read back. The
    association cards are not written here; the caller sets ``ASSON1``, ``ASSOC1`` and ``ASSOM1`` from the result.
    A failed product (``..._ph3_FAILED``) gets no preview.

    **Key Arguments:**

    - ``projection`` -- the ``phase3_spectrum`` of the product
    - ``ph3Path`` -- the path of the Phase 3 product, a file name that ends in ``_ph3.fits``. The file need not exist
    - ``header`` -- the primary header of the product, which gives the title (see ``preview_title``)
    - ``rectified`` -- the sky-subtracted 2D files of the arms of the product, drawn as the 2D row (see
      ``preview_figure``). Default *()*
    - ``log`` -- logger. Default *None*, the logger of this module
    - ``settings`` -- the soxspipe settings dictionary, which finds the skylines. Default *None*, for no skylines
    - ``orderJoins`` -- the wavelength of each order join of the arms in nm, marked on the spectrum row (see
      ``preview_figure``). Default *()*

    **Return:**

    - ``preview`` -- the ``preview_file``: its path, ``name`` (``ASSON1``), ``category`` (``ASSOC1``, always
      ``ANCILLARY.PREVIEW``) and ``md5`` (``ASSOM1``)

    **Raises:**

    - ``ValueError`` -- if the file name is that of a failed product or does not end in ``_ph3``, no bin can be
      drawn, or the header lacks a card the title needs

    **Usage:**

    ```python
    preview = write_preview_png(
        projection, "/path/to/SOXS_20260112T012345_STARE_ph3.fits", primaryHeader, sources, log, settings
    )
    primaryHeader["ASSON1"], primaryHeader["ASSOC1"], primaryHeader["ASSOM1"] = (
        preview.name,
        preview.category,
        preview.md5,
    )
    ```
    """
    ph3Path = Path(ph3Path)
    if ph3Path.stem.endswith(FAILED_SUFFIX):
        raise ValueError(f"The product {ph3Path.name!r} is a failed product ({FAILED_SUFFIX}), so it gets no preview.")
    if not ph3Path.stem.endswith(PHASE3_STEM_SUFFIX):
        raise ValueError(
            f"The Phase 3 product {ph3Path.name!r} has no {PHASE3_STEM_SUFFIX} stem, so it has no preview name."
        )
    figure = preview_figure(projection, header, rectified, log, settings, orderJoins=orderJoins)
    path = ph3Path.with_name(preview_file_name(ph3Path.stem))
    # NO SOFTWARE CHUNK, SO THE BYTES (AND THE MD5) DO NOT CHANGE WITH THE MATPLOTLIB VERSION STRING
    figure.savefig(path, format="png", metadata={"Software": None})
    return preview_file(path=path, name=path.name, category=PREVIEW_CATEGORY, md5=md5_of_file(path))
