#!/usr/bin/env python
"""
*draw the rows of the Phase 3 preview: the spectrum, the 2D images, the SNR and the sky*

The preview of a Phase 3 product (``phase3_preview``) looks like the flux-calibrated QC plot of the merged spectrum
(``plot_merged_spectrum_qc``), so an archive user sees the picture the pipeline QC shows. Each function here draws one
row on a cell of the figure grid. All the rows use the wavelength range of the product on their x axis. The rows take
their data from the one table of ``WAVE``, ``FLUX_COUNTS``, ``SNR`` and, when the product has ``BGFLUX``, ``SKY`` that
``phase3_preview.preview_frame`` builds, so the helpers of the QC plot read it unchanged. A bin with no data is NaN, so
a line breaks at a gap.

The 2D row draws the sky-subtracted rectified frame of each arm (``rectified_2d_qc_panel``). A joined product has two
panels side by side, and the width of each follows its wavelength span, so its x axis lines up with the spectrum above.
The two arms overlap in wavelength, but the joined spectrum takes each wavelength from one arm only, so the panels
meet half way between the end of the UV-VIS image and the start of the NIR image. An arm whose 2D file cannot be used
leaves its slot empty with a note. A 2D file never makes the preview fail: a file that cannot be read is logged, and the
row is left out when no arm has an image.

Author
: David Young

Date Created
: December 11, 2026
"""

from __future__ import annotations

from contextlib import contextmanager
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

import numpy as np

from soxspipe.commonutils.merged_spectrum_qc_overlays import (
    SMOOTHED_COLOUR,
    SMOOTHED_LINEWIDTH,
    SPECTRUM_COLOUR_CALIBRATED,
    SPECTRUM_COLOUR_UNCALIBRATED,
    savgol_smooth,
    shade_telluric_bands,
    skyline_style,
    to_float_array,
)
from soxspipe.commonutils.phase3_product import ARM_LABELS
from soxspipe.commonutils.rectified_2d_qc_panel import (
    LABEL_FONT_SIZE,
    PANEL_CAPTION,
    WAVELENGTH_AXIS_LABEL,
    draw_rectified_2d_panel,
    usable_rectified_2d_image,
)
from soxspipe.commonutils.spectrum_columns import FLUX_COUNTS_COLUMN, WAVE_COLUMN

if TYPE_CHECKING:
    import logging
    from collections.abc import Iterator, Mapping, Sequence

    from matplotlib.axes import Axes
    from matplotlib.figure import Figure
    from matplotlib.gridspec import SubplotSpec
    from pandas import DataFrame, Series

    from soxspipe.commonutils.phase3_rectified_files import rectified_source
    from soxspipe.commonutils.rectified_2d_qc_panel import rectified_2d_image

# THE Y LABELS OF THE QC PLOT: THE FLUX IN PHYSICAL UNITS WHEN A RESPONSE WAS APPLIED, AND IN ELECTRONS OTHERWISE
CALIBRATED_UNIT_LABEL = "erg s$^{-1}$ cm$^{-2}$ $\\AA^{-1}$"
COUNTS_UNIT_LABEL = "$e^{-}$"
TITLE_FONT_SIZE = 11
LINE_WIDTH_FLUX = 0.3
LINE_WIDTH_SNR = 0.4
SNR_LINE_COLOUR = "black"
SKY_LINE_COLOUR_CALIBRATED = "#2aa198"
SKY_LINE_COLOUR_UNCALIBRATED = "#859900"
# THE Y LIMITS OF THE FLUX ROW COME FROM THE SIGMA-CLIPPED FLUX AS THEY DO IN THE QC PLOT
CLIP_SIGMA_LOWER = 3.0
CLIP_SIGMA_UPPER = 15.0
STATS_SIGMA = 5.0
STATS_ITERATIONS = 3
FLUX_LIMIT_MARGIN_SIGMA = 3.0
SNR_LIMIT_SIGMA = 4.0
# THE FRACTION OF ITS LEVEL THAT A FLUX RANGE OF NO WIDTH IS WIDENED BY, ABOVE AND BELOW
FLAT_MARGIN_FRACTION = 0.08
# THE LOWER Y LIMIT OF THE SKY ROW IS HALF THIS PERCENTILE OF THE POSITIVE SKY, AND THE UPPER IS 1.1 TIMES ITS MAXIMUM
SKY_LOWER_PERCENTILE = 1.0
SKY_LOWER_FACTOR = 0.5
SKY_UPPER_FACTOR = 1.1
# THE ROWS OF THE PICTURE AS HEIGHT RATIOS: THE SPECTRUM, THE 2D IMAGES, THE SNR AND THE SKY
SPECTRUM_RATIO = 3.0
IMAGE_RATIO = 0.7
SNR_RATIO = 1.0
SKY_RATIO = 1.0
# THE NARROWEST A 2D PANEL OF A JOINED PRODUCT MAY BE, AS A FRACTION OF THE WAVELENGTH RANGE OF THE PRODUCT
MIN_ARM_SPAN_FRACTION = 0.02
NO_2D_NOTE = "no 2D spectrum"
# THE ERRORS OF A SKYLINE TABLE THAT IS MISSING OR MALFORMED. THE GUARD ALSO COVERS THE SELECTION FROM THE TABLE, SO
# A KEYERROR OR VALUEERROR THERE ONLY DROPS THE ARM WITH A WARNING; ANY OTHER ERROR IS RAISED
SKYLINE_ERRORS = (OSError, KeyError, ValueError)
# THE 30 SKYLINES OF THE PREVIEW ARE DRAWN CLEARLY, UNLIKE THE FAINT MARKS OF THE QC PLOT, WHICH MARK MANY MORE LINES
PREVIEW_SKYLINE_STYLE = skyline_style(colour="#808080", alpha=0.6, linewidth=0.6)
# THE PREVIEW MARKS THIS MANY SKYLINES IN ALL, SHARED BETWEEN THE ARMS BY THE WAVELENGTH SPAN EACH HAS IN THE PICTURE
PREVIEW_SKYLINE_COUNT = 30
# THE COLUMNS OF THE TABLE THE ROWS ARE DRAWN FROM (SEE phase3_preview.preview_frame)
SNR_COLUMN = "SNR"
SKY_COLUMN = "SKY"


class Preview2dError(Exception):
    """*a step that is only needed for the 2D images of the preview failed, and the cause is in* ``__cause__``

    The 2D images only decorate the preview, so the figure can be drawn again without them. A step that is not about
    the 2D images raises its own error, which is a bug and is not caught.
    """


@contextmanager
def as_preview_2d_error(step: str) -> Iterator[None]:
    """*raise ``Preview2dError`` from any exception of the code in the block, naming the step*

    **Usage:**

    ```python
    with as_preview_2d_error("draw the 2D row"):
        row = draw_2d_row(figure, cell, images, frame, waveRange)
    ```
    """
    try:
        yield
    except Exception as error:
        raise Preview2dError(f"the preview failed to {step}: {type(error).__name__}: {error}") from error


@dataclass(frozen=True)
class image_row:
    """*the 2D row of the preview: what it drew, and where*

    **Key Arguments:**

    - ``drawn`` -- the images that were drawn, with the arm that has none left out
    - ``panels`` -- the axes of the row, one for each arm, an empty slot included
    - ``spans`` -- the wavelength span of each panel in nm, or an empty tuple for a row of one panel
    """

    drawn: list[rectified_2d_image]
    panels: list[Axes]
    spans: tuple[float, ...] = ()


def flux_unit_label(isCalibrated: bool) -> str:
    """*the unit of the flux for a y label: physical flux units when a response was applied, electrons otherwise*"""
    return CALIBRATED_UNIT_LABEL if isCalibrated else COUNTS_UNIT_LABEL


def _clipped_flux_limits(flux: np.ndarray) -> tuple[float, float]:
    """*the y limits of the flux row: the range of the sigma-clipped flux, widened by 3 sigma of its clipped scatter*

    A range of no width is widened by ``FLAT_MARGIN_FRACTION`` of the level, or by 1 for a level of 0.
    """
    from astropy.stats import sigma_clip, sigma_clipped_stats

    clipped = sigma_clip(
        flux, sigma_lower=CLIP_SIGMA_LOWER, sigma_upper=CLIP_SIGMA_UPPER, maxiters=1, cenfunc="mean", stdfunc="std"
    )
    _, _, std = sigma_clipped_stats(flux, sigma=STATS_SIGMA, stdfunc="std", cenfunc="mean", maxiters=STATS_ITERATIONS)
    low = float(clipped.min() - FLUX_LIMIT_MARGIN_SIGMA * std)
    high = float(clipped.max() + FLUX_LIMIT_MARGIN_SIGMA * std)
    if high > low:
        return low, high
    # A FLAT SPECTRUM, OR ONE BIN, HAS NO RANGE: WIDEN IT BY A FRACTION OF ITS LEVEL
    margin = abs(high) * FLAT_MARGIN_FRACTION or 1.0
    return low - margin, high + margin


def draw_spectrum_row(
    figure: Figure, cell: SubplotSpec, frame: DataFrame, waveRange: tuple[float, float], isCalibrated: bool, title: str
) -> tuple[Axes, bool]:
    """*draw the spectrum row: the flux and its Savitzky-Golay smoothed flux*

    **Key Arguments:**

    - ``figure`` -- the preview figure
    - ``cell`` -- the grid cell of the row
    - ``frame`` -- the ``WAVE`` and ``FLUX_COUNTS`` columns of the product (see ``phase3_preview.preview_frame``)
    - ``waveRange`` -- the ``(lower, upper)`` x limits in nm
    - ``isCalibrated`` -- *True* when ``FLUX_COUNTS`` holds a physical flux, which sets the colour and the unit
    - ``title`` -- the title of the row

    **Return:**

    - ``panel`` -- the axes of the row
    - ``hasSmoothed`` -- *True* if the smoothed flux has a finite value

    **Usage:**

    ```python
    panel, hasSmoothed = draw_spectrum_row(figure, grid[0, :], frame, (600.0, 900.0), True, title)
    ```
    """
    panel = figure.add_subplot(cell)
    colour = SPECTRUM_COLOUR_CALIBRATED if isCalibrated else SPECTRUM_COLOUR_UNCALIBRATED
    panel.plot(frame[WAVE_COLUMN], frame[FLUX_COUNTS_COLUMN], linewidth=LINE_WIDTH_FLUX, color=colour, zorder=1)
    smoothed = savgol_smooth(frame[FLUX_COUNTS_COLUMN])
    panel.plot(frame[WAVE_COLUMN], smoothed, linewidth=SMOOTHED_LINEWIDTH, color=SMOOTHED_COLOUR, zorder=2)
    panel.set_xlim(*waveRange)
    panel.set_ylim(*_clipped_flux_limits(frame[FLUX_COUNTS_COLUMN].to_numpy()))
    panel.set_ylabel(f"flux ({flux_unit_label(isCalibrated)})", fontsize=LABEL_FONT_SIZE)
    panel.set_title(title, fontsize=TITLE_FONT_SIZE)
    return panel, bool(np.isfinite(smoothed).any())


def draw_snr_row(figure: Figure, cell: SubplotSpec, frame: DataFrame, waveRange: tuple[float, float]) -> Axes:
    """*draw the SNR row: the smoothed ``FLUX / ERR`` of each bin, or the raw ratio when the spectrum is too short*

    The y limits are those of the SNR panel of the QC plot: from 0 to the clipped mean plus 4 sigma. A spectrum with no
    finite SNR, or whose upper limit is not above 0, gets ``EMPTY_SNR_YLIM``.

    **Key Arguments:**

    - ``figure`` -- the preview figure
    - ``cell`` -- the grid cell of the row
    - ``frame`` -- the ``WAVE`` and ``SNR`` columns of the product
    - ``waveRange`` -- the ``(lower, upper)`` x limits in nm

    **Return:**

    - ``panel`` -- the axes of the row

    **Usage:**

    ```python
    panel = draw_snr_row(figure, grid[2, :], frame, (600.0, 900.0))
    ```
    """
    from astropy.stats import sigma_clipped_stats

    from soxspipe.commonutils.toolkit import EMPTY_SNR_YLIM

    panel = figure.add_subplot(cell)
    snr = savgol_smooth(frame[SNR_COLUMN])
    if not np.isfinite(snr).any():
        snr = to_float_array(frame[SNR_COLUMN])
    panel.plot(frame[WAVE_COLUMN], snr, linewidth=LINE_WIDTH_SNR, color=SNR_LINE_COLOUR, zorder=1)
    panel.set_xlim(*waveRange)
    upper = EMPTY_SNR_YLIM[1]
    if np.isfinite(snr).any():
        mean, _, std = sigma_clipped_stats(
            snr, sigma=STATS_SIGMA, stdfunc="std", cenfunc="mean", maxiters=STATS_ITERATIONS
        )
        upper = float(mean + SNR_LIMIT_SIGMA * std)
    # A SPECTRUM WITH NO SNR ABOVE 0 WOULD GIVE AN UPPER LIMIT AT OR BELOW THE LOWER ONE
    panel.set_ylim(*((0, upper) if upper > 0 else EMPTY_SNR_YLIM))
    panel.set_ylabel("SNR", fontsize=LABEL_FONT_SIZE)
    panel.set_xlabel(WAVELENGTH_AXIS_LABEL, fontsize=LABEL_FONT_SIZE)
    return panel


def _positive_sky(frame: DataFrame) -> Series:
    """*the sky column with NaN in every bin that is not finite and above 0, which a log axis cannot show*"""
    sky = frame[SKY_COLUMN]
    return sky.where(np.isfinite(sky) & (sky > 0))


def has_sky_values(frame: DataFrame) -> bool:
    """*does the table have a sky column with a positive value to draw on the log axis of the sky row?*"""
    return SKY_COLUMN in frame.columns and bool(_positive_sky(frame).notna().any())


def draw_sky_row(
    figure: Figure, cell: SubplotSpec, frame: DataFrame, waveRange: tuple[float, float], isCalibrated: bool
) -> Axes:
    """*draw the sky row: ``BGFLUX`` on a log axis, in the flux unit of the product*

    Only a finite, positive value is drawn, because the axis is logarithmic. The lower y limit is half the 1st
    percentile of the positive values, so a near-zero bin does not stretch the axis.

    **Key Arguments:**

    - ``figure`` -- the preview figure
    - ``cell`` -- the grid cell of the row
    - ``frame`` -- the ``WAVE`` and ``SKY`` columns of the product. Check ``has_sky_values`` first
    - ``waveRange`` -- the ``(lower, upper)`` x limits in nm
    - ``isCalibrated`` -- *True* when ``SKY`` is in physical flux units, which sets the unit and the colour

    **Return:**

    - ``panel`` -- the axes of the row

    **Usage:**

    ```python
    if has_sky_values(frame):
        panel = draw_sky_row(figure, grid[3, :], frame, (600.0, 900.0), True)
    ```
    """
    sky = _positive_sky(frame)
    positive = sky.dropna().to_numpy()
    panel = figure.add_subplot(cell)
    colour = SKY_LINE_COLOUR_CALIBRATED if isCalibrated else SKY_LINE_COLOUR_UNCALIBRATED
    panel.plot(frame[WAVE_COLUMN], sky, linewidth=LINE_WIDTH_FLUX, color=colour, zorder=1)
    panel.set_yscale("log")
    panel.set_ylim(SKY_LOWER_FACTOR * np.percentile(positive, SKY_LOWER_PERCENTILE), SKY_UPPER_FACTOR * positive.max())
    panel.set_xlim(*waveRange)
    panel.set_ylabel(f"sky flux ({flux_unit_label(isCalibrated)})", fontsize=LABEL_FONT_SIZE)
    panel.set_xlabel(WAVELENGTH_AXIS_LABEL, fontsize=LABEL_FONT_SIZE)
    return panel


def load_arm_images(
    rectified: Sequence[rectified_source],
    arms: Sequence[str],
    frame: DataFrame,
    isCalibrated: bool,
    log: logging.Logger,
) -> dict[str, rectified_2d_image | None]:
    """*the usable 2D image of each arm, with no image for an arm whose 2D file is missing or cannot be used*

    A file that cannot be used is logged at debug level (see ``usable_rectified_2d_image``). A file that raises
    something unexpected is logged as a warning, with its traceback, and treated the same way, because a 2D image only
    decorates the preview and must not fail the product. A product with a response needs 2D images with one too.

    **Key Arguments:**

    - ``rectified`` -- the sky-subtracted 2D files of the product (see ``phase3_rectified_files``)
    - ``arms`` -- the arms of the product, in wavelength order
    - ``frame`` -- the ``WAVE`` and ``SNR`` columns of the product, whose high-SNR columns set the display limits
    - ``isCalibrated`` -- *True* when the product has a response applied
    - ``log`` -- logger

    **Return:**

    - ``images`` -- the image of each arm in ``arms``, or *None*

    **Usage:**

    ```python
    images = load_arm_images(sources, ("VIS", "NIR"), frame, True, log)
    ```
    """
    images: dict[str, rectified_2d_image | None] = {}
    for arm in arms:
        source = next((source for source in rectified if source.arm == arm), None)
        if source is None:
            log.debug(f"The preview has no 2D spectrum for the {arm} arm: the product has no 2D file for it.")
            images[arm] = None
            continue
        try:
            images[arm] = usable_rectified_2d_image(source.path, log, frame, requireCalibrated=isCalibrated)
        except Exception as error:
            log.warning(
                f"The preview has no 2D spectrum for the {arm} arm: {type(error).__name__}: {error}", exc_info=True
            )
            images[arm] = None
    return images


def arm_wave_ranges(
    images: Mapping[str, rectified_2d_image | None], waveRange: tuple[float, float]
) -> dict[str, tuple[float, float]]:
    """*the wavelength range of each arm panel of a joined product, which together span the wavelength range*

    The panels meet at one wavelength: half way between the end of the blue image and the start of the red image, or
    at the end or the start of the only image there is. The cut keeps ``MIN_ARM_SPAN_FRACTION`` of the range from each
    end, so a panel never has no width.

    **Key Arguments:**

    - ``images`` -- the image of the blue arm and then that of the red arm, with at least one image
    - ``waveRange`` -- the ``(lower, upper)`` wavelength range of the product in nm

    **Return:**

    - ``ranges`` -- the ``(lower, upper)`` range of each arm in nm

    **Usage:**

    ```python
    ranges = arm_wave_ranges({"VIS": visImage, "NIR": nirImage}, (350.0, 2400.0))
    ```
    """
    (blue, blueImage), (red, redImage) = images.items()
    low, high = waveRange
    if blueImage is not None and redImage is not None:
        cut = 0.5 * (blueImage.waveEdges[-1] + redImage.waveEdges[0])
    elif blueImage is not None:
        cut = blueImage.waveEdges[-1]
    else:
        cut = redImage.waveEdges[0]
    margin = MIN_ARM_SPAN_FRACTION * (high - low)
    cut = float(min(max(cut, low + margin), high - margin))
    return {blue: (low, cut), red: (cut, high)}


def _draw_empty_slot(figure: Figure, cell: SubplotSpec, arm: str, xRange: tuple[float, float]) -> Axes:
    """*an empty slot for the 2D image of an arm that has none, on the wavelength range of the arm, with a note*"""
    slot = figure.add_subplot(cell)
    slot.set_xlim(*xRange)
    slot.set_yticks([])
    slot.set_xlabel(WAVELENGTH_AXIS_LABEL, fontsize=LABEL_FONT_SIZE)
    slot.text(0.5, 0.5, f"{NO_2D_NOTE} ({ARM_LABELS[arm]})", transform=slot.transAxes, ha="center", va="center")
    return slot


def draw_2d_row(
    figure: Figure,
    cell: SubplotSpec,
    images: Mapping[str, rectified_2d_image | None],
    frame: DataFrame,
    waveRange: tuple[float, float],
) -> image_row:
    """*draw the 2D row: one full-width panel for one arm, two panels side by side for two arms*

    Two panels share a nested grid in proportion to their wavelength ranges (see ``arm_wave_ranges``), with no gap.
    Each is captioned with its arm, and the right panel has no y label or ticks. An arm with no image gets an empty slot
    with a note. Call ``align_arm_panels`` when the whole figure is drawn, so the x axes line up with the spectrum.

    **Key Arguments:**

    - ``figure`` -- the preview figure
    - ``cell`` -- the grid cell of the row
    - ``images`` -- the image of each arm, one entry for a single-arm product and two for a joined one, in wavelength
      order. At least one image is not *None*
    - ``frame`` -- the ``WAVE`` and ``SNR`` columns of the product
    - ``waveRange`` -- the ``(lower, upper)`` wavelength range of the product in nm

    **Return:**

    - ``row`` -- the ``image_row``

    **Usage:**

    ```python
    row = draw_2d_row(figure, grid[1, :], {"VIS": visImage, "NIR": None}, frame, (350.0, 2400.0))
    ```
    """
    if len(images) == 1:
        (image,) = images.values()
        return image_row([image], [draw_rectified_2d_panel(figure, cell, image, frame, waveRange=waveRange)])
    ranges = arm_wave_ranges(images, waveRange)
    spans = tuple(high - low for low, high in ranges.values())
    grid = cell.subgridspec(1, len(ranges), width_ratios=spans, wspace=0)
    drawn, panels = [], []
    for column, (arm, image) in enumerate(images.items()):
        if image is None:
            panel = _draw_empty_slot(figure, grid[0, column], arm, ranges[arm])
        else:
            caption = f"{ARM_LABELS[arm]} {PANEL_CAPTION}"
            panel = draw_rectified_2d_panel(figure, grid[0, column], image, frame, caption, ranges[arm])
            drawn.append(image)
        if column > 0:
            panel.set_ylabel("")
            panel.tick_params(labelleft=False)
        panels.append(panel)
    return image_row(drawn, panels, spans)


def align_arm_panels(figure: Figure, spectrumPanel: Axes, row: image_row) -> None:
    """*put the 2D panels of a joined product side by side under the spectrum, so each wavelength is in one column*

    The constrained layout makes room for the tick labels of every panel, which leaves a gap between the two panels and
    sets the left edge of the row by the width of its own tick labels. So the figure is laid out once, the layout is
    then frozen, and the panels are placed from the frame of the spectrum: side by side with no gap, over the width of
    the spectrum, each as wide as its wavelength span. A row of one panel is already as wide as the spectrum, and is
    left as it is.

    **Key Arguments:**

    - ``figure`` -- the preview figure, with every row drawn
    - ``spectrumPanel`` -- the axes of the spectrum row
    - ``row`` -- the 2D row (see ``draw_2d_row``)

    **Usage:**

    ```python
    align_arm_panels(figure, spectrumPanel, row)
    ```
    """
    if not row.spans:
        return
    figure.draw_without_rendering()
    figure.set_layout_engine("none")
    frame = spectrumPanel.get_position()
    bottom = min(panel.get_position().y0 for panel in row.panels)
    top = max(panel.get_position().y1 for panel in row.panels)
    left = frame.x0
    for panel, span in zip(row.panels, row.spans, strict=True):
        width = frame.width * span / sum(row.spans)
        panel.set_position([left, bottom, width, top - bottom])
        left += width


def skyline_arm_ranges(
    images: Mapping[str, rectified_2d_image | None], waveRange: tuple[float, float]
) -> dict[str, tuple[float, float]]:
    """*the wavelength span each arm has in the preview, which shares the skylines between the arms*

    A single-arm product has the whole range. A joined product has the span of the panel of each arm (see
    ``arm_wave_ranges``), or the whole range for each arm when no arm has an image to say where the panels meet.

    **Key Arguments:**

    - ``images`` -- the image of each arm of the product, in wavelength order (see ``load_arm_images``)
    - ``waveRange`` -- the ``(lower, upper)`` wavelength range of the product in nm

    **Return:**

    - ``ranges`` -- the ``(lower, upper)`` span of each arm in nm

    **Usage:**

    ```python
    ranges = skyline_arm_ranges({"VIS": visImage, "NIR": nirImage}, (350.0, 2400.0))
    ```
    """
    if len(images) == 1 or all(image is None for image in images.values()):
        return dict.fromkeys(images, waveRange)
    return arm_wave_ranges(images, waveRange)


def skyline_shares(spans: Sequence[float], count: int = PREVIEW_SKYLINE_COUNT) -> list[int]:
    """*split ``count`` skylines between arms in proportion to their spans, by the largest-remainder rule*

    Each arm gets the whole part of its exact share, and the lines left over go one each to the arms with the largest
    fractions, so the shares always add up to ``count``. A span that is not finite or is
    negative counts as 0, and spans that add up to nothing share the lines equally.

    **Key Arguments:**

    - ``spans`` -- the wavelength span of each arm in nm
    - ``count`` -- the number of lines to share. Default ``PREVIEW_SKYLINE_COUNT``

    **Return:**

    - ``shares`` -- the number of lines of each arm, in the order of ``spans``

    **Usage:**

    ```python
    shares = skyline_shares([400.0, 200.0])
    ```
    """
    usable = [span if np.isfinite(span) and span > 0 else 0.0 for span in spans]
    total = sum(usable)
    exact = [count * span / total if total > 0 else count / len(usable) for span in usable]
    shares = [int(value) for value in exact]
    byFraction = sorted(range(len(usable)), key=lambda index: exact[index] - shares[index], reverse=True)
    for index in byFraction[: count - sum(shares)]:
        shares[index] += 1
    return shares


def load_skylines(
    log: logging.Logger, settings: Mapping[str, Any] | None, armRanges: Mapping[str, tuple[float, float]]
) -> DataFrame | None:
    """*the brightest skylines of the arms of the product, ``PREVIEW_SKYLINE_COUNT`` in all, all in one style*

    The table of each arm is read as the QC plot reads it (``get_skylines_dataframe``). Skylines are only a mark on
    the picture, so a table that cannot be read or lacks a ``WAVELENGTH`` or ``FLUX`` column (see ``SKYLINE_ERRORS``) is
    logged as a warning and left out, and the arms that are left share the lines. An arm that is not in ``ARM_LABELS``
    has no table and is skipped. The lines are shared between the arms in proportion to the span of each (see
    ``skyline_shares``), and each arm keeps the lines with the highest ``FLUX`` inside its span. An arm with fewer
    lines in its span than its share leaves the slots to the other arms, so ``PREVIEW_SKYLINE_COUNT`` lines are marked
    whenever that many exist. The arms are served from the blue end of the spectrum, whatever order ``armRanges`` is
    in. A wavelength is kept once, even when two tables hold it. The table is sorted by wavelength. Every kept line is
    marked as a plain skyline (``ISOLATED`` is *False*), so
    the preview has one skyline style and one legend entry.

    **Key Arguments:**

    - ``log`` -- logger
    - ``settings`` -- the soxspipe settings dictionary, or *None* for no skylines
    - ``armRanges`` -- the ``(lower, upper)`` span in nm that each arm has in the preview (see ``skyline_arm_ranges``)

    **Return:**

    - ``skylines`` -- a table with ``WAVELENGTH`` and ``ISOLATED`` columns, or *None*

    **Usage:**

    ```python
    skylines = load_skylines(log, settings, {"VIS": (350.0, 1000.0), "NIR": (1000.0, 2400.0)})
    ```
    """
    import pandas as pd

    from soxspipe.commonutils.toolkit import get_skylines_dataframe

    if settings is None:
        return None
    candidates: dict[str, DataFrame] = {}
    for arm in sorted(armRanges, key=lambda name: armRanges[name][0]):
        if arm not in ARM_LABELS:
            log.debug(f"The preview marks no skylines for the arm {arm!r}: it is not one of {', '.join(ARM_LABELS)}.")
            continue
        try:
            candidates[arm] = _candidates_in_span(get_skylines_dataframe(log, settings, arm), armRanges[arm])
        except SKYLINE_ERRORS as error:
            log.warning(f"The preview marks no {arm} skylines: {type(error).__name__}: {error}")
    if not candidates:
        return None
    shares = skyline_shares([armRanges[arm][1] - armRanges[arm][0] for arm in candidates])
    chosen: dict[float, None] = {}
    for arm, share in zip(candidates, shares, strict=True):
        _take_brightest(candidates[arm], share, chosen)
    # AN ARM WITH FEWER LINES THAN ITS SHARE LEAVES SLOTS, WHICH THE ARMS WITH LINES TO SPARE FILL, BLUE FIRST
    for table in candidates.values():
        _take_brightest(table, PREVIEW_SKYLINE_COUNT - len(chosen), chosen)
    return pd.DataFrame({"WAVELENGTH": sorted(chosen), "ISOLATED": False})


def _candidates_in_span(table: DataFrame, span: tuple[float, float]) -> DataFrame:
    """*the lines of the table in the span that have a flux, the brightest first (the lowest wavelength on a tie)*"""
    inSpan = table[(table["WAVELENGTH"] >= span[0]) & (table["WAVELENGTH"] <= span[1]) & table["FLUX"].notna()]
    return inSpan.sort_values(["FLUX", "WAVELENGTH"], ascending=[False, True])


def _take_brightest(candidates: DataFrame, count: int, chosen: dict[float, None]) -> None:
    """*add up to ``count`` of the brightest candidates to ``chosen``, skipping a wavelength that is already there*

    A line on the boundary of two arms is in the table of both, and so is a line that two tables share, so a wavelength
    is marked once.
    """
    added = 0
    for wavelength in candidates["WAVELENGTH"]:
        if added >= count:
            return
        if wavelength not in chosen:
            chosen[float(wavelength)] = None
            added += 1


def _row_ratios(hasImages: bool, hasSky: bool) -> list[float]:
    """*the height ratios of the rows that the figure has: the spectrum, the 2D images, the SNR and the sky*

    A row that is not there has no ratio, because a row of zero height stops constrained layout from applying.
    """
    return [SPECTRUM_RATIO, *([IMAGE_RATIO] if hasImages else []), SNR_RATIO, *([SKY_RATIO] if hasSky else [])]


def _add_legend(
    figure: Figure,
    panels: list[Axes],
    row: image_row,
    hasSmoothed: bool,
    hasTellurics: bool,
    hasJoins: bool,
    marks: tuple[bool, bool],
) -> None:
    """*add the legend of the QC plot below the last row, naming the lines, bands and marks the figure shows*"""
    from soxspipe.commonutils.merged_spectrum_qc_overlays import merged_qc_legend_handles
    from soxspipe.commonutils.rectified_2d_qc_panel import has_excluded_cells, has_masked_cells
    from soxspipe.commonutils.toolkit import MERGED_LEGEND_FONT_SIZE, MERGED_LEGEND_OFFSET_POINTS, legend_below_axis

    with as_preview_2d_error("read the masked cells of the 2D images for the legend"):
        hasMasked = any(has_masked_cells(image) for image in row.drawn)
        hasExcluded = any(has_excluded_cells(image) for image in row.drawn)
    handles = merged_qc_legend_handles(
        hasSmoothed=hasSmoothed,
        hasTellurics=hasTellurics,
        hasJoins=hasJoins,
        hasCalibrationSkylines=marks[0],
        hasOtherSkylines=marks[1],
        hasMasked=hasMasked,
        hasExcluded=hasExcluded,
        spectrumColour=panels[0].lines[0].get_color(),
        otherSkylineStyle=PREVIEW_SKYLINE_STYLE,
    )
    legend_below_axis(
        panels[-1],
        figure,
        fontsize=MERGED_LEGEND_FONT_SIZE,
        handles=handles,
        ncol=len(handles),
        offsetPoints=MERGED_LEGEND_OFFSET_POINTS,
    )


def draw_preview_rows(
    figure: Figure,
    frame: DataFrame,
    images: Mapping[str, rectified_2d_image | None],
    skylines: DataFrame | None,
    waveRange: tuple[float, float],
    isCalibrated: bool,
    title: str,
    orderJoins: Sequence[float] = (),
) -> None:
    """*draw every row of the preview on the figure, with the telluric bands, the joins, the skylines and the legend*

    The rows are the spectrum, the 2D images, the SNR and the sky, in the height ratios 3, 0.7, 1 and 1. The 2D row is
    left out when no arm has an image, and the sky row when the table has no sky. A failure of a step that only the 2D
    images need raises ``Preview2dError``; any other failure is raised unchanged. The telluric bands go on the spectrum
    only, and the skylines on the spectrum, SNR and sky rows, not on the 2D images, as in the QC plot. The order joins
    go on the spectrum row only, with the mark of the QC plot (``mark_order_joins``). A join outside the wavelength
    range of the product is left out. The panels of the arms tile the range, so this keeps each join inside the panel of
    its own arm.

    **Key Arguments:**

    - ``figure`` -- a new preview figure with a constrained layout
    - ``frame`` -- the ``WAVE``, ``FLUX_COUNTS``, ``SNR`` and, if any, ``SKY`` columns of the product
    - ``images`` -- the image of each arm of the product (see ``load_arm_images``)
    - ``skylines`` -- the skylines to mark (see ``load_skylines``), or *None* for none
    - ``waveRange`` -- the ``(lower, upper)`` wavelength range of the product in nm
    - ``isCalibrated`` -- *True* when the flux is in physical units
    - ``title`` -- the title of the spectrum row
    - ``orderJoins`` -- the wavelength of each order join in nm. Default *()*, for no join marks and no legend entry

    **Usage:**

    ```python
    draw_preview_rows(figure, frame, images, skylines, (350.0, 2400.0), True, title, (545.0, 710.0))
    ```
    """
    from soxspipe.commonutils.toolkit import mark_order_joins, mark_skylines

    hasImages = any(image is not None for image in images.values())
    hasSky = has_sky_values(frame)
    ratios = _row_ratios(hasImages, hasSky)
    grid = figure.add_gridspec(len(ratios), 1, height_ratios=ratios)
    rows = iter(range(len(ratios)))
    spectrumPanel, hasSmoothed = draw_spectrum_row(figure, grid[next(rows), :], frame, waveRange, isCalibrated, title)
    imageRow = image_row([], [])
    if hasImages:
        with as_preview_2d_error("draw the 2D row"):
            imageRow = draw_2d_row(figure, grid[next(rows), :], images, frame, waveRange)
    panels = [spectrumPanel, draw_snr_row(figure, grid[next(rows), :], frame, waveRange)]
    if hasSky:
        panels.append(draw_sky_row(figure, grid[next(rows), :], frame, waveRange, isCalibrated))
    hasTellurics = shade_telluric_bands(spectrumPanel, *waveRange)
    joins = [wave for wave in orderJoins if np.isfinite(wave) and waveRange[0] <= wave <= waveRange[1]]
    mark_order_joins(joins, [spectrumPanel])
    marks = (False, False) if skylines is None else mark_skylines(skylines, panels, PREVIEW_SKYLINE_STYLE)
    _add_legend(figure, panels, imageRow, hasSmoothed, hasTellurics, bool(joins), marks)
    with as_preview_2d_error("place the 2D panels under the spectrum"):
        align_arm_panels(figure, spectrumPanel, imageRow)
