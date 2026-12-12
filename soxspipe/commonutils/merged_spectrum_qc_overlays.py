#!/usr/bin/env python
"""
*Overlays of the order-merged spectrum QC plot: telluric bands, Savitzky-Golay smoothing and the figure legend*

The QC plot of the order-merged spectrum marks the major telluric absorption bands on its flux panel
(``shade_telluric_bands``), draws a smoothed copy of the flux and the SNR over the raw lines (``savgol_smooth``), and
has one legend for the whole figure (``merged_qc_legend_handles``).

The merged spectrum sits on a fixed log-wavelength grid, so a window of a fixed number of bins is a fixed velocity
width at every wavelength. The telluric bands are in nm and in air, and the smoothing treats the spectrum as ordered
along the wavelength axis, so the ``WAVE`` column must be in nm and in ascending order.

Author
: David Young

Date Created
: December 3, 2026
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    import numpy.typing as npt
    from matplotlib.artist import Artist
    from matplotlib.axes import Axes

# THE MAJOR TELLURIC BANDS AS (LABEL, LOWER, UPPER) IN NM, IN AIR. THEY ARE THE PLOT'S OWN LIST, NOT THE BANDS THE
# RESPONSE FIT MASKS
TELLURIC_BANDS_NM = (
    ("O$_2$ B", 686.0, 697.0),
    ("H$_2$O", 716.0, 735.0),
    ("O$_2$ A", 758.0, 771.0),
    ("H$_2$O", 810.0, 835.0),
    ("H$_2$O", 890.0, 990.0),
    ("H$_2$O", 1100.0, 1170.0),
    ("H$_2$O", 1330.0, 1500.0),
    ("H$_2$O", 1790.0, 1970.0),
    ("CO$_2$", 1995.0, 2030.0),
)
# THE COLOURS OF THE RAW FLUX LINE OF AN UNCALIBRATED AND A FLUX-CALIBRATED SPECTRUM
SPECTRUM_COLOUR_UNCALIBRATED = "#dc322f"
SPECTRUM_COLOUR_CALIBRATED = "#2aa198"
TELLURIC_COLOUR = "tab:orange"
TELLURIC_ALPHA = 0.15
TELLURIC_LABEL_FONT_SIZE = 6
# THE LABEL SITS JUST UNDER THE TOP EDGE OF THE PANEL
TELLURIC_LABEL_AXES_Y = 0.98

# THE SAVITZKY-GOLAY WINDOW IS THIS FRACTION OF THE BINS, BUT NEVER FEWER THAN THE MINIMUM NUMBER OF BINS
SAVGOL_WINDOW_FRACTION = 0.005
SAVGOL_MIN_WINDOW_BINS = 7
SAVGOL_POLYORDER = 2
SMOOTHED_COLOUR = "#073642"
SMOOTHED_LINEWIDTH = 0.6

# THE SKYLINES ARE FAINT ON THE PLOT SO THAT THEY DO NOT HIDE THE SPECTRUM. THE LEGEND SWATCHES ARE MORE VISIBLE
CALIBRATION_SKYLINE_ALPHA = 0.08
SKYLINE_ALPHA = 0.25
SKYLINE_LINEWIDTH = 0.2
SKYLINE_LEGEND_ALPHA = 0.8
LEGEND_LINEWIDTH = 0.8
CALIBRATION_SKYLINE_COLOUR = "blue"
OTHER_SKYLINE_COLOUR = "grey"
ORDER_JOIN_ALPHA = 0.5


@dataclass(frozen=True, slots=True)
class skyline_style:
    """*how the marks of the ordinary (not calibration) skylines are drawn, to replace the faint style of the QC plot*

    **Key Arguments:**

    - ``colour`` -- the colour of the lines and of the legend handle
    - ``alpha`` -- the opacity of the lines and of the legend handle
    - ``linewidth`` -- the width of the lines
    """

    colour: str
    alpha: float
    linewidth: float


SPECTRUM_LEGEND_LABEL = "spectrum"
SMOOTHED_LEGEND_LABEL = "Savitzky-Golay smoothed"
TELLURIC_LEGEND_LABEL = "telluric band"
ORDER_JOIN_LEGEND_LABEL = "order join"
CALIBRATION_SKYLINE_LEGEND_LABEL = "calibration skyline"
OTHER_SKYLINE_LEGEND_LABEL = "skyline"


def shade_telluric_bands(panel: Axes, waveMin: float, waveMax: float) -> bool:
    """*shade the telluric bands that overlap a wavelength range and label each at the top of the panel*

    The shading lies behind the spectrum. A band label is centred on the part of its band that is in the range.

    **Key Arguments:**

    - ``panel`` -- the panel to draw on
    - ``waveMin`` -- the lower end of the wavelength range (nm)
    - ``waveMax`` -- the upper end of the wavelength range (nm)

    **Return:**

    - ``hasBands`` -- *True* if at least one band was drawn

    **Usage:**

    ```python
    from soxspipe.commonutils.merged_spectrum_qc_overlays import shade_telluric_bands
    hasBands = shade_telluric_bands(panel, 650.0, 1000.0)
    ```
    """
    hasBands = False
    for label, lower, upper in TELLURIC_BANDS_NM:
        if upper <= waveMin or lower >= waveMax:
            continue
        panel.axvspan(lower, upper, color=TELLURIC_COLOUR, alpha=TELLURIC_ALPHA, linewidth=0, zorder=0)
        panel.text(
            (max(lower, waveMin) + min(upper, waveMax)) / 2,
            TELLURIC_LABEL_AXES_Y,
            label,
            transform=panel.get_xaxis_transform(),
            ha="center",
            va="top",
            fontsize=TELLURIC_LABEL_FONT_SIZE,
            color=TELLURIC_COLOUR,
        )
        hasBands = True
    return hasBands


def to_float_array(values: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """*the values of a column as a new float array, with a masked value as NaN and any unit left out*

    **Key Arguments:**

    - ``values`` -- an array, a list, a column with a unit, a masked column or a quantity

    **Return:**

    - ``floats`` -- a new float array. Masked values are NaN

    **Usage:**

    ```python
    from soxspipe.commonutils.merged_spectrum_qc_overlays import to_float_array
    snr = to_float_array(mergedOrders["SNR"])
    ```
    """
    raw = np.ma.asarray(getattr(values, "value", values))
    return np.ma.filled(raw.astype(float), np.nan)


def savgol_smooth(values: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """*smooth a spectrum column with a Savitzky-Golay filter, one run of finite bins at a time*

    The window is ``SAVGOL_WINDOW_FRACTION`` of all the bins, whatever the length of a run, so every run has the same
    velocity width. It is an odd number of at least ``SAVGOL_MIN_WINDOW_BINS``. Each contiguous run of finite bins is
    smoothed on its own, so nothing bridges a gap and no bin next to a gap borrows from the other side. A run shorter
    than the window stays NaN. The input is not changed, and a unit or mask on the column is dropped.

    **Key Arguments:**

    - ``values`` -- the column to smooth: an array, a column with a unit, a masked column or a quantity, in
      ascending wavelength order

    **Return:**

    - ``smoothed`` -- a new float array as long as ``values``. Bins that are not finite, and runs shorter than the
      window, are NaN

    **Usage:**

    ```python
    from soxspipe.commonutils.merged_spectrum_qc_overlays import savgol_smooth
    smoothed = savgol_smooth(mergedOrders["FLUX_COUNTS"])
    ```
    """
    from scipy.signal import savgol_filter

    flux = to_float_array(values)
    smoothed = np.full(flux.shape, np.nan)

    window = max(SAVGOL_MIN_WINDOW_BINS, int(flux.size * SAVGOL_WINDOW_FRACTION))
    window += 1 - window % 2

    # THE START AND STOP INDEX OF EVERY RUN OF FINITE BINS
    isFinite = np.concatenate(([False], np.isfinite(flux), [False]))
    edges = np.flatnonzero(np.diff(isFinite.astype(int)))
    for start, stop in zip(edges[::2], edges[1::2], strict=True):
        if stop - start >= window:
            smoothed[start:stop] = savgol_filter(flux[start:stop], window, SAVGOL_POLYORDER)
    return smoothed


def merged_qc_legend_handles(
    *,
    hasSmoothed: bool,
    hasTellurics: bool,
    hasJoins: bool,
    hasCalibrationSkylines: bool,
    hasOtherSkylines: bool,
    hasMasked: bool,
    hasExcluded: bool = False,
    spectrumColour: str,
    otherSkylineStyle: skyline_style | None = None,
) -> list[Artist]:
    """*the proxy handles for the one legend of the merged-spectrum QC plot, in a fixed order*

    The order is the spectrum, the smoothed spectrum, the telluric bands, the order joins, the calibration skylines,
    the other skylines, the masked cells of the 2D image and its excluded cells. All but the first (the spectrum) are
    present only when the plot shows them.

    **Key Arguments:**

    - ``hasTellurics`` -- did the plot shade any telluric band?
    - ``hasJoins`` -- did the plot mark any order join?
    - ``hasCalibrationSkylines`` -- did the plot mark any calibration skyline?
    - ``hasOtherSkylines`` -- did the plot mark any other skyline?
    - ``hasMasked`` -- does the plot have a 2D image with masked cells?
    - ``hasExcluded`` -- does the plot have a 2D image with cells that the extraction leaves out? Default *False*
    - ``hasSmoothed`` -- did the plot draw a smoothed spectrum?
    - ``spectrumColour`` -- the colour of the raw flux line
    - ``otherSkylineStyle`` -- the style the other skylines are drawn in, if not that of the QC plot. Its colour and
      opacity give the legend handle, which keeps ``LEGEND_LINEWIDTH`` as its width. Default *None*

    **Return:**

    - ``handles`` -- the ``Line2D`` and ``Patch`` handles to pass to ``legend_below_axis``

    **Usage:**

    ```python
    from soxspipe.commonutils.merged_spectrum_qc_overlays import merged_qc_legend_handles
    handles = merged_qc_legend_handles(
        hasSmoothed=True,
        hasTellurics=True,
        hasJoins=False,
        hasCalibrationSkylines=True,
        hasOtherSkylines=True,
        hasMasked=False,
        spectrumColour="#2aa198",
    )
    ```
    """
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    from soxspipe.commonutils.rectified_2d_qc_panel import (
        EXCLUDED_COLOUR,
        EXCLUDED_LEGEND_LABEL,
        MASKED_COLOUR,
        MASKED_LEGEND_LABEL,
    )

    handles = [Line2D([], [], color=spectrumColour, linewidth=1.0, label=SPECTRUM_LEGEND_LABEL)]
    if hasSmoothed:
        handles.append(Line2D([], [], color=SMOOTHED_COLOUR, linewidth=1.0, label=SMOOTHED_LEGEND_LABEL))
    if hasTellurics:
        handles.append(
            Patch(facecolor=TELLURIC_COLOUR, alpha=TELLURIC_ALPHA * 2, linewidth=0, label=TELLURIC_LEGEND_LABEL)
        )
    if hasJoins:
        handles.append(
            Line2D(
                [],
                [],
                color="black",
                linestyle="--",
                linewidth=LEGEND_LINEWIDTH,
                alpha=ORDER_JOIN_ALPHA,
                label=ORDER_JOIN_LEGEND_LABEL,
            )
        )
    if hasCalibrationSkylines:
        handles.append(
            Line2D(
                [],
                [],
                color=CALIBRATION_SKYLINE_COLOUR,
                linewidth=LEGEND_LINEWIDTH,
                alpha=SKYLINE_LEGEND_ALPHA,
                label=CALIBRATION_SKYLINE_LEGEND_LABEL,
            )
        )
    if hasOtherSkylines:
        colour, alpha = (OTHER_SKYLINE_COLOUR, SKYLINE_LEGEND_ALPHA)
        if otherSkylineStyle is not None:
            colour, alpha = otherSkylineStyle.colour, otherSkylineStyle.alpha
        handles.append(
            Line2D(
                [],
                [],
                color=colour,
                linewidth=LEGEND_LINEWIDTH,
                alpha=alpha,
                label=OTHER_SKYLINE_LEGEND_LABEL,
            )
        )
    if hasMasked:
        handles.append(Patch(facecolor=MASKED_COLOUR, label=MASKED_LEGEND_LABEL))
    if hasExcluded:
        handles.append(Patch(facecolor=EXCLUDED_COLOUR, label=EXCLUDED_LEGEND_LABEL))
    return handles
