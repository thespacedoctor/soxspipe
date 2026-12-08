#!/usr/bin/env python
"""
*Shared building blocks of the raw-versus-master pixel-distribution QC plots of the master bias and master dark recipes*

Author
: David Young & Marco Landoni

Date Created
: December 8, 2026
"""

################# GLOBAL IMPORTS ####################

HISTOGRAM_HALF_WIDTH_SIGMA = 5
HISTOGRAM_BINS = 100
# HALF-WIDTH (e-) OF THE HISTOGRAM RANGE WHEN EVERY PLOTTED PIXEL HAS THE SAME VALUE
HISTOGRAM_FLAT_HALF_WIDTH = 0.5
RAW_SERIES_COLOUR = "C0"
MASTER_SERIES_COLOUR = "C1"
LIMIT_COLOUR = "0.4"
# OPACITY OF THE FILLED HISTOGRAMS, LOW ENOUGH FOR THE OVERLAP OF THE TWO SERIES TO SHOW
HISTOGRAM_FILL_ALPHA = 0.4
STATS_TABLE_FONT_SIZE = 7
STATS_TABLE_EDGE_COLOUR = "0.8"
STATS_TABLE_EDGE_WIDTH = 0.4
# LEFT PADDING OF THE LABEL COLUMN, AS A FRACTION OF THE CELL WIDTH
STATS_TABLE_LABEL_PAD = 0.04
# TABLE POSITION IN AXES COORDINATES (LEFT, BOTTOM, WIDTH, HEIGHT): BELOW THE AXES AND THE X-AXIS LABEL
STATS_TABLE_BBOX = (0.0, -0.45, 1.0, 0.28)
STATS_TABLE_COLUMNS = ("", "mean (e-)", "median (e-)", "RON (e-)")
STATS_TABLE_NOT_APPLICABLE = "—"


def finite_unmasked_pixels(data, *masks):
    """*return the finite pixel values that no mask flags*

    **Key Arguments:**

    - ``data`` -- the pixel array
    - ``masks`` -- any number of boolean masks the same shape as `data` (`True` = exclude). `None` masks are skipped

    **Return:**

    - ``pixels`` -- 1D array of the finite, unmasked pixel values

    **Usage:**

    ```python
    pixels = finite_unmasked_pixels(frame.data, frame.mask, badPixelMask)
    ```
    """
    import numpy as np

    data = np.asarray(data)
    keep = np.isfinite(data)
    for mask in masks:
        if mask is not None:
            keep &= ~np.asarray(mask, dtype=bool)

    return data[keep]


def require_pixels(samples, plotName):
    """*raise a clear error if any plotted sample has no pixels*

    **Key Arguments:**

    - ``samples`` -- pairs of (name, pixel array) to check
    - ``plotName`` -- the name of the plot, used in the error message

    Raises `ValueError` for the first sample with no pixels. A frame with every pixel masked is unusable, so the
    recipe stops rather than writing a plot of NaN values.

    **Usage:**

    ```python
    require_pixels((("raw frame", rawPixels), ("master dark", masterPixels)), "dark")
    ```
    """
    for name, pixels in samples:
        if len(pixels) == 0:
            raise ValueError(
                f"The {name} has no finite, unmasked pixels to plot in the {plotName} distribution QC plot"
            )


def histogram_bin_edges(rawPixels, masterPixels, centre, frameRon):
    """*return the histogram bin edges: the centre plus or minus five frame RONs*

    If the frame RON is zero or not finite, the edges span the range of all plotted pixels instead.

    **Key Arguments:**

    - ``rawPixels`` -- the plotted raw-frame pixel values
    - ``masterPixels`` -- the plotted master-frame pixel values
    - ``centre`` -- the flux level to centre the histogram on
    - ``frameRon`` -- the RON of the plotted raw frame

    **Return:**

    - ``binEdges`` -- `HISTOGRAM_BINS + 1` strictly increasing bin edges
    """
    import numpy as np

    if np.isfinite(frameRon) and frameRon > 0:
        low = centre - HISTOGRAM_HALF_WIDTH_SIGMA * frameRon
        high = centre + HISTOGRAM_HALF_WIDTH_SIGMA * frameRon
    else:
        allPixels = np.concatenate([rawPixels, masterPixels])
        low, high = float(np.min(allPixels)), float(np.max(allPixels))
        if low == high:
            low, high = low - HISTOGRAM_FLAT_HALF_WIDTH, high + HISTOGRAM_FLAT_HALF_WIDTH

    return np.linspace(low, high, HISTOGRAM_BINS + 1)


def format_statistic(value):
    """*return a statistic to two decimal places, or a dash if it was not measured*

    **Key Arguments:**

    - ``value`` -- the statistic, or *None*
    """
    return STATS_TABLE_NOT_APPLICABLE if value is None else f"{value:.2f}"


def _style_stats_table(table):
    """*apply the house style to the statistics table: thin grey edges, a bold header and a left-aligned label column*

    **Key Arguments:**

    - ``table`` -- the `matplotlib.table.Table` to style in place
    """
    table.auto_set_font_size(False)
    for (rowIndex, columnIndex), cell in table.get_celld().items():
        cell.set_fontsize(STATS_TABLE_FONT_SIZE)
        cell.set_edgecolor(STATS_TABLE_EDGE_COLOUR)
        cell.set_linewidth(STATS_TABLE_EDGE_WIDTH)
        if rowIndex == 0:
            cell.set_text_props(fontweight="bold")
        if columnIndex == 0:
            cell.set_text_props(ha="left")
            cell.PAD = STATS_TABLE_LABEL_PAD


def draw_distribution(ax, series, binEdges, statsTable, title, limits=(), limitsLabel=None):
    """*draw the filled raw and master histograms, their mean and median lines, and the statistics table onto `ax`*

    Each histogram is a translucent fill in the series colour with no outline. The statistics table sits below the
    x-axis label, in axes coordinates, so it stays inside a figure saved with `bbox_inches="tight"`.

    **Key Arguments:**

    - ``ax`` -- the matplotlib axes to draw on
    - ``series`` -- one (label, pixels, mean, median, colour) tuple for each histogram
    - ``binEdges`` -- the histogram bin edges
    - ``statsTable`` -- the dictionary with the table `columns` and `rows`
    - ``title`` -- the title of the plot
    - ``limits`` -- flux values to mark with a vertical dashed grey line, such as clipping limits. Default none
    - ``limitsLabel`` -- the one legend entry for all of the `limits` lines. Default *None*, for no entry

    **Usage:**

    ```python
    fig, ax = plt.subplots()
    draw_distribution(ax, series, summary["binEdges"], summary["statsTable"], "VIS bias pixel-flux distribution")
    ```
    """
    for label, pixels, mean, median, colour in series:
        ax.hist(
            pixels,
            bins=binEdges,
            histtype="stepfilled",
            color=colour,
            alpha=HISTOGRAM_FILL_ALPHA,
            linewidth=0,
            label=label,
        )
        ax.axvline(mean, color=colour, linestyle="-", linewidth=0.8)
        ax.axvline(median, color=colour, linestyle=":", linewidth=0.8)

    for index, limit in enumerate(limits):
        ax.axvline(
            limit,
            color=LIMIT_COLOUR,
            linestyle="--",
            linewidth=0.8,
            label=limitsLabel if index == 0 else None,
        )

    ax.set_yscale("log")
    ax.set_xlabel("flux (e-)")
    ax.set_ylabel("pixel count")
    ax.set_title(title, fontsize=9)
    ax.legend(fontsize=8, loc="upper right")

    table = ax.table(
        cellText=statsTable["rows"],
        colLabels=statsTable["columns"],
        cellLoc="right",
        colLoc="right",
        bbox=STATS_TABLE_BBOX,
    )
    _style_stats_table(table)


def save_distribution_plot(filePath, draw):
    """*draw a distribution plot on fresh axes and save it as a QC PDF, closing the figure whatever happens*

    **Key Arguments:**

    - ``filePath`` -- the path to save the PDF to
    - ``draw`` -- a function that takes the matplotlib axes and draws the plot onto them

    **Return:**

    - ``filePath`` -- the path the plot was saved to
    """
    import matplotlib.pyplot as plt

    from soxspipe.commonutils.toolkit import save_qc_plot

    fig, ax = plt.subplots()
    try:
        draw(ax)
        save_qc_plot(filePath, dpi=None, figure=fig)
    finally:
        plt.close(fig)

    return filePath
