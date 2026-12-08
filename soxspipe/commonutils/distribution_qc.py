#!/usr/bin/env python
"""
*Shared building blocks of the raw-versus-master pixel-distribution QC plots of the master bias and master dark recipes*

Author
: David Young & Marco Landoni

Date Created
: December 8, 2026
"""

################# GLOBAL IMPORTS ####################

import os

HISTOGRAM_HALF_WIDTH_SIGMA = 5
HISTOGRAM_BINS = 100
# MOST BINS A HISTOGRAM IS WIDENED TO, SO A VERY HOT PIXEL CANNOT MAKE THE PLOT UNREADABLY LARGE
HISTOGRAM_MAX_BINS = 1000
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

    **Usage:**

    ```python
    binEdges = histogram_bin_edges(rawPixels, masterPixels, rawMean, frameRon)
    ```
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


def cover_pixels(binEdges, *pixelSamples):
    """*widen histogram bin edges to hold every plotted pixel, keeping the bin width where the bin limit allows*

    The edges are returned unchanged if every pixel already lies inside them. A tail of outlying pixels adds bins
    of the same width as the core bins, up to `HISTOGRAM_MAX_BINS`; past that limit the bins widen.

    **Key Arguments:**

    - ``binEdges`` -- the strictly increasing bin edges of the core of the distribution
    - ``pixelSamples`` -- the plotted pixel value arrays, each with at least one pixel

    **Return:**

    - ``binEdges`` -- evenly spaced edges that run from at most the lowest to at least the highest pixel

    **Usage:**

    ```python
    binEdges = cover_pixels(coreEdges, rawPixels, masterPixels)
    ```
    """
    import numpy as np

    low = min(binEdges[0], *(float(np.min(pixels)) for pixels in pixelSamples))
    high = max(binEdges[-1], *(float(np.max(pixels)) for pixels in pixelSamples))
    if low == binEdges[0] and high == binEdges[-1]:
        return binEdges

    coreBinWidth = binEdges[1] - binEdges[0]
    binCount = int(np.clip(np.ceil((high - low) / coreBinWidth), HISTOGRAM_BINS, HISTOGRAM_MAX_BINS))
    return np.linspace(low, high, binCount + 1)


def format_statistic(value):
    """*return a statistic to two decimal places, or a dash if it was not measured*

    **Key Arguments:**

    - ``value`` -- the statistic, or *None*

    **Return:**

    - ``cell`` -- the statistic as a string with two decimal places, or a dash for *None*

    **Usage:**

    ```python
    cell = format_statistic(rawRon)
    ```
    """
    return STATS_TABLE_NOT_APPLICABLE if value is None else f"{value:.2f}"


def pixel_summary(rawPixels, masterPixels, kind):
    """*return the mean and median of the plotted raw-frame and master pixels*

    **Key Arguments:**

    - ``rawPixels`` -- the plotted raw-frame pixel values (e-)
    - ``masterPixels`` -- the plotted master-frame pixel values (e-)
    - ``kind`` -- the frame type, `bias` or `dark`, used in the error message and the master's name

    **Return:**

    - ``summary`` -- dictionary with the keys `rawMean`, `rawMedian`, `masterMean` and `masterMedian`

    Raises `ValueError` if either sample has no finite, unmasked pixels. A frame with every pixel masked is
    unusable, so the recipe stops rather than writing a plot of NaN values.

    **Usage:**

    ```python
    summary = pixel_summary(rawPixels, masterPixels, "dark")
    ```
    """
    import numpy as np

    require_pixels((("raw frame", rawPixels), (f"master {kind}", masterPixels)), kind)

    return {
        "rawMean": float(np.mean(rawPixels)),
        "rawMedian": float(np.median(rawPixels)),
        "masterMean": float(np.mean(masterPixels)),
        "masterMedian": float(np.median(masterPixels)),
    }


def stats_table(*rows):
    """*return the statistics table for the plot: the column headers and the rows*

    **Key Arguments:**

    - ``rows`` -- the table rows, each a list of cell strings. See `stats_row`

    **Return:**

    - ``statsTable`` -- dictionary with the keys `columns` and `rows`

    **Usage:**

    ```python
    statsTable = stats_table(stats_row("raw frame", rawMean, rawMedian, frameRon))
    ```
    """
    return {"columns": list(STATS_TABLE_COLUMNS), "rows": [list(row) for row in rows]}


def stats_row(label, mean=None, median=None, ron=None):
    """*return one row of the statistics table, with a dash for each statistic that is not given*

    **Key Arguments:**

    - ``label`` -- the label in the first column
    - ``mean`` -- the mean (e-). Default *None*
    - ``median`` -- the median (e-). Default *None*
    - ``ron`` -- the RON (e-). Default *None*

    **Return:**

    - ``row`` -- the label and three cell strings

    **Usage:**

    ```python
    row = stats_row("RAW RON (QC)", ron=rawRon)
    ```
    """
    return [label, format_statistic(mean), format_statistic(median), format_statistic(ron)]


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


def draw_distribution(ax, rawPixels, masterPixels, summary, kind, arm, limits=(), limitsLabel=None):
    """*draw the filled raw and master histograms, their mean and median lines, and the statistics table onto `ax`*

    Each histogram is a translucent fill in the series colour with no outline. The statistics table sits below the
    x-axis label, in axes coordinates, so it stays inside a figure saved with `bbox_inches="tight"`.

    **Key Arguments:**

    - ``ax`` -- the matplotlib axes to draw on
    - ``rawPixels`` -- the plotted raw-frame pixel values (e-)
    - ``masterPixels`` -- the plotted master-frame pixel values (e-)
    - ``summary`` -- the plot summary, with the keys `rawMean`, `rawMedian`, `masterMean`, `masterMedian`,
      `binEdges` and `statsTable`
    - ``kind`` -- the frame type, `bias` or `dark`, used in the legend and the title
    - ``arm`` -- the arm name, used in the title
    - ``limits`` -- flux values to mark with a vertical dashed grey line, such as clipping limits. Default none
    - ``limitsLabel`` -- the one legend entry for all of the `limits` lines. Default *None*, for no entry

    **Usage:**

    ```python
    fig, ax = plt.subplots()
    draw_distribution(ax, rawPixels, masterPixels, summary, "bias", "VIS")
    ```
    """
    series = (
        ("raw frame (earliest by MJD-OBS)", rawPixels, summary["rawMean"], summary["rawMedian"], RAW_SERIES_COLOUR),
        (f"master {kind}", masterPixels, summary["masterMean"], summary["masterMedian"], MASTER_SERIES_COLOUR),
    )
    for label, pixels, mean, median, colour in series:
        ax.hist(
            pixels,
            bins=summary["binEdges"],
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
    ax.set_title(f"{arm} {kind} pixel-flux distribution (solid: mean, dotted: median)", fontsize=9)
    ax.legend(fontsize=8, loc="upper right")

    table = ax.table(
        cellText=summary["statsTable"]["rows"],
        colLabels=summary["statsTable"]["columns"],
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


def register_distribution_plot(recipe, productPath, kind, draw):
    """*save the distribution plot in the QC directory and register it as a QC product of the recipe*

    **Key Arguments:**

    - ``recipe`` -- the recipe, which supplies `qcDir`, `arm` and `add_product`
    - ``productPath`` -- the path of the master product, used to name the plot
    - ``kind`` -- the frame type, `bias` or `dark`, used in the file name, the product label and the description
    - ``draw`` -- a function that takes the matplotlib axes and draws the plot onto them

    **Return:**

    - ``filePath`` -- the path to the PDF plot

    **Usage:**

    ```python
    filePath = register_distribution_plot(self, productPath, "dark", lambda ax: draw(ax))
    ```
    """
    from soxspipe.commonutils.toolkit import utcnow_string

    filename = os.path.basename(productPath).replace(".fits", f"_{kind.upper()}_DISTRIBUTION_QC_PLOT.pdf")
    filePath = save_distribution_plot(os.path.join(recipe.qcDir, filename), draw)

    recipe.add_product(
        productLabel=f"{kind.upper()}_DISTRIBUTION_QC_PLOT",
        fileName=filename,
        filePath=filePath,
        productDesc=f"{recipe.arm} raw vs master {kind} pixel-flux distribution",
        reductionDateUtc=utcnow_string(),
        fileType="PDF",
        label="QC",
    )

    return filePath
