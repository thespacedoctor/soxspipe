# soxs_mdark

:::{include} ./descriptions/soxs_mdark.inc
:::


## Input

:::{include} ./inputs/soxs_mdark.inc
:::

:::{include} ./static_files/soxs_mdark.inc
:::


## Parameters

:::{include} parameters/soxs_mdark.inc
:::


## Method

The raw dark frames are stacked together (using the [`clip_and_stack`](../utils/clip_and_stack.md) utility) into master-dark frames and, in the process, clipping rogue pixels from the individual raw frames and reducing the read-noise contribution. The algorithm used in the `soxs_mdark` recipe is shown in {numref}`soxs_mdark_diagram`.

:::{figure-md} soxs_mdark_diagram
![](soxs_mdark.png){width=600px}

The soxs-mdark recipe algorithm.
:::

### Pixel distribution QC plot

The recipe writes `<product stem>_DARK_DISTRIBUTION_QC_PLOT.pdf` in the QC directory and lists it in the products table with file type `PDF` and label `QC`. The plot shows the pixel flux (in electrons) of the earliest raw dark frame and of the master dark on the same axes, with the mean as a solid line and the median as a dotted line. A table below the plot lists the mean, median and RON of the two frames, the `RAW RON` QC and the `MDARK MEDIAN` QC. A dash marks a value that is not a pixel statistic of the plotted frame.

The histogram is centred on the clipped mean of the raw frame and, like the master bias plot, spans five frame RON on each side. The range grows to hold every plotted pixel, so hot pixels stay on the axes. Two dashed lines mark the limits at which the recipe clips the earliest raw frame (`frame-clipping-sigma`); the recipe masks pixels beyond the limits of each raw frame before it stacks the frames. The plot marks only the limits of the earliest raw frame. It does not mark the clip that the recipe applies after stacking (`stacked-clipping-sigma`). The plot shows every pixel of the raw frame that its bad-pixel mask does not flag, so it includes the pixels the clip masks. If the raw frame or the master dark has no finite, unmasked pixels, the recipe stops with an error.

### Master dark read noise (NIR)

The `MASTER RON` QC of a NIR master dark is the median absolute deviation (MAD) of the differences between each pixel and its neighbour in the next column, multiplied by 1.4826 and divided by $\sqrt{2}$. The recipe leaves out a pair that holds a masked pixel. The acceptable range is [0,15] $e^{-}$.

A NIR master dark has a smooth gradient of dark signal across the frame. The differences between neighbours cancel it, so the value is the pixel noise of the stacked frame. The standard deviation of the whole frame measures the gradient as well. For the 3600 s SOXS master dark `20260112T193924_NIR_3_MDARK_3600_0S_SOXS`, built with the current recipe, it gives 19.1 $e^{-}$ against a pixel noise of 10.5 $e^{-}$. The QC of the UVB and VIS arms stays the standard deviation of the unmasked pixels.

### Read noise cross-check (NIR)

The `RAW RON` QC of a NIR master dark is a quality-control value only. No later recipe takes its read noise from it. The recipe compares `RAW RON` with the value of the `read-noise-by-ndsamples` table at the `ESO DET NDSAMPLES` of the master dark (see [prepare frames](../utils/prepare_frames.md)). If the two differ by more than 20% of the table value, the recipe writes a warning to the log. The check does not change the QC flag or the product. It does not run if the master dark has no usable `ESO DET NDSAMPLES`, and it does not run for X-Shooter, UVB or VIS.

## Output

:::{include} output/soxs_mdark.inc
:::



## QC Metrics


:::{include} qcs/soxs_mdark.inc
:::


## Recipe API

:::{autodoc2-object} soxspipe.recipes.soxs_mdark.soxs_mdark
:::
