# soxs_mflat

:::{include} ./descriptions/soxs_mflat.inc
:::


## Input


:::{include} ./inputs/soxs_mflat.inc
:::

:::{include} ./static_files/soxs_mflat.inc
:::




## Parameters


:::{include} parameters/soxs_mflat.inc
:::

## Method

The algorithm used in the `soxs_mflat` recipe is shown in {numref}`soxs_mflat_diagram`.

:::{figure-md} soxs_mflat_diagram
![](soxs_mflat.png){width=600px}

The `soxs_mflat` recipe algorithm. At the top of the diagram, NIR input data is found on the right and VIS on the left. 
:::

The individual flat field frames have bias and dark signatures removed using the [`detrend`](../utils/detrend.md) utility.

### Dropping saturated VIS lamp flats

A saturated lamp flat puts a flat plateau at the ADC ceiling into the stacked master flat. The normalised flat is then much too low over the blaze peak of the brightest orders, and a spectrum flat-fielded with it comes out too bright. For SOXS VIS, the recipe therefore checks each lamp flat (QTH or DOME) before it normalises the flats:

1. A raw pixel is saturated when its raw value, before bias subtraction, is at or above the VIS `saturation` level in the detector parameters file (65535 ADU, the 16-bit ADC ceiling). See [`prepare_frames`](../utils/prepare_frames.md).
2. A pixel is in the order when it is within half the slit length (`slit_length`, in units of `slit-step-arcsec`) of an order centre in the order table.
3. A flat with more than 200 saturated in-order pixels is left out of the stack. The recipe logs a warning that names the frame and its count. A flat with 200 or fewer is kept: a small bright spot seen in some flats holds at most 149 such pixels.
4. When flats were left out and fewer than 5 are left (the fewest frames of a SOXS flat set), the recipe fails with a message such as `4 of 5 flats saturated (more than 200 saturated in-order pixels); too few left to build the master flat (1 left, at least 5 needed)`. The reducer then uses another master flat of the same setup for the recipes that need one, as it does for any failed master flat.

The rule does not apply to NIR, whose detector has no hard ceiling (the up-the-ramp fit compresses values above about 40000 to 45000 ADU), or to X-Shooter. The `N SATURATED FLATS` and `N SATURATED ORDER PIX` QCs report the result.

### Normalising Exposure Levels in Individual Flat Frames

Once calibrated, exposure levels in the individual flat frames are normalised, as the total illumination varies from frame to frame. The individual frame exposure levels are calculated in two stages.

In the first stage, the mean inner-order pixel value across the frame is used as a first approximation of an individual frame's exposure level. To calculate this mean value, the order locations identify a curved slice N pixels wide centred on each order centre, and bad pixels are masked (see {numref}`soxs_mflat_normalise_1`). The collected inner-order pixel values are then sigma-clipped to exclude outlying values, and a mean value is calculated.

:::{figure-md} soxs_mflat_normalise_1
![image-20240924114204481](../_images/image-20240924114204481.png){width=600px}

The inner regions of the echelle orders are used to calculate a mean exposure level for the individual flats.
:::

In a first attempt to normalise the exposure levels of individual frames, they are divided by their mean inner-order pixel value. These normalised flat frames are combined using the [`clip_and_stack`](../utils/clip_and_stack.md) utility to create a first-pass master-flat frame.

The second stage divides each original dark and bias-subtracted flat frame by this first-pass master flat (see {numref}`soxs_mflat_normalise_2`). This removes the typical cross-plane illumination. So now, the mean inner-order pixel value across the frame will better estimate each frame's intrinsic exposure level.

:::{figure-md} soxs_mflat_normalise_2
![image-20240924114517126](../_images/image-20240924114517126.png){width=600px}

An individual flat frame divided by the first-pass master flat.
:::

On this frame, the mean inner-order pixel value is calculated again, and the original dark and bias-subtracted flat is re-normalised by being divided by this accurate measurement of its intrinsic exposure level.

### Building a Final Master-Flat Frame

These re-normalised flats are then combined for a second time into a master-flat frame.

:::{figure-md} soxs_mflat_master
![image-20240924114854412](../_images/image-20240924114854412.png){width=600px}

A master-flat frame for Xshooter NIR.
:::

Finally, order edges are located with the [`detect_order_edges`](../utils/detect_order_edges.md) utility, and the inter-order area pixel value is set to 1. 

Low-sensitivity pixels are flagged and added to the bad-pixel map, and the final master-flat frame is written to disk.

### UV Master Flat Frame Stitching

As the UV-VIS uses a combination of D-lamp and QTH-lamp flat sets, a further step is required to stitch the best orders from each of these master flats together into a dual-lamp master flat (see {numref}`soxs_mflat_ubv_stitching`).

:::{figure-md} soxs_mflat_ubv_stitching
![](stitch_uv_mflats.png){width=600px}

The algorithm used to stitch together master flat frames from the UVB D- and QTH lamps to form a single flat frame covering the entire UVB wavelength range.
:::



For both the D-Lamp and QTH-Lamp master flat frames, we have the number of pixel positions that contributed to the final order-edge fit for each order. We use these numbers to decide which orders to slice and stitch from the D-Lamp to the QTH-Lamp master flat frame. 

With a crossover order now selected, the median flux from a square window at the centre of this order in both D- and QTH frames is measured. Using the ratio of these fluxes, the D-Lamp frame is scaled to the QTH-Lamp frame.

From the upper order-edge polynomial for the D-Lamp, we define a curved, intra-order line 5 pixels above the upper edge of the crossover order selected previously. This line is used to slice and stitch the D-Lamp and QTH-Lamp orders together. This process is done on the flux images, error maps and bad-pixel maps. Typically, the bluest orders from the D-Lamp will be selected, with the remaining orders coming from the QTH-Lamp.

Finally, the combined normalised frames for the D and QTH lamps are stacked to obtain a good flux level in each order. This stacked frame is used to re-detect the order edges (the resulting order table is used going forward).


## Output

:::{include} output/soxs_mflat.inc
:::

## QC Metrics



:::{include} qcs/soxs_mflat.inc
:::

:::{figure-md} soxs_mflat_qc_fig
![image-20260414112522708](../_images/image-20260414112522708.png){width=500px}

A QC plot resulting from the `soxs_mflat` recipe (SOXS NIR). The top panel shows the upper and lower-order edge detections registered in the individual cross-dispersion slices in a SOXS NIR flat frame. The bottom panel shows the global polynomial fits to the upper and lower-order edges, with the area between the fits filled with different colours to reveal the unique echelle orders across the detector plane.
:::



## Recipe API

:::{autodoc2-object} soxspipe.recipes.soxs_mflat.soxs_mflat
:::
