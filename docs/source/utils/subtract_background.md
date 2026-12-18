# subtract_background

The [`subtract_background`](#soxspipe.commonutils.subtract_background) utility fits, models and removes the background scattered light within an image.

Here's the workflow for subtracting a frame's background:

:::{figure-md} subtract_background_util
![](subtract_background.png){width=600px}

The algorithm fits, models, and subtracts the scattered background light from an image.
:::


{numref}`raw_frame_with_background_light` shows an example frame with background scattered light present. The first task of the utility is to use the order location table to mask pixels within the echelle orders and the locations of bad pixels (see {numref}`raw_frame_with_background_light_masked`).


:::{figure-md} raw_frame_with_background_light
![image-20240920135732439](../_images/image-20240920135732439.png){width=600px}

An example NIR lamp flat frame containing scattered background light.
:::

:::{figure-md} raw_frame_with_background_light_masked
![image-20240920140302799](../_images/image-20240920140302799.png){width=600px}

The NIR lamp flat now with inter-order and bad pixels masked.
:::

A bspline is fitted to the unmasked fluxes of each line of pixels in the masked frame, to model the shape of the scattered background light along the entire line (including the masked regions). See {numref}`background_spline`. The direction of the fit depends on the frame:

- **SOXS VIS and X-Shooter:** each detector row is fitted. The rows cross the orders. The outer 20 pixels of the frame are set to zero and are part of the fit.
- **SOXS NIR master flats:** each detector column is fitted, because the NIR orders run along the rows. The outer 20 pixels of the frame are left out of the fit and take the value of the nearest fitted column or pixel.
- **SOXS NIR science frames:** each detector row is fitted, with the border set to zero, as for SOXS VIS. These rows run along the NIR orders.

If you rebuild a SOXS NIR master flat that was made before this fit ran across the orders, also rebuild the response that was made with it. The pipeline does not check for a mix of old and new.

:::{figure-md} background_spline
![image-20240920140729800](../_images/image-20240920140729800.png){width=600px}

The red points are the unmasked data located along a single column in the masked frame. The blue line is the bspline fitted to the data, providing a model for the scattered background light contaminating the inter-order regions. The frame in this instance is a master flat frame.
:::


A Gaussian filter is applied to the image to remove the structure resulting from bad row fits, and finally, the modelled background image is subtracted from the original frame. 


:::{figure-md} background_iamge_blurred
![image-20240920135302518](../_images/image-20240920135302518.png){width=600px}

The final image of the model background scattered light, which is then subtracted from the original data frame. The frame in this instance is a master flat frame. 
:::



### Utility API



	:::{autodoc2-object} soxspipe.commonutils.subtract_background.subtract_background
	:::
