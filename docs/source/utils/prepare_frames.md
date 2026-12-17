# prepare_frames

The purpose of [`prepare_frames`](#soxspipe.recipes.base_recipe.base_recipe.prepare_frames) is to prepare the raw SOXS frames for data reduction by trimming the overscan regions, converting the data count unit to electrons and assigning an initial error map and bad-pixel maps.

:::{figure-md} prepare_frame_util
![](prepare_frame.png){width=600px}

This is the algorithm used to prepare raw frames for data reduction.
:::

**1. Trim Overscan**

The first thing we need to do is trim off the overscan area of the image. The science-pixel regions for the detectors are read from the detector parameters file.

**Saturated pixels.** The science and standard-star recipes (`soxs_stare`, `soxs_nod`, `soxs_offset` and their standard-star versions) then find the saturated pixels of each raw frame, in ADU, before the gain correction. A pixel is saturated when its value is at or above the `saturation` level of the arm in the detector parameters file:

- SOXS VIS: 65535 ADU, the ceiling of the ADC.
- SOXS NIR: 45000 ADU. The NIR detector has no hard ceiling. Above about 40000 to 45000 ADU the up-the-ramp fit compresses the values, and in the core of a strongly saturated pixel group it returns a wrong value near 0 (a "hole"). The NIR detector parameters set `saturation-holes`, so these holes are saturated too. A hole is below 10% of the level and below 10% of the brightest pixel next to it. The first hole of a group touches a saturated pixel, and the median of its 8 neighbours is at least 40% of the level. Low pixels joined to it are holes too. Sky beside a saturated pixel and a dead pixel away from saturation are not holes.
- X-Shooter: the `saturation` levels of `xsh_detector_parameters.yaml` (UVB 65000 ADU, VIS 65535 ADU, NIR 200000 ADU), with no holes.

The saturated pixels are added to the bad-pixel mask, so sky modelling and optimal extraction do not use them. The mask does not recover the lost flux: the extraction keeps only the flux of the unsaturated wings. Two QCs report the damage:

- `N SATURATED PIXELS`: the number of saturated pixels in the most saturated raw frame of the spectrum. Information only.
- `N SATURATED TRACE`: the number of dispersion pixels whose object trace holds a saturated pixel. The trace is the slit within 3 arcsec of the fitted object centre (the slit centre when no object was found), and only pixels inside the `WLMIN`-`WLMAX` window of their order count. A nod or offset recipe counts the saturated pixels of every raw frame in each extraction and keeps the largest count. A count of 10 or more separates a saturated trace from a cosmic-ray hit. A standard-star recipe (`soxs_stare`, `soxs_nod` or `soxs_offset` reducing a standard star) fails at 10 or more, through the `n-saturated-trace` range `[-1, 10]` in the `qc-acceptable-ranges` of every arm. A science recipe does not fail: at 10 or more it logs a warning that names the frame and the count, because the flux in the core of the trace is lost.

`soxs_mflat` writes `N SATURATED PIXELS` too, for information only. It does not mask the pixels. On SOXS VIS it keeps the saturated pixels of each lamp flat, leaves a flat with more than 200 saturated in-order pixels out of the stack, and fails when fewer than 5 flats are left (see [`soxs_mflat`](../recipes/soxs_mflat.md)).

On SOXS NIR, `soxs_disp_solution` and `soxs_spatial_solution` also find the saturated pixels of each raw arc frame. They do not mask the pixels. They drop the arc lines with a saturated core (see [`create_dispersion_map`](./create_dispersion_map.md)).

**2. ADU to Electrons**

Next, the pixel data is converted from ADU to electron counts by multiplying each pixel value in the raw frame by the detector gain (the gain is read in units of electrons/ADU).

$$\rm{electron\ count} = \rm{adu\ count} \times \rm{gain}$$

**3. Generating an Uncertainty Map**

Next, an uncertainty map is generated for the raw image and added as the 'ERR' extension of the image.

For each pixel, the uncertainty is the square root of the variance:

$$\rm{error} = \sqrt{\frac{\max(\rm{electron\ count}, 0) + \rm{readnoise}^2}{\rm{NDIT}}}$$

A bias frame has the read noise only, so its error is $\rm{readnoise} / \sqrt{\rm{NDIT}}$.

NDIT is the number of integrations in the file (`ESO DET NDIT`). A raw NIR file is the mean of its NDIT integrations, so its variance is the variance of one integration divided by NDIT. A frame with no NDIT card, such as a VIS or X-Shooter UVB frame, is one integration (NDIT is 1). The same is true for a card that is not a whole number from 1 to 10000, and the recipe writes a warning. X-Shooter NIR frames carry the same card, so those with an NDIT above 1 change in the same way. The read noise is the value for one integration. Stacking and flux calibration need no NDIT term, because the error of each prepared frame already includes it. The sky-fit weights of the stare sky subtraction and the sky-line SNR gate of the skyline tuning divide the noise model by NDIT in the same way.

**Read noise of SOXS NIR frames.** For a SOXS NIR frame, the read noise comes from the number of up-the-ramp samples in the frame (`ESO DET NDSAMPLES`). The table `read-noise-by-ndsamples` in `soxs_detector_parameters.yaml` gives the read noise in $e^{-}$ at 2, 4, 7, 10, 39, 77 and 128 samples, from 17.50 $e^{-}$ at 2 samples to 7.55 $e^{-}$ at 128 samples. The recipe interpolates linearly in log(NDSAMPLES) between these points. It does this for each frame, in nod and stare mode, with or without a master dark in the SOF. The `QC RAW RON` of a master dark does not set the read noise.

The recipe uses the fallback `ron` of the NIR detector parameters (7.55 $e^{-}$, the 128-sample value) and writes a warning for a frame with no `ESO DET NDSAMPLES` card, or with a value that is not a whole number inside the range of the table (2 to 128). If the raw frames of a SOF have different sample counts, the recipe uses the largest read noise and writes a warning. The table is a single set of values and does not follow two effects that the yaml file lists: a night-to-night scatter of about ±15% at 128 samples, and a drift of about +20% at 2 to 10 samples between 2025-09 and 2026-10.

**Read noise of X-Shooter NIR frames.** An X-Shooter NIR frame has a table in the same form, `read-noise-by-ndsamples` in `xsh_detector_parameters.yaml`. It gives the read noise at 8, 10, 13, 40, 91, 128, 181, 361 and 903 samples: 17.91 $e^{-}$ at 8 samples, 5.96 $e^{-}$ at 361 samples and 6.60 $e^{-}$ at 903 samples. The recipe interpolates in the same way as for SOXS.

A recipe uses the table when its SOF names no master dark (`MASTER_DARK_NIR`), and a nodding recipe always uses it, because it ignores the dark. This includes `soxs_mdark` itself, whose uncertainty map now uses the table, and a `soxs_mflat` or `soxs_order_centres` run without a master dark. A stare SOF with a master dark takes the `QC RAW RON` of the dark, as before.

The fallback `ron` is 6.75 $e^{-}$, the 128-sample value. A frame of 2 to 7 samples (a DIT under 5 s) or of more than 903 samples (a DIT over 600 s) is outside the table. It takes the fallback, and the recipe writes a warning.

The values come from 9 sets of 3 raw darks. The 903-sample set was taken in 2021, the others in 2019. The values include the dark-current shot noise, which these frames do not let you separate.

UVB and VIS frames do not use this table.

**Read noise of SOXS VIS science frames.** A science recipe (`soxs_stare`, `soxs_nod`, `soxs_offset` and their standard-star versions) measures the read noise of each raw VIS science frame from its own prescan. The prescan is the strip of unexposed columns 8 to 45 of the raw frame (rows 50 to 4045; the `prescan-pixels` key in `soxs_detector_parameters.yaml`). The recipe measures it before it trims the frame. The read noise is the standard deviation of the prescan pixels, in ADU, times the gain. The recipe first removes pixels more than 4 standard deviations from the median, so cosmic rays in the prescan do not bias the value. Bias, dark and lamp frames in the SOF of a science recipe are not science frames. They keep the read noise of the master bias.

The recipe uses this value, in place of the `QC RAW RON` of the master bias, in the uncertainty map of that frame. A night frame can have more read noise than the morning master bias (for example 5.1 $e^{-}$ against 3.8 $e^{-}$), and the old uncertainty was then too small. The frame keeps the value in its header as `ESO QC SCI RON`. When the recipe stacks frames, the stack carries the root mean square of the values of its frames. Each later step reads the value from the frame it works on:

- The bias-pedestal correction of the photon noise uses it.
- The sky fit uses $\sqrt{r_{\rm science}^2 + r_{\rm bias}^2 / N}$, where $r_{\rm bias}$ is the single-frame read noise of the master bias and $N$ is the number of frames the master bias combined.
- The sky-line signal-to-noise of the extraction uses it.

The recipe writes the value to the product headers as the `QC SCI RON` keyword, in $e^{-}$, and to the QC table. A reduction that extracts each frame on its own writes the value of that frame to each product. A nod or offset cycle writes the value of its A−B difference, $\sqrt{r_A^2 + r_B^2}$. The stacked spectrum of several cycles, and the combined spectrum of a nod reduced as stare, write the root mean square of the values that went into them.

The recipe writes a warning, and uses the read noise of the master bias for that frame, if the prescan is missing from the frame or if its scatter is not a positive number. The frame then has no `QC SCI RON` keyword.

The calibration recipes, the NIR arm and X-Shooter do not use the prescan. They keep the read noise that the master bias or the sample-count table gives.

<!-- **Bitmap Extension**

The appropriate bitmap extension is selected and simply added as the 'FLAG' extension of the frame. -->

**4. Bad Pixel Mask**

The default detector bitmap is read from the static calibration suite and converted to a boolean mask, with values >0 becoming TRUE to indicate these pixels must be masked. All other values are set to FALSE. This map is added as the 'QUAL' extension of the image. 

**The SOXS maps.** SOXS ships one NIR map and one VIS map, used for every date. The VIS map comes in three binnings (1x1, 2x1 and 2x2). The maps flag two kinds of pixel:

- Hot pixels, which have a high dark rate: at least 0.5 e-/s in the NIR and above 100 e-/hr in the VIS.
- Low-response pixels, which read well below their neighbours in a lamp flat: below 70% in the NIR and below 80% in the VIS.

| Map | Hot | Low response | Flagged pixels |
| -- | -- | -- | -- |
| NIR | 462 | 398 | 819 |
| VIS 1x1 | 2 | 2 | 4 |
| VIS 2x1 and 2x2 | 2 | 1 | 3 |

A pixel can be both hot and low. A pixel of a binned VIS map is bad when any 1x1 pixel under it is bad.

A NIR pixel is flagged only when it is bad on both nights of a period, in most of the periods between detector warm-ups. The same rule applies to the low-response VIS pixels. The VIS hot pixels come from a single night, because the archive holds only one night of VIS darks.

The header of each map gives the thresholds, the input nights and the build date. The `REASON` image of the file gives the reason for each flagged pixel (1 hot, 4 low response, 5 both). The recipes read only the first image and ignore `REASON`. The script `tools/build_soxs_bad_pixel_maps.py` rebuilds the maps from the raw archive.

Finally, the prepared frames are saved into an intermediate frames location with the prefix `pre_`.

Viewing the image in DS9 (using the command `ds9 -multiframe -tile columns pre_filename.fits` to show all extensions as tiled frames), we can see the 'FLUX', 'QUAL' and 'ERR' extensions are now all present.

:::{figure-md} image_extensions
![image-20240910102057203](../_images/image-20240910102057203.png){width=600px} 

Each prepared frame has data (FLUX), bad-pixel mask (QUAL) and uncertainty map (ERR) extensions. 
:::

## Recipe API

:::{autodoc2-object} soxspipe.recipes.base_recipe.base_recipe.prepare_frames
:::

