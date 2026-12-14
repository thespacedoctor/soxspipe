# soxs_stare

:::{include} ./descriptions/soxs_stare.inc
:::


## Input



:::{include} ./inputs/soxs_stare.inc
:::

:::{include} ./static_files/soxs_stare.inc
:::



## Parameters

:::{include} parameters/soxs_stare.inc
:::

## Method

The algorithm used in the `soxs_stare` and `soxs_stare_std` recipes is shown in {numref}`soxs_stare_diagram`.


:::{figure-md} soxs_stare_diagram
![](soxs_stare.png){width=600px}

The `soxs_stare`/`soxs_stare_std` recipe algorithm. At the top of the diagram, NIR input data is found on the right and VIS on the left. 
:::

A stare SOF holds all the frames of one observation block (OB) and arm that share the same slit, binning, readout speed and exposure time. The `stack_before_extraction` setting (default `True`) controls how the recipe treats them. The `--no-stack` command-line option overrides the setting for one run (see [Extract each frame with `--no-stack`](#extract-each-frame-with-no-stack)).

- When `stack_before_extraction` is `True` and the SOF has more than one object frame, a call to [`clip_and_stack`](../utils/clip_and_stack.md) combines the frames into a single frame. The stack is a sigma-clipped mean, so its counts are on the same scale as one frame. It carries the header of the first frame (the exposure time of one exposure, and the airmass and `DATE-OBS` of the first frame). Flux calibration and the response curve divide the counts by that exposure time, so all stacked frames must have the same exposure time; if they do not, the recipe stops with an error that names each frame and its exposure time. Flux calibration and the response curve of a standard star do not use that airmass: they use the mean airmass of all the stacked frames (see [`flux_calibration`](../utils/flux_calibration.md)). The product header lists every raw frame of the SOF.

  The stacked frame is detrended using the [`detrend`](../utils/detrend.md), optionally dividing by a master flat field and fitting and removing the background scattered light. The sky-flux is modelled and removed using the `subtract_sky` util, and finally, the object is optimally extracted once using the [`horne_extraction`](../utils/horne_extraction.md) utility. The recipe does not align or trace the frames before it stacks them, because the object stays at one slit position.
- When `stack_before_extraction` is `False`, the recipe runs the steps above on each object frame on its own. The products and QC rows of frame N are named `<sof name>_F<N>` (for example `..._F1` and `..._F2`), and the header of each product lists only its own raw frame. If any frame fails a QC, the recipe marks the whole SOF as failed. Only stare frames are extracted one by one: the PAE flat-lamp and nodding-standard fallbacks are always stacked.
- Flux-standard frames (`STD,FLUX`) are always stacked first, even when the setting is `False`. The stacked pass writes the SOF-level response curve (`<sof name>_RESP.fits`) that later science SOFs read. If the setting is `False` and you did not give `--no-stack`, the recipe logs a warning and stops there.

### Frames with no object

A frame taken with no target on the slit holds only sky. In a stack it lowers the S/N, and on its own it gives a spectrum of noise that passes every QC. Before the stack, the recipe tests each stare object or standard frame for an object:

1. The recipe detrends the frame (bias or dark, and the master flat), with no background subtraction.
2. For each order, it takes the median flux in each 0.25 arcsec bin along the slit. The 2.0 arcsec at each slit end are left out, because the slit illumination falls off there. The sky fills the slit evenly and gives a flat profile. An object adds a peak.
3. It subtracts the median of each order's profile and divides the profile by its robust scatter. It adds the profiles of all orders and divides the sum by the square root of the number of orders.
4. The object contrast is the peak of the summed profile.

On the frames of 4FGL J0427.8-6704 (DY-2446), the frames with no target on the slit have a contrast of 2.5 to 4.3. The VIS frames with the target have 20.5 to 49, and the NIR frames of the OBs whose NIR stack shows the target have 12.6 to 51. The default threshold of 8.0 sits between them. Some NIR frames taken with a good VIS frame score 2.6 to 3.4: their NIR stacks have a median S/N below 0.5, so the test finds no object in them, and the recipe stacks all of them with the no-object warning when no frame of the SOF passes. An object within 2.0 arcsec of a slit end is not seen by the test.

A frame whose contrast is below `object-min-contrast` is left out of the stack. The log has a warning that names the frame and gives its contrast, and the product header lists only the frames in the stack. If no frame reaches the threshold, the recipe stacks every frame, writes the product and warns that no object was detected. A frame whose contrast cannot be measured is stacked. The `N FRAMES NO OBJECT` and `OBJECT DETECTED` QCs record the result. For science frames the test never fails the recipe, because a faint target can be undetected for a valid reason. A standard star must always be detected, so `soxs_stare_std` fails when `OBJECT DETECTED` is 0. The range is in the `qc-acceptable-ranges` of each arm. With `--no-stack`, each frame is tested on its own and is never left out. Nodding frames reduced in stare mode are not tested.

### Nodding frames reduced in stare mode

The recipe also reduces the frames of a nodding SOF, when you use the `--stare` option of `soxspipe nod` and `nod_std` or the `reduce-as-stare` setting. The recipe then reads the frames with the technique `ECHELLE,SLIT,NODDING`, aligns the A frames to each other and the B frames to each other along the slit, stacks the A frames and the B frames apart, extracts each stack, combines the two extractions, needs a master dark on the NIR arm, and marks its products with `_STAREMODE`. See [Reduce the frames in stare mode](soxs_nod.md#reduce-the-frames-in-stare-mode---stare) in the `soxs_nod` page.

### Flux calibration and the ASCII files

The recipe flux-calibrates a science spectrum when a response curve is available. This rule applies to every science spectrum, including a nodding object that the recipe reduces in stare mode. The response curve does not need to come from the same observing mode as the science object. A response curve from a stare or nod standard star calibrates any science spectrum, and the data organiser matches the nearest wide-slit response curve of the two. SOXS and X-Shooter take no offset standards.

The recipe writes one spectrum file for each SOF, `<sof name>_SPECTRUM.fits`. The extraction writes the spectrum in counts. Flux calibration then replaces the file with the calibrated spectrum, so the file name is the same. A nodding frame has a nod offset in its header (`ESO SEQ CUMOFF Y`), but the stare recipe does not add `_A` or `_B` to the name of its spectrum. The barycentric correction, the ASCII file, and the `SPECTRUM_TABLE` row of the products table all use this file.

Each `*SPECTRUM*.fits` file has a `.txt` file of the same name beside it. This includes the not-flattened spectrum of a standard star (`<sof name>_SPECTRUM_NOTFLAT.fits`), and the spectrum of each nod position (`<sof name>_A_STAREMODE_SPECTRUM.fits` and `<sof name>_B_STAREMODE_SPECTRUM.fits`). The ASCII file holds the calibrated spectrum when the spectrum is calibrated. The products table has a `SPECTRUM_ASCII` row for each `SPECTRUM_TABLE` row. The not-flattened spectrum of a stare standard star, which the Horne extraction writes, has no row in the products table, so it has no ASCII row. The stacked not-flattened spectrum of a nodding standard star has a `SPECTRUM_TABLE` row and a `SPECTRUM_ASCII` row, as in the nod mode. The spectrum of each nod position has a `SPECTRUM_TABLE_A` or `SPECTRUM_TABLE_B` row and a `SPECTRUM_ASCII_A` or `SPECTRUM_ASCII_B` row.

### Extract each frame with `--no-stack`

The `--no-stack` option sets `stack_before_extraction` to `False` for one run. It does not change your settings file. It works on `soxspipe reduce all`, `soxspipe reduce sof`, `soxspipe stare` and `soxspipe stare_std`. It has no short form.

- For a science SOF, the recipe extracts each frame on its own and names the products `<sof name>_F<N>`, as described above.
- For a flux-standard SOF, the stacked pass runs first and writes `<sof name>_RESP.fits`. If the SOF has two or more frames, the recipe then extracts each frame as `<sof name>_F<N>`, each with its own response curve and QCs. The stacked response curve stays the one that later science SOFs read.
- If any pass fails a QC, the whole SOF fails, and science SOFs do not use its response curve.
- The reducer skips SOFs that it already reduced. Add `-x` (overwrite) to reduce them again.

Before the sky is modelled, SOXS stare frames get a slit-illumination check. Spatial flexure can shift the sky image along the slit, relative to the master flat and the 2D dispersion map, by an amount that differs from order to order. For each order, the recipe measures this offset from the skylines (`measure_slit_illumination`), finds the slit range that is lit in both the sky image and the master flat, and leaves the pixels outside that range out of the sky model. The range is trimmed by `overlap-margin-arcsec` at each end: 0.45 arcsec for VIS and 0.9 arcsec for NIR in the SOXS default settings. The sky and the flat fall off over about 0.3 arcsec at a slit end, and the sky is back within 2% of its interior level 0.33 to 0.43 arcsec inside the both-lit edge. The larger NIR margin also removes most of a negative sky band at the bottom slit end of NIR frames with a large slit offset (DY-2648). `soxspipe prep` moves a workspace whose `soxspipe.yaml` still has an older default (0.3 arcsec, or 0.45 arcsec for NIR) to the current one. A workspace with any other value keeps it until you change it. The offsets are written as `SLIT ILLUM OFFSET O<N>` QCs, with a QC plot, but they have no acceptable range, so flexure never fails the recipe. The step runs only if `slit-illumination: measure-offset` is `True` (the SOXS default; X-Shooter and a missing `slit-illumination` block leave it off). The offset follows the rotator angle, so the recipe logs `ABSROT` and warns if the input frames differ in `ABSROT` by more than 10 degrees. Three kinds of order get their offset from the sky-continuum edges instead. An order in which every skyline is blended or too close to the end of the order, as on a wide slit, is measured from the continuum on any slit. An order with no lines in the skyline table, such as the SOXS VIS u and g orders below 557.7 nm, is measured from the continuum on the SLIT1.0 only. On a wider slit the wings of a bright object dominate the continuum of such an order, so the order is not masked and the recipe logs the slit and the skipped orders. On the SOXS VIS arm and the SLIT1.0 or SLIT1.5, an order whose skyline fit fails for any other reason (too faint, or a failed fit check, as often happens in the r order of a faint frame) is also measured from the continuum. An order whose skyline fit passes always keeps its skyline offset. NIR orders and other slits keep their skyline result. The recipe splits the order into wavelength chunks, bins each chunk along the slit, and fits the combined profile with the object masked. It accepts the offset only if the fit passes the same checks as a skyline offset and the blue and red halves of the order agree to within `continuum-halves-max-diff-arcsec`. The QC plot names the method of each order, `skyline` or `continuum`.

An order with no accepted offset of its own still gets one if it can, so that its slit ends are masked. The recipe tries these sources in turn and uses the first that gives an offset:

1. `measured`: the order's own accepted offset, from the skylines or the continuum.
2. `halves`: a continuum order that fails only the halves check, with both halves fitted, takes the mean of the two halves. Its uncertainty is half their difference, and this must not exceed `max-order-scatter-arcsec` (0.3 arcsec by default).
3. `partner` (VIS only): the `measured` or `halves` offset of the partner order, order 2 with order 3 and order 1 with order 4, used without a change of sign, because partners shift in the same direction along the slit. A VIS order never borrows from the other pair.
4. `none`: the order is not masked, and the recipe log has a message for the order.

A NIR order never borrows an offset. On a faint NIR frame, a borrowed offset masked many more orders, changed their sky subtraction and moved the object trace.

The overlap mask and the Horne extraction both use this one offset for each order. Each order gets an `ORD<N> SLIT ILLUM SRC` QC that names its source. X-Shooter keeps its earlier behaviour: an order is masked only with its own offset, and it gets no source QC. The master flat's slit fit range for `flat-slit-gradient` keeps its own fallback (see the sky subtraction page).

Note a boxcar extraction is also preformed alongside the Horne extraction. Use the `horne-extraction-slit-length` to control the size of the aperture used to preform the boxcar extraction on the object trace.

## Output

:::{include} output/soxs_stare.inc
:::


## QC Metrics


:::{include} qcs/soxs_stare.inc
:::

:::{figure-md} soxs_stare_qc_fig
![image-20260414115256301](../_images/image-20260414115256301.png)

A QC plot resulting from the `soxs_stare` recipe. This is a SOXS NIR wavelength and flux calibrated spectrum of the standard star CD-325613. The top- and middle-panels show the flux and wavelength calibrated spectrum, the top in linear-flux and the middle in log-flux scale. The bottom panel shows the signal-to-noise ratio across the entire wavelength range covered by the spectrum. If optimal extraction logged warnings or errors, they are printed below the plot (ERROR in red, WARNING in orange, at most 20 lines).

:::



## Recipe API

:::{autodoc2-object} soxspipe.recipes.soxs_stare.soxs_stare
:::
