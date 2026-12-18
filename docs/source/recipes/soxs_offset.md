# soxs_offset


:::{include} ./descriptions/soxs_offset.inc
:::


## Input

<!-- FIND OBs HERE : https://docs.google.com/spreadsheets/d/1-3VXkIWcydvpawwVl_C3pNTU3HgnElJaYFAKow65Fl8/edit#gid=0 -->

:::{include} inputs/soxs_offset.inc
:::

## Parameters

:::{include} parameters/soxs_offset.inc
:::


## Method

The `soxs_offset` recipe reduces frames taken with the target on the slit (ON) and off the slit (OFF, the sky). The `stack_before_extraction` setting chooses how it combines them. The number of different offset positions in the data does not choose the path.

### Find the ON and OFF frames

The recipe sorts the frames into ON and OFF frames before it does anything else. It does this for each template run, that is, for each `ESO TPL START` value in the SOF. It compares the pointing (`RA` and `DEC`) of each frame with the pointing of the first exposure of the run (the lowest `ESO TPL EXPNO`).

- **FixedSkyOffset** (`ECHELLE,SLIT,OFFSET`): a frame is ON when it is within `ESO SEQ JITTER WIDTH` plus 1 arcsec of the first exposure. Every other frame is OFF. The recipe also adds up the `ESO SEQ FIXOFF` steps of the run. The pointing of each frame and this sum must agree to within 1 arcsec. The recipe does not use `ESO DPR TYPE` for this template.
- **GenericOffset** (`ECHELLE,SLIT,GENOFFSET`): a frame is OFF when `ESO DPR TYPE` contains `SKY`. A frame is ON when `ESO DPR TYPE` is `OBJECT` and its pointing is within 1 arcsec of the first `OBJECT` frame of the run.

Each run must have the same number of ON and OFF frames. The recipe stops with an error when it cannot classify a frame, when a card it needs is missing, or when a run has no ON frame or no OFF frame. The error names each frame that caused it. The recipe does not drop frames, and it does not fall back to `soxs_stare`. Use `soxs_stare` for data that were taken without a sky position.

The recipe reduces only `OBJECT` frames and their `SKY` frames. SOXS and X-Shooter take no flux or telluric standards in offset mode, so the data organiser ignores offset-mode standard frames and logs how many it ignored. The recipe stops with an error when an SOF holds a standard-star frame. Reduce a standard star with `soxs_stare` or `soxs_nod`.

The data organiser puts the frames of both templates into the offset SOF. It keeps the frames with `ESO DPR TYPE` `SKY` of an offset template, and it puts each one in the SOF of the `OBJECT` frames of the same arm and template run (`ESO TPL START`). It does not keep `SKY` frames of stare or nodding templates.

### Combine the ON and OFF frames

When `stack_before_extraction` is `True` (the default), the recipe pairs each ON frame with an OFF frame of the same template run, in `ESO TPL EXPNO` order. It measures the position of the object along the slit on each cycle difference ($ON - OFF$), with the continuum-trace method, against the ON frame with the lowest `ESO TPL EXPNO` in the template run with the earliest `ESO TPL START`. For SOXS VIS each order has its own shift. For SOXS NIR and every X-Shooter arm each frame has one shift, the median over the orders. An order or frame with no reliable trace takes the median shift of the others, and the `SLIT ALIGN FALLBACK NUM` QC counts these.

The recipe resamples the ON frames through the 2D map so the object lines up along the slit at fixed wavelength, and then stacks them. It stacks the OFF (sky) frames without alignment. It then computes the difference of the two stacks once and extracts it once. It writes a QC plot of the shifts.

When `stack_before_extraction` is `False`, the recipe extracts each ON/OFF cycle on its own and combines the extracted spectra.

### Line up the orders in the 2D spectrum

Flexure moves the slit image along the slit by an amount that differs from order to order. For SOXS VIS it moves orders 1 and 4 (r and i) one way and orders 2 and 3 (u and g) the other way. Without a correction, the object jumps along the slit where two orders join in the rectified 2D spectrum. The 1D spectrum follows the object trace, so it does not have this problem.

The recipe measures no slit illumination, so it uses the object trace to line up the orders. At each join it compares the traces of the two orders, and then it shifts each order by its slit offset.

- The offsets line up the orders with each other, but they do not give a true slit position. The median offset of each run of overlapping orders is zero. The recipe logs a warning that the slit positions are relative.
- If the object is detected in less than 60% of the trace samples (the `SAMPLES DET FRAC` QC), its trace is too faint to trust. No order is shifted, the recipe still writes the 2D spectrum, and the log warns that it is uncorrected. When the fraction is not known, the recipe skips this check and says so in the recipe log. A spectrum with no object trace at all is also not shifted (see "No object trace").
- If the trace cannot place one order, that order takes the offset of its nearest placed order. The nearest order is the one that is the fewest orders away when the orders are sorted by wavelength, not the one with the smallest wavelength gap. The offset it takes is relative to the group of overlapping orders that the neighbour belongs to. When two placed orders are equally near, one on each side, it takes the mean of their offsets. The log warns when the trace of the order is too scattered to measure.
- SOXS NIR order 10 does not overlap order 11 in wavelength, so it always takes the offset of its nearest placed order. This is normal: it is written to the recipe log, with no warning.
- If the trace can place no order, the 2D spectrum is uncorrected, with a warning.
- The `ORD<N> 2D SLIT SRC` QC gives the source of the offset of each order: `trace`, `neighbour`, or `none`.

### No object trace

`OBJECT DETECTED` is 1 when at least one ON-OFF difference has an object trace, and `N FRAMES NO OBJECT` counts the ON frames of the differences with none. A cycle with no trace is left out of the spectrum, with a warning.

If no difference has a trace, the recipe extracts each one as a robust boxcar, centred on the slit centre (slit position 0 arcsec), and combines them in the normal way. The recipe logs a warning. `OBJECT DETECTED` is 0 and `EXTRACT METHOD` is `boxcar`. A science SOF does not fail because of the missing trace, and the recipe writes the 1D and the 2D spectrum. Check that the object is on the slit before you use them. A standard star builds no response curve and fails.

The recipe writes the extracted orders of the stacked difference to `<sof name>_EXTRACTED_ORDERS_STACK.fits`, and those of cycle N of a `--no-stack` run to a file with the number N.

### Extract each cycle with `--no-stack`

The `--no-stack` option sets `stack_before_extraction` to `False` for one run. It does not change your settings file. It works on `soxspipe reduce all`, `soxspipe reduce sof` and `soxspipe offset`. It has no short form.

- The recipe extracts each ON/OFF cycle on its own.
- If a QC fails, the SOF fails.
- The reducer skips SOFs that it already reduced. Add `-x` (overwrite) to reduce them again.


:::{figure-md} soxs_offset_diagram
![](soxs_offset.png){width=600px}

The `soxs_offset` recipe algorithm.
:::

## Output
 
:::{include} output/soxs_offset.inc
:::


## QC Metrics

:::{include} qcs/soxs_offset.inc
:::

## Recipe API

<!-- :::{autodoc2-object} soxspipe.recipes.soxs_nod.soxs_nod
:::
 -->
