# horne_extraction

The [`horne_extraction`](#soxspipe.commonutils.horne_extraction) utility performs an optimal extraction of a source's flux from an echelle order using the algorithms reported in {cite:t}`horne1986`.


:::{figure-md} horne_extraction_util
![](horne_extraction.png){width=600px}

The algorithm used to optimally extract an object spectrum.
:::

This utility, according to the prescription of {cite:t}`horne1986`, follows those basic steps:

### 1 Determination of the spatial profile

Starting from the order_table computed by the `detect_continumm` utility, the horne_extraction utility runs along the spectral direction and takes, for each wavelength centred in the position measured by the detect_continuum utility, a window of 1x`horne-extraction-slit-length`. Then, the pixels are summed, and each pixel in the slice is normalized as 

$$
pixel_i = \frac{Flux_{pixel_i}}{\sum_{j=0}^{N}{Flux_{pixel_j}}}
$$

where N = `horne-extraction-slit-length`.

The flux is normalised for each cross-dispersion slice to detect the object's profile. Then, multiple parallel polynomials are fitted, and outliers are removed using an iterative fitting procedure. Bad pixels are masked. The final flux for each cross-dispersion slide is a weighted sum, as reported in Horne, with the bad pixels and outliers accounted for.

Then, a low-order polynomial is fitted for each pixel in the slice (multiple parallel polynomials), modelling the value of the fractional flux received along the dispersion axis. During the iterative fitting procedure, bad pixels are masked and outliers (CRHs etc) are removed. The complete set of polynomials represents the object's profile along the spatial direction for each wavelength. For a slice length of N pixels, there will be N different polynomials, one per pixel.

Polynomials are fitted with subsequent iterations. Pixels for which residuals deviate more than the `horne-extraction-profile-clipping-sigma` standard deviation are removed before attempting a new fitting of the data. The procedure is repeated for a maximum of `horne-extraction-profile-clipping-iteration-count` times.

When the procedure above is completed, the actual extraction occurs as follows:

### 2 Extraction of the spectrum for each wavelength for each order.

Using the polynomials computed above, the extracted integrated flux for each wavelength in the order is calculated as follows:

$$
extractedFlux_{\lambda} = \frac{\sum_{i = 0}^{N}{P_{i}^{\lambda} (D_{i}^{\lambda} - S_{i}^{\lambda})}}{\sum_{i = 0}^{N}{(P_{i}^{\lambda})^2 (V_{i}^{\lambda})^{-1}}}
$$

Where $P_{i}^{\lambda}$ is the value of the polynomial for the pixel $i^{th}$ evaluated at wavelength $\lambda$, $D_{i}^{\lambda}$ is the raw pixel value on the 2D image, detrended and sky subtracted, of the science object and $S_{i}^{\lambda}$ is the estimated value, at the same pixel position, of the 2D image of the sky model computed in stare mode. When this utility is applied to nodding or offset mode images, this value is chosen to be zero. $V_{i}^{\lambda}$ is the so-called variance image and is computed as 

$$
V_{i}^{\lambda} = V_{0} + \frac{P_{i}^{\lambda} f_{\lambda} +  S_{i}^{\lambda}}{Q}
$$

Where $V_{0}$ is the square of the readout noise of the detector, $f_{\lambda}$ is the sum of the pixels within the extraction window at each wavelength, and $Q$ is the detector gain. 

Cosmic rays and uncorrected deviant pixels are removed from the extraction by comparing their value with a certain threshold. In particular, for each pixel $i$ in the extraction window the quantity

$$
\frac{(D_{i}^{\lambda} - P_{i}^{\lambda} f_{\lambda} - S_{i}^{\lambda})^2}{V_{i}^{\lambda}}
$$

is computed. Here $D - S$ is the sky-subtracted flux, and $V$ is the rectified variance from the error extension, not the model variance above. The profile-fraction check below is applied after this clip.

In each wavelength column, the pixel with the largest value is removed from the optimal flux if the value is more than the square of `horne-extraction-residual-clipping-sigma` (default 5). Then $f_{\lambda}$ is computed again from the remaining pixels, and the step repeats until no pixel passes the limit, for at most 5 passes. The boxcar fluxes keep the removed pixels. If cosmic rays hit most of the profile in one column, for example the two brightest rows of a short slit, the clip cannot tell them from the object and can remove clean pixels instead.

In NIR columns with no object, the stated variance is larger than the scatter of the rectified pixels, so the default limit removes fewer noise pixels than a limit of 5 standard deviations of the real noise. On 10 VIS and NIR stare, nod and offset frames, the clip mostly removes positive spikes in faint orders. In bright columns it also removes pixels where the fitted profile does not match the data, and the order median flux of a bright order changes by 0.7% or less.

The utility does not clip cosmic rays before it fits the profile. Before the fit, it masks only the pixels with a non-finite flux and the pixels flagged in the bad-pixel mask. The residual clip described above rejects the cosmic rays, on any slit length.

The final flux for each cross-dispersion slice is a weighted sum, as reported in {cite:t}`horne1986`, with the bad pixels and outliers accounted for. Note, if more than 3 bad/outlying pixels are found within a cross-dispersion slice, then the slice is ignored.

The sky spectrum (`skyFlux` in the extracted orders table) is the mean of the sky frame across the extraction window. The sky frame is the sky model of a stare, or the frame of the other slit position of a nod or an offset. The mean leaves out the pixels that the mask of the sky frame flags, such as the pixels of the bad-pixel map and the cosmic rays found in that frame, and the pixels with no finite value. For a nod or an offset, this is not the mask of the object frame. For a stare, the sky model starts with a copy of the mask of the object frame. A rectified pixel is left out when more than 20% of its area is flagged, which is the rule for the object flux too. A wavelength slice with every sky pixel flagged has no sky value (NaN) and keeps its object flux. The sky-line tuning skips such a slice, and `SKY_COUNTS` of a stare is NaN there. A stare order that is too bright for a sky model has no sky value over the whole order, so its `skyFlux` and `SKY_COUNTS` are NaN, not 0.

The weighted sum needs the unmasked pixels of a slice to hold a useful part of the object profile. The profile is normalised so that it sums to 1 over the slit. If the sum of the profile over the unmasked pixels of a slice is less than `horne-extraction-minimum-profile-fraction`, the slice gets no optimal flux and is removed from the extracted orders table. Without this check, a slice whose object pixels are all masked keeps a finite flux of millions of counts with a variance of 10¹² or more, because both sums of the weighted sum are then tiny but not zero.

The default is 0.05, set in each stare, nod and offset recipe block of the settings file. A settings file without the key uses 0.05, and 0 keeps every slice. The value must be at least 0 and less than 1.

On 10 recorded VIS and NIR stare, nod and offset frames, the lowest unmasked profile fraction of an ordinary slice is 0.12 (NIR) and 0.32 (VIS). Every slice below 0.05 has a variance at least 99 times the median variance of the slices around it. The default is therefore 2.4 times below the lowest ordinary NIR slice.

#### Slit edge: spill and the slit-end margin of a flux standard

Each rectified order is a window of rows across the slit, centred on the object. The utility makes two checks of the object against the ends of the usable slit.

- **Spill (`N ORDERS SLIT EDGE`).** This check looks for a slit end in the window: the rows next to the top or the bottom of the window that are off the order, or masked with too few good pixels around them, followed by the first row with good flux. A wavelength slice spills when the first good row holds at least half the peak flux of the slice, so the slit edge cuts the object. An order spills when more than 20% of its slices spill. Every recipe records this QC. A flux standard that spills fails the recipe.
- **Slit-end margin (`N ORDERS NEAR SLIT EDGE`).** The rotator moves the slit image along the slit. On the SOXS VIS arm, the slit ends in night frames at rotator angles of 132 to 171 deg sit 2.3 to 3.9 px (0.6 to 1.1 arcsec) away from the slit ends of the master flat and the 2D map, which are made at rotator angle 0 deg. A standard can therefore pass the spill check and still have starlight on the roll-off of the flat at the slit end. The margin allows for this. A wavelength slice is near the slit end when the centre of the object, taken from the object trace, is closer to a usable slit end than the margin, or beyond the end. An order counts when more than 20% of its checked slices are near the slit end. A flux standard with one such order fails the recipe, and its response curve is not used to flux-calibrate other frames. The calibration matching then uses the nearest response that passed.

Set the margin, in arcsec, with `slit-end-margin-arcsec` in the `vis` and `nir` blocks of `soxs-stare-std` and `soxs-nod-std`. The default is 1.2 for VIS, which is above the largest measured move of 1.1 arcsec. The default is `null` for NIR, which switches the check off, because the move of the NIR slit image has not been measured. A settings file without the key does not check the margin. The value must be `null` or a finite number above 0. `soxspipe prep` adds the key to the `soxspipe.yaml` of an existing workspace and keeps a value that you chose.

Only the flat-fielded extraction of a flux standard that builds a response curve checks the margin. Science frames, the `QUAL_SLIT_EDGE` bit, and the spill check do not use it.

The utility finds the usable slit ends on the whole slit, not in the extraction window. At each dispersion pixel of an order, it uses the 2D map to find the slit positions on the order. A slit position is usable when at least half of the pixels around it (51 pixels along the dispersion axis and a little more than 1 pixel along the slit, at the pixel scale of the order, so binned frames work too) are not flagged in the bad-pixel mask. The slit end is the outer end of the outermost usable stretch that is at least 1 arcsec long. This leaves out the roll-off at the slit end that the master flat flags, and any narrow strip of unflagged pixels beyond it. A masked band with usable slit beyond it, such as a masked star wing, is not a slit end.

A stacked nod standard is extracted from one combined frame: the A-B difference, averaged with the B-A difference after a shift along the slit. The shift masks the upper part of the combined frame, so the edge of that mask is not a slit end. The utility therefore checks the object at nod position A against the slit ends of the A-B difference, and the object at nod position B against those of the B-A difference. The error message names the nod position, the slit position of the object, and the slit position of the usable slit end.

A slice is checked only when the object centre is known and a usable slit end is measured close to its wavelength. "Close" is at most 25 pixels along the dispersion axis, which is half of the 51 pixels that each slit end is measured from. The other slices are left out of the 20%. Each nod position is judged on its own, so a position that cannot be checked does not hide a failure at the other.

The utility writes a warning to the log that names each order, and each nod position, where fewer than half of the slices can be checked. The order still fails if too many of its checked slices are near the slit end. The warning also names an order with no extracted slice, an extraction with no object trace, and an order that uses the fallback slit centre. The fallback takes the mean slit position of all trace points as the centre, which is not the centre of the object in that order, so the check is not reliable there. An order gets the fallback only when its trace has no usable points or its trace fit is degenerate at every degree, which did not occur in the three VIS standards that were checked (stare 084107, nod 081233 and nod 082608). A stare standard with no object trace at all is extracted as a boxcar and already fails the recipe.

### 3 Tuning the wavelength solution to the sky lines

The dispersion map is made from daytime calibration frames. At night, flexure moves the spectra on the detector by a small amount. After extraction, the utility corrects for this order by order. It matches the sky lines in each extracted order to the catalogue of sky lines, measures the offset of every matched line, clips the outliers, and adds the median offset to the wavelength solution of the order. Each catalogue line is matched to one observed line at most, the nearest, and each observed line to one catalogue line. In the VIS arm of SOXS and X-Shooter, catalogue lines too close together for the spectrograph to separate, such as the two lines of an OH doublet, are first merged into one line at their flux-weighted mean wavelength, and count as one line. The X-Shooter merge uses narrower wavelength limits than the SOXS merge, scaled by the resolving powers of the two instruments (4770 / 8900). An order gets a shift only when at least 2 different catalogue lines are kept after clipping. Otherwise a SOXS VIS r or i order, or a SOXS NIR order, takes the shift that the rotator-flexure model predicts, and `SKY SHIFT O<N> SRC` is `model` (see "Rotator flexure"). When the model cannot give a shift, the shift is 0, `SKY SHIFT O<N> SRC` is `none`, and the comment gives the number of lines kept, for example `1 sky lines kept (min 2)`. Each order gets a `SKY SHIFT O<N>` QC (in nm), a `SKY SHIFT O<N> PX` QC (the same shift in detector pixels along the dispersion axis), and a `SKY SHIFT O<N> SRC` QC (where the shift came from). A SOXS VIS order also gets a `SKY SHIFT O<N> ERR` QC (the uncertainty of the shift).

#### Switching the tuning off

Set `tune-wavelength-to-skylines: False` in the recipe block of the settings file (for example `soxs-stare`) to switch off the tuning to the sky lines. The default is `True`. A settings file without the key tunes. When the tuning is switched off, the utility prints a line in the log, adds a note to the QC plot, and writes the `SKY TUNING` QC as `skipped: switched off`. The SOXS VIS r and i orders and every SOXS NIR order then take the shift of the rotator-flexure model (see "Rotator flexure"), and every order gets the `SKY SHIFT` QCs. To keep the arc wavelength solution as it is, also set `apply-flexure-model: False`. Without a model shift no `SKY SHIFT` QCs are written, but a SOXS VIS or NIR frame still gets the `SKY SHIFT O<N> ERR` QCs (see "Uncertainty of the sky shift"). Any value other than `True` or `False` stops the recipe with an error.

#### Attached arc: no tuning

For SOXS, the utility skips this step when the arc is attached to the science exposures. An arc is attached when two conditions are true:

- The time from the end of the earlier exposure to the start of the later one is 7 minutes or less. For an arc taken before the science, this is the time from the end of the arc to the start of the first science frame. For an arc taken after the science, it is the time from the end of the last science frame to the start of the arc. An arc that overlaps the science exposures is 0 minutes away.
- Its rotator angle differs by less than 5 degrees from the science frame nearest to it in time: the first frame for an arc taken before, and the last frame for an arc taken after. The angle of a frame is its angle halfway through the exposure: the mean of `ESO ADA ABSROT START` and `ESO ADA ABSROT END`, or `ESO ADA ABSROT END` when the frame has no start angle.

The science exposures are all the raw science frames of the observation block: one frame for a single stare frame, or every frame of a nod, offset, or stacked stare sequence. Each exposure starts at `MJD-OBS`. It ends `ESO DET SEQ1 EXPTIME` seconds later when the frame has that keyword (NIR, where `EXPTIME` is one DIT and not the whole exposure), and `EXPTIME` seconds later when it does not (VIS). A frame with no usable rotator angle, start time or exposure time is never attached.

The wavelength solution of an attached arc is accurate enough that the tuning only adds noise. The utility prints the arc offsets, adds a note to the QC plot, and writes the `SKY TUNING` QC (`skylines`, or `skipped: attached arc`). The rotator-flexure model then removes the small shift between the rotator angle of the science frame and that of the arc, at most about 0.16 px in VIS and 0.29 px in NIR, from the orders that have a curve (see "Rotator flexure"). `SKY SHIFT O<N> SRC` is `model` for these orders, and the other `SKY SHIFT` QCs are written too. When the model gives no shift, only the `SKY SHIFT O<N> ERR` QCs are written. X-Shooter is always tuned, unless the tuning is switched off.

#### Uncertainty of the sky shift: `SKY SHIFT O<N> ERR` and `SPEC_SYE`

For a SOXS VIS or NIR spectrum, every order gets a `SKY SHIFT O<N> ERR` QC (in nm). It is the uncertainty of the shift that the tuning applied to the order. The formula depends on where the shift came from. This is the `SKY SHIFT O<N> SRC` value, which the utility reads and does not work out again from the shift values.

| Shift of the order | `SKY SHIFT O<N> ERR` |
| --- | --- |
| Measured from the sky lines (`measured`: the VIS i order, and the VIS r order when it is not predicted) | The standard error of the median of the kept sky-line offsets: the scatter of the offsets (nm) times 1.2533, divided by the square root of the number of kept lines |
| r order predicted from i (`model`, `predicted`) | The rms of the r-from-i model (`rms_px` of `r-from-i-transfer`, 0.364 px) times the dispersion of the order |
| r order measured and predicted (`model`, `combined`) | The uncertainty of the inverse-variance combination of the measured shift and the prediction, times the dispersion |
| u and g orders from the transfer model (`model`) | The leave-one-night-out rms of the model (`rms_px` of `ug-wavelength-transfer`: 0.96 px for u and 1.14 px for g) times the dispersion of the order. The rms comes from arcs only |
| NIR order of the pixel fit with an offset of its own (`model`, `own-offset`; an order of `own-correction-orders`) | The standard error of that offset (px) times the dispersion of the order. The fit computes it to decide how much of the offset the order keeps |
| NIR order in the velocity fit (`model`; every order except those of `own-correction-orders`, including an order with no sky lines) | The rms of the kept sky lines of the velocity orders about the velocity (with the own offset and slope of an order from `own-tilt-min-order` up), in px on each line's own pixel scale, times the dispersion of the order, with no square root of the number of lines. An order from `own-tilt-min-order` up that has an offset of its own adds the standard error of that offset (px) to the rms in quadrature, and the QC comment reads `velocity rms + offset SE`. This is the scatter of the fit that set the shift. It is not the pooled `SKY FIT RMS PX`, which also counts the lines of the pixel orders |
| Every other NIR order of the pixel fit: an order of `own-correction-orders` without an offset of its own (`model`, `global`), an order that keeps its own measured shift (`measured`, `own-seed`), and every order after the velocity fit alone fell back | `SKY FIT RMS PX` times the dispersion of the order, with no square root of the number of lines. An `own-seed` order does not get the standard error of the median of its own lines |
| NIR order tuned without the global fit (`skylines-per-order` after a fallback, or `global-fit` switched off) | `untuned` in `sky-shift-uncertainty-nm`, because no `SKY FIT RMS PX` exists. A global fit that is rejected because its rms is too large records no `SKY FIT RMS PX` either, so its orders get the `untuned` value too, and the rms of the rejected fit is not used |
| Order shifted by the rotator-flexure model (`model`, comment `flexure model at ABSROT`), when the arc is not attached | The rms of the model (`rms_px` of `rotator-flexure-model`) times the dispersion of the order |
| No shift applied (`none`) | `untuned` in `sky-shift-uncertainty-nm` of the detector parameters of the arm |
| Every order when an arc is attached, with or without a shift of the rotator-flexure model | VIS: `attached-arc` in `sky-shift-uncertainty-nm`. NIR: the `untuned` value, because the NIR detector parameters have no `attached-arc` value (none was measured), and the log has one info line that says so |

The dispersion is the absolute value of the signed dispersion of the order (nm/px). The QC is rounded to 5 decimals. A nod or offset recipe extracts more than once (each nod position, each cycle), and the QC table keeps the largest value of each order over those extractions.

The merged spectrum gets `SPEC_SYE`, the largest `SKY SHIFT O<N> ERR` of its orders, for both arms. A NIR spectrum whose wavelengths were corrected for the telluric-line shift of the star takes `TELL CORR ERR` instead (see section 5). In the VIS arm the g order usually sets it, so the gap in the u and g validation shows in the header. A NIR frame with an attached arc has the `untuned` value in every order, so its `SPEC_SYE` is that value. A spectrum with no `SKY SHIFT O<N> ERR` QC, for example one from an arm whose detector parameters have no `untuned` value, has no `SPEC_SYE`, and the recipe log has one warning for it. `SPEC_SYE` is recommended, not mandatory, in the ESO Phase 3 standard, so `soxspipe check-phase3` gives a warning for a spectrum without it. The checker fails a negative `SPEC_SYE`.

#### NIR: one velocity across the orders

For the NIR arm of SOXS and X-Shooter, the utility does not tune each order alone. It matches the sky lines of all orders to the catalogue and fits them together, so that an order with few lines takes the shift that its neighbours give it. The shift of a frame is a velocity, not a motion of the detector. Each row of an order is moved by $\Delta\lambda = \lambda \, v(\lambda)$. The velocity $v$ is one polynomial in wavelength that is the same for all orders, so two orders that overlap in wavelength get the same correction at the same wavelength, whatever their pixel scales. The polynomial has the degree `velocity-deg` (default 1). The fit works in pixels, so each line counts by its own pixel scale. It clips lines that are more than `clip-sigma` robust standard deviations from the fit.

The orders in `own-correction-orders` (SOXS default `[10, 11, 12]`) are not part of the velocity fit. Orders 10 and 11 have an arc solution that sits several pixels from the others. Order 12 keeps its own pixel tilt: in the velocity fit its sky lines scatter by 0.222 Å (rms about the catalogue) instead of 0.174 Å (DY-2498). These orders keep a correction in pixels: a polynomial in the order number (`order-deg`) and in the position along the order (`along-order-deg`), fitted to the lines of all orders, plus an offset of their own and, when they have `slope-min-lines` lines or more that span half the order, a slope of their own. An order that is not in the frame is ignored. An empty list puts every order on the velocity. `soxspipe prep` rewrites the old default `[10, 11]` in a workspace `soxspipe.yaml` to `[10, 11, 12]`. Any other list that you set stays.

The orders from `own-tilt-min-order` up (SOXS default `15`) also get an offset and a slope of their own on top of the shared velocity (DY-2502). A shared velocity moves two overlapping orders by the same amount at one wavelength, so it cannot follow a tilt along one order, and the red orders 17 to 19 read high at their red ends. After the velocity fit, each of these orders gets the offset and the slope that the pixel model gives an order: the same `slope-min-lines` threshold, the same reduction toward zero, and the same offset iterations. The utility fits them as terms of the order's own velocity, so the model that it fits is the correction that it applies, whatever the pixel scale does along the order. The limit of 0.6 px on the scatter (below) is judged on the shared velocity alone, as before, so the own terms cannot hide a frame that the limit rejects. An order with too few lines for a slope keeps its offset only. An order with too few lines for an offset keeps the shared velocity. Orders below the setting keep the shared velocity only. The order still counts as `model` in `SKY SHIFT O<N> SRC`, and its `SKY SHIFT O<N>` and `SKY SHIFT O<N> PX` include its own offset. Set `own-tilt-min-order` to `null` to switch the own offset and slope off. `soxspipe prep` adds the key to a workspace `soxspipe.yaml` that does not have it.

The settings are in the `sky-tuning` block of the NIR part of each stare, nod, and offset recipe block. A `sky-tuning` block without a key uses the default. If the pixel fit has fewer than 10 matched lines, is rank-deficient, or scatters by more than 0.6 px after the fit, the utility does not use the global fit. An order that the global fit cannot correct takes the shift of the rotator-flexure model. When no order gives a first shift to start the matching from, the rotator-flexure model gives it (SOXS only). After a fallback the utility prints the reason, tunes each order alone, and writes the `SKY TUNING` QC as `skylines-per-order`. If only the velocity fit fails for one of these reasons, the utility prints the reason and every order, the `own-correction-orders` orders included, takes the pixel correction, which is the correction of the releases before the velocity fit. The QC stays `skylines-global`.

X-Shooter NIR has its own `sky-tuning` blocks, with X-Shooter order numbers (DY-2682). The values were chosen on three X-Shooter NIR stares (2020-10-22, 2020-12-17 and 2021-09-05) by the SOXS criteria:

- `own-correction-orders` is empty, so every order takes the velocity. No order's sky-line rms about the catalogue drops by more than 0.013 Å when the order keeps its own pixel correction. For SOXS order 12 the drop was 0.048 Å.
- `own-tilt-min-order` is 12, the lowest order with sky lines (order 11 had none in any frame). The own offset and slope halve the mean OH overlap split of the order pairs, from 0.136 to 0.070 Å.

The rotator-flexure model stays off for X-Shooter. An X-Shooter settings file without the `sky-tuning` block, from a workspace prepared before DY-2682, keeps the per-order tuning, because the code defaults name SOXS orders. `soxspipe prep` adds the block. X-Shooter has no `sky-shift-uncertainty-nm` values, so the global fit writes no `SKY SHIFT O<N> ERR` QCs for X-Shooter.

The `SKY SHIFT O<N>` QC of an order in the velocity fit is $\lambda v(\lambda)$ at the centre of the order, in nm. `SKY SHIFT O<N> PX` is the same shift as detector motion, using the signed dispersion of the order. `SKY FIT RMS PX` and `SKY FIT NLINES` count the lines of the velocity fit and of the pixel fit together.

#### VIS r and i orders: sky-line signal-to-noise gate

On a faint sky, the sky lines of a SOXS VIS order are too weak to centre, and the median shift of the matched lines is then a noise value. For each order that the utility measures from its own sky lines (the SOXS VIS r and i orders), it first computes the signal-to-noise ratio (SNR) of every catalogue calibration line in the `skyFlux` column, at the position the arc solution gives for the line:

$$
\mathrm{SNR}_{line} = \frac{\max(F_{\pm 4}) - \mathrm{median}(F_{\pm 25})}{\sqrt{\left(\mathrm{median}(F_{\pm 25}) + \sigma_{RON}^{2}\right) / \mathrm{NDIT}}}
$$

$F_{\pm 4}$ is the sky flux within 4 samples of the line position, and $F_{\pm 25}$ is the sky flux within 25 samples. NDIT is the number of integrations that the frame averages (`ESO DET NDIT`, 1 when the card is missing), so the SNR is √NDIT times the SNR of a one-integration frame. $\sigma_{RON}$ is the read noise of one integration that the recipe resolved for the frame. For SOXS NIR it comes from the sample-count table (see [prepare frames](prepare_frames.md)). The SNR values of the lines add in quadrature to give the combined SNR of the order.

If the combined SNR is below `MIN_SKY_LINE_SNR` (5.4), the utility does not apply the shift of the order. The log has an info line like "order 4: sky-line SNR 4.7 (min 5.4); no shift applied". The order then takes the shift of the rotator-flexure model, if there is one. The same check decides whether the i shift can drive the r prediction, and whether the r and i shifts can drive the u and g model. Every SOXS VIS order measured from its own sky lines gets a `SKY LINE SNR O<N>` QC.

If i fails the check, the utility measures r on its own. It applies that r shift only if the second-brightest catalogue line of the r order has an SNR of at least `MIN_R_SECOND_LINE_SNR` (2.5). The 557.7 nm line alone can carry the combined SNR of r above the limit, so two kept lines can be one real line and one noise peak. If the second line is too faint, r gets no shift from the sky, `R SHIFT SOURCE` is `none`, and its comment has the reason, for example "order 1: 2nd sky line SNR 1.8 (min 2.5)". If r is combined with the i prediction and its own combined SNR is below the limit, r uses the prediction alone, and `R SHIFT SOURCE` is `predicted`.

This gate replaces an earlier limit on the scatter of the kept line shifts (1.5 px). The kept residuals lie in a window of 0.1 nm (2.1 px) either side of zero, so noise alone has a standard deviation of about 1.2 px, and that limit could never fire.

On 25 VIS stare standards from 2026 June and July, only the frame 20260626T044348 changes. Its i and r orders get no shift from the sky, and the u and g orders stay unshifted (measured before the rotator-flexure model filled in for a refused order). Its telluric residuals go from -0.56 and -0.62 Å (r and i) to +0.04 Å. The other 24 frames are unchanged. NIR and X-Shooter output is unchanged.

#### VIS u and g orders

The SOXS VIS u (order 2) and g (order 3) orders have no usable sky lines, so they cannot be measured in this way. The utility predicts their shift from the measured shifts of the r (order 1) and i (order 4) orders and from the change in the angle of the derotator (the `ESO ADA ABSROT` keyword) between the science frame and the calibration frame:

$$
\Delta y_{o} = m_{o}\,\frac{\Delta y_{r} + \Delta y_{i}}{2} + c_{o}\,(\cos\theta_{sci} - \cos\theta_{cal}) + s_{o}\,(\sin\theta_{sci} - \sin\theta_{cal})
$$

where $\Delta y_{o}$ is the shift of order $o$ (u or g) in detector pixels along the dispersion axis, science minus calibration. A positive value means the features moved to larger pixel numbers. $\Delta y_{r}$ and $\Delta y_{i}$ are the measured r and i shifts in the same units. $\theta_{sci}$ and $\theta_{cal}$ are the science and calibration `ESO ADA ABSROT` angles. The model converts the predicted pixel shift back to nm with the signed dispersion of the order. The sign comes from the dispersion map: wavelength rises with pixel number in r and i, and falls in u and g.

The coefficients $m_{o}$, $c_{o}$ (`cos`) and $s_{o}$ (`sin`) are in the `ug-wavelength-transfer` block of the VIS section of `soxs_detector_parameters.yaml`. The block also records where they came from (`fit_date`, `n_arcs`, `n_nights`, `absrot_range_deg` and `source`). They were fitted to 72 VIS multi-pinhole arcs taken on 18 nights. With one night left out of the fit at a time, the rms error is 0.96 px for u and 1.14 px for g. An arm without this block (every arm except SOXS VIS) gets no u/g model and no `UG SHIFT SOURCE` QC.

The utility reads the calibration angle from the primary header of the dispersion map. A daytime arc has no usable `ESO ADA ABSROT`, so the utility then uses the park angle of the derotator, 0 degrees. An angle of exactly 0 together with `ESO TEL PARANG START` of exactly 0 is a placeholder value. The utility does not use it as a measured angle.

The model is applied only if all of these guards pass:

| Guard | Limit |
| ----- | ----- |
| Sky lines kept after clipping, order 1 (r) | at least 2 |
| Sky lines kept after clipping, order 4 (i) | at least 10 |
| Combined sky-line SNR, orders 1 (r) and 4 (i) | at least 5.4 |
| Science `ESO ADA ABSROT` | present and usable |

The limit for r is 2, not 4, because the pipeline matches only isolated catalogue lines and keeps 2 or 3 r lines on well-attached frames. A shift from a single r line was a 7 px outlier in the real-data check.

The guards read the sky lines of r and i. An r or i order shifted by the rotator-flexure model fails them, so it never drives the u and g model. The u/g model uses `ESO ADA ABSROT END`.

If a guard fails, the recipe does not fail. The u and g orders keep their calibration wavelengths with no shift, the log has an info line that starts "u/g orders left unshifted", and `UG SHIFT SOURCE` is `none` with the reason as its comment. If the model is applied, `UG SHIFT SOURCE` is `model`.

On eight well-attached VIS stare frames from 2026 June and July, the model gave an rms error against the shift measured on an attached arc of 1.03 px (u) and 1.11 px (g). With no correction, the rms error was 1.54 px and 1.51 px. The rms of the Balmer line cores in g went from 0.080 nm to 0.068 nm. The output of the `soxs_stare`, `soxs_stare_std`, `soxs_nod`, `soxs_nod_std` and `soxs_offset` recipes for VIS u and g is therefore different from earlier versions.

#### Rotator flexure: the model shift, `SKY FLEX PRED PX`, and `SKY FLEX RESID PX`

The spectra move on the detector with the angle of the derotator (`ESO ADA ABSROT`). Daytime arcs are taken with the derotator parked at 0 degrees, so a night frame at another angle sits at a different place than its arc solution says. One harmonic in the angle describes the shift of the sky lines against a daytime arc:

$$
F(\theta) = c + a\cos\theta + b\sin\theta
$$

$F$ is in detector pixels along the dispersion axis. A positive value means the features moved to larger pixel numbers. This is the same sign as `SKY SHIFT O<N> PX`. The shift of a science frame against its arc is $F(\theta_{sci}) - F(\theta_{arc})$. A daytime arc has no usable `ESO ADA ABSROT`, and its reference is 0, not $F(0^\circ)$, because the curve is measured against the daytime arcs. Both angles are halfway through the exposure: the mean of `ESO ADA ABSROT START` and `ESO ADA ABSROT END`, or `ESO ADA ABSROT END` when there is no start angle. The check for an attached arc uses the same angle. The transfers that predict the shift of VIS r from i, and of VIS u and g from r and i, are separate models. They use `ESO ADA ABSROT END`, and the flexure model does not change that.

The coefficients $c$, $a$ (`cos`) and $b$ (`sin`) are in the `rotator-flexure-model` block of `soxs_detector_parameters.yaml`, with the rms of the prediction (`rms_px`) and where they came from:

| Arm | Curve | $c$ (px) | $a$ (px) | $b$ (px) | `rms_px` (px) |
| --- | ----- | -------- | -------- | -------- | ------------- |
| SOXS VIS | order 1 (r) | 0.213 | -0.796 | -1.485 | 0.45 |
| SOXS VIS | order 4 (i) | 0.55 | -1.115 | -1.446 | 0.56 |
| SOXS NIR | one curve for every order | -3.17 | 2.64 | 2.09 | 0.70 |

The VIS curves are fitted to 61 multi-pinhole arcs. The NIR curve is fitted to 5 night arcs and 29 science frames together. No frame covers a rotator angle of -180 to -100 degrees, where the NIR curve predicts -5.7 to -6.5 px. This is an extrapolation. The VIS u and g orders have no curve: the `ug-wavelength-transfer` model covers them. X-Shooter has no `rotator-flexure-model` block, so nothing changes there.

The utility applies the model in these cases. `SKY SHIFT O<N> SRC` is then `model`, with the comment `flexure model at ABSROT`:

- **Fallback.** An order that the sky lines could not shift (`SKY SHIFT O<N> SRC` would be `none`) takes the model shift. `SKY SHIFT O<N> ERR` is the rms of the model times the dispersion of the order.
- **Tuning switched off.** With `tune-wavelength-to-skylines: False`, every order with a curve takes the model shift, with the same uncertainty. `SKY TUNING` stays `skipped: switched off`.
- **Attached arc.** Every order with a curve takes the shift between the rotator angles of the science frame and the arc. `SKY SHIFT O<N> ERR` stays the attached-arc value (VIS) or the `untuned` value (NIR), and `SKY TUNING` stays `skipped: attached arc`.

For SOXS NIR, the model also gives the first shift of the global sky-line fit when no order measured one. The not-flat-fielded extraction gets the same shifts as the flat-fielded one. A frame with no usable `ESO ADA ABSROT` gets no model shift. When the header of the dispersion map cannot be read, the rotator angle of the arc is unknown: the utility logs a warning and applies no model shift.

For each frame, the utility writes two QCs:

- `SKY FLEX PRED PX` is the shift that the model predicts for the frame.
- `SKY FLEX RESID PX` is the shift that the sky lines gave minus the prediction. For SOXS VIS, the sky shift is `SKY SHIFT O4 PX`, the i order. For SOXS NIR, it is the median of the `SKY SHIFT O<N> PX` values of the orders fitted to their sky lines, counted once for each sky line.

The utility logs a warning when the absolute value of `SKY FLEX RESID PX` is more than 2 px. This is about 3 times the rms of the model. It can mean a wrong sky-line match, or a frame that is off the curve. The QCs have no acceptable range, so they never fail a recipe. `SKY FLEX RESID PX` is written only when an order has a shift measured from its sky lines (order i in VIS), because there is nothing to compare otherwise.

The utility writes no flexure QC, and logs one info line, when the frame has no usable `ESO ADA ABSROT` (a daytime frame, or the placeholder of 0 for both `ESO ADA ABSROT END` and `ESO TEL PARANG START`). It writes no flexure QC and logs no info line when `apply-flexure-model` is `False`. A nod or offset recipe extracts more than once. The QC table always holds the values of the last extraction: if the last extraction makes no check, the cards of the earlier one are removed, and if it measured no sky shift, only `SKY FLEX PRED PX` is kept.

Set `apply-flexure-model: False` in the recipe block of the settings file to switch the model off, both its shifts and its QCs. The default is `True`. A settings file without the key uses the model. Any value other than `True` or `False` raises an error. The `soxspipe prep` command adds the key to a session settings file that lacks it.

### 4 Merging of spectral orders

The spectrum is extracted on each order separately. When all orders are extracted, they are merged together in a single spectrum. Since regions of different orders overlap in the wavelength space, they are first rectified on a common, equally spaced wavelength grid in order to merge together. Flux during resampling is conserved. 

Before the merge resamples, it drops each pixel whose variance is more than 1 000 000 times the median variance of the 101 pixels around it. A pixel like this has almost no information, but resampling by linear interpolation would still carry its flux into the merged spectrum. The pixel is removed from the flux, variance, and sky columns. The extracted orders table keeps it. The merge writes the number of dropped pixels to the log. Set `merge-variance-clip-factor` in the recipe block of the settings file to change the factor. A settings file without the key uses 1 000 000, and `inf` switches the mask off. The value must be a number above 1. On the recorded VIS and NIR extractions, sky-line pixels reach 560 000 times the local median at most, so they are kept.

#### The robust boxcar columns

The robust boxcar extraction is the sum of the unmasked rectified pixels across the slit, with no object profile. The SOXS merge resamples it onto the same grid as the flux, with the same weights and the same dropped pixels. It is written as the `FLUX_BOXCAR_COUNTS` column, in electrons. A bin with no data holds 0, as in the other columns. The boxcar has no error column. In a stack of cycles, `FLUX_BOXCAR_COUNTS` is the median of the cycles, as `FLUX_COUNTS` is.

The [flux calibration](flux_calibration.md) passes `FLUX_BOXCAR_COUNTS` through exactly the same factors as `FLUX` and writes the result as `FLUX_BOXCAR`. The join scales the NIR `FLUX_BOXCAR` with the NIR `FLUX`. The Phase 3 product carries `FLUX_BOXCAR` (see [The table columns](../recipes/soxs_join.md#the-table-columns)).

Both columns come after every other column of their table, so the older columns keep their places. The X-Shooter merge does not write them.

#### The `QUAL` column

The merged spectrum of a SOXS arm has a `QUAL` column of integers. 0 means a good bin. The bits add up when a bin has more than one reason.

| Name | Value | Value before DY-1322 | Meaning |
|-----|-------|----------------------|---------|
| `QUAL_MASKED_PIXEL` | 32 | 2 | Masked pixels (bad pixels, or cosmic rays in the detector mask) hold more than `qual-weight-threshold` (default 0.05, which is 5%) of the extraction weight of the bin. |
| `QUAL_CLIP_REJECTED` | 64 | 16 | Pixels that the residual clip of the optimal extraction (Horne 1986 step 8) rejected hold more than `qual-weight-threshold` (default 0.05, which is 5%) of the extraction weight of the bin. The clip leaves a pixel out of the optimal sum only. |
| `QUAL_SLIT_EDGE` | 128 | 4 | The slit edge cuts the object in a slice that contributes to the bin. |
| `QUAL_NO_DATA` | 256 | 1 | No data: no pixel overlaps the bin (for example the gap between two orders), or the variance clip left out every pixel that overlaps it. Flux and `ERR_COUNTS` are 0 and `SNR` is NaN. |
| `QUAL_STACK_REJECTED` | 512 | 8 | A stack of spectra has a row for the bin that cannot contribute to it. |

The bit values rise in the order the reduction sets them. Values 1 to 16 are the reasons a master calibration flags a pixel (see `soxspipe/commonutils/qual_bits.py`), and a merged spectrum does not carry them. Products written before DY-1322 use the older values in the third column.

The optimal extraction corrects the flux for a masked or clip-rejected pixel, because it knows the object profile. A pixel with little weight therefore has little effect on the flux, and it does not flag the bin. The test has these steps:

1. Each pixel of a slice has the weight $P^2/V$: the square of the object profile over the variance. A masked pixel can have a variance that is zero, negative, or not finite. Such a pixel takes the median variance of the other pixels of its slice.
2. Each slice has a masked share, the weight of its masked pixels divided by the weight of all its pixels, and a clip-rejected share in the same way.
3. The merge averages each share in each bin, with the same weights as the flux.
4. The bin gets `QUAL_MASKED_PIXEL` when its masked share is greater than `qual-weight-threshold`, and `QUAL_CLIP_REJECTED` when its clip-rejected share is greater than `qual-weight-threshold`. The two shares are not added together.

Set `qual-weight-threshold` in the recipe block of the settings file. The default is 0.05, and a settings file without the key uses 0.05. The value must be at least 0 and less than 1. 0 flags a bin for any masked or clip-rejected pixel with a weight above 0, so a pixel where the object profile is 0 does not count. In a stack of spectra, such as the cycles of a nod, each spectrum is tested on its own, and a bin of the stack gets each bit that a spectrum in the stack has there.

When the extraction finds no object trace, it uses the boxcar sum. The aperture is centred on the slit centre, or where the nod offset puts the object for nodding frames. A boxcar does not correct for a masked pixel, so any masked pixel flags the bin, whatever the threshold is.

**`FLUX_BOXCAR` can read low in a bin that is not flagged.** The robust boxcar leaves masked pixels out and does not correct for them, but `QUAL` describes `FLUX`. A bin with a masked share at or below `qual-weight-threshold` does not get `QUAL_MASKED_PIXEL`, and its `FLUX_BOXCAR` lacks the flux of the masked pixels.

The extracted orders table (`_EXTRACTED_ORDERS`) keeps the detail. Its `qual` column has `QUAL_MASKED_PIXEL` or `QUAL_CLIP_REJECTED` for a slice with any such pixel, with no threshold. Its `maskedWeightShare` and `clipRejectedWeightShare` columns have the two shares of each slice, from 0 to 1. The table of a boxcar extraction does not have the two share columns.

A bin that loses only some of its pixels to the variance clip keeps the others and gets no `QUAL_NO_DATA`. `QUAL_MASKED_PIXEL`, `QUAL_SLIT_EDGE` and `QUAL_CLIP_REJECTED` come from the pixels that have a weight above 0 in the bin, so a pixel the variance clip left out does not set them. A masked or clip-rejected pixel counts only when it is on the order and, in the optimal extraction, has weight in the object profile. A pixel that the clip rejects sets `QUAL_CLIP_REJECTED` and not `QUAL_MASKED_PIXEL`, so `QUAL_MASKED_PIXEL` keeps its meaning of a pixel that the detector mask flagged. The merge adds no row and drops no row.

The rectified 2D spectrum (`_2D.fits`) has `QUAL_CLIP_REJECTED` too. The extraction finds the clip rejects on its own rectified grid, which is centred on the object, and the 2D spectrum uses the fixed full-slit grid. The extraction therefore maps its rejects back to detector pixels: a pixel is a reject when at least half of its area lies in rejected cells. The full-slit rectification then flags a cell when more than 0.2 of its area is rejected pixels, the same rule as for bad pixels (`QUAL_MASKED_PIXEL`), and the merge to the log-wavelength grid gives a bin `QUAL_CLIP_REJECTED` when any overlapping cell has it. The 2D QC panel draws the cells with `QUAL_CLIP_REJECTED` in orange, like the cells with `QUAL_MASKED_PIXEL`.

The flux calibration keeps a bin with `QUAL_NO_DATA` at flux 0 and `ERR` 0, and a stack leaves such a bin out of its median and variance. A bin that has `QUAL_NO_DATA` in every frame of the stack keeps its row with `QUAL_NO_DATA`.






### 5 Telluric-line shift of the star

After the sky-line tuning, the utility measures how far the telluric absorption lines of the star are from their catalogue wavelengths. It reports the result as QC values. In the NIR arm and the 5 arcsec slit it then corrects the wavelengths for the shift (see "Correction of the NIR wavelengths" below). In every other case the measurement changes no wavelength.

The sky fills the slit evenly, so the tuning makes the wavelength scale right for light that enters at the centre of the slit. The telluric lines are carried by the star, so they enter the slit where the star is. The shift of the telluric lines is therefore the centring offset of the star across the slit width, plus any error that the sky-line tuning left. In a narrow slit the centring part is close to 0, so a narrow-slit value measures the tuning error only. In a 5 arcsec slit the star can sit up to about 1 Å from the slit centre.

The utility uses the sky-tuned orders of the flattened extraction, before the orders are merged, before the flux calibration and before any barycentric correction. The not-flattened extraction measures nothing. It applies the correction of the flattened extraction of the same frame, if there is one.

The line list is `telluric_lines.fits` in the static calibrations. It holds telluric absorption lines from the HITRAN database (H₂O and O₂), in air wavelengths, for these bands:

| Arm | Band | Lines in the list |
| --- | --- | --- |
| VIS | O₂ B (686 to 697 nm) | 9 |
| NIR | H₂O (920 to 980 nm) | 35 |
| NIR | H₂O (1110 to 1160 nm) | 19 |
| NIR | H₂O (1400 to 1500 nm) | 9 |
| NIR | H₂O (1750 to 1850 nm) | 12 |

The H₂O band at 920 to 980 nm is in the NIR list because the VIS arm ends at 850 nm and the NIR orders 20 and 21 cover this band. The list has no O₂ A band and no CO₂ band. The H₂O band at 714 to 735 nm is built, but at the resolving powers of the build no line passed the selection, so it is dropped from the list. One list serves every slit width.

In practice the VIS measurement works for bright standards only. The VIS list has one band, so a VIS spectrum needs at least 5 usable lines in the O₂ B band. On the VIS standard of 2026-01-16 (signal-to-noise ratio 154) the measurement uses 8 lines. A faint VIS spectrum, for example a science object with a signal-to-noise ratio near 3, reads `not measured`.

The list is built by `tools/build_telluric_lines.py`. The script fetches the lines with the `hapi` module from hitran.org, models each band, runs the fit of this utility on the model, and keeps the lines that give a stable centre. A line is kept only if the fit works in every model and the line is neither too shallow nor saturated. The fitted centre of the line must also stay at one place when the resolving power and the water column change. A line that fails this is blended with a neighbour. Of two kept lines that are very close, only the stronger stays. The script drops each band that has fewer than 5 lines left. The models run from the lowest resolving power of each arm up to a resolving power of 5000. The lowest resolving power of an arm is the lowest measured value of its nominal resolving power per slit (`SPEC_RES`): the `SLIT1.5` value, 2811 for VIS and 3462 for NIR. The `SLIT5.0` value is derived from `SLIT1.0`, not measured, and is not used. At the `SLIT5.0` values, and at a resolving power of 1500, no line passes the selection in any band, because the fit cannot follow a line that wide.

The header of the `TELLURIC_LINES` extension of `telluric_lines.fits` records the settings of the build as `HIERARCH` cards: the temperature, the pressure, the airmass and the column of H₂O and of O₂ of the model, the factors on the H₂O column, the resolving powers of each arm, the limits on the line depth, the largest move of the fitted centre, the largest offset from the HITRAN wavelength, the distance below which two features are one, the fewest lines of a band and the bands that were dropped. Read the values there. This page does not repeat them.

The `WAVELENGTH` column of the list (nm, air) is the fitted centre of the model line, which is what the fit returns on the model. The `LINE_NM` column is the HITRAN wavelength of the line in air. The two differ for a line that has a close neighbour. The star is compared with `WAVELENGTH`, so a blend does not bias the shift.

To rebuild the list, run the script with the interpreter of the `soxspipe` environment. Put the repository and a copy of the `hapi` package on `PYTHONPATH`. Do not install `hapi` into the environment. The script docstring has the full usage.

```bash
PYTHONPATH=/path/to/soxspipe:/path/to/dir/with/hapi \
    python tools/build_telluric_lines.py --cache /path/to/hitran/cache \
    --lowest-r-vis 2811 --lowest-r-nir 3462 \
    --out soxspipe/resources/static_calibrations/soxs/telluric_lines.fits
```

The script prints the number of lines of each band and the bands that it dropped.

For each line in an order, the utility fits a Gaussian absorption line on a straight continuum in a window of ±2.5 times the width of a line at a resolving power of 4000. The shift of the line is the fitted centre minus the catalogue wavelength. A fit is rejected when the centre or the width reaches the edge of its allowed range, when the line is shallower than 3 percent, or when the shift is more than 3 Å. When two orders overlap, the fit with the smaller centroid error is used.

A band counts as measured when it has at least 5 lines with a centroid error below 0.3 Å. A value from one measured band is accepted, so there is no minimum number of bands. `TELL SHIFT ERR` and the per-band values show how far to trust it. Any other band is reported as `not measured`. The values are:

- `TELL SHIFT` (nm): the median shift of all lines in the measured bands.
- `TELL SHIFT ERR` (nm): 1.4826 times the median absolute deviation of the line shifts, divided by √N.
- `TELL NLINES`: the number of lines used.

These three QCs always go to the header of the products. The QC table also holds `TELL SHIFT <band>`, `TELL SHIFT ERR <band>` and `TELL NLINES <band>` for each band. When no band is measured, `TELL SHIFT` and `TELL SHIFT ERR` read `not measured` and `TELL NLINES` is 0, as `SKY TUNING` reads when it is switched off. A nod or offset recipe keeps one set of these QCs for each extraction, and the last one wins, as `SKY SHIFT` does. The values have no acceptable range and never fail a recipe. A QC plot (`TELLURIC_SHIFT_QC_PLOT`) shows the shift of each line against wavelength, coloured by band, with the median marked.

Set `measure-telluric-shift: False` in the recipe block of the settings file to switch the measurement off. The default is `True`. A settings file without the key measures. Any value other than `True` or `False` logs a warning, and the utility measures as if the value were `True`. An error inside the measurement is logged as a warning and the recipe goes on. A missing or malformed line list is logged as an error and the recipe also goes on. X-Shooter has no telluric line list, so it measures nothing. When the measurement is off, no correction is applied.

#### Correction of the NIR wavelengths

The shift of the star's telluric lines in the NIR is one constant offset in detector pixels for each extraction (DY-2288). A line reads `p` times the local pixel scale too red. Because the pixel scale grows toward the red, the shift in Å grows too. The utility fits `p` to the measured bands and subtracts `p` times the pixel scale (`pixelScaleNm`) from the wavelength of every pixel of every NIR order:

- `p = Σ w_b d_b s_b / Σ w_b d_b²`, over the measured bands `b`. `s_b` is the band's median line shift, `e_b` its error, and `d_b` the median pixel scale at its measured lines. The weight is `w_b = 1 / (e_b² + (0.15 Å)²)`. The 0.15 Å is the error floor of the line list. Without it the 940 nm band, with the most lines, would set `p` alone.
- The error of `p` is `σp = 1 / sqrt(Σ w_b d_b²)`.
- One measured band is enough. When no band is measured, no wavelength changes.
- The correction runs after the sky-line tuning and before the merge. The merged spectrum, the flux calibration, the response, the barycentric correction, Phase 3 and the rectified 2D spectrum all use the corrected wavelengths. The 2D spectrum adds the same correction to its wavelength layer, at the pixel scale of each column.

The correction applies only in these cases:

- The arm is NIR. The VIS arm has only the O₂ B band, so it is not corrected.
- The slit is 5 arcsec wide. In a narrow slit the measured shift is close to the scatter of the method, and nobody has yet shown that it is a centring offset (DY-2464 is the test that would show it).
- The recipe setting `apply-telluric-shift` is `True`. It sits in the `nir` block of the stare, nod and offset recipes and of their standard-star recipes, with a default of `True`. A settings file without the key applies nothing. Any value other than `True` or `False` logs a warning and applies nothing.

**Emission that fills the slit moves with the correction.** The sky-line tuning was right for light that fills the slit, such as the emission lines of a host galaxy. The correction moves that light by the star's offset too. The correction is for the point source.

The products record the correction:

- `TELL CORR` (`T` or `F`) goes to the header whenever the shift was measured. A recipe with the `apply-telluric-shift` key also writes `F` when nothing was measured, so that `SPEC_SYE` of a stack can tell its uncorrected extractions apart.
- When the correction is applied, the QC table also holds `TELL CORR PX` and `TELL CORR PX ERR` (the pixel offset and its error), `TELL CORR ERR` (see below) and `TELL CORR <band>`, the shift removed at each band that has catalogue lines in the orders. No band card goes to the header.
- `TELL CORR ERR` is `σp` times the largest median pixel scale of the orders, combined in quadrature with 0.11 Å, the scatter between repeat extractions of one star that DY-2288 measured. When every extraction of a spectrum was corrected, `SPEC_SYE` is the largest `TELL CORR ERR` in place of the largest `SKY SHIFT O<N> ERR`. When only some were, `SPEC_SYE` is the larger of the two.

An error inside the fit is logged as a warning, and the wavelengths stay as the sky-line tuning left them.

### Utility API



:::{autodoc2-object} soxspipe.commonutils.horne_extraction.horne_extraction
:::
