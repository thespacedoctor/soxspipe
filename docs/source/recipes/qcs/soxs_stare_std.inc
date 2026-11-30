:::{table} Quality Control metrics calculated in the `soxs_stare_std` recipe. Note that the acceptable ranges are enforced only for standard stars, not for science frames.
:name: soxs_stare_std_qc
:class: longtable
:widths: 15, 45, 10, 30

| Label                | Description                                                | Unit      | Acceptable Range |
| -------------------- | ---------------------------------------------------------- | --------- | --------- |
| `BADPIX FRAC`      | Fraction of bad pixels                                     |           | VIS: [0.0,0.01], NIR: [0.00,0.01] |
| `INNER ORDER PIX MEAN` | Mean inner-order pixel value                          | electrons | VIS: [-40,60], NIR: [-40,60] |
| `INNER ORDER PIX SUM`  | Sum of all inner-order pixel values                   | electrons | - |
| `BADPIX NUM`         | Number of bad pixels                                       |           | - |
| `COSMIC RAY PIX NUM` | Total number of pixels L.A.Cosmic flagged as cosmic rays, over all raw frames. Written only if `use_lacosmic` is on. The count in each frame is in the header of its extension of the `LACOSMIC_MASK` product | pixel | - |
| `N ORDERS`              | Number of orders containing an object trace                |           | VIS: 4, NIR: 15 |
| `SAMPLES DET NUM`                | Number of samples where a continuum is detected            |           | - |
| `SAMPLES DET FRAC`                | Fraction of samples where a continuum is detected        |           | VIS: [0.93,1.0], NIR: [0.7,1.0] |
| `SAMPLES TOT NUM`                | Total number of samples along orders                       |           | - |
| `SAMPLES CLIP NUM`                | Number of continuum sample clipped during solution fitting |           | - |
| `SAMPLES CLIP FRAC`                | Fraction of detected continuum samples clipped during solution fitting |           | VIS: [0.0,0.2], NIR: [0.0,0.3] |
| `X RES MAX`              | Maximum residual in continuum fit along x-axis        | px        | - |
| `X RES MIN`              | Minimum residual in continuum fit along x-axis        | px        | - |
| `X RES SD`              | Std-dev of residual continuum fit along x-axis        | px        | VIS: [0.0,0.2] | 
| `Y RES MAX`              | Maximum residual in continuum fit along y-axis        | px        | - |
| `Y RES MIN`              | Minimum residual in continuum fit along y-axis        | px        | - |
| `Y RES SD`              | Std-dev of residual continuum fit along y-axis        | px        | NIR: [0.0,0.5] |
| `EFF MEDIAN` | The median efficiency (global) |  | VIS: [0.04,0.30], NIR: [0.02,0.2] |
| `SNR MEDIAN` | The median signal-to-noise ratio across all orders (global) |  | VIS: [50,1000], NIR: [7,200] |
| `EFF MEDIAN O<N>` | The median efficiency in order N |  | - |
| `SNR MEDIAN O<N>` | The median signal-to-noise ratio in order N |  | - |
| `EXTRACT APERTURE WIDTH` | Height of the extraction aperture in rows of the rectified order image. `BGFLUX` is `SKY_COUNTS` times this width. Written to the QC table only, not to the header, when a sky model was subtracted | px | - |
| `SLIT DRIFT` | Fitted slit position of the object trace 5% in from the red end of the reddest order, minus that 5% in from the blue end of the bluest order. Signed. Fallback orders are skipped. Not written if every order fell back | arcsec | - |
| `SLIT ZERO WLEN` | Wavelength where a fitted order curve crosses slit position 0. A sign change between two orders does not count. Written only if such a crossing exists. If there are several, the bluest is recorded | nm | - |
| `N ORDERS SLIT EDGE` | Number of orders where the object spills over the slit edge. Flux beyond the slit edge is lost and the extraction in these orders is unreliable. An order spills when more than 20% of its wavelength slices are cut off at the slit edge | | 0 (a spill fails the recipe when it builds the response curve; set in the recipe code, not in `qc-acceptable-ranges`) |
| `SLIT ILLUM OFFSET O<N>` | Along-slit offset of the sky image from the master flat (order N). Written for each order with a usable offset, and only if `slit-illumination: measure-offset` is on. Positive when the sky image sits toward +SLIT | arcsec | - |
| `SLIT ILLUM APPLIED` | 1 if the slit offsets were used to mask the sky model, 0 if no order had a usable offset | | - |
| `SLIT ILLUM N ORDERS` | Number of orders with a usable slit offset | | - |
| `SKY TUNING` | `skylines` if the wavelength solution was tuned to the sky lines, `skipped: attached arc` if a SOXS arc taken within 7 minutes of the science exposures (end of the earlier exposure to start of the later) and within 5 degrees of rotator angle made the tuning unnecessary | | - |
| `SKY SHIFT O<N>` | Wavelength shift that the skyline tuning added to the wavelength solution of order N. Written for every order. For SOXS VIS orders 2 (u) and 3 (g) it is the modelled shift if the model applied, and 0 if not | nm | - |
| `SKY SHIFT O<N> PX` | The same shift as detector motion along the dispersion axis, using the signed dispersion of the order. Positive means the features moved to larger pixel numbers. Not written for an order with no usable dispersion | px | - |
| `SKY SHIFT O<N> SRC` | Where the shift of order N came from: `measured` (from the sky lines of the order), `model` (predicted: the SOXS VIS r, u and g orders, and the NIR orders whose shift comes from the cross-order global fit) or `none` (no shift was applied, so the 0 in `SKY SHIFT O<N>` is a placeholder). The comment gives the reason. Written for every order that has a `SKY SHIFT O<N>` card | | - |
| `SKY SHIFT O<N> ERR` | The uncertainty of the shift of order N, set by where the shift came from (`SKY SHIFT O<N> SRC`): for `measured` (VIS i, and VIS r when it is not predicted), the standard error of the median of the kept sky-line offsets; for the SOXS VIS r order predicted from i, or combined with that prediction, the r-from-i model rms times the dispersion (the combined value is the inverse-variance uncertainty); for the u and g orders from the transfer model, the leave-one-night-out rms of the model times the dispersion; for a NIR order in the velocity fit, the rms of the sky lines of the velocity orders about the velocity times the dispersion; for a NIR pixel-fit order (`own-correction-orders`) with an offset of its own, the standard error of that offset times the dispersion, and for every other pixel-fit order (including an order that keeps its own measured shift, and every order after a velocity-only fallback), `SKY FIT RMS PX` times the dispersion; for a NIR order tuned without the global fit, which has no `SKY FIT RMS PX`, the `untuned` value; for `none`, and for every order when the tuning is switched off, the per-arm `untuned` value of `sky-shift-uncertainty-nm`; for an attached arc, the `attached-arc` value (VIS) or the `untuned` value (NIR, which has no `attached-arc` value). A nod or offset recipe keeps the largest value over its extractions. `SPEC_SYE` of the merged spectrum is the largest of these values. Written for every order of a SOXS VIS or NIR frame | nm | - |
| `SKY FLEX PRED PX` | The shift that the rotator-flexure model predicts for the frame, as detector motion along the dispersion axis. It is the curve at the `ESO ADA ABSROT` angle of the frame minus the curve at the angle of the arc. An arc with no usable `ESO ADA ABSROT` (a daytime arc) counts as 0. SOXS VIS uses the curve of order i, and SOXS NIR uses one curve for the whole arm. Written only when the frame has a usable `ESO ADA ABSROT` and at least one order has a shift measured from its sky lines. X-Shooter has no model and writes nothing. Information only: it changes no wavelength | px | - |
| `SKY FLEX RESID PX` | The shift that the sky lines gave minus `SKY FLEX PRED PX`. For SOXS VIS the sky shift is `SKY SHIFT O4 PX`. For SOXS NIR it is the median of the `SKY SHIFT O<N> PX` values of the orders fitted to their sky lines, counted once for each sky line. The utility logs a warning when the absolute value is more than 2 px. It has no acceptable range, so it never fails the recipe. A nod or offset recipe keeps the value of its last extraction, and no value if its last extraction makes no check | px | - |
| `VRAD BARYCOR` | Barycentric correction at the mean time of the on-target frames, towards the target position (La Silla, astropy `radial_velocity_correction`). A positive value means the wavelengths are multiplied by `1 + v/c`. Written to the header of every merged spectrum. The final science spectrum is shifted by it. A standard star, a `_F<n>` spectrum and a `_CYCLES` spectrum are not. See the [barycentric_correction](../../utils/barycentric_correction.md) utility | km/s | - |
| `VRAD HELICOR` | Heliocentric correction at the same time and position. Written to the header of every merged spectrum | km/s | - |
| `SKY LINE SNR O<N>` | Combined signal-to-noise of the catalogue sky lines in order N. Written for each SOXS VIS order measured from its own sky lines (orders 1 and 4). The skyline tuning does not apply the shift of an order below 5.4 | | - |
| `TELL SHIFT` | Median shift of the star's telluric absorption lines (fitted minus catalogue wavelength, air) over the lines of the measured bands, after the sky-line tuning. For a star in a wide slit it is mostly the centring offset of the star across the slit width. It is informational: it changes no wavelength and has no acceptable range. Reads `not measured` when no band is measured. See the [horne_extraction](../utils/horne_extraction.md) utility | nm | - |
| `TELL SHIFT ERR` | Robust scatter of the line shifts (1.4826 times the median absolute deviation) divided by √N. Reads `not measured` when no band is measured | nm | - |
| `TELL NLINES` | Number of telluric lines used for `TELL SHIFT`. 0 when no band is measured | | - |
| `TELL SHIFT <BAND>`, `TELL SHIFT ERR <BAND>`, `TELL NLINES <BAND>` | The same three values for one telluric band. A band counts as measured when it has at least 5 lines with a centroid error below 0.3 Å, and reads `not measured` otherwise. Written to the QC table only, not to the header | nm | - |
| `SKY HOST LINES MASKED` | Number of host emission-line windows left out of the sky fit, after merging windows of different orders. Written only when at least one was found. Information only: it has no acceptable range | | - |
| `SKY HOST REDSHIFT` | Host redshift inferred from at least 2 detected host-line windows that agree on it. Written only when one was inferred. Information only | | - |
| `SKY HOST LINES INFERRED` | Number of companion host-line windows added at the inferred redshift that touch no detected window of any order, after merging windows of different orders. Written only when a redshift was inferred. Information only | | - |
| `UG SHIFT SOURCE` | How the SOXS VIS u and g shifts were found: `model` (predicted from the r and i shifts and the rotator angle) or `none` (u and g left unshifted). The comment gives the reason. Written only for SOXS VIS | | - |

:::

In the labels that end in `O<N>`, `<N>` is the order number. For the SOXS UV-VIS arm the order numbers are 1 (r), 2 (u), 3 (g), and 4 (i). The same numbers are used in the products, plots, and logs. The UV-VIS spectrograph page lists the wavelength range of each order.
