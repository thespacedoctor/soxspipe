# Release Notes

* **FEATURE**: NIR stare, nod and offset spectra in the 5 arcsec slit, standards included, are corrected for the measured telluric-line shift of the star: one pixel offset fitted to the measured bands is removed, times the local pixel scale, from every order and from the rectified 2D spectrum; new NIR setting `apply-telluric-shift` (default `True`), header card `QC TELL CORR` (T/F), QC-table rows `TELL CORR PX`, `TELL CORR PX ERR`, `TELL CORR ERR` and `TELL CORR <band>`, and `SPEC_SYE` becomes `TELL CORR ERR` when corrected; the wavelengths of VIS, other slits and spectra with no measured band are unchanged; `QC TELL CORR = F` is written when the shift was measured but not applied, or when the recipe has `apply-telluric-shift` but measured nothing, so X-Shooter spectra get no card (DY-2462).
* **FEATURE**: the SOXS order-merged spectra gain `FLUX_BOXCAR_COUNTS`, the robust boxcar extraction merged like `FLUX_COUNTS`, and the flux-calibrated tables and the Phase 3 product gain `FLUX_BOXCAR`, calibrated and NIR-scaled like `FLUX` with `TUCD` `phot.flux.density;em.wl` and no error column; the Phase 3 checker and the docs list it (DY-1339).
* **FEATURE**: the Phase 3 checker compares `TELAPSE`, `TMID`, `SPEC_VAL` and `SPEC_BW` with the primary header, checks a wrong `ASSOM` and the layout, values and WCS of each linked 2D file, and takes the `ORIGFILE` of a failed product's file as its name without the `_FAILED` that follows `_ph3`; a failed product renames its 2D files with it to `<ph3 stem>_FAILED_2D.fits` and refuses, before changing any file, to rename over an earlier failure or a symbolic link, or in a product folder that is or sits below one (DY-2374).
* **FEATURE**: the `soxs-join` recipe writes the Phase 3 product of an observation, `SOXS_<template start>_<STARE|NOD|OFFSET>_ph3.fits` for two good arms (UV-VIS and NIR joined) or `SOXS_<ARM>_<template start>_<mode>_ph3.fits` for one, with its preview. It fails the SOF when no arm is good, renames a product that fails the Phase 3 checker `_FAILED`, refuses a name taken by another `PROV1`, gives the `product_frames` row the Phase 3 name and removes the single-arm product that a joined product retires. `reduce all` now runs the join SOFs (DY-2372).
* **FEATURE**: stare, nod and offset write the rectified 2D spectrum of a final science spectrum beside the merged spectrum: `<SOF>_2D.fits` from the sky-subtracted stare stack, the stacked A-B frame or the ON-OFF frame, and `<SOF>_2D_NOSKYSUB.fits` for stare. It takes the 1D joins, response, extinction and barycentric velocity, and `QUAL_STACK_REJECTED` marks the cells where the stack clip removed more than half of the contributing frames. A nodding SOF reduced as stare writes the mean of its two positions, and the 2D file is cut at the joins of the final 1D stack. `--no-stack` and standard stars write none, and the sof map predicts both product rows (`SCI_SLIT_FLUX_2D_<ARM>`, `SCI_SLIT_FLUX_2D_NOSKYSUB_<ARM>`) (DY-2367).
* **FEATURE**: the data organiser writes one `soxs-join` SOF per observation from `product_frames`, pairing the UV-VIS and NIR merged spectra that hold the same `(OBS ID, TPL START)` set and mode (a nod SOF reduced as stare joins as `NOD`), and warns when a frame has no `eso tpl start`; `reduce all` skips the new `soxspipe join` recipe, a stub, until the join is built, and says so in the log (DY-2370).
* **FEATURE**: new `phase3_preview` module draws the single-panel PNG preview of a Phase 3 product (`FLUX` with an `ERR` band against `WAVE`, joined or single-arm, titled with the object, the arm and the `FLUXCAL` state), names it `<ph3 stem>_preview.png` and returns the `ASSON1`, `ASSOC1` and `ASSOM1` values; no recipe uses it yet (DY-2363).
* **FEATURE**: new `joined_keywords` module makes the header, table-header cards and QC rows of the joined spectrum from its two arms (`EXPTIME` median, `TEXPTIME` maximum, `NCOMBINE` sum, `SPEC_RES` mean, `LAMRMS` pooled, `SPEC_SYE` maximum, `APERTURE`, `TELAPSE`, `TMID`, `SNR`, `WAVELMIN`, `WAVELMAX`, `QC NIR SCALE` and mean `VRAD`), and `phase3_check_joined` checks a joined product alone and against its arms; no recipe uses them yet (DY-2369).
* **FEATURE**: one-row `SPECTRUM v2.0` projection for the Phase 3 product, with the DY-2293 column descriptors, and checker rules for its table and range keywords (DY-2362).
* **FEATURE**: the rectified 2D module writes the `FLUX`, `ERR` and `QUAL` file with an `AWAV-LOG` by `SLIT` WCS, and `rectified_2d_file_name` names it; no recipe uses it yet (DY-2366).
* **FEATURE**: new join module scales the NIR spectrum to the UV-VIS, cuts at the `join-wavelength-nm` setting and adds an `EXPOSURE` column, with a `soxs-join` settings block; no recipe uses it yet (DY-2368).
* **FEATURE**: new `rectified_spectrum` module merges the rectified full-slit orders on the log-λ grid and flux-calibrates them; no recipe uses it yet (DY-2365).
* **FEATURE**: a stack sets `QUAL_STACK_REJECTED` on each bin where a stacked spectrum has a row but cannot contribute (DY-2353).
* **FEATURE**: the `soxs-join` recipe copies the rectified 2D spectra of each arm beside the Phase 3 product, found through `product_frames`, as `<ph3 stem>_2D*.fits` (`<ph3 stem>_UVVIS_2D*.fits` and `<ph3 stem>_NIR_2D*.fits` in a joined product), linked from `ASSON2` with `ASSOC = 'ANCILLARY.2DSPECTRUM'` and `ORIGFILE` set to the new name, with the NIR `FLUX` and `ERR` of a joined product multiplied by `QC NIR SCALE`; a missing 2D file fails the SOF before any file is written (DY-2373).
* **FEATURE**: new `--noplots` option for every recipe command and for `reduce all` and `reduce sof`, and new `qc-plots` setting (default `True`), skip saving the QC plots for a faster run: no QC plot PDF is written and the recipe product table lists none; the option overrides the setting and is refused with `--showplots` (DY-1327).
* **FEATURE**: `--showplots` shows each recorded QC plot in a window as it is saved, for every recipe command and for serial `reduce all` and `reduce sof`; the run waits until the window is closed. It is refused with `-m`, `-w` or the watch daemon, and stops at startup when there is no display. Every QC PDF is now saved through `toolkit.save_qc_plot` (DY-1343).
* **FEATURE**: new developer tool `tools/fitsverify_products.py` runs `fitsverify` over the FITS products in a workspace's `reduced` and `qc` folders, skips raw frames, lists every warning and error, and exits nonzero on any; CI does not run it (DY-2080).
* **ENHANCEMENT**: the Phase 3 preview PNG now looks like the flux-calibrated QC plot: the spectrum with its smoothed flux, telluric bands and sky lines; the sky-subtracted 2D spectra below it (UV-VIS and NIR side by side in a joined product, each aligned in wavelength with the spectrum, in counts for an uncalibrated product); then the signal-to-noise ratio and the `BGFLUX` sky. A 2D file that cannot be read or drawn leaves its panel out and does not fail the product (DY-2742).
* **ENHANCEMENT**: the Phase 3 preview marks the order joins on the spectrum row, read from the new `ESO QC ORDER JOIN WAVE <red>-<blue>` header cards that stare, nod, offset and response now write (nm), and marks the 30 brightest sky lines in all, shared between the arms by their wavelength span, in one clearly visible grey style; arms reduced before this change show no joins (DY-2744).
* **ENHANCEMENT**: SOXS NIR `lacosmic-grow-pixels` is 1 (was 0) in the stare, nod and offset recipes and the stare and nod standards, so the wings of NIR cosmic-ray tracks are masked like VIS ones, now that the sky-line background keeps L.A.Cosmic off the OH lines; `soxspipe prep` moves a workspace still on the old default of 0 to 1 (DY-2716).
* **FEATURE**: stare, nod and offset, and the stare and nod standards, mask saturated raw pixels (at or above the arm's `saturation` level: SOXS VIS 65535 ADU, SOXS NIR 45000 ADU plus the near-0 "holes" the NIR ramp fit leaves in saturated cores, X-Shooter from its detector parameters) and count the new `N SATURATED TRACE` QC, the dispersion pixels whose object trace (within 3 arcsec of the object, inside `WLMIN`-`WLMAX`) holds a saturated pixel; at 10 or more a standard-star recipe fails through the new `n-saturated-trace` range (`[-1, 10]`, every arm) and a science recipe logs a warning instead of failing; the new information-only `N SATURATED PIXELS` QC counts the most saturated raw frame, in `soxs_mflat` too, which neither masks nor fails; `soxspipe prep` adds the range to existing workspaces (DY-2721).
* **ENHANCEMENT**: `reduce all -m` keeps the warnings of its worker processes off the terminal and prints one line per recipe group, `N warnings from M reductions; see the per-recipe .log files`, when there are any, where M counts the reductions the group ran; errors still print, and serial runs still print warnings on the terminal. In serial and `-m` runs alike, a recipe's own warnings now also go to its `.log` file beside the Python warnings (DY-2728).
* **ENHANCEMENT**: the optimal-flux panel of the extracted-spectrum QC plot (`EXTRACTED_ORDERS_QC_PLOT`) also draws the 1σ error, the square root of the variance spectrum, as a thin black line with a legend entry; the panels and figure size are unchanged (DY-1333).
* **ENHANCEMENT**: the two messages for an order with no slit-illumination offset (its slit ends are not masked from the sky model; the rectified 2D spectrum places it with no slit shift) are logged at INFO+1, so they go to the recipe log and no longer to the console as warnings (DY-2657).
* **ENHANCEMENT**: `soxs_nod` and `soxs_nod_std` write the `OBJECT DETECTED` and `N FRAMES NO OBJECT` QCs (1 when at least one nod position found an object trace; the frames of the positions with none), and a nod with no trace in any position reports its QC table and fails cleanly instead of stopping with an error: every arm of `soxs-nod-std`, SOXS and X-Shooter, gains `object-detected: [0.5,1.5]` in `qc-acceptable-ranges`, so a nod standard fails through its QC, and a science nod is marked failed with a message that no trace was found; `soxspipe prep` adds the range to existing workspaces (DY-2727).
* **ENHANCEMENT**: `soxs_stare_std` fails when no object is detected: every arm of `soxs-stare-std`, SOXS and X-Shooter, gains `object-detected: [0.5,1.5]` in `qc-acceptable-ranges`, so `OBJECT DETECTED = 0` fails the QC; `soxspipe prep` adds the range to existing workspaces, and `soxs_stare` science frames still only warn (DY-2720).
* **ENHANCEMENT**: X-Shooter NIR stare, nod and offset spectra are tuned to the sky lines by the global NIR fit, with X-Shooter `sky-tuning` defaults (`own-correction-orders: []`, `own-tilt-min-order: 12`); an X-Shooter settings file without the block keeps the per-order tuning (DY-2682).
* **ENHANCEMENT**: soxspipe requires `fundamentals==3.1.1` (was 3.1.0), so importing it no longer replaces the terminal's `TERM` with `vt100`, and the "Default settings have been added" message shows a shortened settings path; the docs requirements pin the same version (was 3.0.2).
* **ENHANCEMENT**: a nodding SOF reduced in stare mode accepts different numbers of A and B frames, with a warning that gives the two numbers, when each position has at least one frame, and the slit alignment measures each frame against the frame of the other position nearest in time; nod mode still needs equal numbers, for SOXS and X-Shooter (DY-2701).
* **ENHANCEMENT**: every `QUAL` bit is renumbered so the values rise in the order the reduction sets them: 1 bad-pixel map, 2 hot pixel, 4 cold pixel, 8 low sensitivity, 16 order edge, 32 masked pixel, 64 clip rejected, 128 slit edge, 256 no data and 512 stack rejected. Products written before this change use the old values (1 no data, 2 masked pixel, 4 slit edge, 8 stack rejected, 16 clip rejected), and the Phase 3 checker accepts only the new ones (DY-1322).
* **ENHANCEMENT**: the master bias, dark and flat write `QUAL` as int32 reason bits, the bitwise OR of every reason that flagged a pixel: 1 bad-pixel map, 2 hot pixel, 4 cold pixel (clipped above or at and below the frame centre), 8 low sensitivity and 16 partly illuminated order edge, with a master flat taking the bits of its master bias and dark. In a master bias or dark, a masked pixel in the detector bad-pixel map carries only bit 1, and hot and cold mark only the other masked pixels, which the stack clip masked. The bits are information only: every reader treats a non-zero `QUAL` as bad, an older boolean `QUAL` reads the same, and no other product value changes (DY-1322).
* **ENHANCEMENT**: new `QUAL_CLIP_REJECTED` bit marks a pixel that the residual clip of the optimal extraction rejected, in the 1D spectrum (where it no longer sets `QUAL_MASKED_PIXEL`) and in the rectified 2D spectrum, which maps the rejects back to detector pixels and rectifies them with the full-slit transformer; the Phase 3 checker accepts it and the 2D QC panel draws it in orange like `QUAL_MASKED_PIXEL` (DY-2626).
* **ENHANCEMENT**: stare tests each object or standard frame for an object before the stack and leaves a frame whose object contrast (the peak of its cross-slit profile, summed over the orders, in units of its scatter) is below the new `object-min-contrast` setting (default 8.0) out of the stack, with a warning that names it; when no frame holds an object every frame is stacked with a warning, and the `N FRAMES NO OBJECT` and `OBJECT DETECTED` QCs record the result. The test never fails the recipe (DY-2446).
* **ENHANCEMENT**: stare sky subtraction leaves out of the sky fit each pixel whose wavelength is outside its order's `WLMIN`-`WLMAX` window, the range extraction keeps; such pixels are 0 and flagged in `QUAL` in `SKYMODEL` and the 2D `SKYSUB`, so an optical ghost below `WLMIN` in VIS order 1 no longer shows there (DY-2661).
* **ENHANCEMENT**: the workspace database template gains the UVB raw and product views, one counterpart of each VIS view, made with the VIS and NIR views from one definition (`workspace_arm_views`); `soxspipe prep` adds any missing view to an existing workspace without a refresh, and SOXS output does not change (DY-2669).
* **ENHANCEMENT**: new per-arm recipe setting `lacosmic-grow-pixels` grows each pixel L.A.Cosmic newly flags in a raw frame by that many pixels in every direction (VIS 1, NIR 0), so the wings of cosmic-ray hits are masked; bad pixels are not grown, and the `LACOSMIC_MASK` product, `NCRPIX` and `COSMIC RAY PIX NUM` include the grown pixels (DY-2601).
* **ENHANCEMENT**: new developer script `tools/measure_join_crossover.py` finds the wavelength where the S/N of the UV-VIS and NIR merged spectra cross in their overlap, from pairs of `_SPECTRUM` files, and reports the S/N of each arm at the cut (DY-2379).
* **ENHANCEMENT**: the `soxs-join` cut `join-wavelength-nm` moves from 822 nm to 844.78 nm, a NIR bin edge at the measured S/N crossover of the UV-VIS and NIR arms, and `scale-windows-nm` moves from `[[795, 810], [835, 850]]` to `[[806, 810], [836, 846]]`, where both arms have a signal-to-noise ratio above 2 (DY-2379).
* **ENHANCEMENT**: `soxs-join` writes the two single-arm products and logs a warning with the join error when two good arms fail to join, unless their `ESO OBS ID` or `ESO TPL START` differ (DY-2596).
* **ENHANCEMENT**: SOXS VIS stare sky subtraction returns the skyline pixels that the pre-fit clip flagged outside the object to the sky fit when the slit is 1.5 arcsec wide or less, so bright skylines such as [O I] 557.7 nm are no longer left under-subtracted on their sides. Wider slits and X-Shooter are unchanged, and a `restore_skyline_cores_outside_object` value in a workspace `soxspipe.yaml` still wins (DY-2582).
* **ENHANCEMENT**: the sky b-spline fit places its knots from the data: from iteration 5 it splits a knot interval at its median wavelength when the mean residuals of its 4 sub-bins fail a noise test (χ² at a 10⁻³ false-split level, scaled by the order's own residual scatter, with a pooled test for a weak misfit over the whole order, a 6-pixel minimum interval and a 5σ outlier cut), and the starter grid stays as the base for the whole fit. This removes the u and g sky bands of moonlit VIS frames (SwiftJ0840 u `bandMad` 0.745 to 0.299) and changes the flux of a VIS flux standard by 0.2% or less. The `starting_points_per_knot` setting is removed from the SOXS and X-Shooter stare and stare-std settings, and `soxspipe prep` deletes it from a workspace `soxspipe.yaml`, whatever its value, through a new `removed` section of `settings_migrations.yaml` (DY-2505).
* **ENHANCEMENT**: every FITS table product with a wavelength column (merged, stacked and flux-calibrated spectra, extracted orders, response and efficiency curves, and the dispersion-solution line tables) marks that column with `TUCDn = 'em.wl;obs.atmos'`, and every ASCII spectrum starts with a comment line that says its wavelengths are in air; a new docs page, *Wavelengths are in air*, states the convention. No data values change (DY-2256).
* **ENHANCEMENT**: the continuum slice fit (`detect_continuum`) and the arc-line resolution fit (`create_dispersion_map`) now drop a Gaussian fit that did not converge (`fit_info['ierr']` not 1 to 4) as if it had failed the range check, and log the number dropped at debug level (DY-2410).
* **ENHANCEMENT**: the flux-calibrated merged-spectrum QC plot shows the sky-subtracted 2D spectrum in place of the log-flux panel (DY-2583)
* **ENHANCEMENT**: the 2D spectrum panel of the flux-calibrated QC plot shows the slit from -5 to 5 arcsec (or the edges of a shorter slit), so the image fills the panel, and draws masked cells red with a legend that says so (DY-2589).
* **ENHANCEMENT**: the 2D spectrum panel of the flux-calibrated QC plot also treats a cell with the masked-pixel bit and flux exactly 0 as having no data, so it is drawn red and left out of the display stretch and the column binning; the 2D file is not changed (DY-2590).
* **ENHANCEMENT**: the 2D spectrum panel of the flux-calibrated QC plot draws the cells the extraction leaves out (good cells with the masked-pixel bit, or a binned column where more than half of them carry it) in solid orange, with a legend entry and out of the display stretch, and is 30% shorter; the stack-rejected bit is not shown (DY-2625).
* **ENHANCEMENT**: the order-merged spectrum QC plots have a tidier layout: the 2D panel is titled "sky-subtracted, order merged image" above the image with no overlay text or in-image legend, one legend below the bottom panel lists only what is drawn, `ORDER JOIN` markers show on the top panel only, skyline markers are darker, the major telluric bands are shaded and labelled, and a Savitzky-Golay smoothed spectrum is drawn over the flux, with the smoothed SNR in place of the raw SNR. Constrained layout now applies to these plots, because an empty zero-height grid row had stopped it and the panels overlapped (DY-2598).
* **ENHANCEMENT**: shell completion for bash, zsh and fish: `soxspipe completion <shell>` prints the script to add to your shell profile, and the tab key completes commands, options, session IDs, SOF files, folders and settings files. Completion never opens the workspace database. The unused readline `tab_complete` helper is removed (DY-2614).
* **ENHANCEMENT**: `soxspipe --help` now shows only the common commands (`prep`, `reduce`, `session`, `list`); `soxspipe --help-all` shows every command in groups. Each command's help groups its options as common or advanced, gives examples and ends with a link to its docs page, and the new `soxspipe docs [command]` opens that page in a browser (DY-2613).
* **ENHANCEMENT**: the command line runs on click and rich-click instead of docopt, through the new `fundamentals` click entry point; every command, flag and argument works as before, `--help` comes from click and still lists every command form with its options (each command also has its own `--help`), the docs usage page is generated from it, and docopt is no longer a dependency. A settings file given as `--settings x`, `--settings=x` or `-sx` is no longer replaced by the session settings file (DY-2612).
* **ENHANCEMENT**: the `prep` report names the workspace folder and shows the raw folder relative to the current folder, headers and names are coloured on a terminal (never in a log file, with `NO_COLOR`, or off a terminal), the `reduce` progress bar is cyan, and the root help example and `-m` help show that `-m` runs reductions in parallel (DY-2655).
* **ENHANCEMENT**: the `prep` report always names the raw folder `raw/`, and adds `(links to <absolute target>)` when `raw` is a symbolic link, as the `--vlt` option makes it, in place of a long relative path to the link target (DY-2689).
* **ENHANCEMENT**: `soxspipe prep` writes one `README.md` at the top of `reduced/`, from the new `reduced_readme.md` resource, that says how the folder is laid out (one folder per night, one per recipe) and links to the readthedocs page of each recipe's products; a new session gets it when it is made, `prep` rewrites it when its text differs from the packaged text (so an edit is replaced and a new release's text reaches an old workspace), and a `reduced/` folder that cannot be written logs a warning (DY-1329).
* **ENHANCEMENT**: `spectroscopic_image_quality_checks`, `add_snr_efficiency_qcs` and `response_qc_rows` append their QC rows through `concat_tables`, so an integer count already in the QC table stays an integer when these rows follow it. No QC verdict or header value changes (DY-2588).
* **ENHANCEMENT**: the `tests` and `dev` extras install `pytest-testmon`, so `pytest --testmon-forceselect` runs only the tests a change affects; the README says when to use it and when to run the full suite (DY-2712).
* **REFACTOR**: the calibration matcher, the match recovery and the missing-calibration report take the instrument as a required argument, and the report no longer gates an X-Shooter NIR calibration on a read speed (DY-2694).
* **REFACTOR**: remove the dead `fit_order_polynomial` method of `_base_detect` (no caller since 2022, and it raised `TypeError` before it fitted anything) and its API doc entries; no product changes (DY-2414).
* **REFACTOR**: remove the unused docstring-rendering module left over from the package template, and its coverage `omit` entry; no product changes (DY-2653).
* **REFACTOR**: remove the unused `chebyshev_xy_polynomial` class from `polynomials` (no caller since DY-2414), its tests and its API doc entries; no product changes (DY-2586).
* **ENHANCEMENT**: a flux standard logs an order join whose level ratio was measured but has an error above `max-ratio-error` at INFO, with the ratio, its error and the limit, not at WARNING; a join with no data to measure stays at WARNING, and the join still takes 1.0 (DY-2510).
* **REFACTOR**: a not-flattened `horne_extraction` now raises a `ValueError` at construction when it has no flat pass hand-off (`flatPass`), `detect_continuum` loses its `notFlattened` parameter, and the `_NOTFLAT` object-trace and trace-residual file names, the no-hand-off trace detection and the no-hand-off untuned-wavelength fallback are removed; no recipe built a not-flattened extraction without a hand-off, and the products are unchanged (DY-1715).
* **REFACTOR**: stare, nod and offset find the RESP product and check its basis card through one `base_recipe` helper, `_locate_response_product`, in place of three copies of the lookup. No product or message changes (DY-1722).
* **REFACTOR**: stare, nod and offset find the `DISP_IMAGE` product through one `base_recipe` helper, `_locate_dispersion_image`, in place of three copies of the lookup. No product or error changes (DY-2587).
* **REFACTOR**: every instrument branch tests one instrument identifier (`soxs` or `xsh`), mapped once from the `INSTRUME` value (`SOXS`, `XSHOOTER` or `SHOOT`) and once from the `instrument` setting where the settings load; an unknown instrument value now raises a `ValueError`, and `horne_extraction` gives a frame with no `INSTRUME` card the settings instrument; header writing keeps the real `INSTRUME` value, and SOXS output does not change (DY-2666).
* **ENHANCEMENT**: count QCs (the bad, hot and cold pixel numbers, `N LOW SENS`, `N ORDER EDGE`, `N ORDERS`, the `SAMPLES` and `DETLINES` counts, `PINHOLE COUNT MIN`, `WAVE NLINES`, `COSMIC RAY PIX NUM` and the sky and telluric line counts) print with no decimals in the QC report and stay integers in the QC table and the FITS header, where a float column used to turn them into `1234.0`; a float QC that equals a whole number keeps its four decimals, and QC ranges and verdicts are unchanged (DY-2112).
* **ENHANCEMENT**: the real-data gate reduces one UV-VIS and one NIR stare SOF that are the two arms of one template run (CD-32 5613, `(OBS ID, TPL START)` of 1000609316 and 2026-01-24T08:07:48), joins them with `soxs-join`, joins the NIR offset alone into a single-arm product, and fails on any Phase 3 checker failure or `_FAILED` product; the stare baselines are provisional until a CI re-record, and the dataset needs a new archive (DY-2375).
* **ENHANCEMENT**: YAML is parsed with libyaml's `CSafeLoader` (the pure-Python `SafeLoader` when libyaml is missing) through one shared helper, `commonutils/yaml_loader.py`, and the YAML files that ship inside the package (default and advanced settings, detector parameters, keywords, SOF map, host lines, settings-migration registry) are parsed once per process and returned as a deep copy; a workspace `soxspipe.yaml` is still read on every call. The data organiser spends about 0.03 s instead of about 0.8 s parsing YAML in one integration test (DY-2635).
* **ENHANCEMENT**: `soxs_mdark` writes `<product>_DARK_DISTRIBUTION_QC_PLOT.pdf`, which compares the pixel flux histograms of the earliest raw dark frame and the master dark, with the RON and median flux QCs, widens the range to keep the hot-pixel tail on the axes and marks the frame clipping limits; the bias and dark plots share their histogram and table code (DY-1330).
* **DOCS**: add the `soxs_join` recipe page (DY-2519).
* **FIXED**: the object trace of a nod difference whose two frames have different bias levels is found again: a continuum slice of an object trace whose median is more than one noise sigma below zero is raised to zero before the trace is searched for, so a negative pedestal no longer keeps a faint trace below the detection threshold; other slices and order-centre traces are unchanged. When no object trace can be found, the error names the object frame and the orders that kept too few samples instead of blaming the flat (DY-2699).
* **FIXED**: NIR L.A.Cosmic no longer flags the edges of bright, flat-topped OH sky lines on wide slits as cosmic rays: new per-arm setting `lacosmic-sky-line-median` gives L.A.Cosmic a running median of that many pixels along the slit as its background (SOXS NIR 5; SOXS VIS and every X-Shooter arm null, which leaves them unchanged), and `soxspipe prep` adds it to existing workspaces (DY-2716).
* **FIXED**: an order of the SOXS stare rectified 2D spectrum that has no slit-illumination offset takes an offset measured from the object trace, lined up with its neighbours where the orders overlap, so the object no longer jumps along the slit at its order joins when the spatial solution is old (up to 1.8 arcsec on a VIS SLIT5.0 frame with calibrations 146 days older); a run of orders with no slit-illumination offset at all is placed with a median offset of zero and the log warns that its slit positions are relative; an order with neither stays unshifted and the recipe log says so, and a new `ORD<N> 2D SLIT SRC` QC names the source each order used (DY-2711).
* **FIXED**: the bulk workers of `reduce all -m` no longer write the cursor-up and erase-line escape, so the "Running N reductions for the ... recipe" line stays on the terminal; every in-place line rewrite now goes through `terminal_lines.erase_previous_line`, which writes the escape only on a terminal and never in a bulk worker, and a terminal-wide rule follows each recipe reduction on the console, serial and `-m`, but not in the log files (DY-2724).
* **FIXED**: the progress bar of `reduce all -m` moves by one as each SOF finishes, instead of jumping from 0 to 100% at the end of the batch; a SOF that crashes or times out also moves it, the bar shows the running count of failed SOFs, a SOF run again after a worker crash is counted once, and an error line printed while the bar is open starts on a cleared line with the bar redrawn below it (DY-2734).
* **FIXED**: after a regroup turns `reduce-as-stare` on or off for `soxs-nod`, the `soxs-join` SOF lists the science spectrum of the mode in use, not the one the other mode would have written (DY-2709).
* **FIXED**: the data organiser writes each SOF file to a temporary file in the `sof` folder and moves it into place, so a killed write no longer leaves a truncated SOF; a SOF on disk that differs from the SOF map, such as one an earlier killed write left truncated, is rewritten on the next `prep`, and a complete, current SOF is left untouched (DY-2697).
* **FIXED**: `soxspipe prep` writes one X-Shooter UVB master-flat SOF with the D2-lamp (`LAMP,DFLAT`) and QTH-lamp (`LAMP,QFLAT`) flats of the same setup and night, and the nearest order table of each lamp, so the UVB `mflat` no longer stops with only one lamp. The SOF is named after its earliest frame, with both lamps (`..._MFLAT_UVB_LOW_D2_UVB_HIGH_..._<exptime of the earliest frame>S_...`). A UVB flat set that lacks a lamp, or has fewer than the minimum frames of one lamp, is not written and is named in a warning; its frames join the set when the missing lamp arrives. On the next `prep`, a workspace prepared before this change regroups its one-lamp UVB flat SOFs as one SOF and deletes their product rows. SOXS SOFs and X-Shooter VIS and NIR SOFs do not change (DY-2704).
* **FIXED**: the data organiser writes the `qc-acceptable-ranges` of every arm block of a recipe to the workspace database, so the ranges of a `uvb:` block (X-Shooter) now reach the `quality_control` table; the arm blocks come from the settings, not a fixed `acq`, `vis`, `nir` list, and SOXS rows do not change (DY-2698).
* **FIXED**: the per-arm raw and product views of the workspace database (`raw_<stage>_<arm>_<recipe>`, `product_<stage>_<arm>_<recipe>`) sort by the `mjd-obs` column; they ended with `order by 'mjd-obs'`, a string constant, so rows within a group came in no defined time order. `soxspipe prep` replaces an outdated view of an existing workspace, and the packaged template holds the fixed views (DY-2684).
* **FIXED**: X-Shooter stare, nod and offset leave the response table out of the gain check, as SOXS already does, so a science set whose response comes from a flux standard read at another speed and gain is reduced instead of refused; the response is per electron, so it does not depend on the gain, and SOXS is unchanged (DY-2705).
* **FIXED**: X-Shooter stare, nod and offset leave the response table out of the gain check, as SOXS does, so a response from a standard read at another speed and gain no longer refuses the science set (DY-2705).
* **FIXED**: an X-Shooter NIR frame's exposure lasts DIT × NDIT (`ESO DET DIT` × `ESO DET NDIT`), not the one DIT in its `EXPTIME`, when it weights the mean airmass of a flux-calibrated product and sets the exposure window of the attached-arc time offset; UVB, VIS and SOXS are unchanged (DY-2683).
* **FIXED**: an X-Shooter NIR frame's exposure lasts DIT × NDIT (`ESO DET DIT` × `ESO DET NDIT`), not the one DIT in its `EXPTIME`, when it weights the mean airmass of a flux-calibrated product; UVB, VIS and SOXS are unchanged (DY-2683).
* **FIXED**: the X-Shooter sky-line table flags 552 lines as isolated, not 2 (143 in the VIS range, 440 in the NIR range), by the `merge_blended_skylines` rule with its widths scaled per arm by the SOXS to X-Shooter resolving-power ratio; `tools/build_xsh_skyline_isolated_flag.py` rebuilds the flag and the table header records the rule; SOXS is unchanged (DY-2725).
* **FIXED**: FITS products pass `fitsverify` with no warnings: each HDU with a string continued over `CONTINUE` cards gets `LONGSTRN = 'OGIP 1.0'`, and the `CRMASK` extensions of the `_LACOSMIC_MASK.fits` QC product are numbered by `EXTVER`, so no two share a name and version (DY-2080).
* **FIXED**: after a session regroup turns `reduce-as-stare` on (or off) for nodding SOFs, the calibration matcher skips the product rows of the mode the session does not use, so a science SOF names the `_STAREMODE_RESP.fits` response that its stare-reduced standard writes, not the nod-mode `_RESP.fits` that no run writes; workspaces without such a regroup match as before (DY-2629).
* **FIXED**: every FITS image the pipeline reads goes through `read_ccd`, so the stare, dispersion-solution, order-centres and spatial-solution recipes, the bad-pixel map read and the optimal extraction no longer print astropy's note that the `RADECSYS` keyword copied from the raw frame is deprecated; any other WCS note is still logged (DY-2659).
* **FIXED**: the calibration matcher finds the response curve of an X-Shooter flux standard, taken through the `5.0x11` wide slit in every arm, so X-Shooter science sets get a response and are written; SOXS still uses `SLIT5.0` (DY-2695).
* **FIXED**: the calibration matcher no longer asks an X-Shooter NIR frame for a read speed, which the frame does not have, so X-Shooter NIR darks, flats and arcs match their calibrations and their sets are written; SOXS is unchanged (DY-2694).
* **FIXED**: X-Shooter SOF names of `disp_solution` and `spat_solution` take the short forms `DSOL` and `SSOL`, as SOXS does, so the product paths that `soxspipe prep` predicts and lists in the `order_centres` SOFs are the files the recipes write; SOXS names are unchanged, and the new names apply to workspaces prepared after this change (an existing X-Shooter workspace keeps its old SOF names until it is prepared again from scratch) (DY-2700).
* **FIXED**: `session_refresh`, which `reduce all` runs after a recipe fails or recovers, loads the session settings first, so a nodding SOF that `reduce-as-stare` reduces as stare keeps its stare-mode product names in `product_frames` instead of being renamed for nod mode; SOXS runs with `reduce-as-stare` off are unchanged (DY-2693).
* **FIXED**: the sky-line table of X-Shooter has its `ISOLATED` column, which the file names `isolated`, so the merged-spectrum QC plot of an X-Shooter standard star or nodding object no longer stops with `KeyError: 'ISOLATED'`, and a table with both columns raises a `ValueError`; Horne sky-line tuning on X-Shooter NIR now sees the table's isolated flag, which marks only 2 of its 795 lines (near 1924 nm); SOXS is unchanged (DY-2693).
* **FIXED**: `soxspipe prep` groups X-Shooter frames by setup and night, not by `ESO TPL NEXP`: a bias, dark or flat group needs 3 frames (`minimum frames` in `xsh_sof_map.yaml`) and a smaller one is skipped with a warning; SOXS is unchanged (DY-2671).
* **FIXED**: `soxspipe prep --refresh` records the product and `_ERROR.log` of a SOF whose calibration match changed since the backup, and of every SOF built from it, in `stale_files_pending`, deletes them, clears the statuses of the dependents and writes the SOF files of all of them again, so a standard star built on a fallback calibration that has since recovered is rebuilt without `RecipeProductExistsError` and its science stare no longer keeps a `pass` on products built from the old standard. A refresh that changes no match deletes nothing (DY-2644).
* **FIXED**: the SOXS NIR master dark `QC MASTER RON` uses the MAD sigma of neighbouring-pixel differences, as X-Shooter NIR does, so the dark gradient no longer inflates it (a 3600 s master dark: 19.1 e- before, 10.5 e- now); the `soxs-mdark` QC ranges move into the `vis` and `nir` blocks, and NIR gains `master-ron: [0,15]` (DY-2691).
* **FIXED**: the X-Shooter NIR read noise is a table by `ESO DET NDSAMPLES` (17.91 e- at 8 samples to 6.60 e- at 903, fallback 6.75 e-), not one 8.0 e- value; every X-Shooter NIR SOF with no `MASTER_DARK_NIR` uses it, `soxs_mdark` itself and nod and offset included, and SOXS output is unchanged (DY-2692).
* **FIXED**: a SOXS VIS frame binned 1x2 now stops with a `ValueError` that names the instrument, the arm and the binning and says it is not supported, in place of a `KeyError`; the `BP_MAP_RP_VIS_1x2.fits` entry, which named a file that was never packaged, leaves `soxs_detector_parameters.yaml`, and a test checks that every bad-pixel map named in the SOXS and X-Shooter detector parameters exists (DY-2690).
* **FIXED**: `reduce all -m` stores `fail` for a recipe that fails through `clean_up(forceFail=...)` with no flagged QC (a flux standard that spills over or comes near the slit edge, a stare, nod or offset failure), where it stored `pass`, so a failed response no longer calibrates other frames; the slit-edge failure stores a message naming the `N ORDERS SLIT EDGE` or `N ORDERS NEAR SLIT EDGE` check, after the response-curve message when that failed too (DY-2642).
* **FIXED**: `xsh_sof_map.yaml` has no row for frames that X-Shooter never makes or `prep` ignores: the dome flat, the SOXS `GENOFFSET` offset technique and the `STD,SKY` sky frames (DY-2696).
* **FIXED**: `soxspipe prep` groups X-Shooter frames into SOF files again: `xsh_sof_map.yaml` holds an active entry for every recipe and frame type of the SOXS map, ported from the v0.14.1 `typeMapXSH`, plus the UVB D2 and QTH lamp flats and order definitions, the format check and the telluric standards, and the 2009 `SHOOT` frames group like `XSHOOTER` ones. X-Shooter template completeness stays as it was, and SOXS grouping is unchanged (DY-2670).
* **FIXED**: the X-Shooter NIR master dark `QC MASTER RON` is the MAD sigma of the differences between neighbouring unmasked pixels over the square root of two, where it was the standard deviation of the stacked frame, which measured the smooth dark signal of about 200 e- across the frame (130.4 e- against a `QC RAW RON` of 13.8 e-; now 9.2 e-). SOXS and the X-Shooter UVB and VIS arms keep the standard deviation (DY-2672).
* **FIXED**: X-Shooter flux calibration reads the ESO Paranal extinction curve, `extinction_paranal.fits` (the ESO `ATMOS_EXT_UVB` table, 300-1099 nm, resampled to whole Å), in all three arms, where it read the La Silla curve; the NIR arm applies none. SOXS keeps `extinction_lasilla.fits`. The new developer tool `tools/build_extinction_paranal.py` rebuilds the file from the ESO table (DY-2673).
* **FIXED**: the X-Shooter default settings hold every SOXS key, so the standard, offset and join recipes no longer raise `KeyError` on X-Shooter: new `soxs-stare-std`, `soxs-nod-std`, `soxs-offset`, `soxs-offset-std`, `soxs-join` and `order-join-levels` sections, the missing stare and nod keys, and an entry for each of UVB, VIS and NIR. Values copy SOXS unless X-Shooter needs its own, and each standard or offset section copies the X-Shooter stare or nod section it follows, with no SOXS standard-only values. This turns L.A.Cosmic on for X-Shooter, which skipped it for lack of `lacosmic-sigma`: `lacosmic-sigma` is 15, the `sigclip` of v0.14.1, and `lacosmic-grow-pixels: 1` grows each hit by 1 pixel on UVB and VIS. `soxspipe prep` adds the new keys to an existing X-Shooter workspace; a new test fails when a key is in one default settings file only, apart from an allow-list and `qc-acceptable-ranges`, and SOXS defaults are unchanged (DY-2668).
* **FIXED**: X-Shooter recipes construct again: `xsh_keywords.yaml` declares every alias SOXS has, mapping three to X-Shooter cards and marking eleven as absent, which the code reads as optional (DY-2667).
* **FIXED**: stare sky subtraction no longer masks the object as cosmic rays in an order where the object sits outside the object slit range found from all orders together: the pre-fit-clipped pixels within 3 arcsec of the order's own object centre are not tested. On the CD-32 5613 VIS stare this removes the false slit-edge spill in order r and raises the median SNR from 152.6 to 182.4 (DY-2651).
* **FIXED**: the SOXS stare rectified 2D spectrum places each order on the slit at its slit-illumination offset, so the object no longer jumps along the slit at an order join (up to about 2 arcsec at the VIS 540 nm join); an order with no offset is not shifted and the log warns, and X-Shooter, nod and offset are unchanged (DY-2647).
* **FIXED**: a SOXS stare order whose slit-illumination offset is rejected still has its slit ends masked, with an offset from the mean of its continuum halves or, on VIS, from its partner order; the new `ORD<N> SLIT ILLUM SRC` QC records the source, and X-Shooter is unchanged (DY-2646).
* **FIXED**: `soxs-join` measures the NIR scale in one window, 836-846 nm (`scale-windows-nm: [[836, 846]]`). The 806-810 nm window is dropped because the NIR flux there is about 21% low (the NIR response is extrapolated over NIR order 24) and faint sources carry an additive NIR residual. `soxspipe prep` moves a workspace `soxspipe.yaml` that holds either earlier default, `[[795, 810], [835, 850]]` (DY-2368) or `[[806, 810], [836, 846]]` (DY-2379), to the new one (DY-2608).
* **FIXED**: a single nod frame reduced in stare mode reports its flux-calibrated spectrum, not a counts `_SPECTRUM_A.fits` (a stare recipe adds no nodding suffix), and every `*SPECTRUM*.fits` of stare, nod and offset, including `_SPECTRUM_NOTFLAT` and each nod position, has an ASCII `.txt` beside it (DY-2627).
* **FIXED**: stare sky subtraction now tests the pixels the pre-fit clip removed outside the object against the final sky model, with the residual-clip limit on the high side only, and flags those above it (cosmic rays) in the `SKYSUB` `QUAL`; the sky model is unchanged (DY-2622).
* **FIXED**: the `SKYSUB` frame `QUAL` of `soxs_stare` and `soxs_stare_std`, and so the `_2D` products, flags the pixels the b-spline sky-fit residual clip flagged above the sky model; the sky model mask is unchanged (DY-2601).
* **FIXED**: a requeue for a recovered calibration records the stale product files of the SOFs it resets in the same transaction, so a run killed before it deleted them, or a file that could not be deleted, no longer leaves a fallback-built product that the recipe refuses to rebuild; the next SOF build deletes the recorded files, keeps a file rewritten since, and warns about one it still cannot delete (DY-2597).
* **FIXED**: a late frame that rejoins a set records the stale product files of the SOFs it resets in the same transaction, so a run killed before it deleted them no longer leaves a product that the recipe refuses to rebuild; the next SOF build deletes them (DY-2615).
* **FIXED**: a join SOF that uses a product rebuilt from a recovered calibration, or from a set that gained a late frame, is queued again with its stale Phase 3 files deleted, and the log names it; it used to keep the fallback build because it lists no raw frames (DY-2599).
* **FIXED**: a `_FAILED` rename of the `soxs-join` recipe that fails part way puts back the files it renamed, logs the error and now fails the SOF with a message that names it, where the error was unhandled and the SOF was not marked failed (DY-2594).
* **FIXED**: the `soxs-join` recipe checks the names of all its products for another observation's `PROV1` before it writes any, so a collision on the second of two uncalibrated products leaves no file of the first on disk (DY-2595).
* **FIXED**: `soxspipe watch start` launches the daemon as a new detached process instead of forking the CLI process, so Apple Accelerate can no longer segfault it in `lstsq` after a fork, and `soxspipe watch status` reports a daemon that died (pid file present, process gone) and says to run `soxspipe watch start` again; the pid file and the log stay in `~/.config/soxspipe/`, a `watch stop` during start-up clears the pid file, a pid file that holds garbage, `0` or a negative number is treated as stale and never signalled, and the daemon now starts in the workspace directory (it used to start in `~/.config/soxspipe/` and change into the workspace) (DY-2516).
* **FIXED**: the `_ph3` file-name stamp is the `ESO TPL START` of the earliest on-target frame by `MJD-OBS`, whatever the order of the SOF, and a frame rejected later still counts, so a re-reduction keeps the name; the final merged spectrum also takes the `ESO TPL ID` and `ESO TPL EXPNO` of that frame, and per-frame and per-cycle spectra keep their own template cards (DY-2593).
* **FIXED**: a late frame that rejoins a set now also deletes the preview, 2D and `_FAILED` files of the stale Phase 3 product of its join SOF, not only the `_ph3.fits` file (DY-2518).
* **FIXED**: the flux-standard recipes measure the level of each order over its neighbour in their overlap (the median of 8 bin ratios, with its error) and store the joins and the factors chained from a fixed reference order per arm (VIS g, NIR 16; new `order-join-levels` settings block) in new `ORDER_JOINS` and `ORDER_LEVELS` extensions of the `_RESP.fits` product; stare, nod and offset spectra apply the factors of their response to the object counts of each order before the 1D merge and the sky-subtracted 2D merge, which removes the 10% step at the VIS r/i join. A join that cannot be measured keeps 1.0 with a WARNING and an `ORDER JOIN RATIO <red>-<blue>` QC that reads `not measured`, and a response made before this change leaves every order at 1.0 with a WARNING (DY-2485).
* **FIXED**: the NIR spatial solution finds arc lines down to 3σ (`pinhole-detection-thres-sigma` of `soxs-spat-solution`, was 5σ), so the faint Xe I 1438.496 nm set enters the order 13 fit on all 5 nights of 2026-01 and Ne I 1434.217 nm on 3. At 5σ that line was found in only 3 or 4 of its 9 pinholes and `mph_line_set_min` dropped the set, so the order 13 solution extrapolated blue of Xe I 1436.499 nm. The order 13 and 14 red-end `wavelength-ramps` are refitted on the new solution: the order 13 slope goes from 0.010 to 0.009 Å/nm, and the order 14 joint moves from 1436.499 to 1438.496 nm (the solution now keeps that line on 3 of 5 nights) with a slope of -0.001 Å/nm (was 0.002). On 11 frames of 5 nights the 13/14 OH overlap split goes from +0.113 to +0.022 Å after sky tuning (+0.058 Å on the 14 line pairs develop also has), 12/13 from +0.060 to +0.021 Å and 14/15 from +0.048 to +0.005 Å. The mean `X RES SD` rises from 0.083 to 0.101 px because about 43 faint sets per night join the fit. `soxspipe prep` rewrites the old threshold, joint and slopes in a workspace `soxspipe.yaml` and leaves any other value as it is; a spatial solution must be rebuilt to use them (DY-2507).
* **FIXED**: a nod flux standard that spills over the slit edge (`N ORDERS SLIT EDGE` above 0) now fails the `soxs-nod` recipe, as a stare standard does, so its response curve is no longer used to flux-calibrate other frames; calibration matching falls back to the nearest passing response (DY-2482).
* **FIXED**: the NIR sky tuning keeps order 12 on its own pixel correction: `own-correction-orders` defaults to `[10, 11, 12]`, which restores the order 12 sky-line rms about the catalogue from 0.222 to 0.174 Å on 9 sky spectra (DY-2477 had raised it). `soxspipe prep` rewrites the old default `[10, 11]` in a workspace `soxspipe.yaml` to `[10, 11, 12]` and leaves any other list as it is (DY-2498).
* **FIXED**: the NIR sky tuning gives each velocity order from order 15 up an offset and a slope of its own on top of the shared velocity (`own-tilt-min-order`, default 15, `null` switches it off), which brings the mean absolute OH overlap split from 15/16 to 20/21 from 0.050 to 0.015 Å on 11 frames of 5 nights. The fit rms limit still judges the shared velocity alone, a tilted order's `SKY SHIFT O<n> ERR` adds the standard error of its own offset in quadrature, and `soxspipe prep` adds the key to a workspace `soxspipe.yaml` (DY-2502).
* **FIXED**: the NIR order 13 and 14 red-end wavelength ramps (`wavelength-ramps` of `soxs-spat-solution`) are refitted on the current spatial solution, from 0.040 and 0.016 to 0.010 and 0.002 Å/nm, because later line-table fixes had moved those order ends and the old ramps over-corrected. On the 4 narrow-slit frames of 2026-01 (4 nights) the 12/13 OH overlap split goes from -0.30 to +0.06 Å and the 1451.50 nm line of 13/14 from -0.31 to -0.10 Å. The 13/14 split reads +0.11 Å, above the +0.07 Å target, because the 1435.28 nm line still reads 0.3 Å high (DY-2497). `soxspipe prep` rewrites the old slopes in a workspace `soxspipe.yaml` and leaves any other slope as it is; a spatial solution must be rebuilt to carry the new slopes (DY-2503).
* **FIXED**: a VIS flux standard whose object holds half its peak within `slit-end-margin-arcsec` (default 1.2 arcsec, `null` for NIR; set in `soxs-stare-std` and `soxs-nod-std`) of a usable slit end now fails the recipe, because the slit image moves up to 1.1 arcsec along the slit with the rotator and the rotator-0 flat's slit-end roll-off can lie under the star; the new `N ORDERS NEAR SLIT EDGE` QC counts the orders, `soxspipe prep` adds the setting to a workspace `soxspipe.yaml`, and science frames, `QUAL_SLIT_EDGE` and `N ORDERS SLIT EDGE` do not change (DY-2509).
* **FIXED**: one Ctrl-C now ends a pooled step: soxspipe requires `fundamentals` 3.0.2, whose worker pool teardown is bounded and kills workers that do not exit (DY-2514).
* **FIXED**: a serial `reduce all` rebuilds a recipe that was killed or cancelled after its product was written but before it recorded a verdict, instead of skipping it for good as a failed run, and `reduce all -m` does the same for a recipe that a serial run left interrupted. A recipe now adds a row for its session and SOF to a new `interrupted_runs` table of the workspace database when it starts, and every verdict deletes it, so a recipe that failed its QC is still not rerun, one session never changes how another reads a SOF, and `prep --refresh` keeps the rows. `reduce all` prints a message that names the recipe and the `-x` remedy when it skips a failed recipe whose product exists, and the end report says a blocking recipe was interrupted (DY-2512).
* **FIXED**: the workers and the log-queue manager of `reduce all -m` end within a second of the death of their parent, however it died, and `reduce all -m` writes `fail` and the interrupted marker for every SOF of a batch before its workers start, so a product that a killed run left with no verdict is rebuilt by the next run and never recorded as `pass` with no QC rows. A crashed worker, and an input that never started before the batch deadline, also stay interrupted. A refusal to run over an existing product is told apart by type, not by message text, and no longer writes `pass` unless the stored status already says `pass`: a QC-failed SOF keeps `fail`, a SOF with no verdict stays unrun, and both print why they were skipped. A worker that crashes just after the pool starts it now breaks the pool at once; before, the crash could go unseen until another worker finished or the batch deadline passed (DY-2515).
* **FIXED**: a SOF waits for an interrupted calibration (a cut-off run, not a QC failure) instead of falling back to the next nearest one, including an optional one and the second of the two nearest `mflat` or `spat_solution` products, and when a calibration that failed its QC passes, in a serial or `-m` run, the SOFs built on a fallback for it and the SOFs built from them are rebuilt, with a log line naming each SOF and its new calibration (DY-2513).
* **FIXED**: `soxspipe reduce sof` on a `soxs-join` SOF runs the join only and reduces no arm SOF, as `soxspipe join` does; it used to reduce every science SOF the join SOF lists first, so a single-arm join SOF could start the reduction of the other arm. An arm whose product is missing is a failed arm of the join (DY-2592).
* **FIXED**: the "cannot be reduced" report at the end of `prep` and `reduce all` also lists a blocked `nod_std` or `stare_std` flux-standard set, with ` (flux standard)` after its `eso dpr type`, so a run that cannot make a response curve says so (DY-2517).
* **FIXED**: the VIS g/u order-level factor is no longer applied, which removes the 6 to 8% step it put at the g/u join of flux-calibrated spectra; new `skip-joins` key of `order-join-levels` (VIS default `["3-2"]`) lists joins whose ratio is still measured and stored in `ORDER_JOINS` (new `APPLIED` column) but chains as 1.0, and science re-chains the factors of a response made before this change without the skipped joins (DY-2585).
* **FIXED**: a serial `reduce all` refreshes the SOFs when a calibration records a new QC `fail`, as `-m` does, so its dependents run on the fallback calibration and not on the failed one (DY-2600).
* **FIXED**: the SOXS NIR response fit masks the 810-835 nm telluric band like the UV-VIS fit, and a new arm-end guard (`arm_end_min_run_bins`, 2 for both SOXS arms, 0 for X-Shooter) keeps a run of 2 or more high bins at an end of the usable range in the fit, where the high-side clip used to reject them as absorption. The SOXS NIR `smoothing_penalty` drops from 1 to 0.1, so the fit follows the steep blue end. The NIR fit now starts at 797-807 nm, not 828 nm, and the self-calibrated 805-810 nm flux of the three 2026-01 flux standards rises from 0.78-0.80 to 0.95-0.97 of the catalogue (810-830 nm stays about 25% low, the NIR order 24/23 level step of DY-2618); the NIR response redder than 835 nm moves by up to 4%, and UV-VIS responses do not change. A telluric wing reference bin within the wing reach of another region is no longer used, so the new region does not drop the 835-865 nm bins as a wing. `soxspipe prep` rewrites the old NIR `telluric_regions` and `smoothing_penalty` defaults in a workspace `soxspipe.yaml` (DY-2609).
* **FIXED**: `prep --refresh` and the automatic rebuild of a database that will not open copy the pending stale-file rows from the backup into the rebuilt database, so a stale product that a killed run left on disk is still deleted before its rebuild and no longer makes the recipe refuse to run; a missing or unreadable table only warns (DY-2624).
* **TEST**: the real-data stare gate reads the rectified 2D spectrum of each arm and checks that the object sits within 0.5 arcsec of the same slit position on both sides of every order join, skipping joins with a window in the 1340-1450 nm or 1800-1950 nm telluric bands or below a peak contrast of 20, and reports every join's offset, contrast and status; the VIS joins are report-only until the 2D misalignment from the gate's old VIS spatial solution is fixed (DY-2711) (DY-2654).
* **TEST**: the real-data stare and NIR offset gate tests expect the `FLUX_BOXCAR` and `FLUX_BOXCAR_COUNTS` columns at the end of the merged spectrum (DY-2710).
* **TEST**: `reduce all` without a `prep` before it is tested to delete the pending stale product files before its recipe loop, in the serial and `-m` paths, so a SOF whose stale product was left by a kill after a requeue commit runs in that call and is not skipped. The start-of-run SOF refresh already deleted them, so behaviour does not change (DY-2643).
* **TEST**: every test of the offline suite runs under a 300 s timeout from `pytest-timeout` (now in the `tests` extra), so a hung test fails with the stack of the hung thread, in place of stalling the CI job until its cap; `tests/conftest.py` sets the default, only when the plugin is installed, so a run without it is unchanged, and `tests/real_data` runs without a timeout (DY-2645).
* **TEST**: the tests that fake `sqlite3.connect` replace it on the `sqlite3` name of the module under test, not on the global `sqlite3`, so a full run with `--cov-context=test` no longer ends with `INTERNALERROR` and cascade errors (DY-2630).
* **TEST**: the merged-spectrum QC legend test draws the figure on an Agg canvas to measure the legend, so it passes with matplotlib 3.11, where a closed figure has no renderer (DY-2598).
* **TEST**: re-record the real-data gate values that the 3σ NIR spatial solution and the refitted ramps move, from six identical CI runs scaled by three develop runs (two of each after the rebase onto the DY-2485 order-level correction): NIR spatial solution `GOODLINES FRAC` (20250514T121227 0.5468 to 0.6075, 20251128T122217 0.4661 to 0.5552) and `XY RES MEDIAN` (20251128T122217 0.13367 to 0.14656), and the NIR standard-star response median and points (up to 0.7%, at 1650 and 2020 nm) (DY-2507).
* **TEST**: the master-flat test of `calibrate_frame_set` now fails when the SOXS D-lamp or QTH-lamp flats skip bias subtraction: it checks that `detrend` runs three times on the D-lamp, QTH-lamp and dome flats, returns the bias-subtracted values, and that the plain-flat lookup is issued (DY-2634).
* **TEST**: the stare and nod stack tests share three module-scoped stacks (no flat, flat, jittered B frame) instead of computing ten, with a copy of every frame for each test (DY-2633).
* **TEST**: the data organiser integration tests copy a cached template workspace, built once per distinct input and shared by the pytest-xdist workers, instead of building one per test, and 13 tests that shared their arrange and act are merged with every assertion kept (DY-2632).
* **TEST**: the reducer spawn-pool, data organiser, toolkit plot and worker-log tests merge 12 tests that repeated the same spawned pool, `prepare` or plot run, keeping every assertion; the isolated-rerun overwrite cases run in-process, and the reducer dispatch and scratch tests skip the reducer's `gc.collect()`, which `test_resource_leak_pins.py` still pins (DY-2638).
* **TEST**: 11 extraction and sky unit tests that repeated another test's run or render are dropped or merged, with every assertion kept: the open-gate standard-star cases, the NDIT-is-one tests, three per-order plot tests, the sky-sampling interpolation test and one legacy slit-tilt case (DY-2637).
* **TEST**: the merged-spectrum, rectified 2D panel and dispersion-map QC plot tests lay out the figure without writing the PDF, the Phase 3 writer tests write a placeholder preview in place of the rendered PNG, and 6 tests that repeated a plot or a real NIR response run merge into the tests that cover them, and the joined-keyword tests build the joined pair once per module (DY-2640).
* **TEST**: 25 settings, sky, join and migration unit tests read the shipped `soxs_default_settings.yaml`, `xsh_default_settings.yaml` and `test_settings_*.yaml` through one cached loader in `tests/factories` (a deep copy per call) instead of parsing them for every test, and the verbatim stare copy of the stack-before-extraction test is dropped (DY-2639).
* **TEST**: re-record the real-data gate's two nod standards (`SNR MEDIAN` VIS 292.84 to 347.83 and NIR 98.76 to 130.83, `EFF MEDIAN` VIS 0.1406 to 0.1368 and NIR 0.1181 to 0.1073), both standard-star response curves (VIS 750 nm +5.3%, NIR 1650 nm +9.4% and 2020 nm +17.8%) and the NIR offset row count, red end, wave step, `SNR MEDIAN` and fluxcal median (8.27e-15 to 1.27e-14), from six identical CI runs of develop d3d39027; the stare test reports its values before it checks the product set, so the VIS stare can be re-recorded after DY-2651 (DY-2376).
* **TEST**: 10 unit and integration tests that could pass without checking their subject now check it (the host-line catalogue is not read with the mask off, the `xsh` registry checks skip while the registry is empty, and length, row-count and nothing-kept checks are added), and 8 tests with identical bodies are merged into three parametrized tests (DY-2641).
* **TEST**: new `tests/factories/bare_recipes.bare_recipe` builds a recipe without running `__init__` and sets the state `__init__` and the object-frame readers set, so a new recipe attribute is one edit; the integration tests that built recipes by hand with `__new__` now use it (DY-1672).
* **TEST**: an autouse fixture in `tests/conftest.py` restores the handlers of the root and `py.warnings` loggers, the root level and the logging levels after every test, so a `print` level or `consoleLog` handler left by one test no longer fails `test_warnings_reach_the_console` when the offline suite runs on several workers (DY-2708).
* **ENHANCEMENT**: the CI `tests` job timeout is back to 30 min, now that the median suite step is 19.7 min over 5 `develop` runs (DY-2632).
* **ENHANCEMENT**: the data organiser no longer calls the unused `rawGroups.style.hide(axis="index")` when it groups raw frames, so preparing a workspace does not import the pandas Styler and `matplotlib.pyplot`, which built the matplotlib font cache once per process (DY-2636).
* **ENHANCEMENT**: the offset standard-star recipe config is removed, because SOXS and X-Shooter take no offset standards: no SOF map routes `STD` frames in offset mode, `prep` ignores them and logs how many, `soxs_offset` rejects a standard frame, the `soxs-offset-std` settings block is gone (`prep` deletes it from existing workspace settings), and the template database loses its `offset_std` views (DY-2729).

## v0.20.0 - November 30, 2026

* **FEATURE**: stare, nod and offset write the `SKY FLEX PRED PX` and `SKY FLEX RESID PX` QCs (px): the shift that a rotator-flexure model (`rotator-flexure-model` in `soxs_detector_parameters.yaml`: VIS r and i, one NIR curve) predicts from `ESO ADA ABSROT`, and the sky-measured shift minus it. A residual above 2 px logs a warning. No QC range, no wavelength changes, X-Shooter unchanged; the new recipe setting `apply-flexure-model` (default `True`) switches it off.
* **FEATURE**: `soxspipe prep` migrates superseded and missing settings in the active session's `soxspipe.yaml`.
* **FEATURE**: stare, nod and offset (standards included) write the `TELL SHIFT` (nm), `TELL SHIFT ERR` and `TELL NLINES` QCs, the shift of the star's telluric absorption lines against a HITRAN line list built by `tools/build_telluric_lines.py`; the shifts read `not measured` when no band has 5 lines under 0.3 A. QC only: no wavelength changes, and `measure-telluric-shift: False` switches it off.
* **FEATURE**: stare, nod and offset list the on-target frames (stare frames, nod A and B, offset ON; a nod position or ON frame with no object trace leaves the list with a warning) and write `EXPTIME` = `TEXPTIME` (the summed time on target), `NCOMBINE`, `MJD-OBS`, `MJD-END`, `OBIDi`, `PROG_ID` (or `MULTI` with `PROGIDi`) and `PROVi` to `<SOF stem>_SPECTRUM.fits`, on a copy of the header; flux calibration and `response_function` (which now takes `exptime`) still divide by one frame's exposure time, `check-phase3` checks the cards, and flux values are unchanged.
* **FEATURE**: `soxspipe check-phase3 <file>...` checks ESO Phase 3 spectra against the standard and exits 1 if any file fails.
* **FEATURE**: three developer scripts in `tools/` measure the log-wavelength step, the per-slit `SPEC_RES` and the sky-shift uncertainty of untuned orders, and print the yaml to paste into `soxs_detector_parameters.yaml`; no reduction output changes.
* **FEATURE**: the stare sky fit infers the host redshift from the host-line windows it found (at least 2 windows that agree on one redshift for different lines of `resources/host_emission_lines.yaml`) and leaves the other lines of that list out of the fit too, so a weak line such as [NII] 6548 no longer dips below the continuum. A redshift that two windows fit equally with another redshift (for example [NII] 6548 with Hα against the two [SII] lines) is not inferred, and the redshift must be between -0.005 and 0.5. A companion window is skipped near a catalogue skyline, and a frame with fewer than 2 windows is unchanged. The log gives the redshift and the added windows, and the information-only `SKY HOST REDSHIFT` and `SKY HOST LINES INFERRED` QCs record them. There is no redshift setting.
* **FEATURE**: the stare sky fit leaves host emission lines that fill the slit out of the fit and interpolates the sky across them, so the sky model no longer removes them from the object. The line windows are found in the frame with no redshift: narrow excess in most of the slit that changes along it, so skylines, star wings, cosmic rays and telluric absorption are not taken. The `host-line-mask` (default `True`), `host-line-sigma` (5.5), `host-line-min-slit-contrast` (0.3) and `host-line-padding-pixels` (3) settings of `sky-subtraction` control it, a missing key takes the default. The log lists the windows and the information-only `SKY HOST LINES MASKED` QC counts them; a frame with no window gives the same products as before, and nod mode without `--stare` is unchanged.
* **FEATURE**: `soxspipe nod` and `nod_std` take `--stare`. The `reduce-as-stare` key (default `False`) of the `soxs-nod` and `soxs-nod-std` settings does the same for `reduce`. `soxs_stare` then reduces the nodding frames with a sky model and no A-B subtraction. It aligns the A and B frames along the slit before stacking, and shifts B by the nominal throw when no object position is measured. NIR needs `MASTER_DARK_NIR`, which the data organiser now adds to NIR nod SOFs as an optional calibration. Products carry `_STAREMODE` and `ESO PRO TECH` `ECHELLE,SLIT,STARE`. Nod-mode products are unchanged.
* **FEATURE**: the merged spectrum gets `RA` and `DEC` decoded from `ESO TEL TARG ALPHA` and `DELTA` of the earliest on-target frame that has them (J2000, `RADESYS` `FK5`, `EQUINOX` 2000.0, never the pointing cards; with none, the spectrum has no `RA` and `DEC` and a warning says the arm fails), and `FLUXCAL`, `TOT_FLUX` and `FLUXERR` (`ABSOLUTE` and -2.0 once a response is applied, else `UNCALIBRATED` and -1.0); `check-phase3` checks them.
* **FEATURE**: the merged spectrum gets `SPEC_RES` (the nominal `spec-res` value for its arm and slit, ignoring a NIR `JH` suffix on the slit name; a slit with no row, such as `BLANK`, leaves it out with a warning and the arm fails), and `LAMRMS`, `LAMNLIN` and `SPEC_ERR` = `LAMRMS / sqrt(LAMNLIN)` from the new `WAVE RMS` (nm, over all fitted detections along the dispersion axis) and `WAVE NLINES` (distinct arc lines) QCs of the `DISP_TAB` the recipe reduced with; a `DISP_TAB` without them leaves the three out with a warning. `soxspipe check-phase3` checks the ranges of these keywords and `SPEC_ERR` against the other two. X-Shooter is unchanged.
* **FEATURE**: SOXS VIS stare, nod and offset write a per-order `SKY SHIFT O<n> ERR` QC (nm), the uncertainty of the sky shift by its `SRC` class, and the merged spectrum gets `SPEC_SYE`, the largest of them; `check-phase3` fails a negative `SPEC_SYE`.
* **FEATURE**: SOXS NIR stare, nod and offset write the per-order `SKY SHIFT O<n> ERR` QC (nm) too, and the NIR merged spectrum gets `SPEC_SYE` by the VIS rule: an order in the velocity fit has the rms of the velocity orders' sky lines about the velocity times the dispersion, an `own-correction-orders` order with its own offset the standard error of that offset, every other pixel-fit order (the model alone, its own measured shift, or any order after a velocity-only fallback) `SKY FIT RMS PX` times the dispersion, and an unshifted order, a per-order-tuned order (no fit rms) and every order of a frame with an attached arc (the NIR has no `attached-arc` value, so one info line says `untuned` is used) the `untuned` value.
* **FEATURE**: the final science spectrum of stare, nod and offset has barycentric wavelengths (`WAVE` x `1 + v/c` after flux calibration, no resampling, `SPECSYS = 'BARYCENT'`), with one velocity per product from astropy at La Silla, the mean on-target frame midpoint and the target position, and no IERS download; standards, `_F<n>` and `_CYCLES` stay topocentric, every SOXS merged spectrum gets `ESO QC VRAD BARYCOR` and `HELICOR`, and `check-phase3` fails a `_ph3` product that is not barycentric.
* **FEATURE**: the flux-calibrated SOXS stare spectrum gets a `BGFLUX` column after `ERR`: the subtracted sky summed over the extraction aperture (`SKY_COUNTS` times the aperture width in pixels, no Horne weights), calibrated through the same factors as `FLUX`; the extraction records the width as the `EXTRACT APERTURE WIDTH` QC, and a stare run with no sky model, nod, offset and X-Shooter spectra have no `BGFLUX`.
* **ENHANCEMENT**: stare, nod and offset write a `SKY SHIFT O<n> SRC` QC for every order that has a `SKY SHIFT O<n>` QC: `measured` (the order's own sky lines), `model` (VIS r predicted or combined, VIS u and g from the prediction, and NIR orders shifted by the global fit, `global` or `own-offset`) or `none` (no shift applied, so the 0 is a placeholder), with the reason as the comment; it covers VIS i refused by the line-count or sky-line SNR guard, which no card marked before, and a NIR per-order fallback order with no sky line. `tools/measure_sky_shift_uncertainty.py` reads it when present. Only QCs are added: shifts, `PX` QCs, `R SHIFT SOURCE`, `UG SHIFT SOURCE` and the spectra do not change.
* **ENHANCEMENT**: `soxs_detector_parameters.yaml` holds the measured `log-wavelength-step-kms` (VIS 17.83 and NIR 13.16 km/s, against the provisional 18 and 11 km/s of ADR 0003), the `spec-res` table by slit (SLIT0.5, SLIT1.0, SLIT1.5 measured, SLIT5.0 nominal) and `sky-shift-uncertainty-nm` (`untuned` for VIS and NIR, `attached-arc` for VIS only) for each SOXS arm, each with its nights, date and scatter in a comment; nothing reads them yet, so reduction output does not change.
* **ENHANCEMENT**: the NIR single-pinhole line table takes the multi-pinhole table's Ritz change: 120 XeI and HgI lines (3 in order 10) move from NIST observed to NIST Ritz wavelengths (up to 1.5 Å), and the 7 misidentified sets are removed, so the two tables agree outside orders 10 and 11. On both NIR arcs the dispersion solution `XY RES MEDIAN` falls from 0.266 and 0.283 px to 0.232 and 0.248 px, the spatial solution finds the same order 10 sets and passes every QC, the order 10 anchors of the dispersion solution do not move, and the sky lines of the 6 frames are no worse (orders 11 to 19: pooled p10-p90 width 0.290 to 0.281 Å). `DETLINES TOT` and `DETLINES NUM` of the NIR dispersion solution fall by 7.
* **ENHANCEMENT**: new recipe setting `tune-wavelength-to-skylines` in the stare, nod and offset recipe blocks (standard-star blocks included) switches the skyline wavelength tuning of the extraction off when `False`; the default is `True`, a `soxspipe.yaml` without the key still tunes, and a switched-off run writes the `SKY TUNING` QC as `skipped: switched off`.
* **ENHANCEMENT**: the NIR stare sky model takes the along-slit illumination from the master flat (new `flat-slit-gradient` setting, `True` for NIR `soxs-stare` and `soxs-stare-std`, `False` for VIS and X-Shooter, a missing key means `False`): it divides the sky fit by 1 / P(s), P being a quadratic fitted to the flat's slit profile (spectral shape divided out in 60 wavelength chunks) inside the both-lit slit range, measures the fit's residuals in the same divided space, and falls back to 1 with a logged reason for a bad flat, which removes the coherent +0.35 %/arcsec sky residual along the slit.
* **ENHANCEMENT**: the stare sky B-spline fit weights each pixel for the data it fits, `flux / slit_normalisation_ratio`: the noise-model weight of the raw-flux sky times the ratio (the previous spline times the ratio for the later fits), and the residual clip divides the noise of the raw-flux sky by the ratio, which changes the NIR weights by about 5 to 10 % with `flat-slit-gradient` on and nothing with it off.
* **ENHANCEMENT**: with `flat-slit-gradient` on, SOXS NIR stare scales the master-flat gradient by a fixed k per order (0.60 to 0.80 in orders 15 to 22, 1 elsewhere) and logs it, so orders 17 to 19 are no longer over-corrected; VIS and X-Shooter keep k = 1.
* **ENHANCEMENT**: the `_FLUXCAL.fits` table of every recipe now also holds `ERR_CALIBRATED` (the square root of `VARIANCE` through the same calibration factor as the flux, float64), `FLUX_COUNTS`, `VARIANCE` and `SNR`, and, for stare and stare-mode nodding, `SKY_COUNTS` in e-/pix, in the order `WAVE, FLUX_CALIBRATED, ERR_CALIBRATED, FLUX_COUNTS, VARIANCE, SKY_COUNTS, SNR`; the ASCII spectrum is now written once, after flux calibration, from that table as `<stem>_FLUXCAL.txt` (`WAVE` in Å), and a run with no flux-calibrated table (no response product, a standard star, the `_CYCLES` pass) writes `<stem>_EXTRACTED_MERGED.txt` from the merged table as before; `soxs_nod`, `soxs_nod_std`, `soxs_offset` and `soxs_offset_std` no longer write a `SKY_COUNTS` column to any product, as their sky frame is the other nod frame, not a sky model; a frame with no sky model keeps NaN in `SKY_COUNTS`.
* **ENHANCEMENT**: `soxs_nod` and `soxs_nod_std` write an information-only `NOD HOST CONTAM` QC, the number of narrow features at the negative trace of the A-B difference (before flat-fielding) that the object does not explain, above `host-contamination-sigma` (default 5), and log a warning that names the wavelength ranges; it never fails the recipe, and a VIS nod standard gives 0 while the AT2025aggl VIS nod gives 3 (host [NII] 654.8 nm, H-alpha and [NII] 658.3 nm rest, seen at 665.6 nm, 667.1 nm and 669.3 nm).
* **ENHANCEMENT**: Python warnings (`py.warnings`) raised during a recipe now also print to the terminal and go to the per-recipe `.log`, as well as `soxspipe.log`, once each, in serial, single-recipe and bulk runs; the recipe's own WARNING and ERROR messages stay out of the recipe `.log`.
* **ENHANCEMENT**: the `prep` row delete for a dated-archive frame matches a NULL `eso dpr tech` (`IS ?` instead of `= ?`); no shipped row has one, as the column is `NOT NULL`, so behaviour is unchanged today.
* **ENHANCEMENT**: the image transformer converts the cell corners of each order to detector pixels in chunks of 1 million rows instead of one table of every order, so the peak memory of a NIR stare reduction falls from 12 to 14 GB to under 4 GB; the products are unchanged.
* **ENHANCEMENT**: `image_transformer` can rectify the whole slit on a fixed arcsec grid (`fullSlit=True` with `fixedSlitCentreArcsec`, the same edges in every order, in rows of `slitStepArcsec` or of the arm's new `slit-step-arcsec` in `soxs_detector_parameters.yaml`, provisionally 0.272 arcsec for VIS and 0.329 for NIR, and an error for X-Shooter), `cache_image(squaredWeights=True)` propagates variance as the sum of w^2 sigma^2 per cell, and `apply_wavelength_shifts` adds skyline shifts or NIR sky corrections to the wavelength layer; no recipe uses them yet, and the Horne layers are unchanged.
* **ENHANCEMENT**: `soxs_offset` classifies its frames as ON or OFF for each template run (`ESO TPL START`) by their pointing relative to the run's first exposure, not by the sign of `SEQ FIXOFF`: for FixedSkyOffset a frame is ON within `SEQ JITTER WIDTH` + 1 arcsec, checked against the sum of the `SEQ FIXOFF` steps to 1 arcsec, and for GenericOffset (`ECHELLE,SLIT,GENOFFSET`, now accepted, with `DPR TYPE` SKY frames) `DPR TYPE` gives ON or OFF and an OBJECT frame must be within 1 arcsec of the run's first OBJECT frame; each run needs equal ON and OFF counts and the ON-OFF cycles pair within a run, and a frame that cannot be classified, a missing card or a run with no OFF frame fails the SOF with an error that names the frames, with no silent drop and no stare fallback.
* **ENHANCEMENT**: `write_fits_table_to_disk(phase3=...)` gives a table the Phase 3 header hygiene: it drops `BUNIT`, `SXSPRE` and the ccdproc cards from every HDU, sets `ORIGFILE`, `ORIGIN`, `PROCSOFT` and `REFERENC`, removes the primary `EXTNAME` and names the table with `extname`; the merged spectrum and the flux-calibrated spectrum are written this way with `EXTNAME = 'SPECTRUM'`, and all other tables, the file names and the `PRO CATG` values are unchanged; `strict=True` also raises on a value over 68 characters or a `CONTINUE` card, for the `_ph3` product of `soxs-join` only, because a merged spectrum file name is longer than 68 characters; `phase3='joined'` (also drops the `ESO DET`, `INS`, `SEQ` and `QC` cards of the arm header) has no caller until `soxs-join`, and `ESO PRO REC1 PIPE ID` and `PROCSOFT` share `phase3.pipe_id()`.
* **ENHANCEMENT**: the data organiser builds `soxs-offset` SOFs for GenericOffset (`ECHELLE,SLIT,GENOFFSET`) frames too and keeps the `SKY` frames of both offset templates in them instead of ignoring them, so an OFF frame reaches the SOF; a SKY frame that arrives after its run was grouped rejoins the SOF of its run, `prep` clears the old ignore flag of these frames in an existing workspace, and stare and nod SOFs are unchanged.
* **ENHANCEMENT**: the console and the recipe logs no longer show six expected library warnings, each hidden by its full message and category (anchored at both ends; astropy's "The fit may be unsuccessful" is a prefix match because its tail varies): astropy's truncated header comment and `sigma_clip` NaN notice, set process-wide from `base_recipe` and the command line after any filter the user set, and the LevMar "fit may be unsuccessful" notice, SciPy's two `matmul` covariance notices and matplotlib's collapsed `constrained_layout` notice, hidden inside a `with` block at their call sites only. Other warnings of the same classes still show, and a fit that does not converge is still accepted as before.
* **ENHANCEMENT**: the stare sky fit and sky-line S/N gate divide noise by NDIT and the gate uses the resolved read noise (NIR changes), unusable offsets get a fallback flat fit range with a warning, and VIS knots are finer.
* **ENHANCEMENT**: CI skips the required test suite, the basic checks and the integration tests when a change touches only `CHANGES.md`; the changelog check still runs, and the required `tests` check still passes.
* **ENHANCEMENT**: CI also skips the test job when a push to a pull request only moved its base, meaning a merge from or rebase onto the base branch that leaves the pull request's own code diff unchanged, and the run on the previous head passed; the decision comes from the shared `change-scope` workflow in `thespacedoctor/reusable-workflows`, which now also makes the `CHANGES.md`-only check.
* **ENHANCEMENT**: stare, nod and offset write one merged spectrum, `<SOF stem>_SPECTRUM.fits`, in place of `_EXTRACTED_MERGED.fits` and `_FLUXCAL.fits`, and an existing offset product is now skipped.
* **ENHANCEMENT**: SOXS merged spectra sit on a fixed log-wavelength grid (17.83 and 13.16 km/s steps), cut at the order joins, with no flux interpolated across the NIR order gap and no 2-decimal `WAVE` rounding; X-Shooter is unchanged.
* **ENHANCEMENT**: SOXS nod, offset and stare-mode nodding stacks group bins by integer index on the log-wavelength grid, not by `WAVE` rounded to 4 decimals, so the stacked `WAVE` is exactly the grid wavelength; X-Shooter is unchanged.
* **ENHANCEMENT**: three routine messages are now logged at INFO instead of WARNING: a flat-slit-gradient fit range that uses the median slit-illumination offset, a master-flat slit ratio set to 1, and raw response samples dropped as non-finite; the zero-offset fallback stays a warning.
* **ENHANCEMENT**: the SOXS merged spectrum and its stack hold `ERR_COUNTS` (the error in electrons) in place of `VARIANCE`, and, once a response is applied, `FLUX` and `ERR` in place of `FLUX_CALIBRATED` and `ERR_CALIBRATED`; flux values are unchanged and X-Shooter is unchanged.
* **ENHANCEMENT**: SOXS merged spectra and stacks no longer round `FLUX_COUNTS` and `FLUX_DENSITY_COUNTS` to 3 decimals (`SNR` keeps 2); X-Shooter keeps its rounding.
* **ENHANCEMENT**: SOXS merged spectra and stacks get a `QUAL` column: bit 1 for a bin with no pixel left (in the gap between orders, or every pixel left out by the variance clip; flux and `ERR_COUNTS` stay 0 and `SNR` NaN), bit 2 when a contributing pixel was masked or rejected, bit 4 when the slit edge cuts the object in a contributing slice; a bin that loses only some pixels is not flagged. Flux calibration keeps a bit-1 bin at flux 0 and `ERR` 0, and stacks leave bit-1 bins out of the median and its variance, so one exposure with a gap no longer pulls the stack down. X-Shooter is unchanged.
* **REFACTOR**: remove the stare sky-subtraction `slit_tilt_refit` setting, its refit and its slit-tilt model: with the arc shape the refit gains 0.005 rms/ERRS on order 11, and default sky subtraction is unchanged; a `slit_tilt_refit` key left in a workspace `soxspipe.yaml` is ignored.
* **REFACTOR**: `compute_extractions` no longer adds `horneNumerator`, `horneDenominator` and `optimalExtraction` to the caller's `orderRectifiedImages` dict (nothing read them); extraction output is unchanged.
* **REFACTOR**: remove the debug leftovers of the arc-line resolution fit in `create_dispersion_map` (a dead plotting block, a `random` call and commented-out code), and return early for a fit that is too narrow instead of raising and catching an exception; the resolution values are unchanged.
* **DOCS**: the comments above `log-wavelength-step-kms` in `soxs_detector_parameters.yaml` say that the reduction multiplies the step by `BINY` for VIS and uses it unchanged for NIR, which has no binning card.
* **DOCS**: the "Refresh a workspace" section moved from `usage.md`, which the docs build regenerates from the `cl_utils` docstring and so deleted it, to the preparing-a-workspace page; the tracked `usage.md` now equals the generated file and a unit test checks that.
* **FIXED**: in the NIR single-pinhole line table, Hg I 1711.631 nm becomes 1711.671 nm (9 rows) and 1720.603 nm becomes 1720.641 nm (8 rows), where the arcs put them (both read about 0.4 Å off); only those wavelength cells change, and the multi-pinhole table has neither line. On 6 calibration arcs the dispersion-solution `X RES SD` falls from 0.2575 to 0.2559 px, the order 11 leave-one-set-out rms from 0.371 to 0.340 Å, no QC verdict changes, and the other order 11 lines near them read 0.05 Å further off.
* **FIXED**: the SOXS NIR spatial solution writes static wavelength ramps for the red ends of orders 13 (0.040 A/nm beyond 1549.097 nm) and 14 (0.016 A/nm beyond 1436.499 nm) into its dispersion map (`ESO PRO WLRAMP13` and `WLRAMP14` cards, new `wavelength-ramps` setting with `apply` and `orders`, and `apply: False` switches it off and stays off when `soxspipe prep` adds missing keys; the spatial-solution header gains the recipe parameter record `apply = True`, the ramps switch), where the arc fit has no line; the 12/13 OH split falls from +0.53 to +0.05 A and 13/14 from +0.22 to +0.12 A before and after sky tuning, no other overlap pair moves, the arc fit and its QCs do not change, and a spatial solution built before this change has no ramp and logs one info line saying so.
* **FIXED**: the NIR sky tuning applies the frame offset as one velocity (Δλ/λ, a polynomial in wavelength) to every order except those of the new `own-correction-orders` setting (default `[10, 11]`), which keep the pixel correction, so overlapping orders get the same correction at the same wavelength; the new `velocity-deg` setting (default 1) sets the degree, a velocity fit that fails leaves every order with the pixel correction, and the two new settings shift every later `ESO PRO REC1 PARAM<n>` header record by 2.
* **FIXED**: the stare object-wing correction no longer steps on or off when the sky-to-core ratio S/G of an order crosses 1: it is scaled by a weight that falls linearly from 1 at S/G 0.8 to 0 at S/G 1.2, and the log gives S/G and the weight of a partly corrected order.
* **FIXED**: a master-flat pixel with flux below the float32 machine epsilon (about 1.2e-7), such as a background-subtracted inter-order pixel holding a tiny positive residue, is now unusable like a zero or negative one, so `detrend` masks it instead of giving it an uncertainty above 1.8e19 whose float32 square overflowed in the nod slit alignment and shift-and-add.
* **FIXED**: the real-data gate expects the `_SPECTRUM.log` of the NIR offset reduction and re-records the four dispersion solutions that moved.
* **FIXED**: `tools/measure_log_wavelength_step.py` reads the VIS spectral binning from `ESO DET BINY`, the card that bins `NAXIS2`, the axis the VIS wavelength runs along, and not from `ESO DET BINX`, which divided the step of a VIS 2x1 frame by 2 wrongly; the NIR spectral card is `ESO DET BINX`.
* **FIXED**: `tools/measure_spec_res.py` and `tools/measure_log_wavelength_step.py` read a NIR frame that has no `ESO DET BINX` or `BINY` card as unbinned (binning 1) and no longer stop on every NIR frame; a VIS frame with no card still stops.
* **FIXED**: `tools/measure_spec_res.py` fits each arc line along the dispersion of the `DISP_IMAGE` maps (numpy axis 0 for VIS, axis 1 for NIR) and not across it, which gave a resolving power about 3 to 13 times too high.
* **FIXED**: the first multi-pinhole pass of the spatial solution also moves each shift group along the dispersion axis by its median offset (it moved the group along the slit only), so an order whose first guess is 4 to 6 px off no longer loses most of its lines to the narrow later passes and fails `GOODLINES FRAC`.
* **FIXED**: in order 11 of both NIR pinhole line tables, Hg I 1719.828 and 1732.896 nm move from their NIST Ritz to their NIST observed wavelengths, 1719.867 and 1732.941 nm, where the NIR arcs put them (the Ritz values read 0.3 to 0.5 Å off); the pinhole positions and every other row are unchanged. On 4 calibration nights the telluric lines at 1751 to 1760 nm and 1794 to 1796 nm now agree within 0.06 to 0.08 Å (0.08 to 0.13 Å before), and the NIR spatial-solution `X RES SD` falls on 4 of 5 nights.
* **FIXED**: in both NIR pinhole line tables, Hg I 1692.027 nm in orders 11 and 12 moves to 1692.090 nm, where the arc puts it (it read 0.8 Å off in both orders), and the Ne I 1716.194 nm set leaves order 11 (it read +0.3 Å off on every night, cause not proven); pinhole positions and every other row are unchanged. On 5 calibration nights the spatial-solution `X RES SD` falls from 0.0864 to 0.0817 px and the order 12 leave-one-out rms from 0.137 to 0.057 Å, and the telluric split stays under 0.1 Å. The real-data baselines of the NIR dispersion and spatial solutions (`XY RES MEDIAN`, `GOODLINES FRAC`), NIR master flats (`INNER ORDER PIX MEAN`, `ORDEXP50`), NIR nod standard (`SNR MEDIAN`, response curve) and the NIR offset and stare reductions (SNR, flux, sky and detected-fraction values) are scaled by the branch/develop ratio of one local run, pending six CI runs.
* **FIXED**: order 10 of the NIR multi-pinhole line table again holds Ar I 1863.2289 and 1874.5005 nm as full 9-pinhole sets at their Ritz wavelengths from the NIST Ar I energy levels; both arcs find all 9 pinholes of each set and keep them in the fit.
* **FIXED**: the NIR single-pinhole line table no longer lists Ar II 2002.881 nm in order 10: its set sat 8.9 px from the nearest arc peak, which has no clear NIST identity, and the dispersion solution already clipped it.
* **FIXED**: the UVB and VIS master bias `ERRS` is built from the read noise measured on the raw bias frames (the `QC RAW RON` value) over the square root of the number of frames that contributed to each pixel, not from the header read noise; without a measured value (fewer than two raw frames) the unmasked pixels keep the header read noise and a warning is logged; masked pixels keep the single-frame value.
* **FIXED**: the multi-pinhole spatial solution no longer rejects arc-line stamps as ambiguous, so VIS night arcs stop crashing; the ambiguity rule still applies to the dispersion solution.
* **FIXED**: `prep` now ignores NIR frames from a simulated detector (`ESO DET SOFW MODE` not `NORMAL`) or a warm one (`ESO INS TEMP217 VAL` above the new `nir-max-detector-temp-k`, 80 K), counts the NIR slit-wheel `SWSIM` only for frames that need the slit, and no longer ignores a bias or dark for `slit = UNDEFINED`.
* **FIXED**: `_RESP.fits` and `_EFFICIENCY.fits` carry the exposure time of one frame of the standard in `EXPTIME`, as their values are per frame, not the summed time of the merged spectrum; their values are unchanged.
* **FIXED**: `ESO PRO REC1 RAWi` of a nod or offset cycle now lists the cycle's raw frames when a file name differs from its `ARCFILE` (the recipe passed `ARCFILE` values to a filter that matches file names), the nod cycles pair each frame with its own file name after sorting by time, a header stamped again drops the records of the first stamp, a name that matches no raw frame logs a warning, and the flux-calibrated nod and offset `_SPECTRUM` takes the header of the merged spectrum, so it lists every raw input (it listed none, or the frames of the first cycle); flux values are unchanged.
* **FIXED**: the spatial-solution set-offset guard now judges a multi-pinhole set against a MAD-sigma of at least `poly-clipping-set-offset-min-sigma` (new setting: 0.08 px for the SOXS NIR spatial solution, 0 px elsewhere), so in a tightly fitted order a correct set is no longer dropped because the other sets scatter less. The NIR arcs drop 6 and 7 sets instead of 7 and 11, the arc QCs pass and the order 10 sky lines improve.
* **FIXED**: a `nod_std` SOF that `soxs-nod-std: reduce-as-stare` reduces as stare now records its merged spectrum and response in `soxs-stare-std` with the `_STAREMODE` marker, as the stare recipe writes them.
* **FIXED**: the SOXS NIR spatial solution now chooses its first-iteration multi-pinhole shift as SOXS VIS does (slit-centred whole spacing plus the median offset), so a latched end pinhole no longer moves a detector-grid group by one spacing (rotated night arcs; `XY RES MEDIAN` 0.44 to 0.23 px on 24 Jan 2026 06:27); daytime arcs and X-Shooter are unchanged.
* **FIXED**: every Ar line of the NIR multi-pinhole table now carries its NIST ion (`ArI` or `ArII`) and NIST Ritz air wavelength (the NIST observed wavelength for 8 Ar I lines with no Ritz value), moving each by at most 0.09 Å. The 31 Ar sets with no NIST Ar I or Ar II line are removed: 10 are wrong or unmeasured lines (among them 1469.34 nm and the only order 9 set), and 21 agree with the arc to within 0.20 Å but are not in NIST. The arc QCs pass and the sky lines are no worse.
* **FIXED**: order 10 of the NIR multi-pinhole table gains four full 9-pinhole sets for strong arc lines it did not list: Ne I 1859.1540 and 1862.5158 nm (NIST Ritz; the 1862.5 nm peak is not Ne II 1862.734) and Ar I 1981.7507 and 1996.5729 nm (Ritz from the NIST Ar I energy levels, as NIST ASD lists no Ar I line there). Both arcs pass every QC, the order 10 sky-line rms falls on all 9 sky spectra (for example 0.87 to 0.77 Å on 040147), and in orders 11 to 19, 7 sky cells are better, 67 the same and 7 worse, with no median moving by more than 0.05 Å. The two Ar I sets do not yet enter the fit: too few of their pinholes are found.
* **FIXED**: `base_util` (the base of the Horne extraction and the image transformer) reads the 2D dispersion map into memory and closes the file before its constructor returns, also when it raises, so a stare, nod or offset extraction no longer leaves one map file open for the garbage collector (`ResourceWarning: unclosed file`); the output is unchanged.
* **FIXED**: the NIR `soxs-mflat` `ordexp90` QC range is now `[30000, 70000]`, not `[30000, 60000]`, so the brighter-lamp NIR master flats of October 2026 pass; the `ORDEXP10`, `ORDEXP50` and `ORDEXP90` header comments now say they measure the in-order flux (median over the input frames), not the inter-order flux; VIS is unchanged.
* **FIXED**: stare mode of a nodding SOF stacks and extracts the A frames and the B frames apart and combines the two extractions, instead of shifting the B frames onto the A frames, so the sky residual has no coverage step and the crowded-slit gate finds no false second source. Genuine stare frames and nod mode are unchanged.
* **FIXED**: the SOXS NIR read noise is looked up from each frame's `ESO DET NDSAMPLES` (new `DET_NDSAMPLES` keyword alias) in a table of `soxs_detector_parameters.yaml`, 17.50 e- at 2 samples to 7.55 e- at 128, interpolated linearly in log(NDSAMPLES), in nod and stare mode with or without a master dark, and the fallback `ron` for a frame with no usable count (logged as a warning) is now 7.55 e-, not 7.3 e-; the master dark's `QC RAW RON` no longer sets the read noise, and `soxs_mdark` warns when it is more than 20% from the table value at the dark's own count; the stare sky fit is sqrt(ron_frame^2 + ron_dark^2 / N), so NIR `ERRS`, `VARIANCE`, `SNR` and `SNR MEDIAN` change; X-Shooter, UVB and VIS are unchanged.
* **FIXED**: a NIR nod reduction (`soxs_nod`, `soxs_nod_std`, `soxs_offset`) no longer takes its read noise from the `MASTER_DARK_NIR` that was added to NIR nod SOFs, because A-B already removes the dark. It keeps the nominal read noise, and the NIR nod standard `SNR MEDIAN` returns to its value before that dark was added, which had lowered it by about 11% although that entry says nod-mode products are unchanged. `--stare` and `reduce-as-stare` still take the dark's `QC RAW RON`, and UVB and VIS nod still take the master bias.
* **FIXED**: the per-frame uncertainty map divides its variance by `ESO DET NDIT` (new `DET_NDIT` keyword alias for SOXS), because a raw NIR file is the mean of its NDIT integrations: `ERRS` is divided by sqrt(NDIT), and with it `VARIANCE`, `ERR_CALIBRATED`, `SNR` and `SNR MEDIAN` change for NDIT > 1 science and standard frames (`SNR MEDIAN` rises by about sqrt(2) for NDIT 2, flux and `EFF MEDIAN` are unchanged); X-Shooter NIR frames with NDIT > 1 change the same way; frames with NDIT 1, with no NDIT card (VIS, X-Shooter UVB and VIS) or with an invalid card (not a whole number from 1 to 10000, read as 1 with a warning) are unchanged, and the master-dark read noise and the sky-fit weights are not scaled by NDIT.
* **FIXED**: the SOXS and X-Shooter NIR master dark `QC RAW RON` is the median over consecutive raw-dark pairs of the MAD sigma of the pair difference over sqrt(2), with the settling first dark left out, instead of the clipped standard deviation of the first two darks (10.27 e- against about 6.6 e- on the 2026-01-31 300 s dark), so NIR errors shrink and UVB, VIS and `MASTER RON` stay as they are.
* **FIXED**: `soxspipe nod --stare` and `nod_std --stare` now register the `EXTRACTED_MERGED_TABLE` product row of the stare recipe, which the nodding offset in the frame header had suppressed, so the stare-mode products match a normal stare run; the per-position extractions of `soxs_nod` and `soxs_offset` still register none.
* **FIXED**: the Horne extraction no longer runs the pre-fit cosmic-ray clip of the rectified order image (`_sigma_clip_and_mask`), which could not fire on the shipped 10 to 20 row slits (a 7 sigma clip needs about 50 rows); the residual clip on (D - P f - S)^2 / V rejects cosmic rays on any slit length, the non-finite (NaN and infinite) and flagged bad pixels are still masked, and the caller's bad-pixel mask is no longer overwritten.
* **FIXED**: a single-recipe `soxspipe` command with `-o <dir>` now looks for its product, its `_ERROR.log` and its recipe log under `<dir>/reduced/`, where the recipe writes them, in both the pre-run check and the recipe, instead of in the current directory's session, so it is skipped when `<dir>` holds the product and runs when only the current directory does; the pre-run check reads the command, SOF, `-o` and `-x` from the parsed command line, so `mbias -o <dir> f.sof`, `--output=<dir>` and a leading flag are checked, and `-x` is honoured; a `workspace-root-dir` of `./` or no key predicts the same path as before.
* **FIXED**: every workspace and product path (`workspace-root-dir`, `-o`, SOF and frame paths, order-table, 2D-map and dispersion-map paths, the scratch root) now expands only a leading `~` or `~user`, as `os.path.expanduser` does, in the writers, the product-exists checks and the readers, so `-o /data/a~b` is no longer rewritten to `/data/a/Users/<user>b` and a product written there can be read back.
* **FIXED**: `prep` no longer replaces a file that already sits at the destination when it files a workspace-root frame into `raw/<date>/`, which in a `--vlt` workspace is the external raw archive: the frame is skipped with a warning that names both paths, is not indexed, and stays in the workspace root (the sweep of unfiled files into `misc/` leaves it), so every later `prep` warns again.
* **FIXED**: a recipe whose start-of-run `fail` status write to `soxspipe.db` errors (for example a busy timeout) now stops with an error that names the SOF and the cause, instead of logging a warning and running on, so a crash can no longer leave the `pass` of an earlier run in place; the write is not retried and the database connection is closed first.
* **FIXED**: the serial `reduce` loop now writes `fail` to the session status of a SOF whose recipe raises, and the recipe's error message to `error_message`, with a fresh database connection as the multiprocessing path does, so a recipe that fails before it writes its own status no longer leaves the `pass` of an earlier run; a product that already exists is still a skip, and an error in the write is logged and the existing failure handling carries on.
* **FIXED**: a master-flat pixel with flux zero, negative or not finite is now unusable in the three steps that divide by the flat or multiply it back, through one shared rule (`unusable_flat_pixels`): the second-pass flat normalisation leaves it out of the normalisation level, `detrend` flat correction and the stare unflattening set the data and uncertainty to NaN and mask it, and none of them raises a `RuntimeWarning`.
* **FIXED**: the `filepath` of the predicted merged-spectrum row (`OBJECT_TAB`) of a stare, nod or offset SOF in `product_frames` now names the folder the recipe writes to (`soxs-stare`, `soxs-nod`, `soxs-offset`, not `soxs-<mode>-obj`), and a nod SOF that the `reduce-as-stare` setting reduces as stare records the stare-mode file (`<SOF>_STAREMODE_EXTRACTED_MERGED.fits` under `soxs-stare`); the data organiser and `utility_setup` take the folder name from one function, `toolkit.recipe_directory_name`, and the nod-as-stare decision comes from `stare_mode.nod_recipe_name_and_marker`, which the skip-if-exists check also uses; no other row changes, and `nod_std` rows keep the nod names.
* **FIXED**: a packaged host emission line list that is not UTF-8, has a `wavelength-nm` too large for a float, or has an infinite or NaN `wavelength-nm` now gives an error that names `host_emission_lines.yaml`, like the other read errors, so the stare sky fit still leaves the detected host-line windows out and only skips the host redshift and companion windows, instead of dropping every host-line window of the frame; the file is read as UTF-8.
* **FIXED**: the package no longer ships the truncated, unreadable `SOXS_MPH_TAB_NIR_ThAr_1x1.fits` (nothing referenced it), and a unit test now reads every HDU of every packaged static calibration `.fits` and fails naming the file.
* **FIXED**: when a late raw frame rejoins its set, `prep` now also queues again every set built from that set's products, at every level (for example the spatial solution and the standard-star reduction that use a rebuilt master flat), in the active session only: each consumer's status is cleared, even `fail`, its SOF name is kept, and its stale product and `_ERROR.log` are deleted after the commit, inside the session's `reduced/` directory and never through a symlink.
* **FIXED**: the workspace database connections of `prep`, `reduce` and the recipes no longer set `PRAGMA synchronous = OFF`, so SQLite keeps its default `FULL` with the rollback (`DELETE`) journal, and an operating-system crash or power loss during a reduction can no longer corrupt `soxspipe.db`; on a copy of the 141k-frame workspace database the `prep` regroup and the `reduce all` selection take the same time as before within run-to-run noise, and a single-row autocommit write takes 0.3 to 0.5 ms longer, so the first `prep` of 141k frames, which inserts one raw frame per commit, takes about 50 s longer on an external disk and the same time on the internal SSD.
* **FIXED**: `data_organiser.prepare` called through the Python API reads frame headers, deletes duplicates and files frames under `rootDir` instead of the process working directory, so it no longer crashes with `could not convert string to float: '--'` from an empty directory or moves a workspace frame into `<cwd>/raw/`; `set_of_files` and `toolkit.predict_product_path` take a `rootDir` argument (default `.`) for the session lookup and relative paths, and the `soxspipe` CLI, which changes into the workspace first, is unchanged.
* **FIXED**: `prep` no longer moves or deletes a frame outside the workspace: a link in the workspace root to an outside frame that is not in a `raw/<date>/` archive folder is skipped with a warning (before, its target was moved into `raw/`), and the duplicate delete only removes an entry whose folder is inside the workspace, and removes a link, never its target; a frame is also not filed into a dated `raw/` folder that links outside the workspace, and only a link that resolves under the raw directory is kept as an archive link.
* **FIXED**: `prep` no longer crashes with `AttributeError: sessionId` on a first run with a root link to a dated raw-archive frame, and its orphan row is deleted by the stored workspace-relative path.
* **FIXED**: `prep` no longer loops for ever when the workspace root holds more frames it cannot file than one 10,000-frame scan window: each later window leaves out the frames already examined, so a fileable frame that sorts after them is still filed, and a sync of more than one window logs one warning with the number of FITS frames left in the root; a `raw/<date>/` folder is now created only just before a frame is moved into it, so a frame that is not moved leaves no empty folder.
* **FIXED**: `prep` leaves out any frame whose header carries `SXSPRE`, so a prepared `_pre` frame saved to the workspace root with `save-intermediate-products: True` is no longer indexed as a second raw frame; the skipped frame is moved to `misc/`.
* **FIXED**: `soxspipe` exits 1 with the error on stderr, and `reduce` logs a failure instead of skipping, for a `FileExistsError` that is not a recipe's existing product, and `soxspipe prep` stops before it changes anything, naming the frames, when FITS frames sit directly in the VLT raw folder instead of a dated subfolder.
* **FIXED**: `prepare` and `session_create` no longer exit with "This command is already running" when called internally or through the API, such as under pytest workers, while another process has the same command line; the top-level `soxspipe` CLI guard is unchanged.
* **FIXED**: `soxspipe reduce` and the watch daemon close the session-lookup `data_organiser` connection once the session is known, instead of holding it open through the whole reduction.
* **FIXED**: `run_recipe` runs `gc.collect()` when a recipe finishes, so the recipe, its memmapped calibration frames and the arrays of its plotting frames (held by matplotlib mathtext exception cycles) are freed at once instead of at the next generation-2 collection, which saves 0.4 to 1.1 GB per VIS recipe in a long process.
* **FIXED**: the Horne profile fit no longer crashes with `SVD did not converge` on a slit row with no more points than `horne-extraction-profile-poly-order` (seen at slit lengths of 21 to 25 px): such a row gets a zero profile, or keeps its last valid fit if clipping empties it on a later pass.
* **FIXED**: the VIS pre-fit clip no longer retries with a lower sigma limit once it already removes about half the pixels Gaussian sky noise would, so it stops clipping 6 to 9% of the off-object sky pixels (the high tail of the noise) on frames such as VV4580Sgr, and the VIS sky model is no longer 0.16 to 0.25 sigma too low. X-Shooter VIS takes the same branch with its default sigma of 3, so it is affected too.
* **FIXED**: the stare object-wing model is now a profile that changes along the wavelength (up to 6 overlapping chunks, each with its own zero point) instead of one profile per order, so it no longer takes too much sky next to the object range at the blue end of an order and too little at the red end (a bright NIR standard lost 1 to 2% of the sky there); extracted flux of a bright standard moves by 1.3% or less per order, and the thermal NIR order 10 (median wavelength above 1900 nm) keeps the single profile because the right correction there is still open.
* **FIXED**: the stare object-wing correction skips an order whose median sky-to-core ratio S/G is above 1 and logs the S/G, so NIR order 10 of a SLIT5.0 standard no longer gets a spurious correction: its flux falls 33 to 49% and the response above 1950 nm rises.
* **FIXED**: a recipe's `.log` and `_ERROR.log` handlers are detached from the shared logger when the recipe finishes or fails (after its own error is logged), so a later recipe's error no longer lands in an earlier recipe's `_ERROR.log` and the next run no longer reports "This recipe previously failed" for it.
* **FIXED**: the SOXS NIR multi-pinhole line table gives its XeI and HgI lines NIST Ritz wavelengths, which the arc measures, instead of NIST observed values (111 lines, up to 1.3 Å; positions unchanged), and drops 7 sets whose arc feature is a different line (1534.82 NeI and 1534.88 Ar in order 13, ArII 1167.79 and 1172.05 in orders 16 and 17, and ArII 1202.71 in order 16), so the order 14 spatial-solution leave-one-out error falls from 0.25 to 0.08 Å and orders 11 and 12 get up to 0.05 Å worse.
* **FIXED**: the optimal extraction now rejects cosmic rays and deviant pixels as the Horne (1986) method describes: in each wavelength column it removes the pixel with the largest (D − P·f)²/V if that is more than the square of `horne-extraction-residual-clipping-sigma` (default 5, set in every stare, nod and offset recipe block), then recomputes the flux, for up to 5 passes; the boxcar fluxes keep those pixels; on 10 VIS and NIR frames, orders with a median S/N above 10 change their median flux by 0.7% or less, faint orders lose positive spikes (order sums of a faint SN frame fall by up to 8%), and merged median fluxes change by 0.5% or less.
* **FIXED**: the Horne pre-fit cosmic-ray clip now weights by distance from the slit centre and clips along the slit, one wavelength column at a time, instead of along wavelength; on the default slit lengths (10 to 20 rows in every shipped recipe block) it clips nothing (one pixel in a column of n is at most √(n − 1) standard deviations from the mean), so NIR orders lose 35 to 207 wrongly masked pixels each, faint NIR order medians move by up to +9.2% (order 20 of a SLIT1.5 SN frame), bright NIR orders by up to +1.2%, and VIS frames by 0.001% or less; the unused `horne-extraction-profile-global-clipping-sigma` setting is removed (a `soxspipe.yaml` that still has it is ignored), and so is a dead `notFlattened` frame assignment.
* **FIXED**: the optimal extraction drops a slice whose unmasked pixels hold less than `horne-extraction-minimum-profile-fraction` (default 0.05, set in every stare, nod and offset recipe block) of the normalised object profile, instead of keeping a finite flux of up to millions of counts with a variance of 10¹² or more; on 10 VIS and NIR stare, nod and offset frames the lowest fraction of an ordinary slice is 0.12, 4 NIR frames lose 21 slices (all with a variance at least 99 times that of their neighbours), no VIS frame changes, and no order median flux moves by more than 0.27%.
* **FIXED**: the order merge drops a pixel whose variance is more than `merge-variance-clip-factor` (default 1e6, set in every stare, nod and offset recipe block) times the median variance of the 101 pixels around it, from the flux, variance and sky columns before it resamples, and logs how many it dropped, so one pixel with a variance of 4.35e12 (NIR order 24, 805.44 nm, frame 20260127T030147) no longer moves the merged flux by 3.30 to 3.42% (now +0.062% and +0.145% at the two tips); of 91 VIS and 154 NIR recorded extractions, no VIS table and 12 NIR tables lose a pixel, at most 0.005% of the merged rows, and the extracted orders table is unchanged.
* **FIXED**: the SOXS NIR single- and multi-pinhole line tables no longer carry mislabelled order 10 arc lines (single-pinhole: 7 ArII sets removed, NeI 1957.7118 moved +3.86 px in x and +0.30 px in y, HgI 1970.018 added; multi-pinhole: the ArII 1948.118, 1982.643 and 1995.242 sets swapped for NeI 1957.7118, HgI 1970.018 and XeI 1878.8146), so on a 2026-01-11 stare standard the order 10 sky lines from 1924 to 2027 nm fall from -6.3 to +2.4 Å to -0.5 to +0.6 Å from the catalogue.
* **FIXED**: `soxs_order_centres` raises a `ValueError` that names the frame and its binning when the order-centre frame is binned, and `soxs_mflat` raises one when the order-centre table records a binning other than 1 (a flat/table binning ratio below 1 on an unbinned flat); `detect_order_edges` rejects a ratio below 1, so one mflat order table can no longer mix two pixel scales; 1x1 order-centre tables with binned flats are unchanged.
* **FIXED**: recipes, `data_organiser` and `create_dispersion_map` no longer change the process-wide warning filters: the blanket `ignore` in `_prepare_single_frame` and the `AstropyWarning` filters of `soxs_mflat` and `data_organiser` are removed, so numpy, pandas and astropy warnings and `python -W` reach the log again; the known noise is dealt with where it starts, as every ESO header card written through `set_header_card` (a `HIERARCH` card, no warning) and as `catch_warnings` blocks around the one call that raises the photutils `NoDetectionsWarning`, the ccdproc empty-collection warning, two astropy WCS header notes, the matplotlib collapsed-axes layout notice and two specutils internal warnings.
* **FIXED**: the `flagged_sky_line` column of the sky fit is a string column from the start (`"none"` for an unflagged pixel, instead of `False`), and `append_qc`, the dispersion-map residual QCs and the `soxs_disp_solution` table merge no longer concatenate onto empty or all-missing tables with `pd.concat` (new `toolkit.concat_tables` keeps the pandas 2 result dtypes), so pandas raises no `FutureWarning` and pandas 3 will not fail or change dtypes; the same pixels are flagged and the products are unchanged.
* **FIXED**: the recipes that merge a detector, mapper or flux-calibration table into `self.qc` or `self.products` (`soxs_order_centres`, `soxs_spatial_solution`, `soxs_mflat`, `soxs_nod`, `soxs_offset`, `soxs_stare`) use `concat_tables`, so pandas no longer raises its `FutureWarning` for a concat of an empty or all-NA table, and the dtypes are unchanged.
* **FIXED**: the dispersion-solution QC plot and the quick-look grid lines no longer pass the `"w-"` format string together with `color=`, so matplotlib no longer warns that the colour is defined twice; the drawn lines are unchanged.
* **FIXED**: stop printing a debug line to stdout for every arc line in the dispersion solution.
* **FIXED**: the single-source arc-line detection passes measure distance from each line's first guess, not from the stamp centre that rounding moves, and give no detection when a second source is less than 1.5 times as far from the guess as the nearest, so sub-pixel rounding no longer decides which of two close lines is kept; the NIR dispersion solution `detlines-frac` QC lower limit is 0.85 (was 0.9), because the rule drops mostly poor-fit lines.
* **FIXED**: object-trace detection (stare, nod, offset and slit alignment) now treats a slice with no finite Gaussian width (no data, no peak or a rejected fit) as unusable, so an order with fewer than 5 real fits triggers the longer-slice retry and `sigma_clip` gets only finite widths; the number of such slices is logged at debug level, and `soxs_order_centres` is unchanged.
* **FIXED**: the X-Shooter UVB and VIS line atlas `xsh/ThAr.fits` holds air wavelengths in nm (it held vacuum wavelengths in Å, so a bootstrapped dispersion solution found no line in any order); every configured line atlas, arc line table and sky-line list marks its wavelength column as air with `TUCDn = 'em.wl;obs.atmos'` (header only), and the unused `soxs/ThAr.fits` is removed.
* **FIXED**: an `ESO QC` card comment that does not fit its 80-character card is cut at the last whole word that fits, or left out when no word fits, instead of being cut mid-word by astropy when the product is written; the QC values and the full comments in the QC table and the workspace database are unchanged.
* **FIXED**: reductions no longer log routine Python warnings: photutils' `NoDetectionsWarning` from the IRAF FWHM probe, the NaN-aware statistics of an all-NaN continuum slice (now skipped first), numpy divide warnings for masked zero or NaN variance in the Horne sums and for zero-flux response samples, astropy's overflow while it scales an unread fit covariance, and matplotlib's non-positive log-axis limit in the merged-spectrum QC plot (whose log panel now starts at half the smallest positive flux); the FITS products are unchanged.
* **FIXED**: the median-flux QC no longer divides an unused flux range by `EXPTIME`, so a master bias (`EXPTIME` = 0) no longer logs a divide-by-zero `RuntimeWarning`; QC values are unchanged.
* **FIXED**: the SOXS VIS science frames of stare, nod and offset take their read noise from their own prescan (raw columns 8 to 45, clipped standard deviation times the gain) instead of the `QC RAW RON` of the master bias, so the `ERRS` plane no longer falls short for night frames with more read noise; the value is written as `QC SCI RON`, a frame with no usable prescan falls back to the master bias with a warning, and calibration recipes, NIR and X-Shooter are unchanged.
* **FIXED**: `sky_error_inflation` is now `True` for the SOXS VIS arm of `soxs-stare` and `soxs-stare-std`, and for a SOXS VIS workspace whose settings lack the key (the missing-key default is now by instrument and arm: SOXS VIS and NIR, X-Shooter NIR), as a stopgap for the VIS `ERRS` plane that is about 20% too low (the science-frame read noise is too low): off-object sky-subtracted residuals divided by `ERRS` fall from 1.17 to 1.27 to 1.01 to 1.03 on the Swift frames, extracted VIS errors rise by 13 to 20% and flux changes by less than 0.4%; revisit it when the prescan read-noise fix lands; nod and offset recipes and X-Shooter VIS are unchanged, but a VIS nod reduced as stare (`--stare`, `reduce-as-stare`) uses the stare settings, so it is inflated too.
* **FIXED**: `tools/measure_sky_shift_uncertainty.py` leaves out and names each order whose shift is a recorded zero and not a measurement (`R SHIFT SOURCE` or `UG SHIFT SOURCE` is `none`, the VIS i order has too few sky lines or a faint sky, or a zero shift has no `PX` card), and the three measurement scripts count observing nights by the night-start date of the data organiser and not by UT date.
* **TEST**: re-record the real-data gate's NIR dispersion and spatial solution `XY RES MEDIAN`, NIR dispersion `DETLINES NUM`, NIR standard-star `SNR MEDIAN` (70.14 to 90.08), VIS stare sky model p90 and NIR stare SNR median (13.95 to 23.94) from six bit-identical CI runs, after merges since v0.19.1 left the gate failing on develop.
* **TEST**: re-record the real-data gate's NIR standard-star `SNR MEDIAN` (99.22 to 98.73) and NIR stare SNR median (23.94 to 23.70) from six bit-identical CI runs, after the NDSAMPLES read-noise table raised their read noise.

## v0.19.1 - November 6, 2026

* **ENHANCEMENT**: on the SOXS VIS SLIT1.0 and SLIT1.5, an order whose skyline slit-offset fit fails (no usable lines or too faint) now takes its offset from the sky-continuum edges, so the faint-frame r and i orders get an offset and the `method` is recorded per order; orders whose skyline fit passes, NIR and other slits are unchanged.
* **ENHANCEMENT**: stare sky subtraction multiplies the `ERRS` of the sky-subtracted frame by the local scatter of the sky-fit residuals, so skyline residuals no longer reach the extraction with error bars that are too small.
* **FIXED**: soxspipe now requires `fundamentals==3.0.1` (was 2.7.6): fresh installs no longer fail on `import six` now that `python-dateutil` 4.0.0 no longer installs it, and a failed parallel map in `fmultiprocess` stops its pool workers instead of leaving them running.
* **FIXED**: SOXS NIR multi-pinhole frames read a new line table, `SOXS_MPH_TAB_NIR_ArHgNeXe.fits`, in which orders 10 and 11 hold only arc lines checked on the arc frame, each with all 9 pinholes on a smooth slit geometry (other orders as before), and the NIR spatial-solution x fit uses order degree 5 and wavelength degree 6 (was 4 and 5), so order 11 keeps 23 arc lines up to 1840 nm (was 9, none past 1789 nm) and its sky lines no longer read up to -1.4 angstrom from the catalogue at 1800-1850 nm; single-pinhole frames are unchanged.
* **FIXED**: recipe products (`_write`, the Phase 3 table writer and the RESP writer) are written to a temporary name and renamed into place, and a product that is cut short or not valid FITS no longer blocks a rerun as "already exists": the rerun logs a warning that names the file and rebuilds it, so a killed run no longer leaves its SOF `fail` with every dependent incomplete.
* **FIXED**: the stare object-wing correction skips an order whose median sky model is at or below `object_wing_min_sky_sigma` (default 1) times the noise of a faint-sky pixel, so it no longer drives a near-zero-sky NIR order negative, and the log reports the leak in e- only when the sky is not above zero.
* **FIXED**: `soxspipe prep` turns a `fail` SOF to `pass` when the QC ranges change only if a failing QC row explains the `fail`, so a recipe that wrote passing QC rows and was killed before `clean_up` (or crashed after them) stays `fail`; a rebuild with `--refresh` now applies the QC ranges after it restores the statuses.
* **FIXED**: the optimal extraction no longer rounds the spectrum it returns when it writes the merged product, so nod stacking no longer crashes when single-frame extractions are saved, and stare flux calibration and QC plots now use the full-precision spectrum (DY-2257).
* **FIXED**: a recipe's settings are now its own deep copy of its block in the settings dictionary, so the stare sky-model fallback (sky subtraction off, slit length 30) and the `--poly` overrides no longer change the shared settings dictionary that later recipes in the same process read; the product header still records the parameters the recipe ran with.
* **FIXED**: SOXS NIR sky-line tuning matches each unresolved OH doublet of the catalogue (components up to 0.14 nm apart) as one line at the mean of its components, and a peak may sit on either component, so order 11 (1700-1800 nm) no longer reads +0.2 to +0.4 angstrom from the catalogue.
* **FIXED**: a recipe that failed or was interrupted on its previous run and now passes refreshes the session's SOF files once per recovered recipe (once per batch with `--multiprocess`), so its dependents run in the same `reduce` instead of the next one, and `reduce all` builds its blocking report after the final refresh, so a recovered recipe is no longer named as a "failed run".
* **FIXED**: a recipe that raises, in its constructor or in `produce_product`, now removes the `<workspace>/tmp/tmpXXXX` scratch directory it made, and `reduce` and the end of each `--multiprocess` batch remove the `mkdtemp` scratch directories left in `<workspace>/tmp/` by failed or killed recipes (28 MB per prepared VIS frame), leaving `tmp/` itself and anything else there; a scratch directory outside `<workspace>/tmp/` is never removed, the sweep skips an empty or non-directory workspace path, the filesystem root, the home directory and a `tmp` symlink, and a failure to remove scratch is logged and never replaces the recipe's error.
* **FIXED**: the single-recipe commands (`mbias`, `mdark`, `disp_solution`, `order_centres`, `spat_solution`, `mflat`, `stare`, `stare_std`, `nod`, `nod_std`, `offset`) now remove the `<workspace>/tmp/tmpXXXX` scratch directory of a recipe that raises, as `reduce` does, and the error reaches the user unchanged (DY-2093).
* **FIXED**: `soxspipe` commands work again after the first `prep --vlt`: the workspace accepts a `raw` link to the configured `vlt-data-raw` folder (itself reached through a link or not) and still refuses a `raw` or `sessions` link to any other location outside the workspace, `prep` never deletes a frame in the VLT raw folder, `--vlt` refuses a real `raw` file or folder instead of replacing it, and an unsafe workspace path now prints its reason on stderr and exits 1 instead of exiting with no output.
* **TEST**: re-record the real-data gate's VIS and NIR stare baselines and the NIR offset row count, wavelength ends and flux-calibrated median.
* **TEST**: re-record the real-data gate's two NIR spatial solution entries, the NIR offset row count, red end and flux-calibrated median, and the NIR stare row count, red end and flux-calibrated median from six bit-identical CI runs of develop a16739c0, after the NIR multi-pinhole rebuild moved them; `XY RES MEDIAN` (0.21581 to 0.15177 and 0.22101 to 0.15931) and the offset red end (2031.96 to 2030.76 nm) were failing the gate.

## v0.19.0 - October 26, 2026

* **FEATURE**: the order location tables from `soxs_order_centres` and `soxs_mflat` get a third extension, `ORDER_TRACES`, listing the unbinned pixel coordinates of each order's centre trace (and upper and lower edges, for the master flat) at every pixel along the dispersion axis; object trace tables are unchanged.
* **FEATURE**: stare, nod and offset (science and standard) write the pixels L.A.Cosmic flags as cosmic rays, without the default bad-pixel mask, to one `_LACOSMIC_MASK.fits` QC product per SOF (one `CRMASK` extension per raw frame, with its file name, observation time and flagged-pixel count), and report the total as the new `COSMIC RAY PIX NUM` QC; nothing is written when `use_lacosmic` is off.
* **FEATURE**: new `--no-stack` option on `reduce all`, `reduce sof`, `stare`, `stare_std`, `nod`, `nod_std` and `offset` extracts each frame or cycle on its own for one run; standards still write the stacked response first, then also extract each frame (`_F<N>`) or cycle (`_CYCLES`, inspection only).
* **FEATURE**: `soxs_stare` and `soxs_stare_std` measure the along-slit offset of the sky image from the master flat for each order, mask the slit ends not lit in both from the sky model (or flag them when sky subtraction is off), and add the `SLIT ILLUM OFFSET O<N>`, `SLIT ILLUM APPLIED` and `SLIT ILLUM N ORDERS` QCs, the `SLIT_ILLUMINATION_QC_PLOT` product and an `ABSROT` spread warning; set by the new `slit-illumination` settings block (on for SOXS, off for X-Shooter), and sky-subtracted output changes.
* **FEATURE**: `soxs_mbias` writes `<product>_BIAS_DISTRIBUTION_QC_PLOT.pdf`, which compares the pixel flux histograms of the earliest raw bias frame and the master bias, with the RON values.
* **FEATURE**: extraction (stare, nod, offset) writes `<template>_SLIT_DRIFT_QC_PLOT<nodding sequence>.pdf`, which plots the object slit position against wavelength before rectification, with per-order fits and residuals; it is not written for the `_NOTFLAT` re-extraction.
* **FEATURE**: extraction (stare, nod, offset) adds the `SLIT DRIFT` (arcsec; fitted slit position 5% in from the red end of the reddest order minus that 5% in from the blue end of the bluest) and `SLIT ZERO WLEN` (nm; bluest wavelength where a fitted order curve crosses slit position 0, never across the gap between orders) QCs to the FITS header, and the slit-drift QC plot shows the drift in its legend and marks the zero crossing; neither QC is written for the `_NOTFLAT` re-extraction.
* **ENHANCEMENT**: SOXS NIR sky-line wavelength tuning fits one detector-motion model over all orders (order and along-order terms, plus a per-order offset and a shrunk per-order slope where an order has enough lines) in place of a median shift per order, seeding each order's match from the global shift or its own measurement, matching the isolated catalogue lines within 2.5 times the arc rms (at most 0.1 nm); an order with too few lines for an offset, or whose lines match about neither seed, keeps its own measured shift; it falls back to per-order shifts when the lines are too few or scatter too much; new `sky-tuning` settings (`global-fit`, `order-deg`, `along-order-deg`, `slope-min-lines`, `clip-sigma`), `SKY TUNING` value `skylines-global` or `skylines-per-order`, and `SKY FIT RMS PX` and `SKY FIT NLINES` QCs; NIR wavelengths change, VIS and X-Shooter do not.
* **ENHANCEMENT**: SOXS VIS stare, nod and offset (not the `-std` recipes) replace the samples of a faint order with a trace anchored to the other order of its band group (u with g, r with i; a faint order can anchor a faint neighbour if its scatter is at most 3 px) and fitted on 15 binned profiles; an order that keeps no bin is left as measured; new `N ORDERS FAINT TRACE` QC (written only above 0), a same-source join warning, and seven `detect-continuum` settings, all off in code unless `faint-order-trace` is set.
* **ENHANCEMENT**: the stare object-wing correction now skips an order whose slit profile shows more than one significant source, because on a crowded slit the faintest 1 arcsec holds light from the other sources, not sky; the log names each skipped order and its source positions.
* **ENHANCEMENT**: the slit shift of nod and offset frames now finds each source with a full 2D Newton step on the wavelength and slit residuals, so a source keeps its wavelength (to about 6e-5 nm on a synthetic tilted, curved map, against 0.015 nm before), and a pixel with an ill-conditioned gradient matrix takes the slit-only step.
* **ENHANCEMENT**: **RESP product format change**: the RESP product no longer holds the legacy table of polynomial coefficients as its first extension; its only table is `RESPONSE`, which is now HDU 1, so any external code that reads HDU 1 by number gets the curve instead of the coefficients and must read `RESPONSE` by name. The `legacy_poly_order` setting is removed and an old workspace `poly_order` is ignored.
* **ENHANCEMENT**: stare, nod and offset now check the `ESO PRO RESP BASIS` card as soon as they find a RESP product in the SOF, so an old-basis RESP fails before any extraction with the same message as flux calibration, which still checks it again.
* **ENHANCEMENT**: Horne extraction no longer computes and resamples the flux density of flat-fielded spectra, which never used it; products are unchanged, except that a flat-fielded `_EXTRACTED_ORDERS` table whose orders do not overlap no longer carries the three `extractedFluxDensity*` columns.
* **ENHANCEMENT**: the offline test suite runs on several CPU cores with `pytest-xdist` (new in the `tests` and `dev` extras): use `-n 4` locally; the required CI `tests` job runs with `-n auto` (2 workers on the hosted runner) and its time limit rises from 20 to 30 minutes; results and coverage match a serial run.
* **ENHANCEMENT**: stacked nod pairs shift the B-A difference onto the A-B difference along the slit using the measured object positions and average them, then extract once, so a science nod makes 1 Horne extraction and a standard 2 instead of 2 and 4; the sky frame is built the same way; falls back to separate A-B and B-A extractions, with a warning, when the positions are not measured or the nod throw is shorter than the Horne aperture; new `NOD COMBINED` and `NOD COMBINE FALLBACK NUM` QCs.
* **ENHANCEMENT**: the SOXS attached-arc test now measures the gap from the end of the earlier exposure to the start of the later, over every raw frame of the stare, nod or offset block, so an arc taken right after a long sequence is attached; NIR exposures end after `ESO DET SEQ1 EXPTIME`, not one DIT.
* **ENHANCEMENT**: SOXS stare, nod and offset skip skyline wavelength tuning when the arc is attached (taken within 7 minutes and 5 degrees of rotator angle of the science frame), because the arc solution is more accurate; new `SKY TUNING` QC records `skylines` or `skipped: attached arc`.
* **ENHANCEMENT**: the three package `__init__.py` files are exempt from the import sorter (`I001`), and a test fails if their import order breaks.
* **ENHANCEMENT**: `_dataframe_to_sqlite` (data organiser and recipes) now writes each dataframe in one `BEGIN IMMEDIATE` transaction, so a failed attempt leaves no partial rows, a `replace` never exposes an empty table, and inserts are about 100 times faster on the autocommit workspace connections; both copies share `sqlite_dataframe_writer`.
* **ENHANCEMENT**: fit the response curve as a log-space spline with telluric and stellar-line masks, so the VIS u band is no longer 30-50% wrong; flux calibration reads the RESP `RESPONSE` table and new `RESP` QCs flag poorly constrained curves.
* **ENHANCEMENT**: nod and offset align frames along the slit through the 2D map and stack them before extraction by default; new `stack_before_extraction` setting and `SLIT ALIGN FALLBACK NUM` QC.
* **ENHANCEMENT**: stare SOFs hold all frames of one OB per arm; new `stack_before_extraction` setting (default `True`) stacks them or extracts each on its own.
* **ENHANCEMENT**: skyline wavelength tuning now predicts the SOXS VIS u and g shifts, which have no usable sky lines, from the r and i sky shifts and the change in `ESO ADA ABSROT` since calibration (coefficients in the `ug-wavelength-transfer` block of the VIS detector parameters; leave-one-night-out rms 0.96 and 1.14 px), so VIS stare, nod and offset wavelength-calibrated u/g output changes; `SKY SHIFT O<N>` is now in nm, and `SKY SHIFT O<N> PX` and `UG SHIFT SOURCE` are new; `flag_poor_data` no longer crashes on text QC values.
* **ENHANCEMENT**: `soxs_stare` now falls back to a robust boxcar extraction at the slit centre when no object trace is found, so a spectrum is still produced; new `EXTRACT METHOD` QC and plot warning flag it, and a standard star with no trace fails with a clear message instead of making a response curve.
* **ENHANCEMENT**: Horne extraction now logs one info line per order with the number of slit rows that stopped at the profile clipping iteration limit while still clipping, split into rows refitted to the surviving points and rows that kept their last fit; nothing is logged when every row converges and extraction output is unchanged.
* **ENHANCEMENT**: the not-flattened extraction that stare, nod and offset standards run for the response curve reuses the object trace of the flattened extraction instead of detecting it again, so it no longer writes `_NOTFLAT` object-trace files; output is unchanged.
* **ENHANCEMENT**: test tooling: a test with no category fails alone under `-n`, each pytest run gets its own base temp directory, and new `tools/check_test_markers.py`, `tools/ci_local.sh` and `lint_ratchet.py --worktree`.
* **ENHANCEMENT**: SOXS VIS u and g orders on the SLIT1.0, which have no skylines, get their slit offset from the sky-continuum edges (object masked, blue and red halves must agree within 0.15 arcsec), so the sky model no longer fits their unlit slit ends; the `SLIT ILLUM` QC plot and log name the method per order.
* **ENHANCEMENT**: routine messages now log at INFO, not WARNING: every Horne extraction warning (still shown as a warning note on the QC plot), the response-fit iteration cap, response QC out of tolerance, a wide ABSROT spread in a stare stack, a BLANK slit-wheel pinhole frame rejected by `prepare`, and an extrapolated object trace.
* **ENHANCEMENT**: the response-function product (`RESP_TAB_<ARM>`) now also holds the fitted response curve in a second table extension, `RESPONSE`, with `WAVE` (nm) and `RESPONSE` columns sampled on the extracted standard-star wavelengths; the coefficient table stays the first extension, and flux calibration now reads it by HDU index.
* **ENHANCEMENT**: `soxspipe reduce all` has a new `-c, --cores <cores>` option that sets the number of worker processes in each recipe's pool when you use `-m`, up to the number of CPUs; without it, pool sizes are unchanged.
* **ENHANCEMENT**: warnings and errors logged during optimal extraction are now printed below the per-order extracted-spectrum QC plot and the order-merged (stare) and stacked (nod, offset) spectrum QC plots, ERROR in red and WARNING in orange, at most 20 lines; nod and offset notes start with their nodding position, e.g. `[A1]`.
* **ENHANCEMENT**: the slit drift QC plot (`SLIT_DRIFT_QC_PLOT`) legend now also gives the science minus multi-pinhole observation time and `ABSROT` difference, assuming 0 deg when the multi-pinhole frame has no `ABSROT`; `read_rotator_angle` moves to `slit_illumination_qc`.
* **ENHANCEMENT**: sky subtraction no longer clips the slit edges of an order that the slit-illumination mask covers. Before, such an order lost another 7% (VIS) or 2% (NIR) of its remaining slit at each end. Other orders are unchanged. Sky-subtracted output changes.
* **ENHANCEMENT**: astropy is upgraded from 6.1.2 to 7.2.2 and `uncompresspy` 0.4.1 is added, so astropy can open LZW-compressed `.fits.Z` frames. Reduction output changes slightly, because astropy 7 no longer computes float32 sigma-clipping statistics with bottleneck, which lost precision.
* **ENHANCEMENT**: optimal extraction logs an ERROR naming each order where the object spills over the slit edge, and adds the `N ORDERS SLIT EDGE` QC; when a flux standard spills, `soxs-stare` fails the recipe so its response curve is not used to flux-calibrate other frames.
* **ENHANCEMENT**: the `soxs_mbias` bias-distribution QC plot now draws filled, translucent histogram bars with no outline, and shows its mean, median and RON values in a table under the plot instead of free text.
* **ENHANCEMENT**: `.fits.Z` frames are now read in place by `prep` and the recipes, so the `uncompress` command is no longer needed; when `X.fits` and `X.fits.Z` both exist the compressed frame wins and `X.fits` is deleted.
* **ENHANCEMENT**: continuum-trace fitting (object traces, order centres, order edges) now works on its own copies of the pixel tables, so it no longer writes into pandas slices of a caller's table and runs with `mode.chained_assignment = "raise"`; reduction output is unchanged.
* **ENHANCEMENT**: `prep` no longer turns off pandas SettingWithCopy warnings for the whole process, so every `soxspipe reduce` run shows them again; order-table unpacking, optimal extraction and the dispersion-map fit now work on their own copies of their tables, so they no longer write into pandas slices and run with `mode.chained_assignment = "raise"`; reduction output is unchanged.
* **ENHANCEMENT**: `soxspipe prep` reads only the primary header of `.fits.Z` frames instead of decompressing each whole file, so indexing new frames is about 20x faster.
* **ENHANCEMENT**: `build_sof_files` refreshes a `calibration_matches` table that the `cal_<type>` views read, from one `CALIBRATION_RULES` rule per calibration type in `calibration_matching.py`, instead of cross-joining every incomplete product with every upstream product; the first SOF-building pass on a 141,391-frame workspace falls from about 1024 s to about 50 s with the same SOFs, ties at equal distance are broken by upstream `mjd-obs` then `filepath`, and a workspace from an older soxspipe makes `prep` and `reduce` stop with a message to run `soxspipe prep --refresh`.
* **ENHANCEMENT**: raw `.fits.Z` frames are now decompressed with the system `gzip`, about 20x faster than `uncompresspy`.
* **ENHANCEMENT**: the SOXS NIR spatial solution now accepts `XY RES SD` up to 0.5 px (was 0.4) and `Y RES SD` up to 0.2 px (was 0.12), so good night multi-pinhole arcs no longer fail QC on residual scatter; an existing workspace keeps its own limits in `soxspipe.yaml`.
* **REFACTOR**: the rule "run serially when multiprocessing is off or debug is on" is now one `runSerially` property on `base_recipe` and `create_dispersion_map` instead of six copies, and the unused copy in Horne extraction is gone; behaviour is unchanged.
* **REFACTOR**: the disabled dispersion-map coefficient cache is removed (`get_cached_coeffs`, which is no longer exported from `soxspipe.commonutils`, its file-name helper and the dead cache write in `write_map_to_file`, which referenced an undefined `hduList`); the x/y fit uses the default coefficients directly and output is unchanged.
* **REFACTOR**: `soxs_mflat` keeps each lamp's products in one record keyed by lamp tag instead of parallel lists, and the UV stitch reads the D and QTH lamps by name; a stitch without one of them now raises a `ValueError` naming the missing lamp.
* **REFACTOR**: the disabled slit-illumination and tilt corrections in sky subtraction (`cross_dispersion_flux_normaliser`, `adjust_tilt`) and the unused `slit_illumination_order` setting are removed; output is unchanged.
* **DOCS**: the UV-VIS instrument page lists the VIS order numbers, bands and wavelength ranges, and the QC pages say what `<N>` means.
* **DOCS**: the `soxs_stare`, `soxs_stare_std`, `soxs_nod`, `soxs_nod_std` and `soxs_offset` QC tables now list the `N ORDERS SLIT EDGE` QC; only a flux-standard stare reduction that builds a response curve fails on a spill.
* **DOCS**: the recipe and user-manual recipe pages now give each figure and table its own label (QC figures use `<recipe>_qc_fig`), and the `soxs_nod_std` and `soxs_stare_std` QC-metric links now point to their own tables.
* **FIXED**: NIR stare sky subtraction now restores only the skyline pixels that the pre-fit clip flagged outside the detected object range, so OH lines are no longer under-subtracted and hot pixels stay clipped (new `restore_skyline_cores_outside_object` setting, on for NIR and off for VIS and XSH); the sky spline is held at its boundary value beyond the fitted range instead of extrapolating.
* **FIXED**: SOXS NIR sky-line tuning now detects the sky lines of each order as peaks of the raw sky flux with a prominence of 5 times the noise, instead of dividing the sky by a continuum fit and keeping peaks above the mean plus one standard deviation, which on some orders (NIR order 15) kept a few continuum-division artefacts and missed every real line, so the global fit had no lines to match there; the VIS and first-pass per-order detection is unchanged.
* **FIXED**: the slit-illumination continuum-edge offset now also runs on any slit for an order whose skylines are all blended or too close to the order end, so wide-slit frames get a slit offset and their unlit slit ends leave the sky model; an order with no lines in the skyline table stays SLIT1.0 only.
* **FIXED**: the stare object-wing correction no longer over-corrects bright stars or skips small leaks: the zero point is now the mean profile more than 3 arcsec from the object, measured on faint-sky pixels, instead of the faintest 1 arcsec, and `object_wing_gate_fraction` is replaced by `object_wing_min_leak_sigma` (default 0.03), which corrects any leak above 0.03 times the noise of a faint-sky pixel; bright-object sky models and fluxes change.
* **FIXED**: the older QC plot functions in `subtract_sky`, `horne_extraction`, `detect_continuum`, `detect_order_edges`, `create_dispersion_map` and `toolkit` now close their figures when plotting raises, instead of leaving them registered in pyplot until a later `plt.close("all")`; plot output is unchanged.
* **FIXED**: the spatial solution now drops a whole multi-pinhole arc-line set that sits off the model by the same signed amount in every pinhole, which the per-pinhole and set clips kept and which the exact least-squares fit no longer clips by luck; the test runs once, on the first fit, per order and axis, at 5 MAD-sigma of the set offsets in the order (new `poly-clipping-set-offset-sigma` setting, orders with fewer than 5 sets skipped), marks the lines `set_offset_clipped` in `FITTED_LINES`, and logs the dropped sets per order.
* **FIXED**: SOXS VIS object-trace and order-centre sampling now measures the trace shift and search window of each order on its own, so a u trace sitting several pixels from the g trace is no longer lost beyond the shared window; the fit now logs a warning and records a `SAMPLES GAP MAX O<n>` QC when an order has no accepted sample over more than `max-unsampled-trace-fraction` (default 0.2) of its length.
* **FIXED**: `prepare` now ignores SOXS pinhole and multi-pinhole frames (`ESO DPR TECH` `ECHELLE,PINHOLE` or `ECHELLE,MULTI-PINHOLE`) whose slit wheel reads `BLANK` (`ESO INS NISE NAME` on the NIR, `ESO INS VISE NAME` on the VIS), logging a warning for each, so no dispersion-solution or spatial-solution SOF is built from a frame with no pinhole spots; run `prepare --refresh` to drop SOFs already built.
* **FIXED**: `reduce all` no longer reduces a SOF again once its session status is `pass`, so a stare SOF reduced frame by frame (`stack_before_extraction: False` or `--no-stack`), which never writes the predicted `_EXTRACTED_MERGED.fits`, is no longer overwritten on every run; failed or unfinished SOFs, including one with any product row not `pass`, are still retried and `-x` still reduces everything again; a SOF that passed but lost its product files is skipped until `-x`.
* **FIXED**: the master-flat order-location table (`*_OLOC_*`) now carries the order-edge fit residual QCs `X RES MIN`, `X RES MAX` and `X RES SD`, which were written to the master-flat image only; values are unchanged.
* **FIXED**: flux calibration and the response curve of a stare, nod or offset now stop with an error naming each frame and its `EXPTIME` when the contributing frames (all stacked stare frames, nod A and B frames, offset ON frames) do not share one exposure time, because they divided the counts of the combined spectrum by the first frame's `EXPTIME` without checking; equal exposures give unchanged output.
* **FIXED**: the atmospheric extinction correction now holds the last table value (about 0.01 mag/airmass) above 900 nm instead of returning NaN, so X-Shooter VIS response and flux-calibrated spectra are no longer blanked above 900 nm; SOXS VIS, which ends near 853 nm, is unchanged.
* **FIXED**: the response curve and flux calibration now divide the flat-fielded counts by the detector binning along the dispersion axis (`ESO DET BINY` on VIS), so a binned VIS science spectrum is no longer calibrated 2x too bright against an unbinned standard; the RESP product carries `ESO PRO RESP BASIS = PER_UNBINNED_PIXEL` and flux calibration refuses a RESP product without it (rebuild the response), and flat-fielded merged spectra no longer carry `FLUX_DENSITY_COUNTS`, which counted the dispersion twice.
* **FIXED**: the VIS spatial solution no longer misnumbers an order's multi-pinhole spots by one when an end pinhole is missing: the first-iteration shift is now no shift or one pinhole spacing, whichever centres the pattern between the slit edges; VIS accepts 8 pinholes and an 8-pinhole solution writes its 2D map image.
* **FIXED**: the UVB and VIS extinction correction of a response curve now uses the same mean airmass as flux calibration, over every raw frame of the standard (all stacked stare frames, nod A and B frames, offset ON frames only), not the start and end midpoint of the first frame; a UVB or VIS standard with no readable airmass now stops with a clear error, and NIR response is unchanged.
* **FIXED**: the UVB and VIS extinction correction of a flux-calibrated stare, nod or offset spectrum now uses the exposure-time-weighted mean airmass of every frame in the product (each frame the midpoint of its `ESO TEL AIRM START` and `END`; nod counts A and B frames, offset only ON frames), not the end airmass of the first frame; the value is written to the new `ESO PRO AIRM MEAN` header card, and NIR flux is unchanged.
* **FIXED**: the not-flattened extraction that stare, nod and offset standards run for the response curve no longer tunes its own skyline shifts, which were unstable on NIR; it applies the per-order shifts the flattened extraction of the same frame or nod pair measured, and records no sky QCs, so the reported `SKY SHIFT` QCs now come from the flattened extraction; flattened science output is unchanged.
* **FIXED**: shifting a frame along the slit now keeps the object flux and lands it on its target where the 2D map's pixel area changes along the slit, so the stacked nod shift-and-add no longer adds up to 10% of flux at the NIR K-band red end (2000-2030 nm, response -6.5%).
* **FIXED**: when nod or offset combines several extracted spectra (each cycle extracted on its own, or a stacked nod that falls back to separate A-B and B-A extractions), the reported `VARIANCE` is now the variance of the per-wavelength median flux, not the median of the input variances: sum(var)/N² for N ≤ 2 spectra and (π/2)·mean(var)/N above, where N counts only the spectra with a value at that wavelength; `SNR` and the SNR QCs rise by up to √N, and flux is unchanged.
* **FIXED**: the UVB and VIS extinction correction now interpolates the La Silla extinction table linearly instead of stepping to the next table value, so the response curve and every flux-calibrated UVB/VIS spectrum no longer jump by up to about 5% at each table wavelength (every 10 nm below 400 nm, every 20 nm above); outside the table the old behavior is kept, and NIR is unchanged.
* **FIXED**: slit alignment no longer raises `TypeError` when no object trace is found in a frame; every order now falls back to the median shift.
* **FIXED**: each session now groups every raw frame when it is created, switched to or prepared, so a session created after the first `prep` gets its SOFs, a late frame reaches every session, and a set with unchanged frames keeps its SOF name and status; `raw_frames.processed` no longer decides what a session groups, and a rejoin resets the status of the active session only.
* **FIXED**: SOXS VIS skyline tuning no longer shifts an order to noise when its sky lines are faint: an r or i shift is applied only if the combined photon-noise SNR of its catalogue lines is at least 5.4, r measured alone also needs its second-brightest line at SNR 2.5 or more, and the same check guards the r prediction and the u/g model; the 1.5 px scatter guard is removed because it could never fire; new `SKY LINE SNR O<N>` QC; VIS output changes for one of 25 checked standards, NIR and X-Shooter are unchanged.
* **FIXED**: `soxspipe reduce all -m` workers no longer write the shared log file themselves; they send their records to the parent process, which writes and rotates the log through its own handlers, so simultaneous rollovers can no longer lose records or raise logging errors; worker warnings and errors still reach the terminal and the file handler levels are unchanged.
* **FIXED**: the not-flattened repeat that stare, nod and offset standards run for the response curve no longer writes a second object-trace residual PDF and `OBJECT_TRACE_RES` product row under the flattened pass's names; its trace files take a `_NOTFLAT` suffix and it adds no row, and no science product changes.
* **FIXED**: the X-Shooter UVB and VIS `ThAr.fits` line atlas now names its source column `source` (it was `Source`), so `bootstrap_dispersion_solution: true` no longer raises `KeyError` when the static line list is built; only the column name changed.
* **FIXED**: the NIR response curve no longer oscillates at the telluric band wings. NIR telluric masks are wider and now include the 890-980 nm water band, bins in the raised wing next to each mask are dropped (new `telluric_wing_max_nm`, `telluric_wing_ref_nm` and `telluric_wing_threshold` settings), and NIR uses a penalised spline that crosses masked gaps with little bending (new `smoothing_penalty` setting, NIR 1 with 30 nm knots; NIR `max_gap_nm_max` 270). `RESP BIN CLIP FRAC` no longer counts wing bins and the response plot marks them. NIR response output changes; VIS and UVB are unchanged.
* **FIXED**: SOXS VIS skyline wavelength tuning no longer shifts the r order to a noise peak. i is measured first, r is predicted from the i shift and the change in `ESO ADA ABSROT` (coefficients in the new `r-from-i-transfer` block of the VIS detector parameters; leave-one-night-out rms 0.36 px), r lines are searched only within 0.05 nm of that prediction, and a measured r is combined with the prediction. Unresolved sky-line doublets in the atlas are merged into flux-weighted lines. No VIS order is shifted from fewer than 2 lines. The new `R SHIFT SOURCE` QC says how r was set. VIS wavelength-calibrated output changes; NIR and X-Shooter are unchanged.
* **FIXED**: a recipe forced to fail with a message no longer loses that message when a QC row also fails, so the reason reaches the database `error_message`.
* **FIXED**: nod and nod_std cycles keep the spectrum and order joins of whichever nod position found an object trace, so the SNR and efficiency QCs are no longer skipped when only one position found one.
* **FIXED**: nod, nod_std and offset recipes now fail with a clear "no object trace was found" error when no cycle extracted a spectrum, instead of a pandas `ValueError`; per-cycle stacking now skips cycles with no trace and keeps the order joins of the last cycle that had one.
* **FIXED**: nod and nod-std recipes no longer crash when one of the A or B extractions finds no object trace; the SNR and efficiency QCs are skipped with a warning and the product is still written.
* **FIXED**: nod and offset slit alignment no longer crashes reduction workers with a segmentation fault; pixels where the 2D map gives an infinite source position (zero determinant) were sent to `scipy.ndimage.map_coordinates`, which read memory before the image. These pixels are still flagged bad, and products are unchanged.
* **FIXED**: `soxspipe reduce all -m` no longer hangs for up to 10 hours when a worker process dies; each SOF runs as its own task, a crashed SOF is recorded as failed, the other SOFs that were running are re-run once on their own, and the results are written to the database. A batch that reaches the timeout now stops its workers and records the unfinished SOFs as failed.
* **FIXED**: SOXS VIS orders now use one numbering everywhere (r=1, u=2, g=3, i=4) in `_EXTRACTED_ORDERS` products, QC cards, plots and messages; extraction products numbered them 1=i, 2=r, 3=g, 4=u before.
* **FIXED**: per-order QCs now write their own header cards (`SNR MEDIAN O<N>`, `EFF MEDIAN O<N>`, `X RES MEDIAN O<N>` and the rest of the dispersion family) on every arm; before, every order wrote the same card, so the unsuffixed card held the last order's value, not the all-order value.
* **FIXED**: the SOXS VIS single- and multi-pinhole line lists now mark the order-1 Th lines at 657.77, 658.46 and 659.35 nm as deleted; each is blended with a stronger Th neighbour and sat 0.8 to 2.7 px off the dispersion and spatial solutions in every pinhole. VIS dispersion and spatial solutions, and the products built on them, change slightly.
* **FIXED**: `compute_extractions` and `compute_boxcar_extractions` no longer sort the caller's slices dataframe in place or add extraction columns to it; they work on a copy, with identical output.
* **FIXED**: Horne object-profile fitting now refits each slit row on the points it keeps (when they are more than the polynomial degree) when clipping stops at the iteration cap while still rejecting points, so the profile no longer includes the outliers the last pass removed; rows that converge are unchanged, and on synthetic frames with cosmic rays the profile moves by up to 0.07% of its peak.
* **FIXED**: the parameter-tuning pools of `soxs_disp_solution`, `soxs_order_centres` and `soxs_spatial_solution` now run serially when multiprocessing is turned off (`turnOffMP`), as in a bulk-reduction worker, instead of trying to start a child pool from a daemonic worker.
* **FIXED**: `prepare()` now sets the active session ID together with the session path when it reads `.sessionid`, so status reads and writes use the session named in the file.
* **FIXED**: the dispersion and spatial solution now stops with a clear "no usable arc lines survived pre-fit clipping" error, with the detected and clipped counts, when the pre-fit QC clip drops every line, instead of crashing in the QC histogram or reporting a failed fit; both xy residual histograms show a "no lines" note when empty.
* **FIXED**: the published order-centre (`ORDER_TAB`) and object-trace (`OBJECT_TAB`) tables now hold `{axisA}min` and `{axisA}max` as the smallest and largest fitted cross-dispersion pixel on the detector; for UVB, VIS and X-Shooter they held the mirrored values (axis length minus the fit), so these columns change, while the SOXS NIR values, the order list and the `{axisB}` columns do not.
* **FIXED**: the SOXS NIR `line-atlas` now points at a packaged `ArHgNeXe.fits` (a copy of the X-Shooter atlas, the only NIR atlas with the `wave`, `ion`, `source` and `amplitude` columns the static line list reads), and the duplicate VIS `line-atlas` key is removed (`thar_murphy.fits`, the value already in effect); tests check that the detector-parameters yaml files repeat no key, name only packaged static calibrations, and name line atlases with the columns the code reads.
* **FIXED**: continuum tracing outside SOXS VIS now retries with every row sampled when the strided probes find no shift (NaN), instead of stopping with "flux too low" first; the error is raised only if the every-row pass also fails.
* **FIXED**: NIR recipes whose SOF names a master dark now use the read noise measured on that master (`QC RAW RON`) instead of the fixed 7.3 e⁻ from the detector settings, for the prepared-frame errors and the nod/offset difference errors; the stare sky fit also adds the master-dark term, RON·√(1+1/N). A master dark from one raw frame, or an older one without `ESO PRO DATANCOM`, falls back to the settings value with a warning, and a value more than 15% from it is used but logged. NIR errors, sky weights and extraction weights change.
* **FIXED**: `detrend` no longer warns that a SOXS dark has a different exposure time from the frame, because SOXS darks are never scaled. X-Shooter keeps one warning, now only when the times differ by more than the 1 ms header tolerance and the dark is scaled.
* **FIXED**: UVB/VIS recipes whose SOF names a master bias now use the read noise measured on that master (`QC RAW RON`) instead of the nominal header value, for the prepared-frame errors, the bias-pedestal correction and the nod/offset difference errors; the stare sky fit also adds the master-bias term, RON·√(1+1/N). Older masters without `ESO PRO DATANCOM` fall back to the header value with a warning, and a value more than 15% from nominal is used but logged. VIS errors, sky weights and extraction weights change; NIR is unchanged.
* **FIXED**: the `RAW RON` QC of `soxs_mbias` and `soxs_mdark` is now measured from the difference of the first two raw frames divided by √2, so fixed-pattern noise no longer inflates it; a master built from one raw frame writes no `RAW RON`, and master biases and darks now record the number of combined frames in `ESO PRO DATANCOM`.
* **FIXED**: skyline wavelength tuning now measures each matched sky line at the midpoint of its half-maximum crossings, not at its brightest sample, so the flat-topped, dipped sky lines of wide-slit frames are no longer measured on a shoulder. On a VIS 5″ standard the r and i shifts go from +0.10 and -0.10 nm to -0.02 and -0.05 nm; wavelength-calibrated output changes.
* **FIXED**: `soxspipe reduce` no longer crashes with `KeyError: 'workspace-root-dir'`; the packaged advanced settings again default the workspace root to the current directory, which an earlier change had removed.
* **FIXED**: `soxs_nod`, `soxs_nod_std` and `soxs_offset` now read the UVB/VIS master bias their SOF names and remove the bias-pedestal photon noise from the A and B errors before differencing; VIS nod and offset ERRS, SNR and extraction weights change, and a SOF with no master bias logs a warning.
* **FIXED**: `detrend` now raises an error when a UVB or VIS frame gets both a master bias and a master dark, because UVB/VIS master darks still carry the bias pedestal and the pedestal was subtracted twice. This includes `soxs_mflat` given a master bias with lamp-off or raw dark frames. NIR is unchanged.
* **FIXED**: stare sky-subtraction rolling-window clipping now sorts each order by wavelength itself, so for distinct wavelengths the sky model and clip flags no longer depend on the row order of the input. Output is unchanged for wavelength-sorted input, as production supplies today.
* **FIXED**: the scattered-light background mask now finds each order's neighbours by their position on the detector, not by order number. SOXS orders now grow into half of each inter-order gap (they grew by 2 px only), and X-Shooter no longer masks the whole frame beyond its first and last orders. Background-subtracted output changes in `soxs_mflat`, `soxs_stare` and `soxs_stare_std`.
* **FIXED**: the `INNER ORDER PIX MEAN`/`SUM` QCs and the 38 dispersion-solution residual, FWHM and R QCs now store numbers rounded to 3 and 5 decimals, not formatted strings, in the QC table, FITS headers and database; all three QC header writers now share `phase3.add_qc_to_header`, which leaves a NaN or infinite QC out of the header instead of crashing the write.
* **FIXED**: Horne profile fitting now stops a slit row's clipping loop once a pass clips nothing, instead of always running to the cap, and `horne-extraction-profile-clipping-iteration-count` now gives that many passes, not one fewer. Rows that still clip at the cap get one more fitting pass, so extracted spectra can change by a very small amount.
* **FIXED**: SOXS darks are now always subtracted unscaled, and X-Shooter darks are scaled whenever their exposure time differs from the frame's, where both used to compare whole seconds only (0.4 s and 0.9 s matched). SOXS NIR output changes where the matched dark's whole-second exposure time differs.
* **FIXED**: the `STRUCTX` and `STRUCTY` master-bias QCs are now fitted against a 0 to N-1 pixel axis; the old axis skipped N-1 and ended at N, so the slopes change, most on small frames.
* **FIXED**: multiprocessing reductions no longer hang on macOS when a forked worker crashes in Apple Accelerate; the bulk recipe pool now uses the spawn start method.
* **FIXED**: the stare sky model no longer carries the wing light of bright objects: each order is refitted without a model of the wings (settings `object_wing_correction`, `object_wing_gate_fraction`). Sky-subtracted output and bright-object fluxes change.
* **FIXED**: the dispersion and spatial solution x and y polynomials are now solved by exact column-scaled linear least squares, not by scipy `curve_fit`, which stopped short of the minimum; `XY RES MEDIAN` drops about 50% on VIS and 2-7% on NIR DSOL, and no longer swings on tiny input changes; dispersion maps move by a median of 0.1-0.4 px, and more at order ends beyond the last arc line. Downstream output changes.
* **FIXED**: stare sky subtraction now leaves out the pixels where the master flat is not finite, not positive, or below 2% of the 95th percentile of its order, weights the sky fit by the flat-fielded noise, and tests for noisy regions in noise units, so the out-of-band order ends no longer distort the sky model or remove the knots of low-flat regions. Sky-subtracted output changes.
* **FIXED**: SOXS VIS recipes now read the read noise of each readout mode from `ESO DET OUT1 RON` (3.3, 3.5 or 5.4 e-), not the 3.8 e- default, and only raw frames are checked for a read-noise mix, so a calibration product from another readout mode no longer stops a recipe. NIR keeps the 7.3 e- default. VIS ERRS and SNR change.
* **FIXED**: the response function now matches the points kept when its clipping loop stops at `max_iteration` while still rejecting points, and a warning is logged; before, it was fitted before the last rejection and could be off by several percent. Flux-calibrated output changes.
* **FIXED**: the response function fit now drops non-finite raw response samples (from zero extracted flux) before smoothing and fitting, and logs how many; before, one such sample in a NIR standard could give all-NaN coefficients and NaN flux-calibrated output with no error. A response with no finite samples now fails the recipe.
* **FIXED**: sigma-clipped polynomial fits (order centres, object traces, order edges, dispersion solution) that stop at the clipping-iteration cap now refit to the rows they keep, so the coefficients and RES QCs match the final set. Reduction output changes.
* **FIXED**: the rectified slit grid has the set number of rows, centred on the object trace, where it was one row short and half a pixel low; an odd `horne-extraction-slit-length` (default 15) now extracts the full length. Extracted spectra change.
* **FIXED**: merged 1D spectra no longer start or end with a made-up bin of zero flux, zero variance and NaN SNR outside the extracted wavelength range.
* **FIXED**: the MASTER RON QC no longer counts clipped and masked pixels, so its value drops by a few percent.
* **FIXED**: order-centre and object-trace positions on the cross-dispersion axis no longer sit 0.5 px too high. Reduction output changes.
* **FIXED**: the 2D dispersion map is now block-reduced by the frame binning divided by the map's own binning, in the map dataframe and in the stare slit-illumination measurement, so a binned map used with a frame of the same binning no longer crashes with `All arrays must be of the same length`; an unbinned map is unchanged.
* **FIXED**: rectification scales dispersion-solution pixel positions to the frame binning when the two differ, for example a 2x2 frame with a 1x1 solution; output for matching binning is unchanged.
* **FIXED**: rectification leaves flagged pixels out of each cell's flux and variance and rescales the cell to its good-pixel area, so unmasked cells no longer carry part of a hot pixel's value. Extracted spectra change.
* **FIXED**: sky-fit weights in noisy low-flux regions are bounded by the pixel noise, so the sky model is no longer pulled toward zero there. Sky-subtracted output changes.
* **FIXED**: sky subtraction no longer crashes on an order with fewer unclipped pixels than the residual window, no longer turns off pandas SettingWithCopy warnings for the whole process, and logs the measured residual floor instead of a constant 5; a knot rule that never fired and the unused `_rectify_order` and `calculate_residuals` methods are removed, and the SKYMODEL and SKYSUB product descriptions say their ERRS is the object frame's uncertainty.
* **FIXED**: extraction (stare, nod, offset) now records the running recipe in the `soxspipe_recipe` column of its products-table rows, instead of always `soxs-stare`.
* **FIXED**: `soxs_offset` gives each cycle and the stacked pair their own object-trace table, residual PDF, extraction products and `_ONOFF` frame (suffixes `_1`, `_2`, `_STACK`), because real offset frames have no `CUMOFF Y` and every cycle used to overwrite one file, so none overwrites another.
* **FIXED**: every recipe now runs from a list of frame paths or a directory as well as a `.sof` file, instead of failing with `AttributeError`; the night date is the earliest `MJD-OBS` minus 15 hours, the QC `sof_name` is `<recipe>_<ARM>_<night>.sof`, and input with no frames or no `MJD-OBS` raises a clear `ValueError`.
* **FIXED**: the sky image-comparison QC plot rotates and flips its three panels, and labels their axes, with the arm's `rotate-qc-plot` and `flip-qc-plot` detector parameters, as the other QC plots do.
* **FIXED**: reading a preserved database (QC history and session statuses restored on a refresh) now goes through a scratch copy, so no file in `backups/` is created or changed; `open_backup_read_only` is now a context manager.
* **FIXED**: `data_organiser.session_switch` now updates `sessionId` as well as `sessionPath`, so a later `prepare()` on the same instance reads and writes the status column of the session switched to.
* **FIXED**: `detrend` no longer counts the electrons of the bias pedestal (about 650 e- in the VIS arm) as signal in the photon-noise term of a frame's ERRS; before, ERRS was 3-6 times too large in sky-dominated pixels of VIS stare, spatial-solution, order-centre, dispersion-solution and master-flat reductions, so extracted-spectrum variance falls and SNR rises by roughly 8-20%.
* **FIXED**: sky subtraction sets QUAL on every pixel it zero-fills and no longer writes a 0 uncertainty, and the SKYSUB bad-pixel QC ignores these flags.
* **FIXED**: the sky fit now weights each pixel by 1/σ from a noise model of the previous fit (σ² = model + RON²) instead of a rolling noise estimate and, in VIS, the pixel's own flux; this removes a bias that put the VIS sky model too high at skyline peaks. The noisy-region reweight is removed and the sky model is no longer clipped at zero. Sky-subtracted output changes.
* **FIXED**: `soxs_stare` now gives the un-flattened sky-subtracted frame an uncertainty of the flat times the flat-corrected uncertainty, where it kept the flat-corrected one; the `_NOTFLAT` extraction of a flux standard and its response curve change, and other stare products do not.
* **FIXED**: continuum tracing outside the SOXS VIS arm (SOXS NIR and X-Shooter order centres, master flats and object traces) no longer crashes with `IndexError` when its first sampling pass finds too few points and the wider retry finds the trace; the retry's trace width was stored in place of the pixel table.
* **FIXED**: the sky b-spline fit now clips outliers on both sides after each fit, at `bspline_fitting_residual_clipping_sigma` times the noise model, and refits with the final knots until no new pixel is clipped (at most 5 refits); cosmic-ray residuals and cold pixels no longer pull the sky model, and clipped pixels are flagged `flagged_bspline_clipped`. Sky-subtracted output changes.
* **FIXED**: the dispersion solution no longer crashes with a `TypeError` when fewer arc lines are left than the polynomial has coefficients, at the start or after clipping, or when the degrees reach zero; it lowers the polynomial degrees and retries, and raises `ArithmeticError` only if no reduced-degree fit succeeds.
* **FIXED**: `clip_and_stack` now leaves a pixel out of the frames that flag it, where only a pixel flagged in every frame was left out, and takes the uncertainty from the frames that contributed at the pixel; `ignore_input_masks=True` now differs from `False`, and the caller's frame masks are no longer cleared. Master bias and master dark change at pixels clipped in some frames, and stacked nod and offset frames change at cosmic-ray pixels.
* **FIXED**: the global order-centre, object-trace and order-edge polynomial fits now use a column-scaled linear least-squares solve instead of `curve_fit`, so they no longer depend on floating-point noise; before, an unrelated code change could move the SOXS NIR order edges and so change the master flat and every later NIR product. Reduction output changes slightly.
* **FIXED**: the lower order-edge fit in `soxs_mflat` now skips rows with no lower-edge position, as the upper-edge fit already did, so an order whose edges could not be measured no longer fails the master flat.
* **FIXED**: the order-centre and object-trace residual plots, the dispersion-map residual plot and the sky-subtraction QC plots now embed their images at full resolution, so the markers line up with the frame when you zoom in. In the residual and dispersion-map plots the QC and settings tables are on separate rows, and on arms that are flipped but not rotated, such as SOXS NIR, the order-centre markers and fit lines are no longer one pixel off their row.
* **FIXED**: in the `soxs_mflat` order-edge QC plot (`_ORD_LOC.pdf`), the flat image is now embedded at full resolution, so the edge markers line up with the order bands when you zoom in. The QC and settings tables are on separate rows and no longer overlap. On arms that are flipped but not rotated, such as SOXS NIR, the edge markers and fit lines are no longer one pixel off their row.
* **FIXED**: `soxs_mflat` records exactly one `MFLAT` product row, for the final master flat; the per-lamp master flats are still written but no longer get `MFLAT`, `MFLAT_DLAMP`, `MFLAT_QLAMP` or `MFLAT_DOME` rows.
* **FIXED**: optimal (Horne) extraction no longer inflates the flux up to about 2.6x when the object core sits on masked slit-edge rows; masked pixels in slit rows with sparse local support now get no profile weight.
* **FIXED**: a SOF listing `X.fits.Z` no longer reads `X.fits` instead or fails, and prepared frames from `.Z` inputs no longer crash on a `.Z` output name.
* **FIXED**: optimal (Horne) extraction no longer inflates the flux by up to 1e6x when the object trace sits on an order edge; the object profile now gives no weight to pixels off the order.
* **FIXED**: the master flat now flags partly illuminated order-edge pixels, which flat-fielding amplified about 6x; set `order-edge-min-flat-fraction` (default 0.5, 0 turns it off) and re-make existing master flats to gain the flags; these pixels are reported as `N ORDER EDGE` and are not counted in the `COLDPIX` QC.
* **FIXED**: `soxs_stare` now shows the raw-stack surface plot only in debug mode (`-d`), where before it opened a window on every run and waited until the window was closed.
* **FIXED**: a poor b-spline sky fit (FITPACK `ier` of 10 or more, including 50) on the first iteration now raises a named `ValueError` instead of `UnboundLocalError`, and after a revert the returned knots match the reverted spline.
* **FIXED**: noisy-region knot pruning in `subtract_sky` removes only the knots that bound noisy pixels, where it always dropped the reddest knot as well.
* **FIXED**: `subtract_sky` anchors the order ends with sigma-clipped, clamped straight-line fits over each end window instead of the whole-order median, and always uses the fitted spline, so the flux-error ratio on a perfectly flat sky is now 0.
* **FIXED**: pixels released when object clipping is reset (more than 85% clipped, or the VIS retry) now rejoin the sky fit.
* **FIXED**: aggressive object masking in `subtract_sky` records the full slit range of each object, including objects that start at the slit edge.
* **FIXED**: the sky QC plot now applies `rotate-qc-plot` and `flip-qc-plot` like the other QC plots, so SOXS NIR image panels are no longer upside down relative to them, and the image axis labels name the right detector axes.
* **FIXED**: the clipped-pixel panel of the sky QC plot no longer hides parts of the order on rotated arms such as SOXS VIS; the order-outline layer is now rotated like the other layers.
* **FIXED**: sky QC plots place pixels correctly for y-dispersion arms such as SOXS NIR and no longer crash on non-square frames.
* **FIXED**: the Read the Docs build installs the package with `pip` instead of `python setup.py install`, as the repository no longer has a `setup.py`.
* **FIXED**: a raw frame added after `prep` grouped its set now rejoins that set on the next plain `prep`: the set keeps its SOF name, its status is reset in every session, and its stale product is deleted.
* **FIXED**: `quicklook_image` now shows the inter-order mask from a dispersion map instead of silently dropping it, and no longer modifies the caller's frame.
* **FIXED**: `quicklook_image` no longer crashes with `RecursionError` when it is given a `CCDData` with `ext=False` and a dispersion map overlay, as in `soxspipe stare -xd`.
* **FIXED**: `quicklook_image` called without `settings` now skips the dispersion map and skyline overlays with a warning instead of raising.
* **FIXED**: the real-data workflow's `NPY_DISABLE_CPU_FEATURES` now names numpy's `AVX512_*` dispatch groups, so AVX512 runners no longer run the AVX512_SKX/CLX kernels.
* **FIXED**: before each b-spline sky fit, `subtract_sky` drops knots that would leave a knot interval with no sample (duplicate knots, knots outside the sampled wavelength range, and knots with no sample since the previous knot), which used to make FITPACK reject the fit (`ier=30`) and revert (or raise on the first iteration); dropped and duplicate knots no longer count as new knots in the stop check.
* **FIXED**: each recipe now gets its own scratch directory under `<workspace>/tmp` from `tempfile.mkdtemp` instead of a random number, so two recipes running at the same time can no longer share one and delete each other's files.
* **FIXED**: `prep` and directory SOFs now read their directory listings in name order, so which frames a capped `prep` pass takes, and which map wins when an arm has two, no longer depend on the filesystem.
* **FIXED**: the order-centre QC plot from `detect_continuum` keeps each order's own colour in every panel and no longer drops the last order from the lower panels when an earlier order's fitted trace is off the detector.
* **FIXED**: a recipe whose QC rows still fail to write to the database after seven attempts now raises the original error, so the SOF is marked `fail`, where before the rows were dropped silently.
* **FIXED**: in a named session, an out-of-range QC value now marks the SOF `fail` in that session's status, where before the session showed `pass` and the failure was written to the `base` session instead.
* **FIXED**: VIS sky-subtraction object clipping now restarts its convergence check after a retry, so an equal first pass no longer ends the loop; its retries stop lowering the sigma limit at 1.5 with a warning, and a non-finite `percentile_clipping_sigma` raises a clear error; a bright VIS order skips sky subtraction on its own (data passed through, sky model 0 and flagged in QUAL) instead of turning sky subtraction off for the whole frame; and the arm test is an exact match. Sky-subtracted output changes where a retry or a bright order occurs.
* **FIXED**: a `prep` interrupted after marking a product SOF `complete = -1` no longer leaves that SOF to be marked complete by the next `prep` without its calibrations being checked.
* **FIXED**: the 2D dispersion map reader and the response function now close the FITS files they open, so a reduction no longer leaves them to the garbage collector with a `ResourceWarning`; products are unchanged.
* **FIXED**: VIS spatial solution first-iteration pinhole shift is a whole number of spacings, set by a real pinhole visible beyond the pattern end, plus the measured remainder, which restores night arcs that an earlier change made worse.
* **TEST**: the real-data gate also checks the NIR nod-standard response at 2020 nm, an extrapolated point inside the telluric masks, held to 5% of the centre recorded from six identical CI runs.
* **TEST**: the real-data nod-standard, stare and NIR offset baselines are re-recorded from six identical CI runs after earlier changes moved them; both nod-standard `SNR MEDIAN` values rise by about √2 (VIS 207.34 to 292.84, NIR 50.06 to 70.14), and the response, efficiency and flux-calibrated medians move by 0.6% or less.
* **TEST**: the real-data NIR response, stare and offset flux-calibration baselines are re-recorded from six identical CI runs after the NIR response fit change; the NIR response median rises 2.8% and both NIR flux-calibrated medians rise 0.6%.
* **TEST**: the real-data stare, NIR offset and calibration baselines are re-recorded from six identical CI runs after earlier changes moved them; VIS `XY RES MEDIAN` falls about 50% and the VIS stare sky model median falls from 61 to 9 e-. The stare and offset checks now report every value before they assert.
* **TEST**: the real-data NIR offset and stare baselines are re-recorded from CI after the astropy 7.2.2 upgrade.
* **TEST**: the real-data VIS and NIR stare baselines are re-recorded from six identical CI runs after the sky-model rework; the VIS sky model 90th percentile falls from 875 to 550.
* **TEST**: characterization tests raise subtract_sky.py coverage from 67.7% to 95.4%.
* **TEST**: the subtract_sky end-anchoring characterization test pins the spline derivative instead of a flux-error-ratio sum that differed between AVX2 and AVX512 CPUs.
* **TEST**: the real-data workflow now also reduces a VIS and an NIR stare SOF, and `tests/real_data/test_stare_baseline.py` checks the stare product set, merged and flux-calibrated spectra, sky model levels and QC values within bands.
* **TEST**: the real-data workflow now runs only on pull requests into `main` and on manual dispatch; it no longer runs on pull requests into `develop` or on a weekly schedule.
* **TEST**: `tools/check_changelog.py` rejects a bullet repeated within one release block, in pre-commit and CI.
* **TEST**: CI now fails when any file is not formatted with the pinned `ruff format`; the whole repository was reformatted once to start clean.
* **TEST**: the real-data gate now fails when any recipe in its reduction chain records a QC `fail` in the `quality_control` table, or when the table is empty; an expected failure must be listed with a reason in `tests/real_data/test_qc_verdict.py`.
* **TEST**: the real-data gate now holds all 23 calibration SOFs and both standard-star `nod` SOFs to baseline QC values within bands, checks each standard star's response curve on a fixed wavelength grid, and fails when it reduces a SOF with no baseline or stops reducing one.

## v0.18.0 - September 30, 2026

* **FEATURE**: added the shared QC, product, timestamp and plot helpers — `utcnow_string`, `append_qc`, `append_product` and `save_qc_plot` in `soxspipe/commonutils/toolkit.py`, plus thin `add_qc`/`add_product` delegators on `base_recipe` that add nothing but a fallback to `self.recipeName` and `self.dateObs`.
* **FEATURE**: added a `[tool.ruff]` house-rule configuration to `pyproject.toml` (line length 120, camelCase-friendly naming ignores, `max-statements = 50`) and applied the 705 safe ruff fixes ahead of it. Import sorting is deliberately withheld from the three package `__init__.py` files, whose import order works around a circular import.
* **ENHANCEMENT**: widened the `eff-median` QC acceptable ranges for `soxs-nod-std` in `soxs_default_settings.yaml` (upper limits 0.30 to 0.60 and 0.2 to 0.5).
* **ENHANCEMENT**: `image_transformer` now has separate `zoomFactorSlit` and `zoomFactorWavelength` sub-sampling factors in place of a single `zoomFactor`, so the slit and wavelength axes of the rectified image can be oversampled independently.
* **ENHANCEMENT**: the missing-calibrations report now says why each calibration is missing (`failed QC`, `failed run`, `not yet reduced`, `not observed` or `no match`), and `get_blocking_calibration_sets` names the raw sof and failure message responsible, printed as a second table by `soxspipe prep` and `soxspipe reduce all`; for `mbias`/`mflat` the reason and blocking sof are scoped to the science set's own binning and readout speed, matching the real `cal_mbias`/`cal_mflat`.
* **ENHANCEMENT**: Raise the whole-package branch-coverage threshold to 70% and add broad deterministic unit and integration coverage for pipeline utilities and recipes.
* **ENHANCEMENT**: refine skyline-based wavelength-shift calibration
* **ENHANCEMENT**: tune skyline detection, iterative matching, clipping, and VIS-order shift fallback behavior.
* **ENHANCEMENT**: update calibration data and default dispersion, spatial, and sky-subtraction thresholds.
* **ENHANCEMENT**: using numba JIT to speed up image rectification
* **REFACTOR**: Widen `structx` and `structy` acceptance limits for SOXS master-bias quality checks.
* **REFACTOR**: Raised the supported Python version floor from 3.11 to 3.12.
* **REFACTOR**: huge refactor of entire code-base. Unit-test coverage is now approaching 90%.
* **REFACTOR**: Limit multiprocessing pool size for stare, nod, and offset recipes to avoid memory issues.
* **REFACTOR**: Update predicted paths for standard response products (now looks for RESP function instead of merge spectra when deciding if the data has been reduced yet).
* **REFACTOR**: correct rectified-image diagnostic orientation and add local CodeGraph metadata exclusions.
* **REFACTOR**: optimising converting dispersion map to pixel arrays
* **REFACTOR**: vectorising calculation of rectification weights
* **DOCS**: adding to doc FAQs
* **FIXED**: a recipe marked as failed because QC values are outside the acceptable limits is now logged as a warning instead of an error.
* **FIXED**: `session_switch` now points the shared `sof_map` database view at the session being switched to.
* **FIXED**: a workspace database locked or busy in another process now makes `data_organiser._get_or_create_db_connection` refuse with `DatabasePreservationError` after the first failed attempt, instead of retrying 50 times (up to about four hours with the 300 s busy timeout)
* **FIXED**: `soxs_mflat` NIR verification now rejects mixed input image types.
* **FIXED**: `base_recipe.qc_ron` now records a MASTER RON QC row when it measures the master frame itself, instead of returning the value without recording it.
* **FIXED**: `soxspipe prep --refresh` and the automatic rebuild of a database that will not open no longer lose quality-control history: the old `soxspipe.db` is first saved to a new `backups/` directory in the workspace root (a verified single-file snapshot, or a byte-for-byte copy if it will not open), and its `quality_control` rows are restored into the rebuilt database before the QC acceptable-range checks run; if the database cannot be saved it is left in place, nothing is rebuilt, and `soxspipe prep` exits with status 1. The automatic rebuild of an unopenable database now restore each session's per-SOF pass/fail status from the backup when the SOF still holds the same frames; SOFs whose frames differ are queued again.
* **FIXED**: `image_transformer` wavelength bins are now evenly spaced in detector pixels along each order's trace instead of evenly spaced in nm, removing an 11–21% blue-to-red flux ramp within every order
* **FIXED**: `image_transformer` slit bins now use each order's arcsec-per-pixel scale measured from the dispersion map instead of a hardcoded value, so the Horne aperture set by `horne-extraction-slit-length` is now that many detector pixels.
* **FIXED**: `image_transformer._determine_rectified_image_boundaries` now fits per-order polynomials of slit position vs wavelength from trace points, so the rectified window follows the object trace along each order (the object trace seems to drift through slit-positions as wavelength increases).
* **FIXED**: `base_recipe._write(..., maskToZero=True)` wrote `1` into masked pixels instead of `0`, contradicting its argument name, docstring and log message, all of which already said `0`.
* **FIXED**: `soxspipe/commonutils/detect_continuum.py`'s `get()` reports a failed continuum fit by returning `None` as its product path, both when the sampled trace detects under 10% of the order and after five failed fitting attempts, and `soxs_order_centres._fit_order_centres` did not check for this, passing the `None` straight to `os.path.basename` so a user whose data could not be fitted saw a bare `TypeError: expected str, bytes or os.PathLike object, not NoneType` traceback instead of a recipe failure.
* **FIXED**: `soxs_order_centres.verify_input_frames` had two rejection messages that never fired as written. The NIR mixed-image-type message was assigned to `erorr`, a misspelling, so it was never raised.
* **FIXED**: `soxs_mflat.mask_low_sens_pixels` sampled the median order flux from the wrong axis when the dispersion axis is y. The `axisA == "y"` branch unmasked the vertical band `interOrderMask[l:u, b]` but then read the flux with `frame.data[b, l:u]`, the horizontal band the `x` branch reads, so the returned `medianOrderFluxDF` came from a different region from the one just unmasked, and the read raised `IndexError` whenever a sampled `b` fell outside the frame's row range, which a frame with more columns than rows can reach. The read is now `frame.data[l:u, b]`, matching the mask.
* **FIXED**: `fit_bspline_curve_to_sky` no longer recomputes the knot-quantile expression that just failed, which had both lost the original traceback and silently retried a transient failure. A failed tuning iteration in `soxs_disp_solution` now propagates rather than leaving the tuning grid quietly recording nothing.
* **FIXED**: the reduction is no longer order-dependent on the CPU it runs on. `create_dispersion_map` sorted its line table on `wavelength` alone, which is not a total key because wavelength repeats across orders and slit positions. Pandas defaults to an unstable quicksort and NumPy dispatches float sorts to SIMD kernels whose permutation of tied rows varies by CPU microarchitecture, so the same input produced different row orders on different runners, changing summation order in the polynomial fits. The sort now uses the full `(wavelength, order, slit_index)` key with `kind="stable"`, and all 20 `sort_values` call sites in the reduction path were made stable.
* **FIXED**: the sigma-clipping decision in `create_dispersion_map.fit_polynomials` no longer flips on last-bit floating-point noise. A residual a fraction of an ULP either side of the threshold changed which lines survived, which changed the next `curve_fit`, which moved the merged spectrum's red end by 12 bins. Residuals are now quantised to 9 decimals as they are computed, well below any physically meaningful difference and well above the noise floor.
* **FIXED**: QC and product rows are now built with `pd.DataFrame([row])` instead of `pd.Series(row).to_frame().T`, so appending a row no longer upcasts the whole `qc_value` column to `object` and numeric QC values keep their dtype through to the FITS headers.
* **FIXED**: the "['skyFlux'] not in index" reduction fails.
* **FIXED**: Detrend master-dark flat frames once, preserve slit-position data in dispersion-map images, and skip optional efficiency products when no estimate is available.
* **FIXED**: Guard merged spectrum QC sky plotting against non-positive sky counts
* **FIXED**: Handle empty and prepared-extension file inputs safely, omit NaN Phase 3 QC headers, and invoke FITS decompression without a shell.
* **FIXED**: Improve flux standard matching via 3 FITS header keywords
* **FIXED**: Restore editable installs by using the supported default setuptools-scm parser for `v`-prefixed tags.
* **FIXED**: Skip efficiency-product creation when the optional response efficiency estimate is unavailable.
* **FIXED**: fixing database to collect the correct response curves
* **FIXED**: pinning the normalisation factor using by ccdproc for flat correction
* **FIXED**: prevent dispersion-map transformations from running outside debug mode and handle invalid sky-plot statistics.
* **FIXED**: `soxs_mflat` order median fluxes now ignore masked pixels, and a fully masked order raises a `ValueError` naming the order (#527).
* **FIXED**: `toolkit.spectroscopic_image_quality_checks` now defaults a missing `WIN_BINX` or `WIN_BINY` header to 1 binning for non-NIR arms instead of failing with an unbound variable, and always uses 1 for NIR arms. #523).
* **TEST**: Add a verified, opt-in real-data NIR-offset acceptance workflow with immutable archive inventory checks and approved scalar baselines.
* **TEST**: Add an isolated synthetic test foundation, branch-coverage ratchet, and repository-owned required CI workflow.
* **TEST**: Add synthetic file-contract coverage for SOF inputs, FITS frame preparation, and Phase 3 products.
* **TEST**: Add synthetic master-flat, order-edge, and response workflow coverage, and raise the branch-coverage ratchet to 46%.
* **TEST**: Characterize dispersion conversion, order tables, stacking, subtraction, extraction, response, flux calibration, continuum fitting, and order-edge detection with deterministic synthetic data.
* **TEST**: Characterize recipe construction, validation, orchestration, product metadata, and failure behavior with isolated synthetic inputs.
* **TEST**: Limit the legacy integration workflow to pull requests targeting `main` and a weekly scheduled run.

## v0.17.4 - July 9, 2026

* **FIXED**: standard extraction fail when no sky have been subtracted.
* **FIXED**: Ignore flux standards missing from the static library when creating SOF files
* **REFACTOR**: Broaden master bias structure QC acceptable ranges.
* **REFACTOR**: Increase decimal precision for many QC metrics.

## v0.17.3 - July 9, 2026

* **FIXED**: issue with stare efficiencies being reported lower than expected (issue with unflattening sky-subtracted data).
* **FIXED**: database to collect the correct response curves for science objects.
* **FIXED**: matching against STD akas.
* **FIXED**: other bugs squashed

## v0.17.2 - July 1, 2026

* **FEATURE**: Added `image_transformer` module to help with image rectification.
* **ENHANCEMENT**: Add order-level rectified image handling for flux, variance, sky, masks, wavelength, and object profile data.
* **ENHANCEMENT**: Split extraction into dedicated mask generation, profile fitting, extraction computation, and debug plotting helpers.
* **ENHANCEMENT**: finding of standard name in FITS headers more robust
* **ENHANCEMENT**: Refreshed static skyline list resource.
* **ENHANCEMENT**: added a 'write_fits_table_to_disk' function to consolidate code writting FITS binary tables to file.
* **ENHANCEMENT**: added a phase3 module (yet to be completed)
* **ENHANCEMENT**: There are now separate recipes for spectroscopic standard star reductions (`soxs_nod_std` and `soxs_stare_std`). Closes #422.
* **ENHANCEMENT**: Improve sky residual modelling and debug plots
* **ENHANCEMENT**: added debugging plots to reveal individual order sky lines
* **ENHANCEMENT**: Logging parallel recipe runtimes
* **ENHANCEMENT**: Expand extracted-order QC plots to show optimal flux, boxcar flux, SNR, and sky flux panels.
* **ENHANCEMENT**: Sky is now plotted in the nodding and offset data extraction QC plots
* **ENHANCEMENT**: Reintroduced writing of the modelled scatter background as a QC FITS image product (alongside PDF) 
* **ENHANCEMENT:** adding quickstart data link to the docs (thanks Markus)
* **ENHANCEMENT:** moving to github actions (away from jenkins)
* **REFACTOR**: Move shared detector, skyline, map, binning setup etc into `base_util` to remove duplicate code.
* **REFACTOR**: clarifying stacked vs frame clipping in settings and docs
* **REFACTOR**: Normalised sky residuals by error.
* **REFACTOR**: Simplify residual floor and skyline flagging logic in determine_residual_floor.
* **REFACTOR**: adjusted laCosmic settings so as not to clip bright skylines
* **REFACTOR**: Disable post-stack clipping when combining normalised mflat frames
* **REFACTOR**: Reuse the shared skyline loader in quicklook and merged-spectrum QC plotting.
* **REFACTOR**: Replaced the `skyModelFrame` parameter in `horne_extraction` with `subtractedFrame` for extracting a sky spectrum in nodding mode -- the subtracted (B or A) frame is now used directly instead of a separate sky model frame
* **REFACTOR**: Tune default clipping iterations and sigma thresholds for master bias and dark recipes.
* **REFACTOR:** updated SNR calculation on extracted spectra. The variance using is now from the propagated errors instead of the SNR being derived from the extracted spectrum itself.
* **REFACTOR:** allowing for NODDING to continue if no trace found in single AB sequence.
* **REFACTOR:** forcing sky-subtraction to be switched off for relatively bright sources in VIS
* **REFACTOR:** information tables are now printed to the terminal in markdown format
* **REFACTOR:** moving to `pyproject.toml` and away from older `setup.py` installation
* **REFACTOR:** renaming `master` branch to `main`
* **REFACTOR:** updating NODDING setting to catch continuum traces closer to the edges (spatially) of the orders 
* **DOCS**: updating docs to include offset mode.
* **DOCS**: updating docs to reflect the decoupling of standard star and science objects in the stare and nodding recipes.
* **FIXED**: soxspipe version checking does not preemptively uncompress files. Thanks @kalabartainaf
* **FIXED:** A fix to the uncompression of last few .Z frames in a batch. Thanks @kalabartainaf
* **FIXED**: Update UTC timestamp handling to avoid deprecated `utcnow` usage.
* **FIXED**: fixing output directory cl-switch bug.
* **FIXED**: Respect post-stack clipping setting during frame combination 
* **FIXED**: Correct top and bottom frame masking in background subtraction
* **FIXED**: Add separate per-frame clipping settings for pre-stack sigma clipping and apply stacked-frame clipping after combination.
* **FIXED**: pass `order` argument to `initial_sigma_clipping` call so per-order clipping is correctly parameterised
* **FIXED**: Replace the zero readout-noise error with a clearer corrupted-frame diagnostic.
* **FIXED:** fixing reduction of VIS binned object data - response curve binning verification was too strict

## v0.17.1 - May 1, 2026

* **FIXED:** case sensitivity issue with the name of the `skylines.fits` file on ubuntu.

## v0.17.0 - May 1, 2026

* **FEATURE:** Offset mode has been integrated into the pipeline.
* **ENHANCEMENT:** Print a table of exported files when running the `raw` command.
* **ENHANCEMENT:** Add new parameters to fit and clip noise from the sky-model spectrum.
* **ENHANCEMENT:** Sky spectrum added to the stare extraction QC plots.
* **ENHANCEMENT:** Add SNR values to the bottom panel of the extracted spectra QC plots.
* **ENHANCEMENT:** Sky flux and variance added to the extracted spectra FITS tables (stare so far).
* **REFACTOR:** Don’t attempt sky-subtraction on *very* bright sources in VIS.
* **REFACTOR:** If continuum fitting fails on a single NOD cycle, still continue and attempt to fit other cycles.
* **REFACTOR:** Add FITS verification.
* **REFACTOR:** Improve sky-subtraction.


## v0.16.0 - April 20, 2026

* **FEATURE:** Added a multiprocessing option when reducing all frames.
* **FEATURE:** Added guardrails to recipes using a new `qc-acceptable-ranges` settings block for each recipe. Lower and upper acceptable ranges can now be set for each QC metric, and a forced failure is triggered if a QC falls outside its defined range.
* **FEATURE:** You can now export all the raw frames needed to reduce a science SOF file (see the `soxspipe raw sof` command and the FAQs in docs).
* **ENHANCEMENT:** Added `ESO TPL NEXP` to the data-organiser database to allow incomplete OB datasets to be filtered out.
* **ENHANCEMENT:** Added an information line at the end of a multiprocessing batch reduction run with details of passes and failures.
* **ENHANCEMENT:** Added checks for corrupt frames so the pipeline warns about them before attempting to reduce the data without the offending files.
* **ENHANCEMENT:** Added database queries to enforce QC guardrails.
* **ENHANCEMENT:** Added guardrail values to the QC database table.
* **ENHANCEMENT:** Added gain to the data organiser.
* **ENHANCEMENT:** Added a `GOODLINES FRAC` QC for the proportion of good, unclipped lines in a pinhole frame.
* **ENHANCEMENT:** Added global and order-specific median efficiency QCs (`EFF MEDIAN`).
* **ENHANCEMENT:** Added SNR QC metrics for all extracted spectra, including global and order-specific values (`SNR MEDIAN`).
* **ENHANCEMENT:** Added `PINHOLE COUNT MIN` to the spatial solution QCs.
* **ENHANCEMENT:** Made `X DIFF SD` and `Y DIFF SD` use the absolute values of the pixel shifts, since VIS pseudo-bands move in different directions.
* **ENHANCEMENT:** Added instrument temperature and AFC numbers to the data-organiser database.
* **ENHANCEMENT:** Added many more FITS keywords to the `raw_frames` table in `soxspipe.db` and the data organiser.
* **ENHANCEMENT:** Added median pinhole FWHM and resolution to FITS header QCs.
* **ENHANCEMENT:** Added more pinhole checks to the spatial solution.
* **ENHANCEMENT:** Added order numbers and error messages to the QC and products tables in the database.
* **ENHANCEMENT:** Added Python files to the allow-list of file extensions that are not moved to the misc directory when `prep` is run.
* **ENHANCEMENT:** Added separate settings for nodding standards versus objects.
* **ENHANCEMENT:** Allowed the response function code to work in multiprocessing mode.
* **ENHANCEMENT:** Creating useful views on the `soxspipe.db` (sorting products and raw frames by recipe).
* **ENHANCEMENT:** Refreshed the pipeline session after each reduction to update the status of each product in the database.
* **ENHANCEMENT:** Updated some QC names and added several more.
* **ENHANCEMENT:** Updated the `prep` command so that the `-r` flag no longer removes previous ERROR logs.
* **REFACTOR:** Renamed QC metrics as suggested in RIX 119.
* **REFACTOR:** Added try/except handling when creating QC and product directories to avoid race condition issues.
* **REFACTOR:** Changed the grid size from 2x2 to 3x3 when determining line shifts in NIR dispersion solutions.
* **REFACTOR:** Cleaned up standards data reduction.
* **REFACTOR:** Optimised the spatial solution for speed.
* **REFACTOR:** Preserved `detector_x` and `detector_y` as the original line-list values in the multipinhole dispersion solution. The X DIFF SD and Y DIFF SD QCs now show the true spread in pixel shifts.
* **REFACTOR:** Reduced the size of dispersion map image files.
* **REFACTOR:** Reduced the size of MBIAS and MDARK products by using `float32` instead of `float64`.
* **REFACTOR:** Reduced the typical `mflat` recipe memory footprint from approximately 7 GB to approximately 2 GB.
* **REFACTOR:** Removed cruft from the data-organiser module.
* **REFACTOR:** Removed previous guardrails that forced recipe failures when QC values strayed beyond set limits. This is now handled with the `qc-acceptable-ranges` setting.
* **REFACTOR:** Removed VIS darks from the data organiser so they are not automatically written to SOF files.
* **REFACTOR:** Sped up Horne extraction.
* **REFACTOR:** Sped up the SNR calculation for extracted spectra.
* **REFACTOR:** Updated extracted spectra in ASCII files to use wavelength in Angström instead of nm, as requested by the consortium. FITS table extractions remain in nm.
* **REFACTOR:** Updated the detect continuum algorithm to fail if fewer than 30% of lines are detected, increased from 10%.
* **DOCS:** Added `horne-extraction-profile-poly-order` and `use_lacosmic` to the `soxs-nod` and `soxs-stare` parameter documentation.
* **DOCS:** Added a note in the documentation about the `soxs_sof_map.yaml` file.
* **DOCS:** Added a QC plot for the response curve and efficiency.
* **DOCS:** Added a section to the documentation about reducing data in multiprocessing mode.
* **DOCS:** Added acceptable ranges to all recipe QCs.
* **DOCS:** Added details of how the efficiency is calculated.
* **DOCS:** Added a note about QC metric guardrails in the `qc-acceptable-ranges` section of the settings.
* **DOCS:** Added details of the `max_iteration` and `poly_order` response function parameters to the `soxs-nod` and `soxs-stare` documentation.
* **DOCS:** Added documentation for targeting and reducing individual science SOF files.
* **DOCS:** Added `GOODLINES FRAC`, `FWHM PIN SD` & `PINHOLE COUNT MIN` to the QC descriptions for dispersion solutions.
* **DOCS:** Added `EFF MEDIAN` & `SNR MEDIAN` to the QC descriptions for standard star reductions.
* **DOCS:** Updated some QC names and added several more.
* **DOCS:** Added stare and nodding QC plots.
* **DOCS:** Noted that the pipeline can now reduce entire datasets in parallel using multiprocessing.
* **DOCS:** Noted that the pipeline can now specifically target and reduce individual SOF files.
* **DOCS:** Replaced Xshooter example QC plots and images with SOXS versions.
* **DOCS:** Updated the quickstart guide to use SOXS data instead of Xshooter.
* **FIXED:** Fixed a bug in the SOXS stare recipe settings.
* **FIXED:** Fixed a substantial bug in `mflat` where the original input flats were being modified during normalisation instead of a copy. This bug was introduced during an attempt to reduce memory usage.
* **FIXED:** Fixed logging for the watch command.
* **FIXED:** Fixed spectroscopic QC measurements where the mask was incorrect.
* **FIXED:** Fixed the inter-order mask used to isolate orders in the `mflat` recipe.
* **FIXED:** fixing slit width matching for std response curve files and science frames.
* **FIXED:** science frames are now being reduced again with the reduce all command.

## v0.15.2 - January 26, 2026

* conda release issue fixed

## v0.15.0 - January 26, 2026

* **FEATURE:** Add a `calculate_rolling_snr` function to robustly compute the SNR ratio across the entire spectrum wavelength range. Algorithm is the [presented here](https://esahubble.org/static/archives/stecfnewsletters/pdf/hst_stecf_0042.pdf).
* **FEATURE:** Added a `--refresh` flag to the prep command. Using this flag will completely refresh the `soxspipe.db` database, delete all ERROR logs, and rebuild all SOF files from scratch.
* **FEATURE:** Show progress when uncompressing `.Z` files.
* **ENHANCEMENT:** A single QC file is written for each recipe. This is a plain text file containing all computed QC values for the recipe.
* **ENHANCEMENT:** Added true NIR gain and RON to detector settings file.
* **ENHANCEMENT:** Checks are in place to determine if darks, pinhole, order trace, and flat frames are 'good'. If not, an error is forced and the pipeline removes the faulty calibration files from downstream SOF files.
* **ENHANCEMENT:** Dark scaling warning is thrown once per recipe as opposed to once per raw frame to be detrended (resulting in multiple duplicate warnings).
* **ENHANCEMENT:** Integrating flux-calibration into the dataorganiser.
* **ENHANCEMENT:** Standard star response function now recorded in the products table of the DO database.
* **REFACTOR:** Cleaned up the text printed after `soxspipe prep`.
* **REFACTOR:** Complete refactoring of the data-organiser. Now much faster, and data-organiser dictionaries are located in one YAML file.
* **REFACTOR:** Corrected validation of response curve files by not checking binning with NIR data (previously this was causing needless fails).
* **REFACTOR:** If the ICS is in simulation mode, data is ignored (e.g. NISE is forced to stay at the 5" slit).
* **REFACTOR:** Massive refactoring of `create_dispersion_map` to make it more readable and manageable.
* **REFACTOR:** Move to adjusting the NIR predicted line-locations in detector quadrants rather than order by order.
* **REFACTOR:** Move to detect continuum on the unflattened frame in stare mode (to mirror what has been done in nodding).
* **REFACTOR:** Moving management of matplotlib backend to a single location in the `base_recipe` class (easier to manage).
* **REFACTOR:** Moving module level imports into classes and methods to reduce memory footprint.
* **REFACTOR:** Raw frames are now sorted into UTC dated folders instead of Chilean time (to match La Silla setup).
* **REFACTOR:** Removed extra stare reductions at the end of `soxspipe reduce all`.
* **FIXED:** Added `jinja2` to `setup.py`.
* **FIXED:** Fixed an issue with the macOS matplotlib backend tripping up Ubuntu reductions (again).

## v0.14.1 - October 20, 2025

* **FEATURE:** Dome flats are now recognised by the data-organiser and are combined into master flats.
* **FEATURE:** Efficiency estimates now also done in stare-mode (alongside nodding).
* **FEATURE:** Efficiency estimates now written out as a FITS binary table.
* **FEATURE:** SNR calculated on merged spectra.
* **ENHANCEMENT:** Spectrum plots now have 3 panels for linear flux, log flux and SNR vs wavelength.
* **ENHANCEMENT:** Order join locations now plotted in extraction QC plots.
* **ENHANCEMENT:** If there is no or little flux in the raw flat frames, an ERROR is raised, and the resulting master flat is removed from the reduction cascade.
* **ENHANCEMENT:** The data organiser will selectively find the nearest dome master flat. If none exists, it will look for a QTH master flat.
* **ENHANCEMENT:** After each reduction run, the pipeline will now report a table of frames that could not be reduced due to a lack of calibration frames. Closes #389 
* **ENHANCEMENT:** Pushing VIS extractions to the very edge of the detector to increase order overlap regions and overall wavelength coverage.
* **REFACTOR:** optimisations to stare and nodding receipes (now ~2x faster)
* **REFACTOR:** A new algorithm has been added to 'dither' the line-lists for each order (both arms) to attempt to successfully find lines if a significant shift is seen between the detector coordinates in the static line-list and those observed on the detector.
* **REFACTOR:** Adjusted all line-lists to reflect the formats now seen in La Silla.
* **REFACTOR:** Nodding parameters changed for robustness. Fixes #390
* **REFACTOR:** Data organiser needs to rebuild the cache of SOF it needs to process after each recipe's specific set is completed. Closes #388 
* **REFACTOR:** Data-organiser and recipes can now determine if CONAD or GAIN keyword values should be used as e-/ADU. Basically `gain = max(CONAD,GAIN)`. Fixes #385
* **REFACTOR:** u-band object tracing is now very robust. Fixes #360
* **REFACTOR:** clipping the NaN flux value before modelling the sky (was making ~1 in 300 images fail)
* **REFACTOR:** if a standard star observed in NODDING mode is not in the static calibration std-star library, the pipeline will issue a warning rather than failing.
* **REFACTOR:** la-cosmic parameters changed to differ for stare vs nod. This improves object tracing in nodding mode. Fixes #390
* **FIXED:** discontinuity issue when stitching stare orders together. Fixes #392
* **FIXED:** master flat not getting used during nodding reductions. 
* **FIXED:** numbering of orders in the unmerged VIS spectrum plots was wrong. Orders are now labelled correctly.
* **FIXED:** tighter clipping when stacking the flats helps reduce noise in the VIS u-band.
* **FIXED:** standard star names can be resolved from OBJECT *or* TARGET keywords
* **FIXED:** The data organiser is now differentiating between stare, nod, and offset modes again. Fixes #383 
* **FIXED:** If one of the cross-dispersion profiles used in the Horne extraction is completely masked, the recipe can skip this profile and continue.
* **DOCS:** Added a warning for the user:

    > A typical user will not need to use the watch command. It is included in the pipeline to allow for automatic/autonomous reductions as data is flowing into a directory. Most users will only need to use the reduce command.


## v0.13.6 - August 30, 2025

* **FIXED:** Final extraction was switched off accidentally. Fixed now.

## v0.13.5 - August 29, 2025

* **REFACTOR:** do not scale SOXS darks if exptimes are not equivalent (dark does not scale linearly). Instead, do not subtract dark and warn the user. fixes #376
* **REFACTOR:** huge speed gain on data organiser prep command
* **REFACTOR:** ignore SOXS Deut flats by default (too many lines seen in the orders)
* **REFACTOR:** improved order edge detection (especially VIS u-band). fixes #378
* **REFACTOR:** Increasing the default SOXS slice height to detect continuum in VIS
* **REFACTOR:** much improved dispersion SOXS VIS solution
* **REFACTOR:** object tracing improved
* **ENHANCEMENT:** added a few more keyword to the data organiser database
* **ENHANCEMENT:** If a previously failed recipe is rerun and succeeds, update SOF files to re-add the product. closes #380
* **ENHANCEMENT:** many updates to the data-organiser to start handling ACQ camera data
* **ENHANCEMENT:** object clipping during VIS sky-subtraction now adjusts some variables dynamically to get an improved result
* **ENHANCEMENT:** The pipeline can now detect and fail gracefully whenever fewer than 9 pinholes are found in any given order. This will stop the pipeline from propagating bad dispersion solutions if there is a problem with the data. fixes #379


## v0.13.4 - April 29, 2025

* **REFACTOR:** small performance gain in prep command
* **ENHANCEMENT:** pipeline no longer attempts to rerun failed recipes (unless forced)
* **ENHANCEMENT:** recipes are now run in chronological order

## v0.13.3 - April 28, 2025

* **FIXED:** soxspipe prep command with the `--vlt` option was having issues when the workspace being prepared was on a separate mount from the data

## v0.13.2 - April 24, 2025

* **FEATURE:** response curves and efficiency plots generated for flux standards in nodding mode
* **REFACTOR:** optimisation of spatial solution recipe
* **REFACTOR:** improved XSH UVB mflat when binning is used
* **REFACTOR:** optimisation of master flat code
* **REFACTOR:** optimisation of background light fitting code
* **REFACTOR:** some optimisations of continuum detection code
* **REFACTOR:** some optimisations of the horne extraction
* **REFACTOR:** optimisation of stare mode (>2 times faster)
* **REFACTOR:** if the object trace produces residuals with a mean > 10 pixels, then a fitting fail is forced.
* **REFACTOR:** Created a `utility_setup` tool to create the QC and product directories needed for recipes and utils (to stop duplicating code)
* **ENHANCEMENT:** Added a lookup table for standard star aliases sometimes used in the FITS header naming.
* **ENHANCEMENT:** Added fill_value="extrapolate" to `interp1d` as some standard stars contained extracted flux outside of the database-stored absolute flux.
* **FIXED:** issue with data-organiser tripping on duplicate files
* **FIXED:** Small bug fixes

## v0.13.1 - April 10, 2025

* **ENHANCEMENT:** can reduce all SOXS UVVIS binnings
* **ENHANCEMENT:** strategically added a few more lines to the SOXS UVVIS line lists.
* **ENHANCEMENT:** added a parameter in the settings file to turn plotting of the sky-model QC plot on or off (off by default as this is a time expensive plot).
* **ENHANCEMENT:** included a parameter in the settings file to turn on-frame sky-subtraction (stare-mode) on or off be default
* **ENHANCEMENT:** added a '--vlt' flag to the prep command. If used, the pipeline will opt to use the `/data/raw` and `/data/reduced` folders found in a typical VLT environment workstation.
* **REFACTOR:** changed parameters sent to daostarfinder to better detect pinhole lines
* **REFACTOR:** data-organiser can now read the exptime from the ACQ camera images (found in the `HIERARCH ESO DET3 EXPO TIME` keyword)	
* ... and much more

## v0.13.0 - April 2, 2025

* **ENHANCEMENT:** added settings and refactored code for SOXS nodding .. first SOXS on sky data can now be reduced.
* **REFACTOR:** rebuilt VIS line lists
* **REFACTOR:** changed some internal file names
* **REFACTOR:** retuned some SOXS VIS recipe parameters
* **FIXED:** gain is now getting read from the FITS headers for non-NIR frames
* **FIXED:** fixed the gain keyword in the SOXS keyword lookup table
* **FIXED:** don't shift slices for 2nd iteration of object trace detection for SOXS VIS (u&g shift in opposite direction from r&i)
* **FIXED:** a SQLite query containing "fail". It is now 'fail' in single quotes.
* **FIXED:** an issue with mixed slit width in SOXS stare mode. We had a PAE setting to allow order centre traces to be reduced in stare mode, but this setting was tripping up true stare-mode data.
* ... and much more

## v0.12.3 - February 25, 2025

* **FIXED:** fixing string literal bug resulting from new sqlite3 release

## v0.12.2 - February 21, 2025

* **ENHANCEMENT:** Pipeline name and version added to product headers.
* **ENHANCEMENT:** recipe ID added to product headers.
* **ENHANCEMENT:** added comments to all settings in the SOXS default settings file
* **ENHANCEMENT:** there are now 2 rounds of object trace detection. The first round helps to locate the slit-position and a typical standard-deviation of the object profile, and the second round uses this information to preform a better measurement and fit of the trace. This is improving the fitting for faint objects.
* **REFACTOR:** adjusted default 'slice' lengths used to detect a continuum in nodding frames.
* **REFACTOR:** many adjustments to improve robustness and extractions
* **FIXED:** recipe command was getting written to the bottom of the log file of the previous recipe instead of the top of the current recipe log

## v0.12.1 - February 10, 2025

* **ENHANCEMENT:** resolution plots added to the `soxs-spatial-solution` QC PDF (if a through-slit arc frame file is provided).

## v0.12.0 - January 31, 2025

* **ENHANCEMENT:** Major updates to the documentation following PAE.

## v0.11.10 - December 19, 2024

* **ENHANCEMENT:** Raw frames & their categories are reported in the FITS headers of the recipe products.
* **ENHANCEMENT:** Intermediate calibration products are reported in the recipe product FITS headers alongside their MD5 hash (DATAMD5)
* **ENHANCEMENT:** Recipe settings and values are reported in the FITS headers of the recipe products.
* **ENHANCEMENT:** The recipe command is now printed before AND after execution to the terminal and the recipe log file.
* **REFACTOR:** The length of SOF and product filenames have been compressed so they can be reported within the FITS header character limit.
* **REFACTOR:** reduced products are now stored in the ESO-compliant nested-folder scheme `/reduced/YYYY-MM-DD/`
* **REFACTOR:** QCs are also stored in a similar nested-folder scheme `/qc/YYYY-MM-DD/`
* **FIXED:** All FITS file products pass fitsverify checks

## v0.11.9 - November 25, 2024

* **REFACTOR:** updating the data-organiser to fix a performance issue.
* **FIXED:** Allow the object trace polynomial orders to dynamically change if a fit to the continuum is not found (ala the order-centre tracing)

## v0.11.8 - November 21, 2024

* **FEATURE:** SOXS UVVIS line-list (first draft) now ships with the code.
* **FEATURE:** pipeline can now 'watch' a folder and automatically reduce raw data added to it. This 'watch' feature can also be run as a system daemon.
* **ENHANCEMENT:** Python 3.11 is the mimimum python version now
* **ENHANCEMENT:** pinning the main packages used by soxspipe
* **ENHANCEMENT:** now recording 'ESO ADA ABSROT END' in the soxspipe.db database
* **ENHANCEMENT:** adding a check to see if the continuum fit is good in each order ... remove bad orders (SOXS VIS only so far)
* **ENHANCEMENT:** improving SOXS extractions (using order centre traces with flat lamps)
* **REFACTOR:** Data-organiser can now work with new SOXS DPR keywords.
* **REFACTOR:** changing order centre clipping to mean and std (not median and mad)
* **REFACTOR:** updated NIR line list after SOXS format change
* **FIXED:** a few bugs

## v0.11.6 - October 15, 2024

* **FIXED:** a regression in the detect continuum code

## v0.11.4 - October 9, 2024

* **ENHANCEMENT:** LaCosmic is run on images prior to source extraction to help remove cosmic ray hits.
* **ENHANCEMENT:** Dichroic region is now clipped from the Xshooter UVB order merge spectrum
* **REFACTOR:** Improved source continuum tracing making nodding reductions more robust.
* **FIXED:** a bug where binning was not taken into consideration when reading the detector format before performing source extraction.

## v0.11.2 - October 7, 2024

* **ENHANCEMENT:** New raw data is to be 'streamed' into the workspace's root folder. When 'soxspipe prep .' is run, the new data is found and filed automatically into the correct `/raw/YYYY-MM-DD/` folder. Adding new raw frames directly into the `raw/YYYY-MM-DD/` nested folder structure is also possible.
* **ENHANCEMENT:** "STD,TELLURIC" frames now recognised in stare mode.
* **REFACTOR:** Made big speed gains in the `order_to_image` method. This speeds up the `soxs_spatial_solution` dramatically.
* **REFACTOR:** exptimes recorded in the SQLite database are now rounded to 2 decimal places. There are occasions where exposure times in the FITS headers are given to 4 dp, and a set of (e.g. flat) frames have exposure times that differ by 0.0001 secs. The pipeline divided these frames into two sets when they should have been grouped together. This was causing failure on some mflat recipes. 
* **FIXED:** Fixed numpy 2.0 compatibility issues so soxspipe can now run with numpy v2.0 and greater
* **FIXED:** Instrument = "SHOOT" now recognised as Xshooter data
* **FIXED:** bug in the detect continuum code that would fail to fit a gaussian in the cross-dispersion slices if NaN values were present.
* **DOCS:** complete update of the SOXS documentation. See https://soxspipe.readthedocs.io
* **DOCS:** 4 installation methods are now reported in the documentation (anaconda is not required to install the pipeline).[main version](https://soxspipe.readthedocs.io/en/main/)user_manual/installation.html

## v0.11.1 - August 15, 2024

* **REFACTOR:** interpolated wavelength resolutions set to match that of the Xshooter pipeline in order-merged spectra (NIR were the same, but now UVB and VIS arms also match Xshooter).
* **FIXED:** bug in the Horne extraction causing artificial 'undulations' in the extracted spectra.
* **FIXED:** bad pixel treatment in Horne extraction (was severely affecting NIR extraction in particular)
* **FIXED:** filename case-sensitivity issue when working on a case-sensitive file system
* **FIXED:** issue where the prep command was looking for a settings file in "~/.config/soxspipe"

## v0.11.0 - July 21, 2024

* **FEATURE:** ascii exports
* **FEATURE:** nodding mode
* **FEATURE:** allowing order-trace frames to be reduced in stare mode for PAE
* **FEATURE:** pipeline is now reducing soxs UVVIS data robustly.
* **FEATURE:** adding code to help tune the pipeline. Add the setting `tune-pipeline: True` to the setttings file and run a recipe command.
* **ENHANCEMENT:** pipeline parameters (in default settings file) are now optimally tuned from UVVIS up to flats and NIR up to spatial solution.
* **ENHANCEMENT:** This release includes many robustness updates

## v0.10.2 - April 23, 2024

* **ENHANCEMENT:** the calibration lamp name is now added to the sof filenames, and hence the product file names
* **ENHANCEMENT:** file summary now shows which calibration lamps are used
* **ENHANCEMENT:** adding bad-pixel maps for SOXS detectors (currently blank)
* **ENHANCEMENT:** pipeline can select default settings for either soxs or xsh (previously there was only one default settings file)
* **FIXED**: SOXS VIS darks are now getting split by EXPTIME in data-organiser

## v0.10.1 - April 11, 2024

* **FEATURE:** the data-organiser has been 'plumbed' to work with SOXS data (will now work with Xshooter or SOXS data).
* **ENHANCEMENT:** clipping of entire MPH set based on their combined RMS scatter from their predicted locations. MPH sets with large scatter are consider poor and removed before polynomial fitting.
* **ENHANCEMENT:** option added to relevant recipes settings to allow toggling of fitting and subtracting of intra-order scattered background light (`subtract_background`)
* **REFACTOR**: added arm and lamp to QC plot titles.
* **REFACTOR** recipe settings can now be set independently for each arm.
* **REFACTOR:** fitting of the scatter background light is now much more robust.
* **REFACTOR:** The scattered light background images are now saved as QC PDFs instead of FITS frames.
* **FIXED**: fixed issue where logs were getting duplicated.
* **FIXED**: the scaling and stitching together of the UVB D2 and QTH lamp flats.

## v0.10.0 - February 20, 2024

* a `bootstrap_dispersion_solution` has been added to the advanced settings. It this is set to True, the pipeline will attempt to bootstrap the initial dispersion solution (using the static line list) with lines from a line-atlas. The line-atlas contains more lines and lines with more precise wavelength measurements.
* **FEATURE**: a new 'reducer' module and terminal command replace the old `_reduce_all/sh` script. This allows the data-organiser to dynamically self-correct if a recipe fails.
* **ENHANCEMENT:** robustness fixes and updates.
* `pinhole_fwhm_px_min` and `pinhole_fwhm_px_max` settings added to `soxs-spatial-solution`. Detected pinholes with a FWHM below/above these values get clipped.
* **FIXED**: The bad-pixel mask from the noise map of the mbias frame is now injected mbias product. The Xshooter UVB electron trap is now clearly visible in the master bias quality extension.
* `mph_line_set_min` setting added to `soxs-spatial-solution`. Full multi-pinholes sets (same arc line) with fewer than mph_line_set_min lines detected get clipped.

## v0.9.9 - January 24, 2024

* **FIXED**: bug fix logger

## v0.9.8 - January 19, 2024

* **FIXED**: bug fix in collecting settings files from the default location


## v0.9.7 - December 7, 2023

* **ENHANCEMENT:** the instrument name is now included in the SOF & product filename.
* **ENHANCEMENT:** setting bad pixels to zero in sky-subtracted product frames.
* **FIXED**: blocking filters now taken into account when building the master-flats and determining the order-edges.
* **FIXED**: master flats taken with blocking filters are no longer matched with multi-pinhole frames fro the spatial solution recipe.
* **FIXED**: master flats with identical slit-widths now matched against science frames within the data-organiser when building SOF files.
* **FIXED**: the order of the columns in the extracted & merged spectrum tables is now WAVE, FLUX (was FLUX, WAVE).
* **FIXED**: specutils dependency added to conda-forge requirements.

## v0.9.4 - December 5, 2023

* **REFACTOR:** orders are now clipped so that only the pixels deemed to be within the flux receiving regions of the order are extracted (according to the static calibration spectral format table).
* **REFACTOR:** `soxspipe prep` will now warn user if no FITS files are found in the workspace directory and quit before moving any files (safer).
* **REFACTOR:** `soxspipe session` commands will look for a sessions directory before creating any new files and folders (cleaner).
* **REFACTOR:** `read_spectral_format` function can now return limits to the usable region of each spectral order if a dispersion map is given.
* **FIXED**: fixes to make detect_continuum more robust.

## v0.9.2 - November 29, 2023

* **ENHANCEMENT:** intra-order background (scattered light) fits are now being written to FITS image files in the QC directories and reported at the end of a recipe run.
* **ENHANCEMENT:** added a `create_dispersion_solution_grid_lines_for_plot` function to allow adding dispersion solution grid to QC plots.  This is extremely useful for quickly diagnosing problems with the fits.
* **REFACTOR:** All product FITS files now pass fitverify without error or warnings. All issues were due to using '-' instead of underscores in FITS binary table column names.
* **REFACTOR:** bad-pixel values set to 0 in data extensions of products
* **REFACTOR:** nans have been replaced by zero in FITS image product
* **FIXED**: a mismatch between daofind results and the original input pixel table was causing dispersion solution to break (a recent bug introduced during code optimisations)
* **FIXED**: the internal soxspipe logger was being interfered with by astropy so that logs were sometimes getting redirected to the wrong place

## v0.9.0 - October 11, 2023

* **FEATURE:** added a `predict_product_path` function to determine the product path from a recipe's input sof file
* **FEATURE:** Merging of individual order extracted spectra from object frame into a single spectrum for each arm
* **FEATURE:** Object spectra are now extracted from the sky-subtracted frames using the Horne 86 method
* **FEATURE:** Real SOXS data is now included in the unit-test suite (starting to replace simulated data unit-tests). `soxs-disp-solu` recipe so far.
* **FEATURE:** SOXS NIR Xe line-lists added to static-calibration suite (single and multi pinhole).
* **FEATURE:** when running a recipe, `soxspipe` writes informative logs to stdoutAND to a log file adjacent to the recipe's product file(s). Error logs are also written if a recipe fails (see docs).
* **ENHANCEMENT:** recipe timing added to the end of the logs
* **ENHANCEMENT:** fitted lines from the dispersion solution are written out to file as a QC product
* **ENHANCEMENT:** flux (and other daostarfinder metrics) are now recorded in the detected line-list QC file. This will help measure degradation of arc-lamps over time.
* **ENHANCEMENT:** FWHM and pixel-scale added to fitted lines from the dispersion solution
* **ENHANCEMENT:** legends added to many of the QC plots
* **ENHANCEMENT:** OB ids now getting add to the data-organiser database tables.
* **ENHANCEMENT:** object trace FITS binary table added to stare-mode products (alongside complimentary QC plot)
* **ENHANCEMENT:** products and QC outputs are differentiated in the table reported upon recipe completion (see label column).
* **ENHANCEMENT:** verifying the master flat used to calibrate object/std spectra has the same slit-witdh as used to take the science frames
* **REFACTOR:** `init` command has been subsumed into the prep command. The `prep` command will generate a settings file to live within the prepared workspace.
* **REFACTOR:** `misc/` directory created by data-organiser even if empty
* **REFACTOR:** close matplotlib plot after writing plots to file
* **REFACTOR:** command-line startup speeds improved
* **REFACTOR:** continuum fitting code made more robust against edge cases (orders of the fit are automatically reduced if fit does not converge)
* **REFACTOR:** soxspipe now has a 'full' and a 'lite' test-suite. Using the lite suite will speed up deploying of new releases.
* **DOCS:** updated docs with a more robust SOXSPIPE upgrade path (users having issue with `conda update ...`)
* **FIXED**: sky-subtraction code and data-organiser fixed to work with binned data


## v0.8.0 - May 18, 2023

* **FEATURE:** we now have a data-organiser to sort data, prepare the required SOF files and generate reduction scripts.
* **ENHANCEMENT:** '.db', '.yaml', '.sh' and '.log' extensions skipped when moving items to the misc folder
* **ENHANCEMENT:** move information printed to STDOUT when preparing a workspace to inform the user of how the data is organised
* **ENHANCEMENT:** code can automatically adjust polynomial fitting parameters to find a dispersion solution if those provided in the settings file fail.
* **ENHANCEMENT:** uncompression of fits.Z files (if any) occurs before data-organising
* **REFACTOR:** speed & robustness improvements to dispersion solution to 2D image map conversion.
* **REFACTOR:** much fast check for product existence so recipes are quickly skipped if they have already run.
* **REFACTOR:** removed the `intermediate-data-root` setting renamed to a more accurate `workspace-root-dir`
* **REFACTOR:** removed the `reduced-data-root` setting.
* **REFACTOR:** updating all depreciated pandas commands so pipeline is now compatible with 1.X and 2.X versions of pandas 
* **FIXED** pandas 1.X and pandas 2.X were doing different things when renaming columns in data-frames. Both 1.X and 2.X now work in the pipeline.

## v0.7.2 - March 3, 2023

* **REFACTOR:** Big improvements on sky-subtraction  
* **REFACTOR:** UV order-edge detection more robust  
* **REFACTOR:** changed quickstart guide compress to gzipped tar  
* **REFACTOR:** updated default settings to be more robust  

## v0.7.1 - November 4, 2022

* **FEATURE:** UV D-Lamp and QTH-Lamp master flats now being stitched together  
* **FEATURE:** errors in error maps now being treated correctly and propagating to combined images  
* **FEATURE:** Pipeline can now 'remember' where it left off in the reduction cascade. If it has run a recipe before it will exit with a message to the user informing them how to force the recipe to rerun.  
* **FEATURE:** added a `twoD_disp_map_image_to_dataframe` function to toolkit  
* **ENHANCEMENT:** PRO CATG now written to product FITS header  
* **ENHANCEMENT:** Handling of binned images when generating flats and order-locations  
* **ENHANCEMENT:** Where possible, product files are given the same name as the SOF file used to generate them (replacing `.sof` extension with `.fits`)  
* **ENHANCEMENT:** SOF files can now contain a file 'tag' to allow users to read the SOF file contents and know exactly which files are being passed to the recipe (e.g. `MASTER_BIAS_UVB`, `LAMP,DORDERDEF_UVB` ... )  
* **ENHANCEMENT:** dispersion solution now working with simulated NIR SOXS data  
* **ENHANCEMENT:** quicklook now renders dispersion solution grid  
* **ENHANCEMENT:** \~40% speed gain in combining images.  
* **REFACTOR:** 2D Map generation now ~6-8 times faster (seeding solutions with nearest neighbour with cubic spline method)  
* **REFACTOR:** SOF filenames reworked to contain the UTC observation date instead of MJD (more in-line with ESO ecosystems)  
* **REFACTOR:** updated workflow for master bias combination  
* **REFACTOR:** updated workflow for master dark combination  
* **REFACTOR:** QC PDF plots now added to their own directory separate from the products    
* **REFACTOR:** products now sub-divided into recipe directories (e.g. `./products/soxs-mbias/`)    
* **DOCS:** mflat docs brought up-to-date    
* **FIXED:** mflat recipe now exits if flat frames are not of a consistent exptime.    


## v0.6.2 - April 13, 2022

* **ENHANCEMENT:** quickstart guide added for calibration recipes  
* **FEATURE:** QCs added for dispersion solution and order centre recipes  
* **REFACTOR:** clean up of stdout information  

## v0.6.1 - April 11, 2022

* **FEATURE:** shipping static calibration files with the code (one less thing for end-users to install and set-up)

## v0.6.0 - April 10, 2022

This is only a summary of some of the updates included in this release:

* **ENHANCEMENT:** All CSV files moved to FITS binary tables - metadata very useful for developing data organiser
* **FEATURE:** 2D image map now created by create_dispersion_solution
`subtract_calibrations` util renamed to `detrend` and added ability to flat correct
* **FEATURE:** 2D image map of wavelength values, slit-position values and order values written alongside polynomial solutions of full dispersion solution
* **FEATURE:** soxspipe now on conda
* **FEATURE:** QCs now being written to FITS header
* **FEATURE:** adding QC and product collection in mbias recipe
* **ENHANCEMENT** RON and bias structure QCs now reported by mbias
* **ENHANCEMENT** nan ignored when scaling quicklook images
* **ENHANCEMENT** RON and bias structure QCs now reported by mdark
* **ENHANCEMENT:** QCs have an option to *NOT* (`to_header`) write to FITS header (default is to write)
* **REFACTOR:** better treatment of masked pixels when stacking images (e.g. in mbias and mdark)
* **REFACTOR:** removed raw frame reports and neater QC table
* **REFACTOR:** fits header keywords neatly sorted before writing to file
* **FIX:** Correct management of mask when determining RON on bias and darks

## v0.5.1 - September 29, 2021

* **FEATURE:** recipes now have a `qc` and `products` attribute. These are pandas data frames used to collect QCs and generated products throughout the life-time of the recipe. They are printed to STDOUT at the end of the recipe (can be used in the future to send post request to health monitor API with JSON content in request body).
* **ENHANCEMENT** added code-base to conda-forge
* **ENHANCEMENT** added bottleneck to the install requirement (makes image combination more efficient)
* **ENHANCEMENT** masked pixel now coloured red in quicklook plots (easier to differentiate from good pixels)
* **ENHANCEMENT** low-sensitivity pixels in lamp-flats now identified and added to bad-pixel mask
* **ENHANCEMENT** add a verbosity flag to the command-line and a verbose parameter to each recipe
* **REFACTOR** inter-order pixel value in flats now set to unity (instead of running background fitting and subtraction)
* **REFACTOR:** recipes now have their recipe name as a `recipeName` attribute

## v0.5.0 - June 10, 2021

* **FEATURE** Added a new `filenamer` module that implements a strict intermediate and reduced file-naming scheme
* **FEATURE:** `soxs_mflat` recipe now included
* **FEATURE:** `soxs_spatial_solution` recipe is now included
* **FEATURE:** `subtract_background` utility added
* **FEATURE:** added a `detect_order_edges` object
* **FEATURE:** Added a `dispersion_map_to_pixel_arrays` function to convert from order-based and wavelength arrays to pixel arrays (first guess dispersion map only so far)
* **FEATURE:** added a quicklook function in toolkit to quickly visualise a frame
* **FEATURE:** added a toolkit module for small functions used throughout soxspipe 
* **FEATURE:** added function in toolkit to unpack an order table into lists of coordinates, one list per order.
* **FEATURE:** added image slice tool to toolkit
* **ENHANCEMENT** Added a `-o <outputDirectory>` switch to the command-line to optionally override the 'intermediate-data-root' setting in the settings file.
* **ENHANCEMENT**: the CI `tests` job timeout is 40 min, up from 30, until the faster data organiser tests of DY-2632 are measured (DY-2631).
* **ENHANCEMENT:** added a fraction of a second tolerance when matching exptimes between darks and science/calibration frames 
* **ENHANCEMENT:** y limits now added to the order table to show limits of order locations on detector
* **REFACTOR:** Change the "SOXSPIPE PRE" date stamp keyword to "SXSPRE" to future-proof for phase III (8 character keyword limit)
* **REFACTOR:** Pandas tables are now used through-out code to pass line-lists between methods
* **REFACTOR:** refactoring of polynomial fitting has made creation of dispersion maps ~50 times faster
* **REFACTOR:** removed OBID from file names and added readout mode. This information is more helpful at the glance.
* **FIXED:** correct binning reported in product file names
* **FIXED:** lines in a sof file beginning with a `#` are considered as comments and therefore ignored by the pipeline.

## v0.4.1 - September 15, 2020

* **FEATURE:** add command-line util for soxs order_centres recipe
* **FEATURE** added the `detect_continuum` utility to fit order centre locations in single pinhole flat frames.
* **ENHANCEMENT:** added a supplementary file list for non-fits input files in set-of-file util
* **ENHANCEMENT:** adding more information residual plots & visualisation of fitting for disp solution
* **ENHANCEMENT:** check that files in the sof files exist before proceeding.
* **ENHANCEMENT:** added spectral format table lookup to detector settings file
* **REFACTOR:** moved chebyshev order/wavelength polynomials into its own class - decoupled from create_dispersion_map class

## v0.4.0 - September 3, 2020

* **FEATURE:** added create_dispersion_map class to be used in `soxs_disp_solution` and `soxs_spatial_solution`
* **FEATURE:** added a `detrend` method to subtract calibration frames (bias and dark) from an input frame
* **FEATURE:** added the dispersion solution recipe and unit tests
* **FEATURE:** added the disp_solution command-line tool
* **DOCS:** major docs overhaul
* **ENHANCEMENT:** added predicted lines lists to detector parameter file
* **ENHANCEMENT:** DPR CATG and DPR TECH added to metadata of sof imagefilecollection objects
* **ENHANCEMENT:** wcs copied from a single frame into the combined frames during clip and stack
* **REFACTOR:** bad-pixel map paths abstracted to detector settings files
* **REFACTOR:** renaming of unit-testing test data directories
* **REFACTOR:** only filenames reported by sof summaries when files are found in the same directory (easier to read on terminal) 
* **FIXED:** fixed detector science pixels for UVB

## v0.3.1 - August 25, 2020

* **FEATURE:** recipe & command-line tool for master dark creation (`mdark`)
* **ENHANCEMENT:** default binning add to detector settings file
* **ENHANCEMENT:** added mixed exposure time unit test for dark-frames
* **ENHANCEMENT:** added default values for gain and ron in the detector settings files. Default values can be overwritten if correct GAIN and RON are found in fits-headers (overwritten for UVB and VIS but not NIR for XShooter)
* **ENHANCEMENT:** can now interrupt "~" as home directory in sof file path
* **FIXED:** binning factor used when trimming frames
* **FIXED:** the trimming dimensions of NIR frames - bad-pixel map now aligns correctly with data frame
* **FIXED:** science pixels for all 3 xshooter detectors in parameters file

## v0.3.0 - August 18, 2020

* **FEATURE:** added a `write` method to the `_base_recipe` to write frames to disk (renames extensions to ESO preferred naming scheme)
* **FEATURE:** detector lookup class added alongside yaml files to host detector specific parameters (rotation, science-pixels etc). Code has been updated to remove hard-wired detector values.
* **FEATURE:** added a cleanup method to remove intermediate file once recipe completes
* **ENHANCEMENT:** parameters for clip and stack method added to the settings files
* **ENHANCEMENT:** added strict typing of data and variables with astropy units to avoid silent mistakes in frame arithmetic 
* **ENHANCEMENT:** added mixing of readout speeds to input frame verification checks
* **ENHANCEMENT:** added readnoise and gain to the list of keyword values to check during frame verification
* **ENHANCEMENT:** inject a 'SOXSPIPE PRE' keyword with timestamp value into prepared frames
* **ENHANCEMENT:** check frames for 'SOXSPIPE PRE' keyword before preparing - raises exception if found
* **ENHANCEMENT:** ron and gain are added to the recipe's detector lookup dictionary during frame verification (so they don't need read again later)
* **REFACTOR:** moved stacking code to it own `clip_and_stack` method hosted in the `_base_recipe`
* **REFACTOR:** moved basic input frame verifications to the `_base_recipe` - so not to repeat code
* **REFACTOR:** removed python 2.7 support - not feasible with CCDProc
* **DOCS:** added workflow diagrams to the documentation for many of the methods implemented (`prepare_frames()`, ``clip_and_stack``)

## v0.2.0 - February 27, 2020

* **FEATURE** added keyword lookups - abstracting exact keyword names from code
