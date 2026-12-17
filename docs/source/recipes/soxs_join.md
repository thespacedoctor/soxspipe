# soxs_join

:::{include} ./descriptions/soxs_join.inc
:::

## Usage

:::{include} ./cl_usage/soxs_join.inc
:::

## Input

:::{include} inputs/soxs_join.inc
:::

:::{include} static_files/soxs_join.inc
:::

## Parameters

:::{include} parameters/soxs_join.inc
:::

## Method

The recipe reads the merged spectrum of each arm in the join SOF and decides which arms are good. It builds the product, writes it, and runs the Phase 3 checker on it. The recipe is the only writer of Phase 3 products.

### Failed arms

An arm is a failed arm when any of these is true:

- The SOF lists the file, but the file is not on disk.
- The file name ends in `_FAILED`.
- The file, or its first table extension, cannot be read.
- The file lacks a mandatory card (see [Input](#input)).
- The binning or the exposure time gives no grid step or exposure.
- The workspace database says the SOF that made the spectrum failed, or flags any of its QC metrics `fail`. This check runs only when the workspace has a database, the session is set, and the database knows the spectrum.
- The arm is `UNCALIBRATED` (`FLUXCAL`) and the other arm is `ABSOLUTE`. The recipe treats the `UNCALIBRATED` arm as failed so that a joined file never mixes units.
- The cards or the spectrum of the arm cannot make a single-arm product. For example, the slit name gives no slit width, the arm lacks a table column, the wavelengths of the arm do not rise, or no bin has a measurable `SNR`.

An arm that the SOF does not list is a missing arm, not a failed arm. It has no reason to log. The recipe plans with the arm that the SOF lists.

When an arm fails, the other arm can still give a product. The recipe logs the reason for each failed arm as a warning. When both arms were good before the single-arm build and one then fails (for example, the slit name gives no slit width), the recipe also logs the "cannot be joined" warning of the fallback (see [When the join fails](#when-the-join-fails)), because the join of the two arms failed first.

Some problems fail the whole SOF and are not treated as a failed arm:

- The two arms are not of one observation: their `ESO OBS ID` or `ESO TPL START` differ.
- The SOF name has no observing mode.
- The product folder does not lie below a `reduced` folder of the workspace.
- The workspace has no database, or an arm has no 2D file (see [The 2D files](#the-2d-files)).

### The three outcomes

| Good arms | Outcome | Files |
|:----------|:--------|:------|
| UV-VIS and NIR, both `ABSOLUTE` | Joined, or single-arm when the join fails (see [When the join fails](#when-the-join-fails)) | One joined product, or one product for each arm |
| One arm, or one `ABSOLUTE` arm next to an `UNCALIBRATED` arm | Single-arm | One product for the good arm |
| UV-VIS and NIR, both `UNCALIBRATED` | Single-arm | One product for each arm, and no join |
| None | No file | None. The recipe fails the SOF |

When there is no good arm, the recipe fails the SOF. The error message gives the reason for each failed arm.

### Joining the arms

Each arm keeps its own fixed log-wavelength grid, so the join resamples nothing. The recipe takes these steps:

1. It measures `NIR SCALE`, the factor that scales the NIR flux to the UV-VIS flux. The factor is the median `FLUX` of the UV-VIS arm divided by the median `FLUX` of the NIR arm. Each median uses the bins of its arm that lie in the scale windows, have `QUAL` 0 and lie in no telluric region, after a sigma clip. The scale does not depend on the cut: each median reads the whole of its arm in the windows, also the bins on the other side of the cut. The default window, 836-846 nm, therefore contains the cut. It lies in NIR order 23, inside the wavelength range of the NIR response fit. Below 828.5 nm the NIR flux is about 21% low, because the NIR response is extrapolated over NIR order 24 there, so the scale is not measured at those wavelengths (DY-2604).
2. It moves the cut wavelength `join-wavelength-nm` to the nearest NIR bin edge.
3. It keeps the UV-VIS bins that end at or below the cut and the NIR bins that start at or above it, so no bin takes flux from both arms.
4. It multiplies the NIR `FLUX` and `ERR` by `NIR SCALE`. It also multiplies the NIR `BGFLUX`, when both arms have a `BGFLUX` column, and the NIR `FLUX_BOXCAR`, when both arms have a `FLUX_BOXCAR` column. It does not change `FLUX_COUNTS`, `ERR_COUNTS` or `BGFLUX_COUNTS`, because they are counts. `NIR SCALE` comes from `FLUX` only, so `FLUX_BOXCAR` has no effect on it. When both arms have a `BGFLUX_COUNTS` column, the joined table has it too, with the values of each arm as they are.

`NIR SCALE ERR` is the standard error of the factor. Each median has a standard error equal to the median-absolute-deviation standard deviation of its bins divided by the square root of the number of bins, and the two combine in quadrature in the ratio. It is a QC value only and does not enter `ERR`.

The joined table has an `EXPOSURE` column. It holds the exposure time of the arm that each bin comes from. If `NIR SCALE` is outside `scale-acceptable-range`, the recipe logs a warning and applies the factor. See [NIR scale factors far from 1](#nir-scale-factors-far-from-1).

### The table columns

The product has one table row. Each column holds one array. The columns are in this order. A column that the spectrum does not have is left out.

| Column | Unit | `TUCD` | Content |
|:-------|:-----|:-------|:--------|
| `WAVE` | `nm` | `em.wl;obs.atmos` | Wavelength in air |
| `FLUX` | `erg.cm**(-2).s**(-1).angstrom**(-1)` | `phot.flux.density;em.wl;src.net;meta.main` | Sky-subtracted flux |
| `ERR` | `erg.cm**(-2).s**(-1).angstrom**(-1)` | `stat.error;phot.flux.density;em.wl;src.net;meta.main` | 1-sigma statistical error of `FLUX` |
| `QUAL` | - | `meta.code.qual` | Quality bits, 0 is good |
| `BGFLUX` | `erg.cm**(-2).s**(-1).angstrom**(-1)` | `phot.flux.density;em.wl;src.net` | Sky summed over the extraction aperture. Stare spectra only |
| `FLUX_COUNTS` | `count` | `phot.count;src.net` | Extracted counts |
| `ERR_COUNTS` | `count` | `stat.error;phot.count;src.net` | 1-sigma error of `FLUX_COUNTS` |
| `EXPOSURE` | `s` | `time.duration;obs.exposure` | Exposure time behind each bin. Joined spectra only |
| `FLUX_BOXCAR` | `erg.cm**(-2).s**(-1).angstrom**(-1)` | `phot.flux.density;em.wl` | Robust boxcar extraction |
| `BGFLUX_COUNTS` | `count` | `phot.count;src.net` | Sky counts summed over the extraction aperture. Calibrated stare spectra only |

`QUAL` describes `FLUX`. Bit 32 (masked pixel) means that masked pixels hold more than `qual-weight-threshold` (default 0.05, which is 5%) of the extraction weight of the bin, and bit 64 (clip rejected) means the same for the pixels that the residual clip of the extraction rejected. `qual-weight-threshold` is a setting of the stare, nod, and offset recipes. At 0, any affected pixel with a weight above 0 sets the bit, so a pixel where the object profile is 0 does not count. The NIR scale (`NIR SCALE`) and the `SNR` header card use only bins with `QUAL` 0, so both can move slightly when the threshold changes. See [The `QUAL` column](../utils/horne_extraction.md#the-qual-column) for every bit. `FLUX_BOXCAR` can read low in a bin with `QUAL` 0, because it leaves masked pixels out and does not correct for them.

`FLUX_BOXCAR` is the robust boxcar extraction (see [The robust boxcar columns](../utils/horne_extraction.md#the-robust-boxcar-columns)). It is in the same units as `FLUX`. Its `TUCD` has no `meta.main`, because only `FLUX` and `ERR` are the main flux and error. It has no error column and no counts column in the product. The comment of the column (`TCOMM`) is `robust boxcar extraction`.

The flux of an `UNCALIBRATED` product is in counts. In that product, `FLUX_BOXCAR` is in counts too, and its `TUCD` is `phot.count`. The Phase 3 checker checks the unit, the `TUCD`, the empty `TUTYP`, the `TCOMM` and the format of `FLUX_BOXCAR`. It fails the product when `FLUX_BOXCAR` is not 0 in a bin with the no-data bit.

`BGFLUX_COUNTS` is the sky that `BGFLUX` comes from, before the flux calibration. It is the sky model, averaged over the extraction aperture, times the width of the aperture. It is in the same basis as `FLUX_COUNTS`: it is not divided by the detector binning and is not calibrated. The join does not multiply it by `NIR SCALE`. A bin with no data has 0. Its `TUTYP` is `eso:Data.BackgroundModel.Value`, and its comment (`TCOMM`) is `Sky counts summed over the extraction aperture`. An `UNCALIBRATED` product has no `BGFLUX_COUNTS`, because its `BGFLUX` already holds counts. A product that the pipeline wrote before DY-2787 has no `BGFLUX_COUNTS`. It gets the column when its flux calibration runs again. The Phase 3 checker checks the unit, the `TUCD`, the `TUTYP` and the format of the column. It fails an `UNCALIBRATED` product that has the column, and a product that has the column but no `BGFLUX`. It does not require the column in an `ABSOLUTE` product.

### NIR scale factors far from 1

A `NIR SCALE` far from 1 is expected when the slit is narrow. It can be below 1 or above 1. A factor below 1 means that the NIR flux is above the UV-VIS flux in the scale windows, and a factor above 1 means that it is below.

The likely cause is slit loss: at a narrow slit, the two arms lose different shares of the light of the target. This cause is not proven.

The table gives the factors of the flux standard CD-32 5613 in January 2026. The range is much wider at 0.5 and 1.0 arcsec than at 5.0 arcsec:

| Slit width (arcsec) | Range of `NIR SCALE` |
|:--------------------|:---------------------|
| 0.5 | 0.28 to 2.19 |
| 1.0 | 0.41 to 2.70 |
| 1.5 | 0.69 to 1.49 |
| 5.0 | 0.95 to 1.13 (4 joins) |

Of 28 joins of all targets at 1.0 arcsec, 14 factors were above 1, 14 were below 1, and only 10 were inside the default `scale-acceptable-range` of 0.7 to 1.3.

The primary header of the joined product records the factor in `ESO QC NIR SCALE` and its standard error in `ESO QC NIR SCALE ERR`. To get the NIR flux before the join, divide the NIR `FLUX` by `ESO QC NIR SCALE`.

**The absolute flux of a narrow-slit spectrum can be wrong by several times.** The scale factor makes the two arms agree with each other. It does not correct the flux of either arm for slit loss, and the joined spectrum takes the flux level of the UV-VIS arm. `FLUXERR` does not include this error (see [The flux-scale uncertainty](#the-flux-scale-uncertainty)).

### The flux-scale uncertainty

The `FLUXERR` card gives the uncertainty of the flux scale in percent:

| Product | `FLUXCAL` | `FLUXERR` |
|:--------|:----------|:----------|
| Joined | `ABSOLUTE` | 20 |
| Single-arm, UV-VIS | `ABSOLUTE` | 11 |
| Single-arm, NIR | `ABSOLUTE` | 8 |
| Single-arm, in counts | `UNCALIBRATED` | -1 |

The values were measured with flux standards that were calibrated with the responses of other standards and other nights. They are the `flux-scale-uncertainty-percent` values of `soxs_detector_parameters.yaml`. The joined value is larger than the two arm values because the error of `NIR SCALE` adds about 12% to the NIR part.

`FLUXERR` is the same for every slit and does not include slit losses. The product has `TOT_FLUX` set to `F`, because no slit-loss correction is applied. The Phase 3 checker fails an `ABSOLUTE` product when its `FLUXERR` is not from 0 to 100.

### When the join fails

Two good `ABSOLUTE` arms can fail to join. The recipe then falls back to the single-arm products and does not fail the SOF for the join error alone. Any error of the join step causes the fallback: an error of the join itself, of the keywords of the joined product, or of the one-row table of the joined spectrum. For example:

- An arm has fewer good bins in the scale windows than `scale-min-bins`, or a median flux in the windows is not positive.
- An arm has no bin on its side of the cut.
- An arm lacks a table column, has no positive exposure time, or has wavelengths that do not rise.
- The arms have different `SPECSYS` values.
- The joined spectrum has no good bin to measure `SNR` from.

The recipe checks first that the two arms are of one observation. If their `ESO OBS ID` or `ESO TPL START` differ, the recipe fails the SOF and does not fall back, whatever else is wrong.

After a fallback, each arm goes through the single-arm build, as when only one arm is good. Each product has the same name, preview, 2D files, and database row that a single-arm product has. If the build fails for an arm (for example, the slit name gives no slit width, or the spectrum has no bin with a measurable `SNR`), the recipe treats the arm as failed, logs the reason, and writes the product of the other arm. If neither arm builds, the recipe fails the SOF. The Phase 3 checker then judges each product, so a product that fails the checker still fails the SOF. For example, a product with `EXPTIME` 0 or a `SPECSYS` that is not `BARYCENT` fails the checker.

The SOF passes only when every product that the recipe writes passes the Phase 3 checker. A fallback does not excuse a product from the checker.

The recipe logs a warning in the recipe log. The warning says that the arms cannot be joined and gives the text of the join error. The fallback adds no header card and no QC row. The recipe removes no single-arm product, because no joined product replaces them.

### Product file names

A product is named from the `ESO TPL START` of the observation and the observing mode:

- A joined product is `SOXS_<stamp>_<mode>_ph3.fits`.
- A single-arm product is `SOXS_<arm>_<stamp>_<mode>_ph3.fits`, where `<arm>` is `VIS` or `NIR`.

`<stamp>` is `ESO TPL START` written as `YYYYMMDDTHHMMSS`. The recipe cuts the fraction of a second and does not round it. For example, `2026-01-02T03:04:05.678` gives `20260102T030405`. The stamp is the `ESO TPL START` of the earliest on-target frame, by `MJD-OBS`, of the merged spectrum. The order of the files in the SOF does not change it. A frame that the recipe classifies as on target counts, even if the reduction rejects it later, so a new reduction of the same data keeps the name. The stare, nod and offset recipes write that value in the `ESO TPL START` card of the merged-spectrum header. They also write the `ESO TPL ID` and `ESO TPL EXPNO` of that frame. `ESO OBS ID` and `DATE-OBS` are not changed. An offset OFF frame is not on target. A per-frame (`_F<n>`) or per-cycle spectrum is not a product, so it keeps the template cards of its own frame. When both arms are joined, they must have the same `ESO TPL START`.

`<mode>` is `STARE`, `NOD` or `OFFSET`, from the SOF name. For example, the names are `SOXS_20260102T030405_STARE_ph3.fits` and `SOXS_VIS_20260102T030405_STARE_ph3.fits`.

The recipe writes the products into the `reduced/<night>/soxs-join` workspace directory. The part of a product file name before `.fits` is the `ph3` stem. Every ancillary file takes this stem.

### The preview

Each product has a preview, `<ph3 stem>_preview.png`. It is a `1400 x 1000 pix` image. It looks like the flux-calibrated QC plot of the merged spectrum (`EXTRACTED_MERGED_FLUXCALIBRATED_QC_PLOT`), so the archive picture and the pipeline QC picture are the same. All the rows use the wavelength range of the product on the x axis.

1. The spectrum. `FLUX` is a line, and the Savitzky-Golay smoothed flux is drawn over it. The telluric bands are shaded, and the order joins are marked with a dashed line and the label `ORDER JOIN`. The picture shows the 30 brightest sky lines, all in one style (medium grey lines behind the data). The title reads `<OBJECT> | <arm> | FLUXCAL <state>`, with `UV-VIS + NIR` as the arm of a joined product.
2. The sky-subtracted rectified 2D spectra. A single-arm product has one panel the full width of the picture. A joined product has the UV-VIS panel and the NIR panel side by side. The width of each panel follows its wavelength span, so each wavelength in the 2D row is in the same column as in the spectrum. The two arms overlap in wavelength, so the panels meet half way between the end of the UV-VIS image and the start of the NIR image. If a 2D file cannot be read, its slot stays empty and carries the note `no 2D spectrum`. The recipe logs the reason at debug level, and the product is still written. If no arm has a usable 2D file, the picture has no 2D row. A product with no flux calibration still shows its 2D image, in counts.
3. The signal-to-noise ratio, `FLUX / ERR`, smoothed.
4. The sky, `BGFLUX`, in the flux unit of the product. The picture has no sky row when the product has no `BGFLUX` column.

Bins with no data (`QUAL_NO_DATA`) are gaps in the lines. A legend below the last row names the lines, the telluric bands, the order joins, and the skylines.

The order joins come from the `ESO QC ORDER JOIN WAVE <red>-<blue>` cards in the headers of the merged spectra. Each card holds the wavelength of one join in `nm`. A joined product shows the joins of both arms. A merged spectrum that was reduced before these cards existed has none, so the preview of its product shows no joins and has no `order join` entry in the legend. Reduce the arm again to add them.

The 30 sky lines are shared between the arms in proportion to the wavelength span that each arm has in the picture (the whole range for a single-arm product, and the width of its 2D panel for a joined product). Each arm keeps the lines with the highest `FLUX` in its static sky-line table. An arm with fewer lines than its share leaves the free places to the other arm, so the picture shows 30 lines whenever the tables hold that many. The QC plots of the arms are not changed.

The recipe draws the preview from the table that it writes, so the picture shows the values in the file. The product header links the preview with `ASSON1`, `ASSOC1` (`ANCILLARY.PREVIEW`) and `ASSOM1` (the md5 sum of the image).

### The 2D files

A Phase 3 product always comes with its 2D files. The recipe finds the rectified 2D spectrum of each good arm through the `product_frames` table of the workspace database. If a 2D file is missing, or is not below the `reduced` folder of the workspace, the recipe fails the SOF before it writes any file.

The recipe copies each 2D file beside the product, sets its `ORIGFILE` to the new name, and names it from the `ph3` stem:

| Product | Sky-subtracted | Before sky subtraction (stare only) |
|:--------|:---------------|:------------------------------------|
| Single-arm | `<ph3 stem>_2D.fits` | `<ph3 stem>_2D_NOSKYSUB.fits` |
| Joined, UV-VIS | `<ph3 stem>_UVVIS_2D.fits` | `<ph3 stem>_UVVIS_2D_NOSKYSUB.fits` |
| Joined, NIR | `<ph3 stem>_NIR_2D.fits` | `<ph3 stem>_NIR_2D_NOSKYSUB.fits` |

In a joined product, the recipe multiplies the `FLUX` and `ERR` extensions of the NIR files by `NIR SCALE`, so the 1D and 2D fluxes agree.

The product header links each 2D file with an `ASSON` card only. The numbers start at 2, because the preview is `ASSON1`. The order is the sky-subtracted files (UV-VIS, then NIR) and then the files before sky subtraction. The links to the 2D files have no `ASSOC` or `ASSOM` card, because the ESO standard defines these cards only for a file that is not FITS. A FITS file gives its category in its own `PRODCATG` card, which is `ANCILLARY.2DSPECTRUM` for the 2D files. The Phase 3 checker (`soxspipe check-phase3`) fails a product that has an `ASSOC` or `ASSOM` card for a FITS file.

### Failed products

The Phase 3 checker decides whether each file the recipe writes passes. For a joined product, the checker also compares the product with its two arms. If a product fails, the recipe:

1. Renames the product and its 2D files. It adds `_FAILED` after the `ph3` stem, so `X_ph3.fits` becomes `X_ph3_FAILED.fits` and the 2D files become, for example, `X_ph3_FAILED_2D.fits` and `X_ph3_FAILED_UVVIS_2D.fits`.
2. Deletes the preview. A failed product has no preview.
3. Marks the SOF as failed and raises an error that lists the findings of the checker.

The rename is a plain file rename. The recipe opens no file and changes no header. The `ORIGFILE` card of each file keeps the name the file had before the rename, which is its name without `_FAILED`, and the checker accepts this.

The recipe checks the rename before it starts. It changes no file if a file is a symbolic link, if a new name is already taken (by the files of an earlier failure, for example), or if the product folder is not below a `reduced` folder of the workspace or has a symbolic link in its path. In these cases the product stays on disk under its `_ph3` name although it failed, and the error message says so. Remove it, and the files of any earlier failure, then run the recipe again.

If a rename fails, for example part way, the recipe puts back the files it already renamed, and the product stays on disk under its `_ph3` name. The recipe marks the SOF as failed, as it does for any failed product. It logs the error of the failed rename, and the error message of the SOF gives the findings of the checker and that error. If a file cannot be put back, the message names it. Remove the product, then run the recipe again. A merged spectrum whose name ends in `_FAILED` is a failed arm in a later join.

### Name collisions

The product name comes from `ESO TPL START` and the mode, so two observations can get one name. If a file with the product name already exists, the recipe compares the `PROV1` card of that file with the `PROV1` of the new product:

- When they are equal, the new product is a re-reduction of the same observation and replaces the file.
- When they differ, the recipe stops with an error and fails the SOF. The existing file stays as it is. If the existing file cannot be read, its `PROV1` counts as different.

The recipe checks the names of all products before it writes any of them. With two `UNCALIBRATED` arms, a name of the second product that is taken by another observation fails the SOF before the recipe writes the first product. The recipe writes no file and does not update the database row in that case.

### Database and retired products

When the workspace has a database, the recipe gives the `product_frames` row of the join SOF the Phase 3 file name, and sets the `eso pro catg` of the row to `SCIENCE.SPECTRUM`. Two `UNCALIBRATED` arms give two products, so the row is copied for the second one.

When the recipe writes a joined product for an observation that earlier got a single-arm product, the data organiser has retired the single-arm join SOF. The recipe deletes the single-arm product, its ancillary files and its database rows, and logs the file name. It does this only when the old product is a `_ph3` product and all its `PROV` frames are frames of the new product, so it never deletes the product of another observation.

## Output

:::{include} output/soxs_join.inc
:::

## QC Metrics

:::{include} qcs/soxs_join.inc
:::

The recipe has no acceptable ranges for its QC metrics. A failure raises an error and fails the SOF instead.

## Recipe API

:::{autodoc2-object} soxspipe.recipes.soxs_join.soxs_join
:::
