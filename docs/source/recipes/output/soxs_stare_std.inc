:::{table} Output files for the `soxs_stare_std` recipe and their respective ESO PRO keywords. Some output file may not be generated depending on the user's pipeline settings.
:name: soxs_stare_std_output
:class: longtable
:widths: 15, 35, 10, 20, 10, 10

| Label                     | Content                                      | Data Type | PRO CATG | PRO TYPE | PRO TECH |
| ------------------------- | -------------------------------------------- | --------- |---------- |---------- |---------- |
| `EXTRACTED ORDERS TABLE`    | Table of the extracted source in each order  | FITS      |     `SCI_SLIT_FLUX_<ARM>`     |      `REDUCED`     |     `ECHELLE,SLIT`      |
| `SPECTRUM TABLE` | Table of the extracted, order-merged spectrum, `<SOF stem>_SPECTRUM.fits`: `WAVE`, `FLUX_COUNTS`, `ERR_COUNTS`, `SKY_COUNTS`, `SNR`, `FLUX_BOXCAR_COUNTS`. When a response product exists, the flux calibration replaces it with the table of `WAVE`, `FLUX`, `ERR`, `BGFLUX`, `FLUX_COUNTS`, `ERR_COUNTS`, `SKY_COUNTS`, `SNR`, `FLUX_BOXCAR`, `FLUX_BOXCAR_COUNTS`, `BGFLUX_COUNTS`. `ERR_COUNTS` is the error of `FLUX_COUNTS` in electrons, and `ERR` is `ERR_COUNTS` scaled by the same factors as `FLUX`. The robust boxcar columns come after `SNR`: see [The robust boxcar columns](../utils/horne_extraction.md#the-robust-boxcar-columns). `BGFLUX` is the sky summed over the extraction aperture, in physical flux. `BGFLUX_COUNTS` is the same sum in electrons, with the basis of `FLUX_COUNTS`, and it is the last column. The not-flattened standard star also writes `<SOF stem>_SPECTRUM_NOTFLAT.fits`, with a `FLUX_DENSITY_COUNTS` column, for the response curve. | FITS | `SCI_SLIT_FLUX_<ARM>` | `REDUCED` | `ECHELLE,SLIT` |
| `SKY SUBTRACTED OBJECT`     | The sky-subtracted object                    | FITS      |       -       |    -       |     -      |
| `SKY MODEL`                 | The sky background model                     | FITS      |         -       |    -       |     -      |
| `SKY SUB RESIDUALS`         | The sky subtraction residuals                | FITS      |        -       |    -       |     -      |
| `RESPONSE_FUNC` | Response curve | FITS | `RESP_TAB_<ARM>` | `REDUCED` | `ECHELLE,SLIT` |
| `EFFICIENCY` | Efficiency estimate | FITS | `EFFICIENCY_TAB_<ARM>` | `REDUCED` | `ECHELLE,SLIT` |
| `SPECTRUM ASCII`    | ASCII spectrum of the `<SOF stem>_SPECTRUM.fits` table, `WAVE` in Å: `<SOF stem>_SPECTRUM.txt`  | TXT       |     -       |    -       |     -      |
| `BKGROUND`                  | Fitted intra-order image background          | PDF     |     -       |    -       |     -      |
| `SKY MODEL QC PLOTS`        | QC plots for the sky-background modelling    | PDF       |     -       |    -       |     -      |
| `SKY SUBTRACTION QUICKLOOK` | Sky-subtraction quicklook                    | PDF       |     -       |    -       |     -      |
| `LACOSMIC_MASK` | QC product: the pixels L.A.Cosmic flagged as cosmic rays, and the pixels grown around them (`lacosmic-grow-pixels`), without the default bad-pixel mask. One `CRMASK` image extension (1 = flagged, 0 = not) per raw frame in observation time order, numbered 1, 2, ... by `EXTVER`. Each header gives the raw file name (`ORIGFILE`), `MJD-OBS`, `DATE-OBS` and the flagged-pixel count, grown pixels included (`NCRPIX`). Written to the QC directory as `_LACOSMIC_MASK.fits`, only if `use_lacosmic` is on | FITS      |     -       |    -       |     -      |
| `OBJECT TRACE RES`          | Residuals of the object trace polynomial fit | PDF       |     -       |    -       |     -      |
| `EXTRACTED ORDERS QC PLOT`  | QC plot of extracted source                  | PDF       |     -       |    -       |     -      |
| `SLIT DRIFT QC PLOT`      | QC plot of the object slit position against wavelength before rectification. The legend gives the slit drift, the science minus multi-pinhole observation time, and the science minus multi-pinhole `ABSROT` (the multi-pinhole angle is assumed to be 0 deg when its frame has no `ABSROT`). A vertical line marks where the trace crosses slit position 0 | PDF       |     -       |    -       |     -      |
| `SLIT_ILLUMINATION_QC_PLOT` | QC plot of the skyline or sky-continuum slit profile of each order against the master flat's lit slit range, with the fitted slit offset. Written as `_SLIT_ILLUM_QC_PLOT.pdf`, only if `slit-illumination: measure-offset` is on | PDF       |     -       |    -       |     -      |
| `EXTRACTED MERGED QC PLOT`  | QC plot of extracted order-merged source     | PDF       |     -       |    -       |     -      |
| `EXTRACTED MERGED FLUXCALIBRATED QC PLOT` | QC plot of extracted order-merged, flux-calibrated source | PDF | - | - | - |
| `RESPONSE QC PLOT` | Response curve QC plot. | PDF | - | - | - |

:::

All wavelengths in these products are in air. See [Wavelengths are in air](/user_manual/reductions/air_wavelengths.md).
