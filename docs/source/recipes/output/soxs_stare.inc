:::{table} Output files for the `soxs_stare` recipe and their respective ESO PRO keywords. Some output file may not be generated depending on the user's pipeline settings.
:name: soxs_stare_output
:class: longtable
:widths: 15, 35, 10, 20, 10, 10

| Label                     | Content                                      | Data Type | PRO CATG | PRO TYPE | PRO TECH |
| ------------------------- | -------------------------------------------- | --------- |---------- |---------- |---------- |
| `EXTRACTED ORDERS TABLE`    | Table of the extracted source in each order  | FITS      |     `SCI_SLIT_FLUX_<ARM>`     |      `REDUCED`     |     `ECHELLE,SLIT`      |
| `SPECTRUM TABLE` | Table of the extracted, order-merged spectrum, `<SOF stem>_SPECTRUM.fits`: `WAVE`, `FLUX_COUNTS`, `ERR_COUNTS`, `FLUX_BOXCAR_COUNTS`, `SKY_COUNTS`, `SNR`. When a response product exists, the flux calibration replaces it with the table of `WAVE`, `FLUX`, `ERR`, `FLUX_BOXCAR`, `FLUX_COUNTS`, `ERR_COUNTS`, `FLUX_BOXCAR_COUNTS`, `SKY_COUNTS`, `SNR`. `ERR_COUNTS` is the error of `FLUX_COUNTS` in electrons, and `ERR` is `ERR_COUNTS` scaled by the same factors as `FLUX`. `FLUX_BOXCAR_COUNTS` is the robust boxcar extraction: the sum of the unmasked rectified pixels across the slit, in electrons, merged onto the grid in the same way as `FLUX_COUNTS`. It has no error column. `FLUX_BOXCAR` is `FLUX_BOXCAR_COUNTS` scaled by the same factors as `FLUX`. | FITS | `SCI_SLIT_FLUX_<ARM>` | `REDUCED` | `ECHELLE,SLIT` |
| `SPECTRUM 2D` | Rectified 2D spectrum of the sky-subtracted stack, `<SOF stem>_2D.fits`: the `FLUX`, `ERR` and `QUAL` images on one log-wavelength by slit grid (the same grid as the 1D spectrum), with an `AWAV-LOG` by `SLIT` WCS. `FLUX` and `ERR` are flux-calibrated when a response product exists, and in `count` (electrons) when it does not. `QUAL` has bits 1, 2 and 8 (bit 8: the stack clip removed more than half of the frames that contributed to the cell). It also flags the pixels that the sky fit clipped above the sky model, such as cosmic-ray wings. On SOXS, each order is placed on the slit at its slit-illumination offset (`SLIT ILLUM OFFSET O<N>`), so the flexure shift of the slit image is removed and the object sits at the same slit position on both sides of an order join. An order with no offset (`ORD<N> SLIT ILLUM SRC` is `none`) is placed with no shift, and the log warns. Written for a science SOF that is stacked; a standard star, X-Shooter and a `--no-stack` run have none. | FITS | `SCI_SLIT_FLUX_2D_<ARM>` | `REDUCED` | `ECHELLE,SLIT` |
| `SPECTRUM 2D NOSKYSUB` | The same rectified 2D spectrum made from the stack before sky subtraction, `<SOF stem>_2D_NOSKYSUB.fits`. When no sky was subtracted, it holds the same data as `<SOF stem>_2D.fits`. | FITS | `SCI_SLIT_FLUX_2D_NOSKYSUB_<ARM>` | `REDUCED` | `ECHELLE,SLIT` |
| `SKY SUBTRACTED OBJECT`     | The sky-subtracted object                    | FITS      |       -       |    -       |     -      |
| `SKY MODEL`                 | The sky background model                     | FITS      |         -       |    -       |     -      |
| `SKY SUB RESIDUALS`         | The sky subtraction residuals                | FITS      |        -       |    -       |     -      |
| `SPECTRUM ASCII`    | ASCII spectrum of the `<SOF stem>_SPECTRUM.fits` table, `WAVE` in Å: `<SOF stem>_SPECTRUM.txt`  | TXT       |     -       |    -       |     -      |
| `BKGROUND`                  | Fitted intra-order image background          | PDF     |     -       |    -       |     -      |
| `SKY MODEL QC PLOTS`        | QC plots for the sky-background modelling    | PDF       |     -       |    -       |     -      |
| `SKY SUBTRACTION QUICKLOOK` | Sky-subtraction quicklook                    | PDF       |     -       |    -       |     -      |
| `LACOSMIC_MASK` | QC product: the pixels L.A.Cosmic flagged as cosmic rays, and the pixels grown around them (`lacosmic-grow-pixels`), without the default bad-pixel mask. One `CRMASK` image extension (1 = flagged, 0 = not) per raw frame in observation time order. Each header gives the raw file name (`ORIGFILE`), `MJD-OBS`, `DATE-OBS` and the flagged-pixel count, grown pixels included (`NCRPIX`). Written to the QC directory as `_LACOSMIC_MASK.fits`, only if `use_lacosmic` is on | FITS      |     -       |    -       |     -      |
| `OBJECT TRACE RES`          | Residuals of the object trace polynomial fit | PDF       |     -       |    -       |     -      |
| `EXTRACTED ORDERS QC PLOT`  | QC plot of extracted source                  | PDF       |     -       |    -       |     -      |
| `SLIT DRIFT QC PLOT`      | QC plot of the object slit position against wavelength before rectification. The legend gives the slit drift, the science minus multi-pinhole observation time, and the science minus multi-pinhole `ABSROT` (the multi-pinhole angle is assumed to be 0 deg when its frame has no `ABSROT`). A vertical line marks where the trace crosses slit position 0 | PDF       |     -       |    -       |     -      |
| `SLIT_ILLUMINATION_QC_PLOT` | QC plot of the skyline or sky-continuum slit profile of each order against the master flat's lit slit range, with the fitted slit offset. Written as `_SLIT_ILLUM_QC_PLOT.pdf`, only if `slit-illumination: measure-offset` is on | PDF       |     -       |    -       |     -      |
| `EXTRACTED MERGED QC PLOT`  | QC plot of extracted order-merged source     | PDF       |     -       |    -       |     -      |
| `EXTRACTED MERGED FLUXCALIBRATED QC PLOT` | QC plot of extracted order-merged, flux-calibrated source | PDF | - | - | - |

:::

All wavelengths in these products are in air. See [Wavelengths are in air](/user_manual/reductions/air_wavelengths.md).
