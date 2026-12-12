:::{table} Output files for the `soxs_nod_std` recipe and their respective ESO PRO keywords. Some output file may not be generated depending on the user's pipeline settings.
:name: soxs_nod_std_output
:widths: 15, 35, 10, 20, 10, 10


| Label                     | Content                                      | Data Type | PRO CATG | PRO TYPE | PRO TECH |
| ------------------------- | -------------------------------------------- | --------- |---------- |---------- |---------- |
| `EXTRACTED ORDERS TABLE`    | Table of the extracted source in each order, one for each extraction: `<SOF stem>_EXTRACTED_ORDERS_<position><cycle>.fits`, for example `_A1` and `_B1`, or `_A1` alone for a combined A-B frame. The products table lists each as `EXTRACTED_ORDERS_TABLE_<position><cycle>`. Written whether or not `save_single_frame_extractions` is on. The extraction for the response curve, which is not flat-fielded, writes `<SOF stem>_EXTRACTED_ORDERS_<position><cycle>_NOTFLAT.fits`, which has no row in the products table, as in `soxs_stare_std`. | FITS      |     `SCI_SLIT_FLUX_<ARM>`      |      `REDUCED`     |     `ECHELLE,SLIT`      |
| `SPECTRUM TABLE` | Table of the extracted, order-merged spectrum, `<SOF stem>_SPECTRUM.fits`: `WAVE`, `FLUX_COUNTS`, `ERR_COUNTS`, `SNR`, `FLUX_BOXCAR_COUNTS`. When a response product exists, the flux calibration replaces it with the table of `WAVE`, `FLUX`, `ERR`, `FLUX_COUNTS`, `ERR_COUNTS`, `SNR`, `FLUX_BOXCAR`, `FLUX_BOXCAR_COUNTS`. `ERR_COUNTS` is the error of `FLUX_COUNTS` in electrons, and `ERR` is `ERR_COUNTS` scaled by the same factors as `FLUX`. The robust boxcar columns come last: see [The robust boxcar columns](../utils/horne_extraction.md#the-robust-boxcar-columns). The not-flattened standard star also writes `<SOF stem>_SPECTRUM_NOTFLAT.fits`, with a `FLUX_DENSITY_COUNTS` column, for the response curve. | FITS | `SCI_SLIT_FLUX_<ARM>` | `REDUCED` | `ECHELLE,SLIT` |
| `RESPONSE_FUNC` | Response curve | FITS | `RESP_TAB_<ARM>` | `REDUCED` | `ECHELLE,SLIT` |
| `EFFICIENCY` | Efficiency estimate | FITS | `EFFICIENCY_TAB_<ARM>` | `REDUCED` | `ECHELLE,SLIT` |
| `SPECTRUM ASCII`    | ASCII spectrum of the `<SOF stem>_SPECTRUM.fits` table, `WAVE` in Å: `<SOF stem>_SPECTRUM.txt`  | TXT       |     -       |    -       |     -      |
| `LACOSMIC_MASK` | QC product: the pixels L.A.Cosmic flagged as cosmic rays, and the pixels grown around them (`lacosmic-grow-pixels`), without the default bad-pixel mask. One `CRMASK` image extension (1 = flagged, 0 = not) per raw frame in observation time order, numbered 1, 2, ... by `EXTVER`. Each header gives the raw file name (`ORIGFILE`), `MJD-OBS`, `DATE-OBS` and the flagged-pixel count, grown pixels included (`NCRPIX`). Written to the QC directory as `_LACOSMIC_MASK.fits`, only if `use_lacosmic` is on | FITS      |     -       |    -       |     -      |
| `OBJECT TRACE RES`          | Residuals of the object trace polynomial fit | PDF       |     -       |    -       |     -      |
| `BKGROUND`                  | Fitted intra-order image background          | PDF       |     -       |    -       |     -      |
| `EXTRACTED ORDERS QC PLOT`  | QC plot of extracted source                  | PDF       |     -       |    -       |     -      |
| `SLIT DRIFT QC PLOT`      | QC plot of the object slit position against wavelength before rectification. The legend gives the slit drift, the science minus multi-pinhole observation time, and the science minus multi-pinhole `ABSROT` (the multi-pinhole angle is assumed to be 0 deg when its frame has no `ABSROT`). A vertical line marks where the trace crosses slit position 0 | PDF       |     -       |    -       |     -      |
| `SLIT ALIGNMENT QC PLOT` | QC plot of the slit shift applied to each frame (or to each order of a frame) before stacking. Written only when more than one frame is aligned | PDF | - | - | - |
| `EXTRACTED MERGED QC PLOT`  | QC plot of extracted order-merged source     | PDF       |     -       |    -       |     -      |
| `EXTRACTED MERGED FLUXCALIBRATED QC PLOT` | QC plot of extracted order-merged, flux-calibrated source | PDF | - | - | - |
| `RESPONSE QC PLOT` | Response curve QC plot. | PDF | - | - | - |

:::

All wavelengths in these products are in air. See [Wavelengths are in air](/user_manual/reductions/air_wavelengths.md).
