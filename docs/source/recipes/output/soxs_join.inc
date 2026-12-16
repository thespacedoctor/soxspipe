:::{table} Output files for the `soxs_join` recipe. File names are described in [Product file names](#product-file-names).
:name: soxs_join_output
:widths: 15, 45, 10, 12, 9, 9

| Label | Content | Data Type | PRO CATG | PRO TYPE | PRO TECH |
| ----- | ------- | --------- | -------- | -------- | -------- |
| `PHASE3_SPECTRUM` | The Phase 3 spectrum, `<ph3 stem>.fits`. It has one table row with the spectrum in array columns | FITS | `SCIENCE.SPECTRUM` | - | - |
| `PHASE3_PREVIEW` | Preview of the spectrum, `<ph3 stem>_preview.png`. `ASSON1` of the product names it, with `ASSOC1` set to `ANCILLARY.PREVIEW` | PNG | - | - | - |
| `SPECTRUM_2D` | Rectified, sky-subtracted 2D spectrum of each arm, copied beside the product. Its own `PRODCATG` is `ANCILLARY.2DSPECTRUM`. See [The 2D files](#the-2d-files). The recipe's own product report does not list it | FITS | - | - | - |
| `SPECTRUM_2D_NOSKYSUB` | Rectified 2D spectrum of each stare arm before sky subtraction, copied beside the product. Its own `PRODCATG` is `ANCILLARY.2DSPECTRUM`. The recipe's own product report does not list it | FITS | - | - | - |

:::
