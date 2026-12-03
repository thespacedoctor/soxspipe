:::{table} Output files for the `soxs_join` recipe. `<stamp>` is the `ESO TPL START` of the observation as `YYYYMMDDTHHMMSS`, and `<mode>` is `STARE`, `NOD` or `OFFSET`. A single-arm product has `VIS` or `NIR` after `SOXS_`.
:name: soxs_join_output
:widths: 18, 52, 10, 20

| Label | Content | Data Type | PRO CATG |
| ----- | ------- | --------- | -------- |
| `PHASE3_SPECTRUM` | The Phase 3 spectrum, `SOXS_<stamp>_<mode>_ph3.fits` for a joined product and `SOXS_<arm>_<stamp>_<mode>_ph3.fits` for a single-arm product. It has one table row with the spectrum in array columns | FITS | `SCIENCE.SPECTRUM` |
| `PHASE3_PREVIEW` | Preview of the spectrum, `<ph3 stem>_preview.png`. `ASSON1` of the product names it | PNG | `ANCILLARY.PREVIEW` (`ASSOC1`) |
| - | Rectified 2D spectra of each arm, copied beside the product (see [The 2D files](#the-2d-files)). They are not listed in the recipe's own product report | FITS | `ANCILLARY.2DSPECTRUM` (`ASSOC` from 2) |

:::
