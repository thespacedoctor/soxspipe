:::{table} Output files for the `soxs_disp_solution` recipe and their respective ESO PRO keywords.
:name: soxs_disp_solution_output
:widths: 15, 35, 10, 20, 10, 10

| Label                    | Content                          | Data Type  | PRO CATG | PRO TYPE | PRO TECH |
| ------------------------ | :------------------------------- | ---------- |---------- |---------- |---------- |
| `DISP MAP`               | first pass dispersion solution   | FITS Table |  `DISP_TAB_<ARM>`         |      `REDUCED`     |    `ECHELLE,PINHOLE`       |
| `DISP MAP LINES`         | dispersion solution fitted lines | FITS Table |  -        |   -        |     -      |
| `DISP MAP LINES MISSING` | undetected arc lines             | FITS Table |  -         |  -         |    -       |
| `DISP MAP RES`           | dispersion solution QC plots     | PDF        |  -         |   -        |     -      |



:::

All wavelengths in these products are in air. See [Wavelengths are in air](/user_manual/reductions/air_wavelengths.md).
