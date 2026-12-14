:::{table} Quality Control metrics calculated in the `soxs_mflat` recipe.
:name: soxs_mflat_qc
:widths: 15, 45, 10, 30

| Label                | Description                                           | Unit      | Acceptable Range |
| -------------------- | ----------------------------------------------------- | --------- | --------- |
| `COLDPIX FRAC`      | Fraction of colf pixels                                |           | - |
| `INNER ORDER PIX MEAN` | Mean inner-order pixel value                     | electrons | VIS: [0.9,1.1], NIR: [0.9,1.1] |
| `INNER ORDER PIX SUM`  | Sum of all inner-order pixel values              | electrons | VIS: [100000,700000], NIR: [1000000,1200000] |
| `COLDPIX NUM `        | Number of cold pixels                                  |           | VIS: [0.0,0.01], NIR: [0.0,0.01] |
| `N LOW SENS`             | Number of low-sensitivity pixels found in master flat | pixels    | - |
| `N SATURATED FLATS` | SOXS VIS only: the number of lamp flats left out of the stack because they hold more than 200 saturated in-order pixels | frame | - |
| `N SATURATED ORDER PIX` | SOXS VIS only: the number of saturated in-order pixels of each input lamp flat, median over the flats | pixel | - |
| `N SATURATED PIXELS` | Number of saturated pixels (at or above the `saturation` level of the arm, plus the NIR holes) in the most saturated raw lamp flat. Information only: the pixels are not masked. SOXS VIS flats with more than 200 saturated in-order pixels are left out of the stack (see `N SATURATED FLATS`) | pixel | - |
| `ORDEXP10`             | 10th percentile of the in-order flux of each input flat frame, median over the frames | electrons | - |
| `ORDEXP50`             | 50th percentile of the in-order flux of each input flat frame, median over the frames | electrons | - |
| `ORDEXP90`             | 90th percentile of the in-order flux of each input flat frame, median over the frames. The range is a lamp-level band, not a linearity limit | electrons | VIS: [10000,150000], NIR: [30000,70000] |
| `X RES MAX`              | Maximum residual in order edge fit along x-axis  | pixels    | - |
| `X RES MIN`              | Minimum residual in order edge fit along x-axis  | pixels    | - |
| `X RES SD`              | Std-dev of residual order edge fit along x-axis  | pixels    | VIS: [0,0.37], NIR: [0,0.2] |



:::

