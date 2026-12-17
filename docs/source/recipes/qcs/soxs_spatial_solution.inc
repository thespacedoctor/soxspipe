:::{table} Quality Control metrics calculated in the `soxs_spatial_solution` recipe.
:name: soxs_spatial_solution_qc
:class: longtable
:widths: 15, 45, 10, 30

| Label | Description                                                          | Unit  | Acceptable Range |
|:----|:-------------------------------------------------------------------|:-----|:-----|
| `DETLINES CLIP NUM` | Total number of detected lines clipped during solution fitting       | lines | - |
| `DETLINES NUM` | Number of lines detected in single pinhole frame                     | lines | - |
| `DETLINES FRAC` | Proportion of input line-list lines detected on single pinhole frame |       | VIS: [0.95,1.0]| 
| `DETLINES TOT` | Total number of line in single line-list                             | lines | - |
| `GOODLINES FRAC` | Proportion of good, unclipped lines in single pinhole frame | lines | VIS: [0.55,1.0] NIR: [0.4,1.0] |
| `N LINES SATURATED` | SOXS NIR only: the number of lines dropped before the final detection pass because their core is saturated on the raw frame. Information only. `DETLINES FRAC` and `GOODLINES FRAC` are fractions of the lines that are left. See [`create_dispersion_map`](../utils/create_dispersion_map.md) | lines | - |
| `PINHOLE COUNT MIN` | The minimum number of pinholes found across all orders (9 in the mask; the top VIS u-order pinhole can be vignetted) | pinholes | VIS: 8 or 9, NIR: 9 |
| `X RES MAX`              | Maximum residual in fitting of pinholes along x-axis (global)  | pixels    | - |
| `X RES MIN`              | Minimum residual in fitting of pinholes along x-axis (global)  | pixels    | - |
| `X RES MEDIAN` | Median of absolute residuals in fitting of pinholes along x-axis (global) | pixels | - |
| `X RES SD`              | Std-dev of residuals in fitting of pinholes along x-axis (global)  | pixels    | VIS: [0,0.25], NIR: [0,0.42] |
| `Y RES MAX`              | Maximum residual in fitting of pinholes along y-axis (global)  | pixels    | - |
| `Y RES MIN`              | Minimum residual in fitting of pinholes along y-axis (global)  | pixels    | - |
| `Y RES MEDIAN` | Median of absolute residuals in fitting of pinholes along y-axis (global) | pixels | - |
| `Y RES SD`              | Std-dev of residuals in fitting of pinholes along y-axis (global)  | pixels    | VIS: [0,0.48], NIR: [0,0.2] |
| `XY RES MAX`              | Maximum residual in fitting of pinholes (global)  | pixels    | - |
| `XY RES MIN`              | Minimum residual in fitting of pinholes (global)  | pixels    | - |
| `XY RES MEDIAN` | Median residual in fitting of pinholes (global) | pixels | VIS: [0,0.7], NIR: [0,0.3] |
| `XY RES SD`              | Std-dev of residuals in fitting of pinholes (global)  | pixels    | VIS: [0,0.5], NIR: [0,0.5] |
| `X DIFF MEDIAN` | Median difference between observed and predicted pinhole detector locations along the x-axis (global)  | pixels    | - |
| `X DIFF SD` | Standard deviation in difference between observed and predicted pinhole detector locations along the x-axis (global) | pixels | - |
| `Y DIFF MEDIAN` | SMedian difference between observed and predicted pinhole detector locations along the y-axis (global)  | pixels    | - |
| `Y DIFF SD` | Standard deviation in difference between observed and predicted pinhole detector locations along the y-axis (global) | pixels | - |
| `XY DIFF MEDIAN` | Median difference between observed and predicted pinhole detector locations (global)  | pixels    | - |
| `XY DIFF SD` | Standard deviation of difference between observed and predicted pinhole detector locations (global) | pixels | - |
| `FWHM PIN MEDIAN` |  Median FWHM of detected lines in pinhole frames (global) | pixels    | VIS: [1.60,1.72], NIR: [1.55,1.85] |
| `FWHM PIN SD` | Standard deviation in FWHM of detected lines in pinhole frames (global) | pixels | VIS: [0.0,0.16], NIR: [0.0,0.145] |
| `R PIN MEDIAN` | Median spectral resolution measured from detected lines in pinhole frames  (global) | | - |
| `WAVE RMS` | RMS of the arc-line residuals along the dispersion axis, over all fitted detections (global). It gives `LAMRMS` | nm | - |
| `WAVE NLINES` | Number of distinct arc lines in the solution, one per order and wavelength however many pinholes detect it (global). It gives `LAMNLIN` | lines | - |
| `X RES MAX O<N>`              | Maximum residual in fitting of pinholes along x-axis (order N)  | pixels    | - |
| `X RES MIN O<N>`              | Minimum residual in fitting of pinholes along x-axis (order N)  | pixels    | - |
| `X RES MEDIAN O<N>` | Median of absolute residuals in fitting of pinholes along x-axis (order N) | pixels | - |
| `X RES SD O<N>`              | Std-dev of residuals in fitting of pinholes along x-axis (order N)  | pixels    | - |
| `Y RES MAX O<N>`              | Maximum residual in fitting of pinholes along y-axis (order N)  | pixels    | - |
| `Y RES MIN O<N>`              | Minimum residual in fitting of pinholes along y-axis (order N)  | pixels    | - |
| `Y RES MEDIAN O<N>` | Median of absolute residuals in fitting of pinholes along y-axis (order N) | pixels | - |
| `Y RES SD O<N>`              | Std-dev of residuals in fitting of pinholes along y-axis (order N)  | pixels    | - |
| `XY RES MAX O<N>`              | Maximum residual in fitting of pinholes (order N)  | pixels    | - |
| `XY RES MIN O<N>`              | Minimum residual in fitting of pinholes (order N)  | pixels    | - |
| `XY RES MEDIAN O<N>` | Median residual in fitting of pinholes (order N) | pixels | - |
| `XY RES SD O<N>`              | Std-dev of residuals in fitting of pinholes along (order N)  | pixels    | - |
| `X DIFF MEDIAN O<N>` | Median difference between observed and predicted pinhole detector locations along the x-axis (order N)  | pixels    | - |
| `X DIFF SD O<N>` | Standard deviation in difference between observed and predicted pinhole detector locations along the x-axis (order N) | pixels | - |
| `Y DIFF MEDIAN O<N>` | SMedian difference between observed and predicted pinhole detector locations along the y-axis (order N)  | pixels    | - |
| `Y DIFF SD O<N>` | Standard deviation in difference between observed and predicted pinhole detector locations along the y-axis (order N) | pixels | - |
| `XY DIFF MEDIAN O<N>` | Median difference between observed and predicted pinhole detector locations (order N)  | pixels    | - |
| `XY DIFF SD O<N>` | Std-dev of difference between observed and predicted pinhole detector locations (order N) | pixels | - |
| `FWHM PIN MEDIAN O<N>` |  Median FWHM of detected lines in pinhole frames (order N) | pixels    | - |
| `FWHM PIN SD O<N>` | Standard-deviation in FWHM of detected lines in pinhole frames (order N) | pixels | - |
| `R PIN MEDIAN O<N>` | Median spectral resolution measured from detected lines in pinhole frames (order N) | | - |

:::

In the labels that end in `O<N>`, `<N>` is the order number. For the SOXS UV-VIS arm the order numbers are 1 (r), 2 (u), 3 (g), and 4 (i). The same numbers are used in the products, plots, and logs. The UV-VIS spectrograph page lists the wavelength range of each order.
