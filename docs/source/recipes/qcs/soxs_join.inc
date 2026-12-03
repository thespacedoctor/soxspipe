:::{table} Quality Control metrics calculated in the `soxs_join` recipe. A joined product has them as `ESO QC NIR SCALE` and `ESO QC NIR SCALE ERR` cards in its primary header. A single-arm product has neither.
:name: soxs_join_qc
:class: longtable
:widths: 15, 55, 10, 20

| Label | Description | Unit | Acceptable Range |
| ----- | ----------- | ---- | ---------------- |
| `NIR SCALE` | The factor that scales the NIR flux to the UV-VIS flux: the median `FLUX` of the UV-VIS arm divided by the median `FLUX` of the NIR arm. Both medians use the bins of each arm that lie in the scale windows, have `QUAL` 0, and lie in no telluric region, after a sigma clip. The recipe multiplies the NIR `FLUX`, `ERR` and `BGFLUX` (when both arms have it) by it. It does not change `FLUX_COUNTS` or `ERR_COUNTS`. It also multiplies the `FLUX` and `ERR` of the NIR 2D files | | `scale-acceptable-range` in the `soxs-join` settings. A factor outside it gives a warning, and the factor is still applied. The recipe does not fail on it |
| `NIR SCALE ERR` | The standard error of `NIR SCALE`. Each median has a standard error equal to the median-absolute-deviation standard deviation of its bins divided by the square root of the number of bins, and the two combine in quadrature in the ratio. It is a QC value only. It is not in `ERR`, which stays statistical | | - |

:::
