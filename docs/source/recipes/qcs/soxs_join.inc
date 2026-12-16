:::{table} Quality Control metrics that the `soxs_join` recipe reports. A joined product has them as `ESO QC NIR SCALE` and `ESO QC NIR SCALE ERR` cards in its primary header. The header of a joined product also has `ESO QC NIR APERTURE` and the mean barycentric and heliocentric corrections, which the recipe does not report. A single-arm product has none of these cards.
:name: soxs_join_qc
:class: longtable
:widths: 15, 55, 10, 20

| Label | Description | Unit | Acceptable Range |
| ----- | ----------- | ---- | ---------------- |
| `NIR SCALE` | The factor that scales the NIR flux to the UV-VIS flux. See [Joining the arms](#joining-the-arms). A factor outside `scale-acceptable-range` in the `soxs-join` settings gives a warning in the log, and the recipe still applies the factor. Factors far from 1 are expected at narrow slits, see [NIR scale factors far from 1](#nir-scale-factors-far-from-1) | | - |
| `NIR SCALE ERR` | The standard error of `NIR SCALE`. It is a QC value only and is not in `ERR`, which stays statistical | | - |

:::
