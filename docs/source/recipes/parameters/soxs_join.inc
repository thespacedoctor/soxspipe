:::{table} The `soxs_join` recipe parameters. They are in the `soxs-join` block of the settings file. The recipe stops with an error that names the key if the block or a key is missing, or if a value cannot work.
:name: soxs_join_parameters
:widths: 25, 40, 10, 10, 15
:class: longtable

| Parameter | Description | Type | Default | Entry Point |
|:----------|:------------|:-----|:--------|:------------|
| `join-wavelength-nm` | Wavelength of the cut between the UV-VIS bins (below) and the NIR bins (above) of the joined spectrum, in nm. The recipe moves it to the nearest NIR bin edge | float | `844.78` | settings file |
| `scale-windows-nm` | Wavelength windows `[lower, upper]` in nm in which the NIR scale factor is measured. Both arms need a signal-to-noise ratio above 2 there. The upper window contains the cut, which does not change the scale | list of pairs | `[[806, 810], [836, 846]]` | settings file |
| `telluric-regions-nm` | Telluric regions `[lower, upper]` in nm. The bins in them are left out of the scale factor in both arms | list of pairs | `[[758, 772], [810, 835]]` | settings file |
| `scale-clip-sigma` | Sigma-clip limit for the flux in the windows, in robust standard deviations (1.4826 times the median absolute deviation) | float | `3` | settings file |
| `scale-clip-iterations` | Largest number of clipping passes. `0` switches the clip off | int | `5` | settings file |
| `scale-min-bins` | Fewest good bins that each arm needs in the windows. With fewer, the scale factor cannot be measured and the join fails | int | `10` | settings file |
| `scale-acceptable-range` | Range `[lower, upper]` of scale factors that give no warning. A factor outside it is still applied | pair | `[0.7, 1.3]` | settings file |

:::
