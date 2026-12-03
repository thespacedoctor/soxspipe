:::{table} Input files for the `soxs_join` recipe. The files are passed to the recipe in a set-of-files (SOF) file that lists one merged spectrum per line, as a path and a tag.
:name: soxs_join_input
:widths: 20, 55, 25

| Data Type | Content | Tag |
|:----|:----|:---|
| FITS Table | Order-merged UV-VIS spectrum of the observation, from a stare, nod or offset recipe. The spectrum is in the first extension. | `SCI_SLIT_FLUX_VIS` |
| FITS Table | Order-merged NIR spectrum of the observation, from a stare, nod or offset recipe. The spectrum is in the first extension. | `SCI_SLIT_FLUX_NIR` |
| FITS Image | Rectified 2D spectra of each arm. The recipe does not read them from the SOF. It finds them through the `product_frames` table of the workspace database. | - |

:::

A join SOF lists one merged spectrum for each arm that the observation has. Blank lines and lines that start with `#` are ignored. The recipe stops with an error if the SOF lists no spectrum, if a line has no known tag, or if one arm is listed twice. A file that the SOF lists but that is not on disk does not stop the recipe: the arm counts as a failed arm (see [Failed arms](#failed-arms)).

The mode of the observation comes from the SOF file name, `<stamp>_<arms>_JOIN_<mode>_<object>.sof`. `<mode>` must be `STARE`, `NOD` or `OFFSET`. The data organiser pairs a UV-VIS and a NIR spectrum in one SOF when the raw frames behind them hold the same set of `(OBS ID, TPL START)` pairs and the same mode. Spectra that do not pair each get a SOF of their own, so each still reaches the archive as a single-arm product.

A spectrum needs these cards in its primary header: `TELESCOP`, `INSTRUME`, `OBJECT`, `RA`, `DEC`, `RADESYS`, `PROG_ID`, `OBID1`, `EXPTIME`, `TEXPTIME`, `MJD-OBS`, `MJD-END`, `NCOMBINE`, `PROV1`, `SPECSYS`, `FLUXCAL`, `SPEC_RES`, `ESO OBS ID` and `ESO TPL START`. To be joined, a spectrum also needs the table columns `WAVE`, `FLUX`, `ERR`, `QUAL`, `FLUX_COUNTS` and `ERR_COUNTS`.
