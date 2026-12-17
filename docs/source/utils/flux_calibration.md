# flux_calibration

The [`flux_calibration`](#soxspipe.commonutils.flux_calibration) utility flux calibrates a scientific spectrum by applying the response function computed by the [`response_function`](#soxspipe.commonutils.response_function) utility.

:::{figure-md} flux_calibration_util
![](flux_calibration.png){width=600px}

The algorithm used flux to calibrate a scientific spectrum by applying a response function.
:::

In detail, the airmass is the mean airmass of every raw frame that contributes to the spectrum: all frames of a stare stack, the A and B frames of a nod, and the ON frames of an offset. Each frame contributes the average of `ESO TEL AIRM START` and `ESO TEL AIRM END`, and frames are weighted by their exposure time: `ESO DET SEQ1 EXPTIME` when a SOXS frame has it, `ESO DET DIT` times `ESO DET NDIT` for an X-Shooter NIR frame, and `EXPTIME` otherwise. A frame that lacks one of the two airmass keywords uses the other, with a warning. The value used is written to the `ESO PRO AIRM MEAN` card of the flux-calibrated product.
Then, the utility loads the extinction curve (a table with wavelength and extinction coefficient $mag_{airmass}$) and rescales it to the airmass calculated before. The extinction curve is then interpolated on a finer grid, which is suitable for application to the extracted scientific spectrum using a linear interpolation schema. The curve covers 310 to 900 nm. Outside this range the end values are held: below 310 nm the first value, and above 900 nm the last value (about 0.01 $mag_{airmass}$), so spectra above 900 nm are not blanked.

The extracted scientific spectrum is then corrected for airmass for each wavelength as follows:

$$
fluxCorrected_{\lambda} = fluxObserved_{\lambda} \times 10^{AM \times mag_{airmass}}
$$

Then, the flat-fielded `FLUX_COUNTS` value for each wavelength is divided by the detector binning along the dispersion axis (`ESO DET BINY` on the VIS arm; the NIR arm is not binned) and by the exposure time reported in the `EXPTIME` keyword. Every frame that contributes to the spectrum (the frames listed above for the airmass) must have this same exposure time, to within 0.001 s, because the counts of the combined spectrum are per single exposure. If the exposure times differ, the recipe stops with an error that names each frame and its exposure time. On the NIR arm, `EXPTIME` is one DIT. At this stage, the 1D spectrum of the scientific object has units of electrons $s^{-1}$ per unbinned pixel. It is not divided by the dispersion of the spectrograph, because the flat-fielding has already done that. The response product must carry the card `ESO PRO RESP BASIS = PER_UNBINNED_PIXEL` (see [`response_function`](../utils/response_function.md)); a response product without it is refused. To finalize the flux calibration, the utility loads the FITS table that contains the fit parameters for the response function given in input to compute the flux calibrated spectrum for each wavelength, applying the formula

$$
F(\lambda) = \frac{C(\lambda)}{S(\lambda)}
$$

where $F(\lambda)$ is the desired 1D scientific spectrum flux calibrated in $erg$ $cm^{-2}$ $s^{-1}$ ${A^{-1}}$, $C(\lambda)$ is the scientific spectrum in counts and $S(\lambda)$ is the response function.

The utility writes the calibrated spectrum to `<SOF stem>_SPECTRUM.fits`, in place of the counts spectrum. The table has the columns `WAVE`, `FLUX` and `ERR`, then `BGFLUX` (a SOXS stare spectrum only: the sky summed over the extraction aperture, passed through the same factors as `FLUX`), then the columns of the counts spectrum: `FLUX_COUNTS`, `ERR_COUNTS`, `SKY_COUNTS` (when the spectrum has a sky model) and `SNR`. When the spectrum has `FLUX_BOXCAR_COUNTS`, the table also has `FLUX_BOXCAR` and `FLUX_BOXCAR_COUNTS` after all these columns (see [The robust boxcar columns](horne_extraction.md#the-robust-boxcar-columns)). A spectrum that has `BGFLUX` also has `BGFLUX_COUNTS` as its last column: the same sky sum in electrons, not divided by the binning and not calibrated, so it has the same basis as `FLUX_COUNTS`. A bin with no data has 0 in it. `ERR_COUNTS` is the statistical error of `FLUX_COUNTS`, in electrons. `ERR` is `ERR_COUNTS` multiplied by exactly the same factors as `FLUX`: the binning, the exposure time, the extinction and the response. The sky is not calibrated. When the spectrum has a `QUAL` column, the calibrated table carries it after `SNR`, and a bin with `QUAL_NO_DATA` (no data) keeps `FLUX` and `ERR` at 0, also outside the response range. The flux calibration has no step that weights by 1/σ². It multiplies bin by bin, so a `QUAL_NO_DATA` bin is kept at `FLUX` = `ERR` = 0 and is not left out of a weighted sum. The weights of the response fit in `response_fit.py` come from the MAD of the ratio, not from `ERR`. An X-Shooter spectrum keeps its older columns `FLUX_CALIBRATED`, `ERR_CALIBRATED` and `VARIANCE`.


<!-- ### Utility API


:::{autodoc2-object} soxspipe.commonutils.flux_calibration.flux_calibration
:::
 -->
