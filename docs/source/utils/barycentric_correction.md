# barycentric_correction

The [`barycentric_correction`](#soxspipe.commonutils.barycentric_correction) utility moves the wavelengths of the final science spectrum from the frame of the telescope (topocentric) to the frame of the Solar System barycentre. The correction takes the Earth's motion out of the wavelengths. It is up to 30.4 km/s, which is about half of one SOXS resolution element.

## What is corrected

Only the final science spectrum of an observation is corrected. The `SPECSYS` card of that spectrum is `BARYCENT`. These spectra keep their telescope wavelengths and have `SPECSYS = 'TOPOCENT'`:

- standard stars, because the response function is the calibration (see [`response_function`](../utils/response_function.md))
- the `_F<n>` spectra of single stare frames
- the `_CYCLES` spectra of the nod and offset inspection pass

X-Shooter spectra do not change.

## How the velocity is found

The utility finds one velocity for each product, with the astropy `radial_velocity_correction` function:

1. The location is fixed to La Silla (latitude -29.2584 deg, longitude -70.7345 deg, height 2377 m). The `ESO TEL GEOLAT`, `GEOLON` and `GEOELEV` cards of the frames are only a check: a card that is not within 0.01 deg (100 m for the height) of the fixed location gives a warning.
2. The time is the mean of the midpoints of the on-target frames. The midpoint of a frame is its `MJD-OBS` plus half of its time on target.
3. The position is the target position (`RA` and `DEC`) of the earliest on-target frame that has one. It is never the pointing of the telescope.

Astropy does not download Earth orientation data, so a reduction never needs the network. For a recent date, the data that come with astropy are out of date. This changes the velocity by about 0.03 m/s. The utility accepts this and gives no warning.

## What the recipe does

The recipe applies the correction after flux calibration. The response function and the extinction correction are measured on the telescope wavelengths, so they stay valid. The utility multiplies every `WAVE` value by

$$
1 + \frac{v}{c}
$$

where $v$ is the barycentric correction and $c$ is the speed of light. The utility does not resample the spectrum. The `FLUX`, `ERR` and count columns do not change. The ASCII spectrum and the QC plots of the recipe show the corrected wavelengths.

A spectrum with no target position or no readable frame time stays topocentric, and the recipe log has a warning.

## Header cards

Every merged spectrum has these cards, also the spectra that stay topocentric:

| Card | Description | Unit |
| ---- | ----------- | ---- |
| `SPECSYS` | `BARYCENT` after the correction, `TOPOCENT` before it and for spectra that are not corrected | |
| `ESO QC VRAD BARYCOR` | Barycentric correction at the mean time of the on-target frames | km/s |
| `ESO QC VRAD HELICOR` | Heliocentric correction at the same time | km/s |

The `soxspipe check-phase3` command fails a `_ph3` product that is not `BARYCENT`. It also fails a velocity card that is not a number or is over 31 km/s in size, and it warns when a barycentric product has no `ESO QC VRAD BARYCOR`.

## Use in the 2D spectrum

The recipe keeps the correction it applied in `barycentricCorrection`. Its `wavelengthFactor` is $1 + v/c$. The 2D spectrum code scales `CRVAL1` and `CDELT1` by this factor, so the 1D and the 2D wavelengths agree.

<!-- ### Utility API


:::{autodoc2-object} soxspipe.commonutils.barycentric_correction
:::
 -->
