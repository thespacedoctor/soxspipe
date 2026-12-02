# Wavelengths are in air

This page tells you which wavelength convention the soxspipe products use. Read it before you compare soxspipe wavelengths or redshifts with a line catalogue.

## The convention

All soxspipe wavelengths are in standard dry air, not in vacuum. The arc-lamp line tables, the line atlases and the sky-line lists that calibrate the wavelength solution are in air, and soxspipe does not convert between air and vacuum. Each product therefore gives its wavelengths in air:

- FITS products give wavelengths in nm.
- ASCII spectra (`.txt`) give wavelengths in Å.
- A barycentric-corrected spectrum (`SPECSYS = 'BARYCENT'`) is still in air. The correction moves each wavelength to the barycentric frame, but it does not convert it to vacuum.

If you compare soxspipe wavelengths with a vacuum catalogue, convert one of the two first. The difference between air and vacuum wavelengths is about 0.22 nm at 800 nm, which is about 80 km/s.

## How each product records it

- **FITS tables.** Each wavelength column (for example `WAVE` in a spectrum or a response curve, `wavelengthMean` in the extracted orders table, and `wavelength` in the dispersion-solution line tables) has the card `TUCDn = 'em.wl;obs.atmos'`. A UCD (Unified Content Descriptor) is a short code that says what a column holds, and `em.wl;obs.atmos` is the UCD that the ESO Science Data Products standard gives for an air wavelength. The Phase 3 `_ph3` spectrum uses the same card.
- **2D spectra.** The wavelength axis of a rectified 2D spectrum has `CTYPE1 = 'AWAV-LOG'`. `AWAV` is the name that the FITS WCS (World Coordinate System, the FITS standard for the axes of an image) gives an air wavelength axis.
- **ASCII spectra.** The first line of the file is the comment `# WAVE is the wavelength in air (standard dry air), in Angstrom`. Readers such as astropy `ascii` skip this line.
- **Products with no wavelength column.** Products such as the dispersion-solution coefficient table and the order table have no wavelength column, so they carry no card. The wavelengths that they give, when you evaluate them, are in air too.
