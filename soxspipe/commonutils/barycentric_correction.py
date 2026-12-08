"""*the barycentric correction of a science spectrum (DY-2361)*

The final science spectrum of an observation has barycentric wavelengths. One velocity serves the whole product: the
astropy ``radial_velocity_correction`` at a fixed La Silla location, towards the target position, at the mean midpoint
of the on-target frames. The wavelengths are multiplied by ``1 + v / c`` after flux calibration, with no resampling
(ADR 0001).

The location is fixed so that the velocity does not depend on the headers of a frame. The ``ESO TEL GEO`` cards of a
frame are only a check on it. Astropy may not download Earth orientation data, so a reduction never depends on the
network. The orientation data that ship with astropy are out of date for a recent date. The error from that is about
0.03 m/s, which is accepted without a warning.

This module has no recipe in it. ``barycentric_correction`` holds the velocity that was applied, so the code that
writes the 2D spectrum can scale its wavelength axis by the same ``wavelengthFactor``.

Author
: David Young

Date Created
: November 29, 2026
"""

from __future__ import annotations

import copy
import logging
import os
import warnings
from collections.abc import Iterator, Sequence
from contextlib import contextmanager
from dataclasses import dataclass
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from collections.abc import Mapping
    from typing import Any

    from astropy.io.fits import Header

    from soxspipe.commonutils.on_target_frames import on_target_frame

SPEED_OF_LIGHT_KMS = 299792.458
SECONDS_PER_DAY = 86400.0
MODULE_LOGGER = logging.getLogger(__name__)

# THE NTT AT LA SILLA, AS ITS ESO TEL GEOLAT, GEOLON AND GEOELEV CARDS GIVE IT
LA_SILLA_LATITUDE_DEG = -29.2584
LA_SILLA_LONGITUDE_DEG = -70.7345
LA_SILLA_ELEVATION_M = 2377.0

# THE FRAME OF THE WAVELENGTHS: BARYCENTRIC AFTER THE CORRECTION, TOPOCENTRIC BEFORE IT AND IN EVERY PRODUCT THAT IS
# NOT CORRECTED. THE CARD NAMES ARE THE SAME AS IN ESO'S OWN X-SHOOTER PRODUCTS
SPECSYS_CARD = "SPECSYS"
BARYCENTRIC_FRAME = "BARYCENT"
TOPOCENTRIC_FRAME = "TOPOCENT"
SPECSYS_COMMENT = "Reference frame of the wavelengths"
SPECTRUM_EXTNAME = "SPECTRUM"
WAVE_COLUMN = "WAVE"
BARYCOR_CARD = "ESO QC VRAD BARYCOR"
HELICOR_CARD = "ESO QC VRAD HELICOR"

# THE CARDS THAT CHECK THE FIXED LOCATION: THE CARD, THE FIXED VALUE, THE DIFFERENCE THAT WARNS AND THE UNIT. A
# KILOMETRE OF LOCATION CHANGES THE VELOCITY BY LESS THAN 0.0005 KM/S, SO THESE ONLY CATCH A WRONG SITE
SITE_CHECKS = (
    ("ESO TEL GEOLAT", LA_SILLA_LATITUDE_DEG, 0.01, "deg"),
    ("ESO TEL GEOLON", LA_SILLA_LONGITUDE_DEG, 0.01, "deg"),
    ("ESO TEL GEOELEV", LA_SILLA_ELEVATION_M, 100.0, "m"),
)

# THE KIND OF CORRECTION THAT ASTROPY NAMES
BARYCENTRIC_KIND = "barycentric"
HELIOCENTRIC_KIND = "heliocentric"

# THE MESSAGES ASTROPY AND ERFA GIVE FOR A DATE THAT IS PAST ITS EARTH ORIENTATION DATA. THE ERROR IS ACCEPTED SILENTLY
IGNORED_WARNING_PATTERNS = ("Tried to get polar motions", ".*dubious year.*")


@dataclass(frozen=True)
class barycentric_correction:
    """The velocity of one product, as astropy gave it.

    **Key Arguments:**

    - ``barycentricKms`` -- the barycentric correction in km/s. It is positive when the observatory moves towards the
      target, so ``wavelength * (1 + v / c)`` is the wavelength in the barycentric frame
    - ``heliocentricKms`` -- the heliocentric correction in km/s, with the same sign
    - ``midpointMjd`` -- the mean midpoint (MJD, UTC) of the on-target frames that the velocity was computed at
    """

    barycentricKms: float
    heliocentricKms: float
    midpointMjd: float

    @property
    def wavelengthFactor(self) -> float:  # noqa: N802
        """*the factor that takes a topocentric wavelength to a barycentric one:* ``1 + v / c``"""
        return 1 + self.barycentricKms / SPEED_OF_LIGHT_KMS


@contextmanager
def _offline_earth_orientation() -> Iterator[None]:
    """*let astropy work out a velocity with no network and no warning about out-of-date orientation data*"""
    from astropy.utils import iers
    from astropy.utils.exceptions import AstropyWarning
    from erfa import ErfaWarning

    with (
        iers.conf.set_temp("auto_download", False),
        iers.conf.set_temp("auto_max_age", None),
        iers.conf.set_temp("iers_degraded_accuracy", "ignore"),
        warnings.catch_warnings(),
    ):
        for pattern in IGNORED_WARNING_PATTERNS:
            warnings.filterwarnings("ignore", message=pattern, category=AstropyWarning)
            warnings.filterwarnings("ignore", message=pattern, category=ErfaWarning)
        yield


def radial_velocity_corrections(raDeg: float, decDeg: float, mjd: float) -> barycentric_correction:
    """*the barycentric and heliocentric corrections at La Silla, towards a position, at one time*

    **Key Arguments:**

    - ``raDeg`` -- the right ascension of the target in degrees (J2000)
    - ``decDeg`` -- the declination of the target in degrees (J2000)
    - ``mjd`` -- the time (MJD, UTC)

    **Return:**

    - ``correction`` -- the ``barycentric_correction``

    **Usage:**

    ```python
    from soxspipe.commonutils.barycentric_correction import radial_velocity_corrections
    correction = radial_velocity_corrections(210.0, -30.0, 61119.6)
    wavelengthNm = wavelengthNm * correction.wavelengthFactor
    ```
    """
    from astropy import units as u
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time

    location = EarthLocation.from_geodetic(
        lon=LA_SILLA_LONGITUDE_DEG * u.deg, lat=LA_SILLA_LATITUDE_DEG * u.deg, height=LA_SILLA_ELEVATION_M * u.m
    )
    with _offline_earth_orientation():
        obstime = Time(mjd, format="mjd", scale="utc", location=location)
        target = SkyCoord(ra=raDeg * u.deg, dec=decDeg * u.deg, frame="icrs")
        barycentric = target.radial_velocity_correction(BARYCENTRIC_KIND, obstime=obstime)
        heliocentric = target.radial_velocity_correction(HELIOCENTRIC_KIND, obstime=obstime)
    return barycentric_correction(
        barycentricKms=float(barycentric.to_value(u.km / u.s)),
        heliocentricKms=float(heliocentric.to_value(u.km / u.s)),
        midpointMjd=float(mjd),
    )


def mean_midpoint_mjd(entries: Sequence[on_target_frame], log: logging.Logger | None = None) -> float | None:
    """*the mean of the midpoints of the on-target frames (MJD, UTC)*

    The midpoint of a frame is its ``MJD-OBS`` plus half of its time on target. A frame with no readable start or time
    on target has no midpoint, so it is left out, with one warning that names it.

    **Key Arguments:**

    - ``entries`` -- the on-target list (``on_target_frame``)
    - ``log`` -- logger. Default *None*, which uses the module logger

    **Return:**

    - ``midpointMjd`` -- the mean midpoint, or *None* when no frame has one

    **Usage:**

    ```python
    from soxspipe.commonutils.barycentric_correction import mean_midpoint_mjd
    midpointMjd = mean_midpoint_mjd(self.onTargetFrames, self.log)
    ```
    """
    log = log or MODULE_LOGGER
    timed = [entry for entry in entries if entry.mjdObs is not None and entry.exposureSeconds is not None]
    untimed = [entry.name for entry in entries if entry.mjdObs is None or entry.exposureSeconds is None]
    if not timed:
        log.warning("No on-target frame has a readable time, so the barycentric correction cannot be computed.")
        return None
    if untimed:
        log.warning(
            f"{', '.join(untimed)} has no readable start or time on target, so the barycentric correction leaves "
            "it out of the mean time."
        )
    midpoints = [entry.mjdObs + entry.exposureSeconds / 2 / SECONDS_PER_DAY for entry in timed]
    return sum(midpoints) / len(midpoints)


def correction_for_frames(
    entries: Sequence[on_target_frame] | None, log: logging.Logger | None = None
) -> barycentric_correction | None:
    """*the barycentric correction of a product: one velocity for its on-target frames*

    The position is that of the earliest frame that has one (see ``first_target_position``), and the time is the mean
    midpoint of the frames. A product with no position or no readable time gets no correction, and a warning says why:
    its wavelengths stay topocentric.

    **Key Arguments:**

    - ``entries`` -- the on-target list (``on_target_frame``), or *None*
    - ``log`` -- logger. Default *None*, which uses the module logger

    **Return:**

    - ``correction`` -- the ``barycentric_correction``, or *None* when it cannot be computed. A missing or empty list
      gives *None* without a warning

    **Usage:**

    ```python
    from soxspipe.commonutils.barycentric_correction import correction_for_frames
    correction = correction_for_frames(self.onTargetFrames, self.log)
    ```
    """
    from soxspipe.commonutils.target_position import first_target_position

    log = log or MODULE_LOGGER
    if not entries:
        return None
    position = first_target_position(entries)
    if position is None:
        log.warning(
            "The on-target frames give no target position, so the spectrum keeps its topocentric wavelengths "
            "(SPECSYS TOPOCENT) and has no barycentric correction."
        )
    midpointMjd = mean_midpoint_mjd(entries, log)
    if position is None or midpointMjd is None:
        return None
    return radial_velocity_corrections(*position, midpointMjd)


def velocity_cards(correction: barycentric_correction) -> list[tuple[str, float, str | None]]:
    """*the* ``ESO QC VRAD BARYCOR`` *and* ``ESO QC VRAD HELICOR`` *cards of a correction*

    **Key Arguments:**

    - ``correction`` -- the ``barycentric_correction``

    **Return:**

    - ``cards`` -- ``(keyword, value, comment)`` tuples, in km/s

    **Usage:**

    ```python
    for keyword, value, comment in velocity_cards(correction):
        set_header_card(header, keyword, value, comment)
    ```
    """
    from soxspipe.commonutils.phase3 import fit_card_comment

    cards = [
        (BARYCOR_CARD, correction.barycentricKms, "[km/s] Barycentric correction"),
        (HELICOR_CARD, correction.heliocentricKms, "[km/s] Heliocentric correction"),
    ]
    # A FULL-PRECISION VELOCITY LEAVES LITTLE ROOM IN A HIERARCH CARD, SO THE COMMENT IS CUT TO WHAT FITS
    return [(keyword, value, fit_card_comment(keyword, value, comment)) for keyword, value, comment in cards]


def with_velocity_cards(
    header: Header, entries: Sequence[on_target_frame] | None, log: logging.Logger | None = None
) -> Header:
    """*give a merged spectrum header its velocity cards and the topocentric frame, on a copy*

    Every merged spectrum records the velocity of its on-target frames (``ESO QC VRAD BARYCOR`` and ``HELICOR``), and
    every one starts as topocentric (``SPECSYS = 'TOPOCENT'``). Only the final science spectrum is shifted, after
    flux calibration (see ``apply_barycentric_correction``). The cards of an earlier stamp go first. A list that gives
    no correction leaves the spectrum topocentric with no velocity cards.

    **Key Arguments:**

    - ``header`` -- the header to stamp. It is not changed
    - ``entries`` -- the on-target list (``on_target_frame``), or *None*
    - ``log`` -- logger. Default *None*, which uses the module logger

    **Return:**

    - ``stamped`` -- a stamped copy of ``header``

    **Usage:**

    ```python
    from soxspipe.commonutils.barycentric_correction import with_velocity_cards
    header = with_velocity_cards(header, self.onTargetFrames, self.log)
    ```
    """
    from soxspipe.commonutils.fits_headers import set_header_card

    stamped = copy.deepcopy(header)
    for keyword in (SPECSYS_CARD, BARYCOR_CARD, HELICOR_CARD):
        stamped.pop(keyword, None)
    set_header_card(stamped, SPECSYS_CARD, TOPOCENTRIC_FRAME, SPECSYS_COMMENT)
    correction = correction_for_frames(entries, log)
    if correction is not None:
        for keyword, value, comment in velocity_cards(correction):
            set_header_card(stamped, keyword, value, comment)
    return stamped


def with_soxs_velocity_cards(
    header: Header,
    entries: Sequence[on_target_frame] | None,
    settings: Mapping[str, Any],
    log: logging.Logger | None = None,
) -> Header:
    """*give a SOXS merged spectrum header the topocentric frame and the velocity of its frames, on a copy*

    Every merged spectrum has ``SPECSYS`` and the velocity cards, the not-flattened spectrum of a standard star too
    (rule DY-2303, code DY-2361). An X-Shooter header gets an unchanged copy, because its code paths do not change. See
    ``with_velocity_cards``.

    **Key Arguments:**

    - ``header`` -- the header to stamp. It is not changed
    - ``entries`` -- the on-target list of the spectrum, or None
    - ``settings`` -- the settings dictionary
    - ``log`` -- logger. Default *None*

    **Return:**

    - ``stamped`` -- a stamped copy of ``header``

    **Usage:**

    ```python
    from soxspipe.commonutils.barycentric_correction import with_soxs_velocity_cards
    header = with_soxs_velocity_cards(header, self.onTargetFrames, self.settings, self.log)
    ```
    """
    from soxspipe.commonutils.instrument_identifier import SOXS_INSTRUMENT, settings_instrument

    if settings_instrument(settings) != SOXS_INSTRUMENT:
        return copy.deepcopy(header)
    return with_velocity_cards(header, entries, log)


def apply_barycentric_correction(
    filePath: str | os.PathLike[str],
    entries: Sequence[on_target_frame] | None,
    log: logging.Logger | None = None,
) -> barycentric_correction | None:
    """*shift the wavelengths of a written merged spectrum to the barycentric frame*

    ``WAVE`` is multiplied by ``1 + v / c``, with no resampling. The file is rewritten in place, atomically, with the
    primary header ``SPECSYS = 'BARYCENT'`` and the velocity cards of the correction that was applied. Every other
    column and card stays as it was. Call this after flux calibration, which measures the response and the extinction on
    the observed wavelengths, and before anything reads the wavelengths of the final spectrum.

    A list that gives no correction (see ``correction_for_frames``) leaves the file untouched and topocentric.

    **Key Arguments:**

    - ``filePath`` -- the path to the merged spectrum (``<SOF stem>_SPECTRUM.fits``)
    - ``entries`` -- the on-target list (``on_target_frame``) of the spectrum
    - ``log`` -- logger. Default *None*, which uses the module logger

    **Return:**

    - ``correction`` -- the ``barycentric_correction`` that was applied, or *None* when the file is unchanged. Its
      ``wavelengthFactor`` scales the wavelength axis of the 2D spectrum

    **Raises:**

    - ``ValueError`` -- when the file is barycentric already, because a second shift would move every wavelength twice

    **Usage:**

    ```python
    from soxspipe.commonutils.barycentric_correction import apply_barycentric_correction
    correction = apply_barycentric_correction(filePath, self.onTargetFrames, self.log)
    ```
    """
    from astropy.io import fits

    from soxspipe.commonutils.atomic_fits import write_hdulist_atomically
    from soxspipe.commonutils.fits_headers import set_header_card

    log = log or MODULE_LOGGER
    correction = correction_for_frames(entries, log)
    if correction is None:
        return None
    with fits.open(filePath, memmap=False) as hdus:
        primary = hdus[0].header
        if primary.get(SPECSYS_CARD) == BARYCENTRIC_FRAME:
            raise ValueError(
                f"{filePath} is already barycentric (SPECSYS = '{BARYCENTRIC_FRAME}'), so it is not shifted again."
            )
        table = hdus[SPECTRUM_EXTNAME]
        table.data[WAVE_COLUMN] = table.data[WAVE_COLUMN] * correction.wavelengthFactor
        check_site_against_header(primary, log)
        set_header_card(primary, SPECSYS_CARD, BARYCENTRIC_FRAME, SPECSYS_COMMENT)
        for keyword, value, comment in velocity_cards(correction):
            set_header_card(primary, keyword, value, comment)
        write_hdulist_atomically(hdus, filePath, checksum=True, overwrite=True)
    return correction


def check_site_against_header(header: Header, log: logging.Logger | None = None) -> None:
    """*warn when the* ``ESO TEL GEO`` *cards of a header differ from the fixed La Silla location*

    The velocity always uses the fixed location. The cards of a frame are only a check on it, so a card that is not
    there gives no warning, and a card that is there but far from the fixed location gives one that names it.

    A card that is not a number gives a warning that names it. The check never raises.

    **Key Arguments:**

    - ``header`` -- the header of a frame or of a merged spectrum
    - ``log`` -- logger. Default *None*, which uses the module logger

    **Usage:**

    ```python
    from soxspipe.commonutils.barycentric_correction import check_site_against_header
    check_site_against_header(fits.getheader(filePath), self.log)
    ```
    """
    log = log or MODULE_LOGGER
    for keyword, fixed, tolerance, unit in SITE_CHECKS:
        value = header.get(keyword)
        if value is None:
            continue
        try:
            difference = abs(float(value) - fixed)
        except (TypeError, ValueError):
            log.warning(
                f"{keyword} is {value!r}, which is not a number, so it cannot check the fixed La Silla location. "
                "The correction does not use the card."
            )
            continue
        if difference > tolerance:
            log.warning(
                f"{keyword} is {value} {unit}, which is not the fixed La Silla location ({fixed} {unit}) the "
                "barycentric correction uses. The correction does not use the card."
            )
