"""*identify a flux standard from where the telescope pointed, with the header names as a check (DY-2736)*

A wrong ``ESO OBS TARG NAME`` once gave a response from the reference spectrum of another star, and it passed QC. The
position selects the reference spectrum; a header name that is another flux standard stops the recipe.

This module imports nothing from a recipe.

Author
: David Young

Date Created
: December 16, 2026
"""

from __future__ import annotations

import math
import re
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass
from typing import Any

# THE LARGEST DISTANCE BETWEEN THE POINTING AND THE CATALOGUE POSITION (DEG). IT IS FAR ABOVE THE PROPER MOTION OF ANY
# STANDARD SINCE J2000 (LTT3218 MOVES 1.7 ARCSEC/YR) AND FAR BELOW THE DISTANCE BETWEEN TWO STANDARDS
MATCH_RADIUS_DEG = 0.1


@dataclass(frozen=True)
class flux_standard:
    """*the position and the header names of one flux standard*

    **Key Arguments:**

    - ``ra`` -- the right ascension (deg, ICRS, epoch J2000)
    - ``dec`` -- the declination (deg, ICRS, epoch J2000)
    - ``names`` -- the names that observers give the star. Spaces, hyphens, underscores and case are ignored
    """

    ra: float
    dec: float
    names: tuple[str, ...]


# KEYED BY THE UPPERCASE COLUMN NAME IN `flux_standards.fits`. POSITIONS: GAIA DR3 AS GIVEN BY SIMBAD, 2026-12-16
FLUX_STANDARDS = {
    "GD71": flux_standard(88.11508, 15.88701, ("GD71",)),
    "LTT3218": flux_standard(130.38512, -32.94248, ("LTT3218", "CD-32 5613")),
    "GD153": flux_standard(194.25968, 22.03129, ("GD153",)),
    "EG274": flux_standard(245.89099, -39.22949, ("EG274", "CD-38 10980")),
    "LTT7987": flux_standard(302.73687, -30.21851, ("LTT7987", "CD-30 17706")),
    "FEIGE110": flux_standard(349.99333, -5.16560, ("Feige110",)),
    "EG21": flux_standard(47.62925, -68.60094, ("EG21", "CPD-69 177")),
}


def identify_standard_frames(
    headers: Sequence[Mapping[str, Any]], kw: Callable[[str], str], available: Iterable[str]
) -> str:
    """*return the one flux standard that every raw frame of a standard-star observation pointed at*

    The merged spectrum cannot be used: its ``RA`` and ``DEC`` are the target position of the observation, not where
    the telescope pointed.

    **Key Arguments:**

    - ``headers`` -- the headers of the raw frames that contribute to the standard's extraction
    - ``kw`` -- the keyword lookup, mapping an alias such as ``OBS_TARG_NAME`` to the header keyword
    - ``available`` -- the uppercase column names of the reference-spectrum table

    **Return:**

    - ``star`` -- the column name of the star's reference spectrum

    Raises what ``identify_flux_standard`` raises for any frame, and a ``ValueError`` when there is no frame or the
    frames pointed at different stars.

    **Usage:**

    ```python
    from soxspipe.commonutils.flux_standards import identify_standard_frames
    star = identify_standard_frames([frame.header for frame in standardFrames], kw, ["WAVE", "EG21", "GD71"])
    ```
    """
    nameCards = (kw("OBS_TARG_NAME"), kw("OBJECT"), kw("OBS_NAME"))
    available = tuple(available)
    stars = {
        identify_flux_standard(
            ra=header.get(kw("RA")),
            dec=header.get(kw("DEC")),
            names={card: str(header[card]) for card in nameCards if card in header},
            available=available,
        )
        for header in headers
    }
    if len(stars) != 1:
        found = ", ".join(sorted(stars)) or "no frame"
        raise ValueError(f"The raw frames of the standard must all point at one flux standard, but they give: {found}")
    return stars.pop()


def identify_flux_standard(*, ra: Any, dec: Any, names: Mapping[str, str], available: Iterable[str]) -> str:
    """*return the flux standard at the telescope pointing*

    **Key Arguments:**

    - ``ra`` -- the ``RA`` card of a raw frame of the standard, where the telescope pointed (deg)
    - ``dec`` -- the ``DEC`` card of the same frame (deg)
    - ``names`` -- the value of each header card that can name the star, keyed by card
    - ``available`` -- the uppercase column names of the reference-spectrum table

    **Return:**

    - ``star`` -- the column name of the star's reference spectrum

    Raises a ``ValueError`` when the pointing is missing or a header name is another flux standard, and a
    ``LookupError`` when no star with a reference spectrum is within ``MATCH_RADIUS_DEG`` of the pointing.

    **Usage:**

    ```python
    from soxspipe.commonutils.flux_standards import identify_flux_standard
    star = identify_flux_standard(ra=47.632, dec=-68.602, names={"OBJECT": "EG 21"}, available=["WAVE", "EG21"])
    ```
    """
    pointing = _pointing(ra, dec)
    nameList = ", ".join(f"{card} = '{name}'" for card, name in names.items()) or "none"
    if pointing is None:
        raise ValueError(
            f"The flux standard cannot be identified: its header has no usable RA and DEC (RA = {ra}, DEC = {dec}). "
            f"The header names are: {nameList}"
        )

    separations = {
        star: _separation(pointing, (FLUX_STANDARDS[star].ra, FLUX_STANDARDS[star].dec))
        for star in available
        if star in FLUX_STANDARDS
    }
    position = f"RA = {pointing[0]:.4f}, DEC = {pointing[1]:.4f} deg"
    star = min(separations, key=separations.__getitem__, default=None)
    if star is None or separations[star] > MATCH_RADIUS_DEG:
        nearest = "" if star is None else f" The nearest is {star}, {separations[star]:.2f} deg away."
        raise LookupError(
            f"No flux standard of the static calibration database is within {MATCH_RADIUS_DEG} deg of the telescope "
            f"pointing ({position}).{nearest} The header names are: {nameList}. "
            f"The available standards are: {', '.join(separations)}"
        )

    contradictions = [
        f"{card} = '{name}' ({', '.join(others)})"
        for card, name in names.items()
        if (others := [named for named in _named_standards(name) if named != star])
    ]
    if contradictions:
        raise ValueError(
            f"The name and the position of the flux standard disagree: the telescope pointed at {star} ({position}), "
            f"but the header says {', '.join(contradictions)}. Correct the header of the raw frames or leave them out"
        )
    return star


def _pointing(ra: Any, dec: Any) -> tuple[float, float] | None:
    """*the pointing as finite floats, or None when a card is missing or is not a finite number*"""
    try:
        pointing = (float(ra), float(dec))
    except (TypeError, ValueError):
        return None
    return pointing if all(math.isfinite(value) for value in pointing) else None


def _separation(first: tuple[float, float], second: tuple[float, float]) -> float:
    """*the distance on the sky between two (RA, Dec) positions, all in degrees*"""
    from astropy.coordinates import angular_separation

    return math.degrees(angular_separation(*(math.radians(value) for value in (*first, *second))))


def _named_standards(headerName: str) -> list[str]:
    """*the flux standards that a header value names*"""
    return [
        star
        for star, standard in FLUX_STANDARDS.items()
        if any(_name_pattern(name).search(headerName) for name in standard.names)
    ]


def _name_pattern(name: str) -> re.Pattern[str]:
    """*a pattern for a star name with any separators, with no letter or digit next to it (not EG 210 or NOTGD71)*"""
    characters = re.sub(r"[\s_-]", "", name)
    return re.compile(r"(?<![^\W_])" + r"[\s_-]*".join(characters) + r"(?![^\W_])", re.IGNORECASE)
