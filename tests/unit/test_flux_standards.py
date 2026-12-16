"""A flux standard is identified by where the telescope pointed; the header names are only a check (DY-2736)."""

from __future__ import annotations

from pathlib import Path

import pytest
from astropy.io import fits
from astropy.table import Table

import soxspipe
from soxspipe.commonutils import keyword_lookup
from soxspipe.commonutils.flux_standards import FLUX_STANDARDS, identify_flux_standard, identify_standard_frames

pytestmark = pytest.mark.unit

CATALOGUE = ("WAVE", "GD71", "LTT3218", "GD153", "EG274", "LTT7987", "FEIGE110", "EG21")
EG21_POINTING = (47.63202, -68.60216)
TARGET_CARD = "ESO OBS TARG NAME"
BLOCK_CARD = "ESO OBS NAME"


def _identify(position: tuple[float, float], names: dict[str, str], catalogue: tuple[str, ...] = CATALOGUE):
    return identify_flux_standard(ra=position[0], dec=position[1], names=names, available=catalogue)


@pytest.mark.parametrize(
    ("position", "names", "star"),
    [
        (EG21_POINTING, {TARGET_CARD: "EG 21", BLOCK_CARD: "SOXS_EG21-STD_stare"}, "EG21"),
        (EG21_POINTING, {TARGET_CARD: "CPD-69  177", BLOCK_CARD: "EG21_7409"}, "EG21"),
        ((88.117229, 15.88365), {TARGET_CARD: "GD 71", "OBJECT": "STD,FLUX"}, "GD71"),
        ((130.376, -32.934), {TARGET_CARD: "CD-32 5613"}, "LTT3218"),
        ((194.26, 22.03), {TARGET_CARD: "GD-153"}, "GD153"),
        ((245.891, -39.230), {TARGET_CARD: "CD-38 10980"}, "EG274"),
        ((302.734, -30.220), {TARGET_CARD: "CD-30 17706"}, "LTT7987"),
        ((349.993, -5.166), {TARGET_CARD: "Feige_110", BLOCK_CARD: "Feige_110_6731"}, "FEIGE110"),
    ],
)
def test_returns_the_star_when_the_name_and_the_position_agree(position, names, star) -> None:
    assert _identify(position, names) == star


def test_fails_when_one_name_is_another_standard_even_if_a_second_name_is_right() -> None:
    """The 2026-01-10 frames: pointed at EG21, `OBS TARG NAME` GD 71, `OBS NAME` right."""
    names = {TARGET_CARD: "GD 71", "OBJECT": "STD,FLUX", BLOCK_CARD: "SOXS_EG21-STD_stare_nod"}

    with pytest.raises(ValueError, match="name and the position of the flux standard disagree") as error:
        _identify(EG21_POINTING, names)

    message = str(error.value)
    assert "EG21" in message
    assert "ESO OBS TARG NAME = 'GD 71' (GD71)" in message
    assert BLOCK_CARD not in message


def test_fails_when_no_catalogue_star_is_near_the_pointing() -> None:
    """The name alone does not select a star."""
    with pytest.raises(LookupError, match="No flux standard of the static calibration database is within") as error:
        _identify((10.0, -60.0), {TARGET_CARD: "GD 71"})

    assert "GD 71" in str(error.value)


@pytest.mark.parametrize(("offset", "isMatched"), [(0.09, True), (0.11, False)])
def test_the_match_radius_is_a_tenth_of_a_degree(offset: float, isMatched: bool) -> None:
    position = (FLUX_STANDARDS["EG21"].ra, FLUX_STANDARDS["EG21"].dec + offset)

    if isMatched:
        assert _identify(position, {}) == "EG21"
        return
    with pytest.raises(LookupError):
        _identify(position, {})


def test_the_separation_is_measured_on_the_sky() -> None:
    """0.2 deg of right ascension is 0.07 deg on the sky at the declination of EG21."""
    position = (FLUX_STANDARDS["EG21"].ra + 0.2, FLUX_STANDARDS["EG21"].dec)

    assert _identify(position, {}) == "EG21"


def test_a_star_without_a_reference_spectrum_is_not_matched() -> None:
    """The X-Shooter database has no EG21."""
    with pytest.raises(LookupError):
        _identify(EG21_POINTING, {TARGET_CARD: "EG21"}, tuple(star for star in CATALOGUE if star != "EG21"))


@pytest.mark.parametrize("name", ["STD,FLUX", "", "EG 210", "NOTGD71", "7GD71", "GD71abc", "EG274b"])
def test_a_name_that_is_no_known_standard_does_not_contradict_the_position(name: str) -> None:
    assert _identify(EG21_POINTING, {TARGET_CARD: name}) == "EG21"


@pytest.mark.parametrize(
    ("star", "name"),
    [
        ("EG21", "SOXS_EG21-STD_stare"),
        ("EG21", "EG21_7409"),
        ("FEIGE110", "Feige_110_6731"),
        ("EG274", "EG274_stare_nod"),
        ("GD71", "GD71_backup"),
        ("LTT7987", "CD-30 17706"),
    ],
)
def test_a_star_name_may_stand_between_separators(star: str, name: str) -> None:
    """The name is recognised: it agrees at its own star and disagrees at another."""
    other = FLUX_STANDARDS["GD153"]

    assert _identify((FLUX_STANDARDS[star].ra, FLUX_STANDARDS[star].dec), {TARGET_CARD: name}) == star
    with pytest.raises(ValueError, match=rf"= '{name}' \({star}\)"):
        _identify((other.ra, other.dec), {TARGET_CARD: name})


def test_a_name_that_mentions_a_second_standard_fails() -> None:
    """One card can name the right star and another one; only the other one is reported."""
    with pytest.raises(ValueError, match=r"ESO OBS NAME = 'EG21_GD71_backup' \(GD71\)"):
        _identify(EG21_POINTING, {BLOCK_CARD: "EG21_GD71_backup"})


@pytest.mark.parametrize("ra", [None, float("nan"), "unknown"])
def test_fails_when_the_header_has_no_usable_pointing(ra: object) -> None:
    with pytest.raises(ValueError, match="no usable RA and DEC"):
        _identify((ra, -68.6), {TARGET_CARD: "EG21"})


def _raw_header(position: tuple[float, float], name: str) -> dict[str, object]:
    return {"RA": position[0], "DEC": position[1], "OBS_TARG_NAME": name}


# THE CARDS AS THEY STAND IN TWO REAL X-SHOOTER FRAMES OF EG274: XSHOO.2019-08-30T23:08:09.921 (VIS) AND
# XSHOO.2019-08-30T23:12:34.328 (NIR)
XSH_EG274_CARDS = [
    """RA      =           245.891664          / 16:23:33.9 RA (J2000) pointing
DEC     =            -39.22876          / -39:13:43.5 DEC (J2000) pointing
OBJECT  = 'STD,FLUX'           / Original target.
HIERARCH ESO OBS TARG NAME   = 'EG274 V11.03' / OB target name
HIERARCH ESO OBS NAME        = 'EG274_nodding' / OB name""",
    """RA      =           245.890851          / 16:23:33.8 RA (J2000) pointing
DEC     =            -39.23000          / -39:13:47.9 DEC (J2000) pointing
OBJECT  = 'STD,FLUX'           / Original target.
HIERARCH ESO OBS TARG NAME   = 'EG274 V11.03' / OB target name
HIERARCH ESO OBS NAME        = 'EG274_nodding' / OB name""",
]


@pytest.mark.parametrize("cards", XSH_EG274_CARDS, ids=["vis", "nir"])
def test_identifies_a_real_xshooter_standard_through_the_xsh_keywords(cards: str, log: object) -> None:
    kw = keyword_lookup(log=log, settings={"instrument": "xsh"}).get
    header = fits.Header.fromstring(cards, sep="\n")
    xshCatalogue = tuple(star for star in CATALOGUE if star != "EG21")

    assert identify_standard_frames([header], kw, xshCatalogue) == "EG274"

    # THE SAME FRAME WITH ANOTHER STAR'S NAME IN ITS OB TARGET CARD
    header["ESO OBS TARG NAME"] = "GD71 V11.03"
    with pytest.raises(ValueError, match=r"pointed at EG274 .* ESO OBS TARG NAME = 'GD71 V11.03' \(GD71\)"):
        identify_standard_frames([header], kw, xshCatalogue)


def test_every_raw_frame_is_checked() -> None:
    good = _raw_header(EG21_POINTING, "EG 21")

    assert identify_standard_frames([good, good], str, CATALOGUE) == "EG21"
    with pytest.raises(ValueError, match="disagree"):
        identify_standard_frames([good, _raw_header(EG21_POINTING, "GD 71")], str, CATALOGUE)


def test_fails_when_the_raw_frames_point_at_different_standards() -> None:
    headers = [_raw_header(EG21_POINTING, "EG 21"), _raw_header((88.117, 15.884), "GD 71")]

    with pytest.raises(ValueError, match="must all point at one flux standard, but they give: EG21, GD71"):
        identify_standard_frames(headers, str, CATALOGUE)


def test_fails_when_there_is_no_raw_frame() -> None:
    with pytest.raises(ValueError, match="no frame"):
        identify_standard_frames([], str, CATALOGUE)


@pytest.mark.parametrize("instrument", ["soxs", "xsh"])
def test_every_shipped_reference_spectrum_has_a_position(instrument: str) -> None:
    """A spectrum without a position could never be matched."""
    path = Path(soxspipe.__file__).parent / "resources" / "static_calibrations" / instrument / "flux_standards.fits"
    with fits.open(path) as hdus:
        stars = {column.upper() for column in Table(hdus[1].data).colnames} - {"WAVE"}

    assert stars <= set(FLUX_STANDARDS)
