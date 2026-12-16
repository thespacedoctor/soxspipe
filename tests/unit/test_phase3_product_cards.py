"""The header cards that make a merged spectrum a Phase 3 product: the ones no earlier writer sets (DY-2372)."""

from __future__ import annotations

import pytest
from astropy.io.fits import Header

from soxspipe.commonutils.keyword_lookup import keyword_lookup
from soxspipe.commonutils.phase3_product_cards import (
    extension_cards,
    primary_cards,
    product_title,
    single_arm_cards,
)
from soxspipe.commonutils.phase3_spectrum import phase3_spectrum_projection
from tests.factories.join_spectra import VIS_STEP_KMS, calibrated_arm_spectrum
from tests.factories.joined_keywords import VIS_EXPTIME_S, arm_product_header

pytestmark = pytest.mark.unit


@pytest.fixture(name="kw")
def _kw(log: object):
    return keyword_lookup(log=log, settings={"instrument": "soxs"}).get


@pytest.fixture(name="projection")
def _projection():
    return phase3_spectrum_projection(calibrated_arm_spectrum(700.0, 720.0, VIS_STEP_KMS), True, fluxErr=11.0)


def _values(cards: list[tuple[str, object, str | None]]) -> dict[str, object]:
    return {keyword: value for keyword, value, _ in cards}


@pytest.mark.parametrize(
    ("mode", "technique"),
    [("STARE", "ECHELLE,SLIT,STARE"), ("NOD", "ECHELLE,SLIT,NODDING"), ("OFFSET", "ECHELLE,SLIT,OFFSET")],
)
def test_the_primary_cards_name_the_category_the_technique_of_the_mode_and_a_spectrum_that_is_not_normalised(
    mode: str, technique: str
) -> None:
    # ACT
    values = _values(primary_cards(mode))

    # ASSERT
    assert values == {"PRODCATG": "SCIENCE.SPECTRUM", "OBSTECH": technique, "CONTNORM": False}


def test_the_extension_cards_repeat_the_target_and_give_the_publisher_title_and_spectral_range(projection) -> None:
    # ARRANGE
    header = arm_product_header("VIS")
    cards = {keyword: value for keyword, value, _ in projection.cards}

    # ACT
    values = _values(extension_cards(header, projection, "SYNTHETIC TARGET SOXS UV-VIS spectrum"))

    # ASSERT
    assert values["OBJECT"] == "SYNTHETIC TARGET"
    assert (values["RA"], values["DEC"]) == (150.1, -27.5)
    assert values["VOPUB"] == "ESO/SAF"
    assert values["TITLE"] == "SYNTHETIC TARGET SOXS UV-VIS spectrum"
    assert values["SPEC_VAL"] == pytest.approx((cards["WAVELMIN"] + cards["WAVELMAX"]) / 2)
    assert values["SPEC_BW"] == pytest.approx(cards["WAVELMAX"] - cards["WAVELMIN"])


def test_the_single_arm_cards_give_the_slit_in_degrees_the_elapsed_time_and_the_mid_time(
    kw: object,
) -> None:
    # ARRANGE
    header = arm_product_header("VIS")

    # ACT
    values = _values(single_arm_cards(header, kw, "VIS"))

    # ASSERT
    assert values["APERTURE"] == pytest.approx(1.0 / 3600.0, rel=1e-12)
    assert values["TELAPSE"] == pytest.approx(VIS_EXPTIME_S, abs=1e-3)
    assert values["TMID"] == pytest.approx(header["MJD-OBS"] + VIS_EXPTIME_S / 2 / 86400.0, abs=1e-9)


def test_the_title_holds_the_object_the_arms_and_the_start_of_the_first_frame() -> None:
    # ACT
    title = product_title("V V818 Sco", "UV-VIS+NIR", "20250513T040815")

    # ASSERT
    assert title == "V V818 Sco SOXS UV-VIS+NIR spectrum 2025-05-13T04:08:15"


def test_a_header_with_no_object_gives_no_extension_cards(projection) -> None:
    # ARRANGE
    header = Header()

    # ACT / ASSERT
    with pytest.raises(KeyError, match="OBJECT"):
        extension_cards(header, projection, "title")
