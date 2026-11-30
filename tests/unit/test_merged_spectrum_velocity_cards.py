"""Every SOXS merged spectrum records the velocity of its on-target frames and starts out topocentric (DY-2361).

The three places that write a merged spectrum header use ``with_merged_spectrum_cards``, so a standard star, a stare
frame spectrum and a nod cycle spectrum get the cards from it. Only the final science spectrum is shifted later.
"""

from __future__ import annotations

from typing import Any

import pytest
from astropy.io import fits

from soxspipe.commonutils.keyword_lookup import keyword_lookup
from soxspipe.commonutils.on_target_frames import on_target_frame
from soxspipe.commonutils.wavelength_keywords import with_merged_spectrum_cards

pytestmark = pytest.mark.unit

SOXS_SETTINGS = {"instrument": "soxs"}
XSH_SETTINGS = {"instrument": "xsh"}
EQUINOX_MJD = 61119.6
VELOCITY_CARDS = ("ESO QC VRAD BARYCOR", "ESO QC VRAD HELICOR")


def _frame() -> on_target_frame:
    return on_target_frame(
        sourceName="a.fits",
        name="a.fits",
        arcfile="a.fits",
        mjdObs=EQUINOX_MJD,
        exposureSeconds=600.0,
        obsId=None,
        progId=None,
        tplStart=None,
        targetRa=270.0,
        targetDec=-23.44,
    )


def test_a_soxs_merged_spectrum_header_is_topocentric_and_has_both_velocity_cards(log: Any) -> None:
    # ARRANGE
    kw = keyword_lookup(log=log, settings=SOXS_SETTINGS).get

    # ACT
    stamped = with_merged_spectrum_cards(fits.Header(), [_frame()], None, "VIS", kw, SOXS_SETTINGS, log)

    # ASSERT
    assert stamped["SPECSYS"] == "TOPOCENT"
    assert stamped["ESO QC VRAD BARYCOR"] == pytest.approx(29.8, abs=1.0)
    assert "ESO QC VRAD HELICOR" in stamped


def test_a_header_with_no_on_target_list_is_still_topocentric(log: Any) -> None:
    # ARRANGE
    kw = keyword_lookup(log=log, settings=SOXS_SETTINGS).get

    # ACT
    stamped = with_merged_spectrum_cards(fits.Header(), None, None, "VIS", kw, SOXS_SETTINGS, log)

    # ASSERT
    assert stamped["SPECSYS"] == "TOPOCENT"
    assert all(card not in stamped for card in VELOCITY_CARDS)


def test_an_x_shooter_merged_spectrum_header_gets_neither_card(log: Any) -> None:
    # ARRANGE: X-SHOOTER CODE PATHS STAY AS THEY ARE
    kw = keyword_lookup(log=log, settings=XSH_SETTINGS).get

    # ACT
    stamped = with_merged_spectrum_cards(fits.Header(), [_frame()], None, "VIS", kw, XSH_SETTINGS, log)

    # ASSERT
    assert "SPECSYS" not in stamped
    assert all(card not in stamped for card in VELOCITY_CARDS)
