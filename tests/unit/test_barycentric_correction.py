"""Unit tests for the barycentric correction of a science spectrum (DY-2361).

The velocity is checked against the motion of the Earth, worked out by hand: on the March equinox the Earth moves
towards the point of the ecliptic at 270 deg of ecliptic longitude at about 29.8 km/s. The tests never compare the
result with a second call to astropy.
"""

from __future__ import annotations

import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table
from astropy.utils import iers

from soxspipe.commonutils.barycentric_correction import (
    SECONDS_PER_DAY,
    SPEED_OF_LIGHT_KMS,
    apply_barycentric_correction,
    check_site_against_header,
    correction_for_frames,
    mean_midpoint_mjd,
    radial_velocity_corrections,
    with_velocity_cards,
)
from soxspipe.commonutils.fits_headers import hierarch
from soxspipe.commonutils.on_target_frames import on_target_frame
from soxspipe.commonutils.phase3 import PER_ARM_MODE, write_fits_table_to_disk
from tests.factories.settings import pipeline_settings

pytestmark = pytest.mark.unit

# THE MARCH EQUINOX OF 2026 (MARCH 20, 14:46 UT). THE EARTH'S ORBITAL SPEED IS THEN ABOUT 29.8 KM/S
EQUINOX_MJD = 61119.6
ORBITAL_SPEED_KMS = 29.8
# THE EARTH'S ROTATION AT LA SILLA GIVES UP TO 0.4 KM/S AND THE ECCENTRICITY OF THE ORBIT ABOUT 0.5 KM/S
HAND_CALCULATION_TOLERANCE_KMS = 1.0
# ECLIPTIC LONGITUDE 270 DEG IS RA 18 H, DEC -23.44 DEG. 90 DEG IS RA 6 H, DEC +23.44 DEG. THE ECLIPTIC NORTH POLE IS
# RA 18 H, DEC +66.56 DEG
TOWARDS_THE_EARTH_MOTION = (270.0, -23.44)
AWAY_FROM_THE_EARTH_MOTION = (90.0, 23.44)
ECLIPTIC_NORTH_POLE = (270.0, 66.56)
# THE SUN MOVES ABOUT THE BARYCENTRE AT UP TO 15 M/S, SO THE TWO CORRECTIONS DIFFER BY LESS THAN THIS
HELIOCENTRIC_GAP_LIMIT_KMS = 0.05
# A DATE BEYOND THE EARTH ORIENTATION DATA THAT SHIPS WITH ASTROPY
FUTURE_MJD = 65000.3


def test_a_target_the_earth_moves_towards_has_the_orbital_speed_as_a_positive_correction() -> None:
    # ACT
    correction = radial_velocity_corrections(*TOWARDS_THE_EARTH_MOTION, EQUINOX_MJD)

    # ASSERT
    assert correction.barycentricKms == pytest.approx(ORBITAL_SPEED_KMS, abs=HAND_CALCULATION_TOLERANCE_KMS)


def test_a_target_the_earth_moves_away_from_has_the_orbital_speed_as_a_negative_correction() -> None:
    # ACT
    correction = radial_velocity_corrections(*AWAY_FROM_THE_EARTH_MOTION, EQUINOX_MJD)

    # ASSERT
    assert correction.barycentricKms == pytest.approx(-ORBITAL_SPEED_KMS, abs=HAND_CALCULATION_TOLERANCE_KMS)


def test_a_target_at_the_ecliptic_pole_has_almost_no_correction() -> None:
    # ACT
    correction = radial_velocity_corrections(*ECLIPTIC_NORTH_POLE, EQUINOX_MJD)

    # ASSERT
    assert abs(correction.barycentricKms) < HAND_CALCULATION_TOLERANCE_KMS


def test_the_heliocentric_correction_is_within_a_few_m_s_of_the_barycentric_one() -> None:
    # ACT
    correction = radial_velocity_corrections(*TOWARDS_THE_EARTH_MOTION, EQUINOX_MJD)

    # ASSERT
    assert abs(correction.barycentricKms - correction.heliocentricKms) < HELIOCENTRIC_GAP_LIMIT_KMS
    assert correction.barycentricKms != correction.heliocentricKms


def test_the_wavelength_factor_is_one_plus_the_barycentric_velocity_over_c() -> None:
    # ACT
    correction = radial_velocity_corrections(*TOWARDS_THE_EARTH_MOTION, EQUINOX_MJD)

    # ASSERT
    assert correction.wavelengthFactor == pytest.approx(1 + correction.barycentricKms / SPEED_OF_LIGHT_KMS, abs=1e-15)
    assert correction.wavelengthFactor > 1


def test_the_correction_records_the_time_it_was_computed_at() -> None:
    # ACT
    correction = radial_velocity_corrections(*TOWARDS_THE_EARTH_MOTION, EQUINOX_MJD)

    # ASSERT
    assert correction.midpointMjd == EQUINOX_MJD


def test_a_date_beyond_the_earth_orientation_data_gives_a_correction_and_no_warning() -> None:
    # ARRANGE / ACT
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        correction = radial_velocity_corrections(*TOWARDS_THE_EARTH_MOTION, FUTURE_MJD)

    # ASSERT: THE TEST SUITE DENIES THE NETWORK, SO A DOWNLOAD ATTEMPT WOULD HAVE FAILED THE CALL
    assert abs(correction.barycentricKms) < ORBITAL_SPEED_KMS + HAND_CALCULATION_TOLERANCE_KMS
    assert [str(warning.message) for warning in caught] == []


def test_the_astropy_earth_orientation_settings_are_restored_afterwards() -> None:
    # ARRANGE
    before = (iers.conf.auto_download, iers.conf.auto_max_age, iers.conf.iers_degraded_accuracy)

    # ACT
    radial_velocity_corrections(*TOWARDS_THE_EARTH_MOTION, FUTURE_MJD)

    # ASSERT
    assert (iers.conf.auto_download, iers.conf.auto_max_age, iers.conf.iers_degraded_accuracy) == before


# THE ON-TARGET FRAMES A CORRECTION IS COMPUTED FROM


def _frame(
    name: str,
    mjd: float | None = EQUINOX_MJD,
    seconds: float | None = 600.0,
    ra: float | None = 270.0,
    dec: float | None = -23.44,
) -> on_target_frame:
    return on_target_frame(
        sourceName=name,
        name=name,
        arcfile=name,
        mjdObs=mjd,
        exposureSeconds=seconds,
        obsId=None,
        progId=None,
        tplStart=None,
        targetRa=ra,
        targetDec=dec,
    )


def _warnings(log: Any) -> list[str]:
    return [message for level, message in log.messages if level == "warning"]


def test_the_midpoint_is_the_mean_of_the_frame_midpoints() -> None:
    # ARRANGE: MIDPOINTS AT +0.5 H AND +2.5 H AFTER THE FIRST START
    frames = [_frame("a.fits", 61000.0, 3600.0), _frame("b.fits", 61000.0 + 2 / 24, 3600.0)]

    # ACT
    midpoint = mean_midpoint_mjd(frames, log=None)

    # ASSERT
    assert midpoint == pytest.approx(61000.0 + 1.5 / 24, abs=1e-9)


def test_a_frame_with_no_readable_time_is_left_out_of_the_midpoint_with_a_warning(log: Any) -> None:
    # ARRANGE
    frames = [_frame("a.fits", 61000.0, 3600.0), _frame("b.fits", None, 3600.0), _frame("c.fits", 61001.0, None)]

    # ACT
    midpoint = mean_midpoint_mjd(frames, log)

    # ASSERT
    assert midpoint == pytest.approx(61000.0 + 0.5 / 24, abs=1e-9)
    assert any("b.fits" in message and "c.fits" in message for message in _warnings(log))


def test_no_frame_with_a_readable_time_gives_no_midpoint_and_a_warning(log: Any) -> None:
    # ACT
    midpoint = mean_midpoint_mjd([_frame("a.fits", None, None)], log)

    # ASSERT
    assert midpoint is None
    assert any("No on-target frame has a readable time" in message for message in _warnings(log))


def test_the_correction_of_a_list_is_the_velocity_at_the_mean_midpoint_towards_the_target(log: Any) -> None:
    # ARRANGE: ONE FRAME THAT STARTS AT THE EQUINOX, TOWARDS THE POINT THE EARTH MOVES TO
    frames = [_frame("a.fits", EQUINOX_MJD, 600.0)]

    # ACT
    correction = correction_for_frames(frames, log)

    # ASSERT
    assert correction is not None
    assert correction.barycentricKms == pytest.approx(ORBITAL_SPEED_KMS, abs=HAND_CALCULATION_TOLERANCE_KMS)
    assert correction.midpointMjd == pytest.approx(EQUINOX_MJD + 300 / SECONDS_PER_DAY, abs=1e-9)
    assert _warnings(log) == []


def test_the_correction_of_a_list_takes_the_position_of_the_earliest_frame_that_has_one(log: Any) -> None:
    # ARRANGE: THE FIRST FRAME HAS NO POSITION, SO THE SECOND ONE GIVES IT. THE THIRD POINTS THE OTHER WAY
    frames = [
        _frame("a.fits", EQUINOX_MJD, 600.0, None, None),
        _frame("b.fits", EQUINOX_MJD, 600.0, *TOWARDS_THE_EARTH_MOTION),
        _frame("c.fits", EQUINOX_MJD, 600.0, *AWAY_FROM_THE_EARTH_MOTION),
    ]

    # ACT
    correction = correction_for_frames(frames, log)

    # ASSERT
    assert correction is not None
    assert correction.barycentricKms > 0


def test_a_list_with_no_target_position_gives_no_correction_and_a_warning_that_the_wavelengths_stay_topocentric(
    log: Any,
) -> None:
    # ACT
    correction = correction_for_frames([_frame("a.fits", ra=None, dec=None)], log)

    # ASSERT
    assert correction is None
    assert any("no target position" in message and "SPECSYS" in message for message in _warnings(log))


def test_a_list_with_no_readable_time_gives_no_correction(log: Any) -> None:
    # ACT
    correction = correction_for_frames([_frame("a.fits", None, None)], log)

    # ASSERT
    assert correction is None


@pytest.mark.parametrize("entries", [None, []])
def test_no_on_target_list_gives_no_correction_and_no_warning(log: Any, entries: Any) -> None:
    # ACT
    correction = correction_for_frames(entries, log)

    # ASSERT
    assert correction is None
    assert _warnings(log) == []


# THE CARDS A MERGED SPECTRUM GETS BEFORE ANY WAVELENGTH IS SHIFTED

BARYCOR = "ESO QC VRAD BARYCOR"
HELICOR = "ESO QC VRAD HELICOR"


def test_the_velocity_cards_give_the_topocentric_frame_and_both_corrections(log: Any) -> None:
    # ARRANGE
    frames = [_frame("a.fits", EQUINOX_MJD, 600.0)]
    expected = correction_for_frames(frames, log)

    # ACT
    header = with_velocity_cards(fits.Header({"OBJECT": "X"}), frames, log)

    # ASSERT
    assert header["SPECSYS"] == "TOPOCENT"
    assert header[BARYCOR] == expected.barycentricKms
    assert header[HELICOR] == expected.heliocentricKms
    assert "[km/s]" in header.comments[BARYCOR]
    assert header["OBJECT"] == "X"


def test_the_velocity_cards_leave_the_header_they_were_given_unchanged(log: Any) -> None:
    # ARRANGE
    original = fits.Header({"OBJECT": "X"})

    # ACT
    with_velocity_cards(original, [_frame("a.fits")], log)

    # ASSERT
    assert list(original.keys()) == ["OBJECT"]


def test_the_velocity_cards_replace_the_cards_of_an_earlier_stamp(log: Any) -> None:
    # ARRANGE
    earlier = fits.Header({"SPECSYS": "BARYCENT", hierarch(BARYCOR): 1.0, hierarch(HELICOR): 2.0})

    # ACT
    header = with_velocity_cards(earlier, [_frame("a.fits", EQUINOX_MJD, 600.0)], log)

    # ASSERT
    assert header["SPECSYS"] == "TOPOCENT"
    assert header[BARYCOR] > 20.0


def test_with_no_correction_the_header_is_topocentric_and_has_no_velocity_cards(log: Any) -> None:
    # ARRANGE
    earlier = fits.Header({hierarch(BARYCOR): 1.0, hierarch(HELICOR): 2.0})

    # ACT
    header = with_velocity_cards(earlier, [_frame("a.fits", ra=None, dec=None)], log)

    # ASSERT
    assert header["SPECSYS"] == "TOPOCENT"
    assert BARYCOR not in header
    assert HELICOR not in header


# SHIFTING THE WAVELENGTHS OF A WRITTEN SPECTRUM

SPECTRUM_LENGTH = 5
WAVELENGTHS_NM = 600.0 + 0.7 * np.arange(SPECTRUM_LENGTH)


def _spectrum_file(tmp_path: Path, log: Any, **primaryCards: Any) -> Path:
    """Write a merged spectrum with the real per-arm table writer, as the recipes do."""
    header = fits.Header({"OBJECT": "SYNTHETIC", "SPECSYS": "TOPOCENT", hierarch("ESO QC SNR MEDIAN"): 12.5})
    for keyword, value in primaryCards.items():
        header[hierarch(keyword)] = value
    table = Table(
        {
            "WAVE": WAVELENGTHS_NM.copy(),
            "FLUX": np.linspace(1e-16, 2e-16, SPECTRUM_LENGTH),
            "FLUX_COUNTS": np.linspace(100.0, 200.0, SPECTRUM_LENGTH),
        }
    )
    table["WAVE"].unit = "nm"
    filePath = tmp_path / "SYNTHETIC_SPECTRUM.fits"
    write_fits_table_to_disk(
        log=log,
        settings=pipeline_settings(tmp_path),
        header=header,
        tables=[table],
        filePath=filePath,
        phase3=PER_ARM_MODE,
        extname="SPECTRUM",
    )
    return filePath


def test_the_wavelengths_of_the_file_are_multiplied_by_one_plus_v_over_c(tmp_path: Path, log: Any) -> None:
    # ARRANGE
    filePath = _spectrum_file(tmp_path, log)
    frames = [_frame("a.fits", EQUINOX_MJD, 600.0)]

    # ACT
    correction = apply_barycentric_correction(filePath, frames, log)

    # ASSERT: THE SHIFT IS v / c TO FLOAT PRECISION, WHATEVER THE WAVELENGTH
    with fits.open(filePath) as hdus:
        shifted = np.asarray(hdus["SPECTRUM"].data["WAVE"], dtype=float)
    assert correction is not None
    np.testing.assert_allclose(shifted / WAVELENGTHS_NM - 1, correction.barycentricKms / SPEED_OF_LIGHT_KMS, atol=1e-14)
    assert correction.barycentricKms == pytest.approx(ORBITAL_SPEED_KMS, abs=HAND_CALCULATION_TOLERANCE_KMS)


def test_every_other_column_of_the_file_is_unchanged(tmp_path: Path, log: Any) -> None:
    # ARRANGE
    filePath = _spectrum_file(tmp_path, log)
    with fits.open(filePath) as hdus:
        before = {name: np.array(hdus["SPECTRUM"].data[name]) for name in ("FLUX", "FLUX_COUNTS")}

    # ACT
    apply_barycentric_correction(filePath, [_frame("a.fits", EQUINOX_MJD, 600.0)], log)

    # ASSERT
    with fits.open(filePath) as hdus:
        for name, values in before.items():
            np.testing.assert_array_equal(hdus["SPECTRUM"].data[name], values)


def test_the_file_header_is_barycentric_and_gives_the_velocities_that_were_applied(tmp_path: Path, log: Any) -> None:
    # ARRANGE
    filePath = _spectrum_file(tmp_path, log)

    # ACT
    correction = apply_barycentric_correction(filePath, [_frame("a.fits", EQUINOX_MJD, 600.0)], log)

    # ASSERT: THE OTHER CARDS, THE EXTENSION NAME AND THE CHECKSUMS SURVIVE
    with fits.open(filePath, checksum=True) as hdus:
        header = hdus[0].header
        assert header["SPECSYS"] == "BARYCENT"
        assert header[BARYCOR] == correction.barycentricKms
        assert header[HELICOR] == correction.heliocentricKms
        assert header["OBJECT"] == "SYNTHETIC"
        assert header["ESO QC SNR MEDIAN"] == 12.5
        assert hdus[1].name == "SPECTRUM"
        assert hdus[0].verify_checksum() == 1
        assert hdus[1].verify_checksum() == 1


def test_a_list_that_gives_no_correction_leaves_the_file_as_it_was(tmp_path: Path, log: Any) -> None:
    # ARRANGE
    filePath = _spectrum_file(tmp_path, log)
    before = filePath.read_bytes()

    # ACT
    correction = apply_barycentric_correction(filePath, [_frame("a.fits", ra=None, dec=None)], log)

    # ASSERT
    assert correction is None
    assert filePath.read_bytes() == before


def test_a_file_that_is_barycentric_already_is_refused(tmp_path: Path, log: Any) -> None:
    # ARRANGE
    filePath = _spectrum_file(tmp_path, log)
    frames = [_frame("a.fits", EQUINOX_MJD, 600.0)]
    apply_barycentric_correction(filePath, frames, log)
    shifted = filePath.read_bytes()

    # ACT / ASSERT: A SECOND SHIFT WOULD MOVE EVERY WAVELENGTH TWICE
    with pytest.raises(ValueError, match="already barycentric"):
        apply_barycentric_correction(filePath, frames, log)
    assert filePath.read_bytes() == shifted


# THE ESO TEL GEO CARDS ONLY CHECK THE FIXED LOCATION

LA_SILLA_CARDS = {"ESO TEL GEOLAT": -29.2584, "ESO TEL GEOLON": -70.7345, "ESO TEL GEOELEV": 2377.0}


def _geo_header(**changes: float) -> fits.Header:
    cards = {**LA_SILLA_CARDS, **{f"ESO TEL {name}": value for name, value in changes.items()}}
    return fits.Header({hierarch(keyword): value for keyword, value in cards.items()})


def test_the_location_cards_of_la_silla_give_no_warning(log: Any) -> None:
    # ACT
    check_site_against_header(_geo_header(), log)

    # ASSERT
    assert _warnings(log) == []


@pytest.mark.parametrize(
    ("changes", "card"),
    [
        ({"GEOLAT": -30.0}, "ESO TEL GEOLAT"),
        ({"GEOLON": -71.5}, "ESO TEL GEOLON"),
        ({"GEOELEV": 2900.0}, "ESO TEL GEOELEV"),
    ],
)
def test_a_location_card_that_differs_from_the_fixed_site_gives_a_warning_that_names_it(
    log: Any, changes: dict[str, float], card: str
) -> None:
    # ACT
    check_site_against_header(_geo_header(**changes), log)

    # ASSERT
    assert any(card in message and "fixed La Silla location" in message for message in _warnings(log))


def test_a_header_with_no_location_cards_gives_no_warning(log: Any) -> None:
    # ACT
    check_site_against_header(fits.Header({"OBJECT": "X"}), log)

    # ASSERT
    assert _warnings(log) == []


def test_applying_the_correction_checks_the_location_cards_of_the_file(tmp_path: Path, log: Any) -> None:
    # ARRANGE: THE FILE SAYS THE FRAMES WERE TAKEN 1 DEGREE FROM LA SILLA
    filePath = _spectrum_file(tmp_path, log, **{"ESO TEL GEOLAT": -28.0})

    # ACT
    apply_barycentric_correction(filePath, [_frame("a.fits", EQUINOX_MJD, 600.0)], log)

    # ASSERT
    assert any("ESO TEL GEOLAT" in message for message in _warnings(log))


@pytest.mark.parametrize("value", ["N/A", "", "-29.2584 S", None])
def test_a_location_card_that_is_not_a_number_gives_a_warning_and_does_not_raise(log: Any, value: Any) -> None:
    # ARRANGE: THE SITE CHECK IS ADVISORY, SO A BAD CARD MUST NEVER STOP A REDUCTION
    header = fits.Header({hierarch("ESO TEL GEOLAT"): value if value is not None else fits.card.Undefined()})

    # ACT
    check_site_against_header(header, log)

    # ASSERT
    assert any("ESO TEL GEOLAT" in message and "not a number" in message for message in _warnings(log))
