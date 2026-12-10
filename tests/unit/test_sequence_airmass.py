"""Unit tests for the airmass of a frame sequence that the extinction correction uses (DY-1695)."""

from __future__ import annotations

from typing import Any

import pytest
from astropy.io import fits

from soxspipe.commonutils.keyword_lookup import keyword_lookup
from soxspipe.commonutils.sequence_airmass import (
    mean_airmass,
    one_frame_exposure_time,
    require_equal_exposure_times,
    sequence_duration,
)

pytestmark = pytest.mark.unit


def _header(**cards: object) -> fits.Header:
    header = fits.Header()
    names = {
        "start": "HIERARCH ESO TEL AIRM START",
        "end": "HIERARCH ESO TEL AIRM END",
        "exptime": "EXPTIME",
        "seq": "HIERARCH ESO DET SEQ1 EXPTIME",
        "xshDit": "HIERARCH ESO DET DIT",
        "soxsDit": "HIERARCH ESO DET SEQ1 DIT",
        "ndit": "HIERARCH ESO DET NDIT",
    }
    for name, value in cards.items():
        header[names[name]] = value
    return header


@pytest.fixture
def soxs_kw(log: Any) -> Any:
    return keyword_lookup(log=log, settings={"instrument": "soxs"}).get


@pytest.fixture
def xsh_kw(log: Any) -> Any:
    return keyword_lookup(log=log, settings={"instrument": "xsh"}).get


def test_each_frame_contributes_the_midpoint_of_its_start_and_end_airmass(log: Any, soxs_kw: Any) -> None:
    # ARRANGE: FRAME MIDPOINTS 1.2 AND 1.6
    headers = [
        _header(start=1.1, end=1.3, exptime=300.0),
        _header(start=1.5, end=1.7, exptime=300.0),
    ]

    # ACT
    airmass = mean_airmass(headers, soxs_kw, log)

    # ASSERT
    assert airmass == pytest.approx(1.4)


def test_frames_are_weighted_by_their_exposure_time(log: Any, soxs_kw: Any) -> None:
    # ARRANGE: 300 S AT 1.2 AND 100 S AT 1.6 GIVE (360 + 160) / 400 = 1.3
    headers = [
        _header(start=1.2, end=1.2, exptime=300.0),
        _header(start=1.6, end=1.6, exptime=100.0),
    ]

    # ACT
    airmass = mean_airmass(headers, soxs_kw, log)

    # ASSERT
    assert airmass == pytest.approx(1.3)


def test_a_nir_frame_is_weighted_by_its_sequence_duration_not_one_dit(log: Any, soxs_kw: Any) -> None:
    # ARRANGE: EQUAL DITS, BUT THE FIRST FRAME RAN 3 TIMES LONGER, SO (3 * 1.2 + 1.6) / 4 = 1.3
    headers = [
        _header(start=1.2, end=1.2, exptime=600.0, seq=2400.0),
        _header(start=1.6, end=1.6, exptime=600.0, seq=800.0),
    ]

    # ACT
    airmass = mean_airmass(headers, soxs_kw, log)

    # ASSERT
    assert airmass == pytest.approx(1.3)


def _warnings(log: Any) -> list[str]:
    return [message for level, message in log.messages if level == "warning"]


def test_a_frame_without_a_start_airmass_falls_back_to_its_end_airmass_and_says_so(log: Any, soxs_kw: Any) -> None:
    # ARRANGE
    headers = [
        _header(end=1.3, exptime=300.0),
        _header(start=1.5, end=1.7, exptime=300.0),
    ]

    # ACT
    airmass = mean_airmass(headers, soxs_kw, log)

    # ASSERT: (1.3 + 1.6) / 2
    assert airmass == pytest.approx(1.45)
    assert any("ESO TEL AIRM START" in message for message in _warnings(log))


@pytest.mark.parametrize("badValue", ["N/A", ""])
def test_an_unreadable_start_airmass_counts_as_missing(log: Any, soxs_kw: Any, badValue: object) -> None:
    # ARRANGE
    headers = [_header(start=badValue, end=1.3, exptime=300.0)]

    # ACT
    airmass = mean_airmass(headers, soxs_kw, log)

    # ASSERT
    assert airmass == pytest.approx(1.3)
    assert _warnings(log)


def test_a_frame_without_an_end_airmass_falls_back_to_its_start_airmass(log: Any, soxs_kw: Any) -> None:
    # ARRANGE
    headers = [_header(start=1.1, exptime=300.0)]

    # ACT
    airmass = mean_airmass(headers, soxs_kw, log)

    # ASSERT
    assert airmass == pytest.approx(1.1)
    assert any("ESO TEL AIRM END" in message for message in _warnings(log))


def test_a_frame_with_no_airmass_is_left_out_of_the_mean(log: Any, soxs_kw: Any) -> None:
    # ARRANGE
    headers = [_header(exptime=300.0), _header(start=1.5, end=1.7, exptime=300.0)]

    # ACT
    airmass = mean_airmass(headers, soxs_kw, log)

    # ASSERT
    assert airmass == pytest.approx(1.6)
    assert _warnings(log)


def test_no_readable_airmass_in_any_frame_gives_none(log: Any, soxs_kw: Any) -> None:
    # ARRANGE
    headers = [_header(exptime=300.0), _header(exptime=300.0)]

    # ACT
    airmass = mean_airmass(headers, soxs_kw, log)

    # ASSERT
    assert airmass is None
    assert _warnings(log)


def test_an_unreadable_exposure_time_gives_every_frame_equal_weight(log: Any, soxs_kw: Any) -> None:
    # ARRANGE: WITHOUT A DURATION ON THE SECOND FRAME, THE WEIGHTS ARE DROPPED FOR ALL FRAMES
    headers = [
        _header(start=1.2, end=1.2, exptime=300.0),
        _header(start=1.6, end=1.6),
    ]

    # ACT
    airmass = mean_airmass(headers, soxs_kw, log)

    # ASSERT
    assert airmass == pytest.approx(1.4)
    assert any("equal weight" in message for message in _warnings(log))


def test_xshooter_frames_without_a_sequence_duration_alias_are_weighted_by_exptime(log: Any) -> None:
    # ARRANGE
    xshKw = keyword_lookup(log=log, settings={"instrument": "xsh"}).get
    headers = [
        _header(start=1.2, end=1.2, exptime=300.0),
        _header(start=1.6, end=1.6, exptime=100.0),
    ]

    # ACT
    airmass = mean_airmass(headers, xshKw, log)

    # ASSERT
    assert airmass == pytest.approx(1.3)


@pytest.mark.parametrize("sentinel", [-99.99, 0.0, 0.5])
def test_an_airmass_below_one_counts_as_missing(log: Any, soxs_kw: Any, sentinel: float) -> None:
    # ARRANGE: AN AIRMASS IS AT LEAST 1, AND THE DATA ORGANISER FILLS MISSING VALUES WITH -99.99
    headers = [_header(start=sentinel, end=1.3, exptime=300.0)]

    # ACT
    airmass = mean_airmass(headers, soxs_kw, log)

    # ASSERT
    assert airmass == pytest.approx(1.3)
    assert _warnings(log)


def test_equal_exposure_times_pass_the_check(soxs_kw: Any) -> None:
    # ARRANGE
    headers = [_header(exptime=300.0), _header(exptime=300.0), _header(exptime=300.0)]

    # ACT / ASSERT
    require_equal_exposure_times(headers, soxs_kw)


def test_exposure_times_that_differ_within_the_tolerance_pass_the_check(soxs_kw: Any) -> None:
    # ARRANGE: A TENTH OF A MILLISECOND IS FLOAT NOISE, NOT A DIFFERENT EXPOSURE
    headers = [_header(exptime=300.0), _header(exptime=300.0001)]

    # ACT / ASSERT
    require_equal_exposure_times(headers, soxs_kw)


def test_unequal_exposure_times_raise_an_error_naming_each_frame_and_its_exposure_time(soxs_kw: Any) -> None:
    # ARRANGE
    first, second, third = _header(exptime=300.0), _header(exptime=60.0), _header(exptime=300.0)
    first["ARCFILE"] = "SOXS.2026-01-01T00:00:00.000.fits"
    second["ORIGFILE"] = "SOXS.2026-01-01T00:10:00.000.fits"

    # ACT
    with pytest.raises(ValueError, match="exposure time") as excinfo:
        require_equal_exposure_times([first, second, third], soxs_kw)

    # ASSERT: FILE NAMES WHEN THE HEADER HAS THEM, THE POSITION WHEN NOT
    message = str(excinfo.value)
    assert "SOXS.2026-01-01T00:00:00.000.fits (300" in message
    assert "SOXS.2026-01-01T00:10:00.000.fits (60" in message
    assert "frame 3 (300" in message


def test_a_frame_without_a_readable_exposure_time_raises_an_error_naming_the_frame(soxs_kw: Any) -> None:
    # ARRANGE
    headers = [_header(exptime=300.0), _header(start=1.1)]

    # ACT / ASSERT
    with pytest.raises(ValueError, match="frame 2"):
        require_equal_exposure_times(headers, soxs_kw)


@pytest.mark.parametrize("badValue", [0.0, -300.0, float("nan"), float("inf"), float("-inf"), "sixty"])
def test_an_exposure_time_that_cannot_divide_the_counts_raises_an_error_naming_the_frame(
    soxs_kw: Any, badValue: object
) -> None:
    # ARRANGE: PLAIN DICTS, BECAUSE A FITS HEADER REFUSES NAN AND INF; EVERY FRAME CARRIES THE SAME BAD VALUE
    headers = [{"EXPTIME": badValue}, {"EXPTIME": badValue}]

    # ACT / ASSERT
    with pytest.raises(ValueError, match=r"no readable EXPTIME in: frame 1, frame 2$"):
        require_equal_exposure_times(headers, soxs_kw)


def test_exposure_times_spread_wider_than_the_tolerance_raise_even_when_each_is_close_to_the_first(
    soxs_kw: Any,
) -> None:
    # ARRANGE: EACH IS WITHIN THE TOLERANCE OF THE FIRST, BUT THE LAST TWO DIFFER BY 0.0018 S
    headers = [_header(exptime=300.0), _header(exptime=300.0009), _header(exptime=299.9991)]

    # ACT / ASSERT
    with pytest.raises(ValueError, match="they differ"):
        require_equal_exposure_times(headers, soxs_kw)


def test_the_exposure_time_is_read_through_the_keyword_map(log: Any) -> None:
    # ARRANGE: THE X-SHOOTER AND SOXS MAPS BOTH POINT EXPTIME AT EXPTIME, SO MAP IT TO A KEY ONLY THE LOOKUP KNOWS
    seen: list[str] = []

    def spy_kw(alias: str) -> str:
        seen.append(alias)
        return "MAPPED_EXPTIME"

    # ACT / ASSERT: THE MAPPED KEY DIFFERS, SO THE CHECK RAISES ONLY IF IT READS THROUGH THE LOOKUP
    with pytest.raises(ValueError, match="they differ"):
        require_equal_exposure_times([{"MAPPED_EXPTIME": 1.0}, {"MAPPED_EXPTIME": 2.0}], spy_kw)
    assert seen and set(seen) == {"EXPTIME"}


def test_one_frame_exposure_time_is_the_exptime_every_frame_shares(soxs_kw: Any) -> None:
    # ARRANGE
    headers = [_header(exptime=120.0), _header(exptime=120.0)]

    # ACT / ASSERT
    assert one_frame_exposure_time(headers, soxs_kw) == 120.0


def test_one_frame_exposure_time_refuses_frames_of_different_lengths(soxs_kw: Any) -> None:
    # ARRANGE
    headers = [_header(exptime=120.0), _header(exptime=60.0)]

    # ACT / ASSERT
    with pytest.raises(ValueError, match="same exposure time"):
        one_frame_exposure_time(headers, soxs_kw)


def test_one_frame_exposure_time_refuses_a_sequence_with_no_frame(soxs_kw: Any) -> None:
    # ACT / ASSERT
    with pytest.raises(ValueError, match="no frame"):
        one_frame_exposure_time([], soxs_kw)


def test_an_xsh_frame_takes_its_exposure_time_from_exptime_because_xsh_has_no_sequence_card(log: Any) -> None:
    # ARRANGE: XSH HAS NO SEQ_EXPTIME CARD, SO THE WEIGHTS COME FROM EXPTIME (300 S AT 1.2, 100 S AT 1.6)
    xshKw = keyword_lookup(log=log, settings={"instrument": "xsh"}).get
    headers = [
        _header(start=1.2, end=1.2, exptime=300.0),
        _header(start=1.6, end=1.6, exptime=100.0),
    ]

    # ACT
    airmass = mean_airmass(headers, xshKw, log)

    # ASSERT
    assert airmass == pytest.approx(1.3)


def test_an_xsh_nir_sequence_lasts_dit_times_ndit_not_the_one_dit_in_exptime(xsh_kw: Any) -> None:
    # ARRANGE: THE 2009 AK-SCO NOD FRAMES HAVE DIT 5 S AND NDIT 8, AND EXPTIME HOLDS THE ONE DIT (DY-2683)
    header = _header(exptime=5.0, xshDit=5.0, ndit=8)

    # ACT
    duration = sequence_duration(header, xsh_kw)

    # ASSERT
    assert duration == pytest.approx(40.0)


def test_an_xsh_uvb_or_vis_sequence_lasts_exptime_because_it_has_no_dit_card(xsh_kw: Any) -> None:
    # ARRANGE
    header = _header(exptime=300.0)

    # ACT
    duration = sequence_duration(header, xsh_kw)

    # ASSERT
    assert duration == pytest.approx(300.0)


def test_an_xsh_nir_frame_without_ndit_lasts_one_dit(xsh_kw: Any) -> None:
    # ARRANGE
    header = _header(exptime=5.0, xshDit=5.0)

    # ACT
    duration = sequence_duration(header, xsh_kw)

    # ASSERT
    assert duration == pytest.approx(5.0)


def test_a_soxs_frame_without_a_sequence_card_lasts_exptime_even_when_it_has_dit_and_ndit(soxs_kw: Any) -> None:
    # ARRANGE: SOXS OUTPUT MUST NOT CHANGE (DY-2664 DECISION 6), SO DIT X NDIT IS FOR X-SHOOTER ONLY
    header = _header(exptime=300.0, soxsDit=100.0, ndit=8)

    # ACT
    duration = sequence_duration(header, soxs_kw)

    # ASSERT
    assert duration == pytest.approx(300.0)


def test_a_frame_with_no_readable_time_has_no_sequence_duration(xsh_kw: Any) -> None:
    # ARRANGE
    header = _header(start=1.2)

    # ACT
    duration = sequence_duration(header, xsh_kw)

    # ASSERT
    assert duration is None


def test_xsh_nir_frames_are_weighted_in_the_airmass_by_dit_times_ndit(log: Any, xsh_kw: Any) -> None:
    # ARRANGE: EQUAL DITS, BUT THE FIRST FRAME HAS 3 TIMES THE NDIT, SO (3 * 1.2 + 1.6) / 4 = 1.3
    headers = [
        _header(start=1.2, end=1.2, exptime=5.0, xshDit=5.0, ndit=24),
        _header(start=1.6, end=1.6, exptime=5.0, xshDit=5.0, ndit=8),
    ]

    # ACT
    airmass = mean_airmass(headers, xsh_kw, log)

    # ASSERT
    assert airmass == pytest.approx(1.3)


@pytest.mark.parametrize("badNdit", [0, -8, 2.5, 20000])
def test_an_xsh_nir_frame_with_an_unusable_ndit_lasts_one_dit(xsh_kw: Any, badNdit: float) -> None:
    # ARRANGE: AN NDIT THAT IS NOT A WHOLE NUMBER FROM 1 TO MAX_NDIT IS TAKEN AS 1, AS ndit.read_ndit DOES
    header = _header(exptime=5.0, xshDit=5.0, ndit=badNdit)

    # ACT
    duration = sequence_duration(header, xsh_kw)

    # ASSERT
    assert duration == pytest.approx(5.0)


def test_an_xsh_nir_frame_with_a_non_positive_dit_lasts_exptime(xsh_kw: Any) -> None:
    # ARRANGE
    header = _header(exptime=5.0, xshDit=0.0, ndit=8)

    # ACT
    duration = sequence_duration(header, xsh_kw)

    # ASSERT
    assert duration == pytest.approx(5.0)
