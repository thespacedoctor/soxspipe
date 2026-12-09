"""The on-target frame list and the frame-accounting cards it gives a merged spectrum (DY-2356).

An on-target frame is a frame whose light is in the product: a stare frame, a nod A or B frame, or an offset ON frame.
The list is built from the raw headers before the recipe edits them, and the cards are stamped on a copy of the
product header, never on a shared frame header.
"""

from __future__ import annotations

from typing import Any

import pytest
from astropy.io import fits

from soxspipe.commonutils.keyword_lookup import keyword_lookup
from soxspipe.commonutils.on_target_frames import (
    build_on_target_frames,
    frame_accounting_cards,
    frames_named,
    frames_without,
    product_template,
    programme_cards,
    read_on_target_frame,
    with_frame_accounting,
    with_product_template_start,
    without_frames,
    without_untraced_positions,
)
from tests.factories.on_target_frames import raw_science_header

pytestmark = pytest.mark.unit

SECONDS_PER_DAY = 86400.0


def _kw(log: Any, instrument: str = "soxs") -> Any:
    return keyword_lookup(log=log, settings={"instrument": instrument}).get


def _names(entries: Any) -> list[str]:
    return [entry.name for entry in entries]


def _warnings(log: Any) -> list[str]:
    return [message for level, message in log.messages if level == "warning"]


def _entry(log: Any, name: str, arm: str = "VIS", **headerCards: Any) -> Any:
    header = raw_science_header(arm, arcfile=f"{name}.fits", **headerCards)
    return read_on_target_frame(header, _kw(log), f"{name}_raw.fits", arm, log)


def _cards(entries: Any) -> dict[str, Any]:
    return {keyword: value for keyword, value, _ in frame_accounting_cards(entries)}


# READING ONE FRAME


def test_a_vis_frame_spends_its_exptime_on_target(log: Any) -> None:
    # ARRANGE
    header = raw_science_header("VIS", exptime=1800.0)

    # ACT
    entry = read_on_target_frame(header, _kw(log), "frame.fits", "VIS", log)

    # ASSERT
    assert entry.exposureSeconds == 1800.0
    assert not _warnings(log)


def test_a_nir_frame_spends_its_dit_times_ndit_on_target_not_its_exptime(log: Any) -> None:
    # ARRANGE: EXPTIME IS ONE DIT ON SOXS NIR
    header = raw_science_header("NIR", dit=900.0, ndit=2)

    # ACT
    entry = read_on_target_frame(header, _kw(log), "frame.fits", "NIR", log)

    # ASSERT
    assert header["EXPTIME"] == 900.0
    assert entry.exposureSeconds == 1800.0


def test_an_x_shooter_nir_frame_reads_its_dit_from_the_x_shooter_card(log: Any) -> None:
    # ARRANGE
    header = fits.Header({"HIERARCH ESO DET DIT": 60.0, "HIERARCH ESO DET NDIT": 3, "MJD-OBS": 61000.0})

    # ACT
    entry = read_on_target_frame(header, _kw(log, "xsh"), "frame.fits", "NIR", log)

    # ASSERT
    assert entry.exposureSeconds == 180.0


def test_a_nir_frame_without_an_ndit_card_is_one_integration(log: Any) -> None:
    # ARRANGE
    header = raw_science_header("NIR", dit=300.0, ndit=None)

    # ACT
    entry = read_on_target_frame(header, _kw(log), "frame.fits", "NIR", log)

    # ASSERT
    assert entry.exposureSeconds == 300.0


def test_a_frame_without_a_time_card_has_no_time_on_target_and_a_warning_names_the_card(log: Any) -> None:
    # ARRANGE
    header = raw_science_header("VIS")
    del header["EXPTIME"]

    # ACT
    entry = read_on_target_frame(header, _kw(log), "frame.fits", "VIS", log)

    # ASSERT
    assert entry.exposureSeconds is None
    assert any("frame.fits" in message and "EXPTIME" in message for message in _warnings(log))


def test_a_frame_records_its_identity_cards(log: Any) -> None:
    # ARRANGE
    header = raw_science_header(
        "VIS", mjd=61000.25, arcfile="SOXS.A.fits", obsId=7, progId="115.X.001", tplStart="2026-01-02T03:04:05"
    )

    # ACT
    entry = read_on_target_frame(header, _kw(log), "frame.fits", "VIS", log)

    # ASSERT
    assert (entry.arcfile, entry.mjdObs, entry.obsId, entry.progId, entry.tplStart) == (
        "SOXS.A.fits",
        61000.25,
        7,
        "115.X.001",
        "2026-01-02T03:04:05",
    )


def test_a_frame_names_itself_by_its_arcfile(log: Any) -> None:
    # ARRANGE
    header = raw_science_header("VIS", arcfile="SOXS.A.fits", ORIGFILE="orig.fits")

    # ACT
    entry = read_on_target_frame(header, _kw(log), "frame.fits", "VIS", log)

    # ASSERT
    assert entry.name == "SOXS.A.fits"
    assert entry.provenance == "SOXS.A"
    assert not _warnings(log)


@pytest.mark.parametrize(
    ("cards", "expectedName"),
    [
        ({"ORIGFILE": "orig.fits"}, "orig.fits"),
        ({}, "frame.fits"),
    ],
)
def test_a_frame_with_no_arcfile_is_named_by_its_origfile_then_its_sof_file_with_a_warning(
    log: Any, cards: dict[str, str], expectedName: str
) -> None:
    # ARRANGE
    header = raw_science_header("VIS", arcfile=None, **cards)

    # ACT
    entry = read_on_target_frame(header, _kw(log), "frame.fits", "VIS", log)

    # ASSERT
    assert entry.arcfile is None
    assert entry.name == expectedName
    assert entry.provenance == expectedName.removesuffix(".fits")
    assert any("frame.fits" in message and "ARCFILE" in message for message in _warnings(log))


def test_a_frame_missing_an_identity_card_keeps_none_and_warns(log: Any) -> None:
    # ARRANGE
    header = raw_science_header("VIS", obsId=None, progId=None, tplStart=None)

    # ACT
    entry = read_on_target_frame(header, _kw(log), "frame.fits", "VIS", log)

    # ASSERT
    assert (entry.obsId, entry.progId, entry.tplStart) == (None, None, None)
    message = " ".join(_warnings(log))
    assert "OBS ID" in message and "OBS PROG ID" in message and "TPL START" in message


def test_a_frame_ends_when_its_time_on_target_is_over(log: Any) -> None:
    # ARRANGE
    entry = _entry(log, "a", mjd=61000.0, exptime=864.0)

    # ACT / ASSERT
    assert entry.mjdEnd == pytest.approx(61000.01, abs=1e-9)


def test_a_frame_with_an_unknown_time_has_no_end(log: Any) -> None:
    # ARRANGE
    header = raw_science_header("VIS")
    del header["EXPTIME"]

    # ACT
    entry = read_on_target_frame(header, _kw(log), "frame.fits", "VIS", log)

    # ASSERT
    assert entry.mjdEnd is None


# BUILDING AND SELECTING THE LIST


def test_the_list_is_sorted_by_observation_time(log: Any) -> None:
    # ARRANGE
    headers = [raw_science_header("VIS", mjd=mjd, arcfile=f"{mjd}.fits") for mjd in (61000.3, 61000.1, 61000.2)]

    # ACT
    entries = build_on_target_frames(headers, ["c.fits", "a.fits", "b.fits"], _kw(log), "VIS", log)

    # ASSERT
    assert [entry.mjdObs for entry in entries] == [61000.1, 61000.2, 61000.3]
    assert [entry.sourceName for entry in entries] == ["a.fits", "b.fits", "c.fits"]


def test_the_list_refuses_two_frames_with_one_file_name(log: Any) -> None:
    # ARRANGE
    headers = [raw_science_header("VIS"), raw_science_header("VIS", mjd=61000.2)]

    # ACT / ASSERT
    with pytest.raises(ValueError, match=r"same\.fits"):
        build_on_target_frames(headers, ["same.fits", "same.fits"], _kw(log), "VIS", log)


def test_the_list_refuses_headers_and_names_of_different_lengths(log: Any) -> None:
    # ACT / ASSERT
    with pytest.raises(ValueError, match="2 headers and 1 file names"):
        build_on_target_frames([raw_science_header("VIS")] * 2, ["a.fits"], _kw(log), "VIS", log)


def test_frames_named_selects_the_entries_of_those_files_in_list_order(log: Any) -> None:
    # ARRANGE
    entries = tuple(_entry(log, name, mjd=61000.0 + index) for index, name in enumerate("abc"))

    # ACT
    selected = frames_named(entries, ["c_raw.fits", "a_raw.fits"])

    # ASSERT
    assert [entry.name for entry in selected] == ["a.fits", "c.fits"]


def test_frames_named_refuses_a_file_with_no_entry(log: Any) -> None:
    # ARRANGE
    entries = (_entry(log, "a"),)

    # ACT / ASSERT
    with pytest.raises(ValueError, match=r"zzz\.fits"):
        frames_named(entries, ["a_raw.fits", "zzz.fits"])


def test_leaving_frames_out_gives_a_new_list_and_one_warning_that_names_them_and_the_reason(log: Any) -> None:
    # ARRANGE
    entries = tuple(_entry(log, name, mjd=61000.0 + index) for index, name in enumerate("abc"))

    # ACT
    kept = without_frames(entries, ["a_raw.fits", "c_raw.fits"], "no object trace was found in the B frames", log)

    # ASSERT
    assert [entry.name for entry in kept] == ["b.fits"]
    assert len(entries) == 3
    assert len(_warnings(log)) == 1
    assert "a.fits" in _warnings(log)[0] and "c.fits" in _warnings(log)[0]
    assert "no object trace was found in the B frames" in _warnings(log)[0]


def test_leaving_no_frames_out_gives_the_same_list_and_no_warning(log: Any) -> None:
    # ARRANGE
    entries = (_entry(log, "a"),)

    # ACT
    kept = without_frames(entries, [], "any reason", log)

    # ASSERT
    assert kept == entries
    assert not _warnings(log)


def test_frames_without_leaves_frames_out_with_no_warning(log: Any) -> None:
    # ARRANGE
    entries = tuple(_entry(log, name, mjd=61000.0 + index) for index, name in enumerate("abc"))
    log.messages.clear()

    # ACT
    kept = frames_without(entries, ["b_raw.fits"])

    # ASSERT
    assert [entry.name for entry in kept] == ["a.fits", "c.fits"]
    assert not _warnings(log)


def test_frames_without_refuses_a_file_with_no_entry(log: Any) -> None:
    # ARRANGE
    entries = (_entry(log, "a"),)

    # ACT / ASSERT
    with pytest.raises(ValueError, match=r"zzz\.fits"):
        frames_without(entries, ["zzz.fits"])


def test_only_the_positions_with_no_trace_leave_the_list_each_with_its_own_warning(log: Any) -> None:
    # ARRANGE
    entries = tuple(_entry(log, name, mjd=61000.0 + index) for index, name in enumerate("abcd"))
    positions = [
        (True, ["a_raw.fits"], "A frame"),
        (False, ["b_raw.fits"], "B frame"),
        (False, ["c_raw.fits"], "C frame"),
    ]

    # ACT
    kept = without_untraced_positions(entries, positions, log)

    # ASSERT
    assert _names(kept) == ["a.fits", "d.fits"]
    warnings = _warnings(log)
    assert len(warnings) == 2
    assert "no object trace was found in the B frame" in warnings[0] and "b.fits" in warnings[0]
    assert "no object trace was found in the C frame" in warnings[1] and "c.fits" in warnings[1]


def test_positions_that_all_have_a_trace_leave_the_list_alone(log: Any) -> None:
    # ARRANGE
    entries = (_entry(log, "a"),)

    # ACT / ASSERT
    assert without_untraced_positions(entries, [(True, ["a_raw.fits"], "A frame")], log) == entries
    assert not _warnings(log)


# THE CARDS


def test_the_exposure_and_the_total_exposure_are_the_sum_of_the_time_on_target(log: Any) -> None:
    # ARRANGE
    entries = tuple(_entry(log, name, mjd=61000.0 + index, exptime=600.0) for index, name in enumerate("abc"))

    # ACT
    cards = _cards(entries)

    # ASSERT
    assert cards["EXPTIME"] == cards["TEXPTIME"] == 1800.0
    assert cards["NCOMBINE"] == 3


def test_the_observation_starts_with_the_first_frame_and_ends_when_the_last_frame_ends(log: Any) -> None:
    # ARRANGE
    entries = (
        _entry(log, "a", mjd=61000.0, exptime=600.0),
        _entry(log, "b", mjd=61000.5, exptime=900.0),
    )

    # ACT
    cards = _cards(entries)

    # ASSERT
    assert cards["MJD-OBS"] == 61000.0
    assert cards["MJD-END"] == pytest.approx(61000.5 + 900.0 / SECONDS_PER_DAY, abs=1e-9)


def test_the_observation_ends_when_the_frame_that_ends_last_ends_even_if_it_did_not_start_last(log: Any) -> None:
    # ARRANGE: THE FIRST FRAME STARTS EARLIER AND LASTS LONGER, SO IT ENDS AFTER THE SECOND
    entries = (
        _entry(log, "a", mjd=61000.0, exptime=3600.0),
        _entry(log, "b", mjd=61000.01, exptime=300.0),
    )

    # ACT
    cards = _cards(entries)

    # ASSERT
    assert cards["MJD-END"] == pytest.approx(61000.0 + 3600.0 / SECONDS_PER_DAY, abs=1e-9)


def test_the_total_exposure_is_not_longer_than_the_time_between_the_start_and_the_end(log: Any) -> None:
    # ARRANGE: THREE BACK-TO-BACK EXPOSURES WITH A GAP BETWEEN THEM
    entries = tuple(
        _entry(log, name, mjd=61000.0 + index * 1000.0 / SECONDS_PER_DAY, exptime=600.0)
        for index, name in enumerate("abc")
    )

    # ACT
    cards = _cards(entries)

    # ASSERT
    elapsedSeconds = (cards["MJD-END"] - cards["MJD-OBS"]) * SECONDS_PER_DAY
    assert cards["TEXPTIME"] <= elapsedSeconds + 1e-3


def test_a_nir_list_totals_dit_times_ndit_for_each_frame(log: Any) -> None:
    # ARRANGE
    entries = tuple(_entry(log, name, "NIR", mjd=61000.0 + index) for index, name in enumerate("ab"))

    # ACT
    cards = _cards(entries)

    # ASSERT
    assert cards["EXPTIME"] == 3600.0


def test_the_observation_ids_are_listed_once_each_in_time_order(log: Any) -> None:
    # ARRANGE
    entries = (
        _entry(log, "a", mjd=61000.0, obsId=11),
        _entry(log, "b", mjd=61000.1, obsId=11),
        _entry(log, "c", mjd=61000.2, obsId=12),
    )

    # ACT
    cards = _cards(entries)

    # ASSERT
    assert (cards["OBID1"], cards["OBID2"]) == (11, 12)
    assert "OBID3" not in cards


def test_one_programme_is_the_prog_id_and_has_no_progid_cards(log: Any) -> None:
    # ARRANGE
    entries = (_entry(log, "a", mjd=61000.0), _entry(log, "b", mjd=61000.1))

    # ACT
    cards = _cards(entries)

    # ASSERT
    assert cards["PROG_ID"] == "115.ABCD.001"
    assert not [keyword for keyword in cards if keyword.startswith("PROGID")]


def test_several_programmes_make_the_prog_id_multi_and_are_listed_in_time_order(log: Any) -> None:
    # ARRANGE
    entries = (
        _entry(log, "a", mjd=61000.0, progId="115.X.001"),
        _entry(log, "b", mjd=61000.1, progId="115.Y.002"),
        _entry(log, "c", mjd=61000.2, progId="115.X.001"),
    )

    # ACT
    cards = _cards(entries)

    # ASSERT
    assert cards["PROG_ID"] == "MULTI"
    assert (cards["PROGID1"], cards["PROGID2"]) == ("115.X.001", "115.Y.002")
    assert "PROGID3" not in cards


def test_each_frame_has_a_provenance_card_without_zero_padding_and_without_its_fits_suffix(log: Any) -> None:
    # ARRANGE
    entries = tuple(_entry(log, f"SOXS.{index}", mjd=61000.0 + index) for index in range(10))

    # ACT
    cards = _cards(entries)

    # ASSERT
    assert cards["PROV1"] == "SOXS.0"
    assert cards["PROV9"] == "SOXS.8"
    assert cards["PROV10"] == "SOXS.9"
    assert "PROV01" not in cards and "PROV11" not in cards


def test_a_list_with_a_frame_of_unknown_time_gives_no_exposure_cards(log: Any) -> None:
    # ARRANGE
    header = raw_science_header("VIS", mjd=61000.1)
    del header["EXPTIME"]
    unknown = read_on_target_frame(header, _kw(log), "b_raw.fits", "VIS", log)
    entries = (_entry(log, "a", mjd=61000.0), unknown)

    # ACT
    cards = _cards(entries)

    # ASSERT
    assert not {"EXPTIME", "TEXPTIME", "MJD-END"} & set(cards)
    assert cards["NCOMBINE"] == 2


def test_an_empty_list_gives_no_cards() -> None:
    # ACT / ASSERT
    assert frame_accounting_cards(()) == []


# READING THE TARGET POSITION


def test_a_frame_reads_its_target_position_from_the_telescope_target_cards(log: Any) -> None:
    # ARRANGE: THE POINTING CARDS DIFFER FROM THE TARGET AND MUST NOT BE USED
    header = raw_science_header(
        "VIS",
        RA=7.58343,
        DEC=-33.25143,
        **{"HIERARCH ESO TEL TARG ALPHA": 3019.8, "HIERARCH ESO TEL TARG DELTA": -331501.08},
    )

    # ACT
    entry = read_on_target_frame(header, _kw(log), "frame.fits", "VIS", log)

    # ASSERT
    assert entry.targetRa == pytest.approx(7.5825, abs=1e-9)
    assert entry.targetDec == pytest.approx(-33.2503, abs=1e-9)
    assert not _warnings(log)


def test_a_frame_with_no_target_cards_has_no_target_position_and_no_warning(log: Any) -> None:
    # ARRANGE: A CALIBRATION FRAME HAS NO TEL TARG CARDS, AND THE PRODUCT WARNS ONCE WHEN NO FRAME HAS THEM
    header = raw_science_header("VIS", RA=7.58343, DEC=-33.25143)

    # ACT
    entry = read_on_target_frame(header, _kw(log), "frame.fits", "VIS", log)

    # ASSERT
    assert (entry.targetRa, entry.targetDec) == (None, None)
    assert not _warnings(log)


def test_a_target_card_that_does_not_decode_warns_with_the_frame_and_the_card(log: Any) -> None:
    # ARRANGE
    header = raw_science_header(
        "VIS", **{"HIERARCH ESO TEL TARG ALPHA": 3099.8, "HIERARCH ESO TEL TARG DELTA": -331501.08}
    )

    # ACT
    entry = read_on_target_frame(header, _kw(log), "frame.fits", "VIS", log)

    # ASSERT
    assert (entry.targetRa, entry.targetDec) == (None, pytest.approx(-33.2503, abs=1e-9))
    warnings = _warnings(log)
    assert len(warnings) == 1
    assert "frame.fits" in warnings[0] and "ESO TEL TARG ALPHA" in warnings[0]


# THE TEMPLATE START THAT NAMES THE PRODUCT (DY-2593)

LATER_TEMPLATE = "2026-01-02T05:00:00"
EARLIER_TEMPLATE = "2026-01-02T03:00:00"


LATER_ID, EARLIER_ID = "SOXS_slt_obs_LATE", "SOXS_slt_obs_EARLY"
LATER_EXPNO, EARLIER_EXPNO = 4, 2


def _template_cards(templateId: str, expno: int) -> dict[str, Any]:
    return {"HIERARCH ESO TPL ID": templateId, "HIERARCH ESO TPL EXPNO": expno}


def _two_templates(log: Any) -> tuple[Any, ...]:
    """Return a SOF listed out of time order: the later template first, a frame of the earlier template after it."""
    headers = [
        raw_science_header(
            "VIS", mjd=61000.5, arcfile="late.fits", tplStart=LATER_TEMPLATE, **_template_cards(LATER_ID, LATER_EXPNO)
        ),
        raw_science_header(
            "VIS",
            mjd=61000.1,
            arcfile="early.fits",
            tplStart=EARLIER_TEMPLATE,
            **_template_cards(EARLIER_ID, EARLIER_EXPNO),
        ),
    ]
    return build_on_target_frames(headers, ["late_raw.fits", "early_raw.fits"], _kw(log), "VIS", log)


def test_a_frame_has_no_product_template_start_until_the_list_is_given_one(log: Any) -> None:
    # ARRANGE / ACT
    entry = _entry(log, "a")

    # ASSERT
    assert entry.productTplStart is None


def test_the_product_template_start_is_that_of_the_earliest_frame_by_mjd_obs_whatever_the_list_order(log: Any) -> None:
    # ARRANGE
    headers = [
        raw_science_header("VIS", mjd=61000.5, arcfile="late.fits", tplStart=LATER_TEMPLATE),
        raw_science_header("VIS", mjd=61000.1, arcfile="early.fits", tplStart=EARLIER_TEMPLATE),
    ]

    # ACT
    entries = build_on_target_frames(headers, ["late_raw.fits", "early_raw.fits"], _kw(log), "VIS", log)

    # ASSERT: THE LIST IS BUILT IN TIME ORDER, SO THE SOF ORDER DOES NOT MATTER
    assert [entry.productTplStart for entry in entries] == [EARLIER_TEMPLATE, EARLIER_TEMPLATE]
    assert [entry.tplStart for entry in entries] == [EARLIER_TEMPLATE, LATER_TEMPLATE]


def test_giving_a_list_its_product_template_start_picks_the_earliest_frame_even_when_the_list_is_not_in_time_order(
    log: Any,
) -> None:
    # ARRANGE
    late = _entry(log, "late", mjd=61000.5, tplStart=LATER_TEMPLATE)
    early = _entry(log, "early", mjd=61000.1, tplStart=EARLIER_TEMPLATE)

    # ACT
    stamped = with_product_template_start((late, early))

    # ASSERT
    assert [entry.productTplStart for entry in stamped] == [EARLIER_TEMPLATE, EARLIER_TEMPLATE]
    assert [entry.name for entry in stamped] == ["late.fits", "early.fits"]


def test_a_frame_with_no_mjd_obs_is_never_the_earliest_frame(log: Any) -> None:
    # ARRANGE
    noTime = read_on_target_frame(
        raw_science_header("VIS", arcfile="none.fits", tplStart=LATER_TEMPLATE, **{"MJD-OBS": None}),
        _kw(log),
        "none_raw.fits",
        "VIS",
        log,
    )
    timed = _entry(log, "timed", mjd=61000.1, tplStart=EARLIER_TEMPLATE)

    # ACT
    stamped = with_product_template_start((noTime, timed))

    # ASSERT
    assert {entry.productTplStart for entry in stamped} == {EARLIER_TEMPLATE}


def test_the_product_template_start_stays_when_the_earliest_frame_leaves_the_list(log: Any) -> None:
    # ARRANGE: THE EARLIEST FRAME IS REJECTED LATER, AS WHEN ITS NOD POSITION FINDS NO OBJECT TRACE
    entries = _two_templates(log)

    # ACT
    kept = without_frames(entries, ["early_raw.fits"], "no object trace was found", log)

    # ASSERT
    assert [entry.name for entry in kept] == ["late.fits"]
    assert kept[0].productTplStart == EARLIER_TEMPLATE


def test_the_product_template_start_is_that_of_the_earliest_frame_that_has_one(log: Any) -> None:
    # ARRANGE: THE EARLIEST FRAME HAS NO TPL START, SO THE SOF ORDER MUST NOT DECIDE THE NAME EITHER
    bare = _entry(log, "bare", mjd=61000.1, tplStart=None)
    later = _entry(log, "later", mjd=61000.5, tplStart=LATER_TEMPLATE)
    latest = _entry(log, "latest", mjd=61000.9, tplStart="2026-01-02T07:00:00")

    # ACT
    stamped = with_product_template_start((latest, bare, later))

    # ASSERT
    assert [entry.productTplStart for entry in stamped] == [LATER_TEMPLATE] * 3


def test_the_product_template_start_is_none_when_no_frame_has_a_template_start(log: Any) -> None:
    # ARRANGE
    entries = (_entry(log, "a", mjd=61000.1, tplStart=None), _entry(log, "b", mjd=61000.5, tplStart=None))

    # ACT
    stamped = with_product_template_start(entries)

    # ASSERT
    assert [entry.productTplStart for entry in stamped] == [None, None]


def test_selecting_frames_by_name_gives_a_list_that_is_not_the_final_one_and_has_no_product_template(log: Any) -> None:
    # ARRANGE
    entries = _two_templates(log)

    # ACT
    selected = frames_named(entries, ["late_raw.fits", "early_raw.fits"])

    # ASSERT: ONLY A LIST BUILT WHOLE AND NARROWED BY REJECTIONS IS THE FINAL ONE
    assert [entry.productTemplate for entry in selected] == [None, None]
    assert [(entry.name, entry.tplStart, entry.mjdObs) for entry in selected] == [
        (entry.name, entry.tplStart, entry.mjdObs) for entry in entries
    ]
    assert all(entry.productTemplate is not None for entry in entries)


def test_the_template_start_card_that_stamping_adds_has_a_comment(log: Any) -> None:
    # ARRANGE
    header = raw_science_header("VIS", tplStart=None)

    # ACT
    stamped = with_frame_accounting(header, _two_templates(log))

    # ASSERT
    assert stamped.comments["ESO TPL START"]


def test_an_empty_list_has_no_product_template_start() -> None:
    # ACT / ASSERT
    assert with_product_template_start(()) == ()


def test_stamping_sets_the_template_start_of_the_earliest_frame_on_the_copy(log: Any) -> None:
    # ARRANGE: THE HEADER IS THAT OF THE FIRST FRAME READ FROM THE SOF, WHICH IS THE LATER TEMPLATE
    header = raw_science_header("VIS", arcfile="late.fits", tplStart=LATER_TEMPLATE)
    entries = _two_templates(log)

    # ACT
    stamped = with_frame_accounting(header, entries)

    # ASSERT
    assert stamped["ESO TPL START"] == EARLIER_TEMPLATE
    assert header["ESO TPL START"] == LATER_TEMPLATE


def test_stamping_a_list_whose_earliest_frame_left_still_gives_its_template_start(log: Any) -> None:
    # ARRANGE
    header = raw_science_header("VIS", arcfile="late.fits", tplStart=LATER_TEMPLATE)
    kept = without_frames(_two_templates(log), ["early_raw.fits"], "no object trace was found", log)

    # ACT
    stamped = with_frame_accounting(header, kept)

    # ASSERT: THE PRODUCT KEEPS THE NAME OF THE REJECTED FRAME'S TEMPLATE
    assert stamped["ESO TPL START"] == EARLIER_TEMPLATE
    assert stamped["PROV1"] == "late"


def test_stamping_a_header_with_no_template_start_card_adds_a_card_astropy_writes_without_a_warning(
    log: Any, recwarn: pytest.WarningsRecorder
) -> None:
    # ARRANGE
    header = raw_science_header("VIS", tplStart=None)

    # ACT
    stamped = with_frame_accounting(header, _two_templates(log))
    written = fits.Header.fromstring(stamped.tostring())

    # ASSERT
    assert written["ESO TPL START"] == EARLIER_TEMPLATE
    assert not [w for w in recwarn if "HIERARCH" in str(w.message)]


def test_stamping_leaves_the_template_start_card_alone_when_the_list_has_none(log: Any) -> None:
    # ARRANGE
    header = raw_science_header("VIS", tplStart=LATER_TEMPLATE)

    # ACT
    stamped = with_frame_accounting(header, (_entry(log, "a", tplStart=None),))

    # ASSERT
    assert stamped["ESO TPL START"] == LATER_TEMPLATE


def test_a_frame_reads_its_template_id_and_exposure_number(log: Any) -> None:
    # ARRANGE
    header = raw_science_header("VIS", **_template_cards(EARLIER_ID, EARLIER_EXPNO))

    # ACT
    entry = read_on_target_frame(header, _kw(log), "frame.fits", "VIS", log)

    # ASSERT
    assert (entry.tplId, entry.tplExpno) == (EARLIER_ID, EARLIER_EXPNO)


def test_the_product_template_is_the_three_template_cards_of_the_earliest_frame(log: Any) -> None:
    # ARRANGE / ACT
    entries = _two_templates(log)

    # ASSERT
    expected = product_template(EARLIER_TEMPLATE, EARLIER_ID, EARLIER_EXPNO)
    assert [entry.productTemplate for entry in entries] == [expected, expected]


def test_the_product_template_comes_from_the_earliest_frame_that_has_a_template_start(log: Any) -> None:
    # ARRANGE: THE EARLIEST FRAME HAS AN ID BUT NO START, SO ITS ID MUST NOT MIX WITH THE START OF ANOTHER FRAME
    noStart = _entry(log, "nostart", mjd=61000.1, tplStart=None, **_template_cards("OTHER_ID", 9))
    later = _entry(log, "later", mjd=61000.5, tplStart=LATER_TEMPLATE, **_template_cards(LATER_ID, LATER_EXPNO))

    # ACT
    stamped = with_product_template_start((later, noStart))

    # ASSERT
    assert {entry.productTemplate for entry in stamped} == {product_template(LATER_TEMPLATE, LATER_ID, LATER_EXPNO)}


def test_stamping_sets_the_three_template_cards_of_the_earliest_frame_and_leaves_the_obs_id_card(log: Any) -> None:
    # ARRANGE: THE HEADER IS THAT OF THE FIRST FRAME READ FROM THE SOF, WHICH IS THE LATER TEMPLATE
    header = raw_science_header(
        "VIS", arcfile="late.fits", tplStart=LATER_TEMPLATE, **_template_cards(LATER_ID, LATER_EXPNO)
    )

    # ACT
    stamped = with_frame_accounting(header, _two_templates(log))

    # ASSERT
    assert (stamped["ESO TPL START"], stamped["ESO TPL ID"], stamped["ESO TPL EXPNO"]) == (
        EARLIER_TEMPLATE,
        EARLIER_ID,
        EARLIER_EXPNO,
    )
    assert stamped["ESO OBS ID"] == header["ESO OBS ID"]
    assert stamped["MJD-OBS"] == 61000.1


def test_stamping_removes_a_template_card_the_earliest_frame_has_no_value_for(log: Any) -> None:
    # ARRANGE
    header = raw_science_header("VIS", tplStart=LATER_TEMPLATE, **_template_cards(LATER_ID, LATER_EXPNO))
    entry = _entry(log, "early", mjd=61000.1, tplStart=EARLIER_TEMPLATE)

    # ACT
    stamped = with_frame_accounting(header, with_product_template_start((entry,)))

    # ASSERT
    assert stamped["ESO TPL START"] == EARLIER_TEMPLATE
    assert "ESO TPL ID" not in stamped and "ESO TPL EXPNO" not in stamped
    assert header["ESO TPL ID"] == LATER_ID


def test_stamping_an_intermediate_list_leaves_all_three_template_cards_of_the_frame_header(log: Any) -> None:
    # ARRANGE: THE HEADER IS THE LATE FRAME'S
    header = raw_science_header(
        "VIS", arcfile="late.fits", tplStart=LATER_TEMPLATE, **_template_cards(LATER_ID, LATER_EXPNO)
    )
    # THE LIST OF THE LATE FRAME ON ITS OWN, AS A PER-FRAME SPECTRUM GETS IT
    entries = frames_named(_two_templates(log), ["late_raw.fits"])

    # ACT
    stamped = with_frame_accounting(header, entries)

    # ASSERT
    assert (stamped["ESO TPL START"], stamped["ESO TPL ID"], stamped["ESO TPL EXPNO"]) == (
        LATER_TEMPLATE,
        LATER_ID,
        LATER_EXPNO,
    )


# STAMPING A HEADER


def test_stamping_gives_a_copy_and_leaves_the_frame_header_unchanged(log: Any) -> None:
    # ARRANGE
    header = raw_science_header("VIS", exptime=600.0)
    before = header.copy()
    entries = (_entry(log, "a", mjd=61000.0, exptime=600.0), _entry(log, "b", mjd=61000.1, exptime=600.0))

    # ACT
    stamped = with_frame_accounting(header, entries)

    # ASSERT
    assert stamped is not header
    assert header == before
    assert header["EXPTIME"] == 600.0
    assert stamped["EXPTIME"] == 1200.0
    assert stamped["NCOMBINE"] == 2


def test_stamping_removes_the_accounting_cards_an_earlier_stamp_left(log: Any) -> None:
    # ARRANGE
    stale = raw_science_header(
        "VIS", PROV1="old1", PROV2="old2", PROV3="old3", OBID1=1, OBID2=2, PROGID1="old", PROG_ID="MULTI", NCOMBINE=3
    )
    stale["TEXPTIME"] = 99.0
    stale["MJD-END"] = 1.0
    entries = (_entry(log, "a", mjd=61000.0),)

    # ACT
    stamped = with_frame_accounting(stale, entries)

    # ASSERT
    assert stamped["PROV1"] == "a"
    assert not {"PROV2", "PROV3", "OBID2", "PROGID1"} & set(stamped)
    assert stamped["PROG_ID"] == "115.ABCD.001"
    assert stamped["NCOMBINE"] == 1


def test_stamping_a_list_of_unknown_time_removes_the_raw_exptime_so_it_cannot_pass_for_a_total(log: Any) -> None:
    # ARRANGE
    header = raw_science_header("VIS", exptime=600.0)
    noTime = raw_science_header("VIS")
    del noTime["EXPTIME"]
    entries = (read_on_target_frame(noTime, _kw(log), "a_raw.fits", "VIS", log),)

    # ACT
    stamped = with_frame_accounting(header, entries)

    # ASSERT
    assert "EXPTIME" not in stamped and "TEXPTIME" not in stamped


def test_stamping_replaces_the_pointing_with_the_target_position_and_sets_the_reference_frame(log: Any) -> None:
    # ARRANGE: A RAW HEADER WITH THE POINTING AND AN OLD REFERENCE FRAME
    header = raw_science_header("VIS", RA=7.58343, DEC=-33.25143, RADECSYS="FK4", EQUINOX=1950.0, OBJECT="SN2026ob")
    entries = (
        _entry(
            log, "a", mjd=61000.0, **{"HIERARCH ESO TEL TARG ALPHA": 3019.8, "HIERARCH ESO TEL TARG DELTA": -331501.08}
        ),
    )

    # ACT
    stamped = with_frame_accounting(header, entries, log)

    # ASSERT
    assert stamped["RA"] == pytest.approx(7.5825, abs=1e-9)
    assert stamped["DEC"] == pytest.approx(-33.2503, abs=1e-9)
    assert stamped.comments["RA"] == "[deg] Spectroscopic target position (J2000)"
    assert (stamped["RADESYS"], stamped["EQUINOX"], stamped["OBJECT"]) == ("FK5", 2000.0, "SN2026ob")
    assert "RADECSYS" not in stamped
    assert header["RA"] == 7.58343


def test_stamping_with_no_target_position_removes_the_pointing_and_warns_once(log: Any) -> None:
    # ARRANGE
    header = raw_science_header("VIS", RA=7.58343, DEC=-33.25143, RADECSYS="FK5", EQUINOX=2000.0)
    entries = (_entry(log, "a", mjd=61000.0), _entry(log, "b", mjd=61000.1))

    # ACT
    stamped = with_frame_accounting(header, entries, log)

    # ASSERT
    assert not {"RA", "DEC", "RADESYS", "RADECSYS", "EQUINOX"} & set(stamped)
    assert len([message for message in _warnings(log) if "ESO TEL TARG" in message]) == 1


def test_stamping_without_a_logger_does_not_lose_the_warning(log: Any, caplog: pytest.LogCaptureFixture) -> None:
    # ARRANGE
    header = raw_science_header("VIS", RA=7.58343, DEC=-33.25143)
    entry = read_on_target_frame(header, _kw(log), "a_raw.fits", "VIS", log)

    # ACT
    with caplog.at_level("WARNING"):
        stamped = with_frame_accounting(header, (entry,))

    # ASSERT
    assert "RA" not in stamped
    assert any("ESO TEL TARG" in record.getMessage() for record in caplog.records)


@pytest.mark.parametrize("entries", [None, ()])
def test_stamping_with_no_list_removes_only_the_pointing_on_a_copy(entries: Any) -> None:
    # ARRANGE
    header = raw_science_header("VIS", RA=7.58343, DEC=-33.25143, RADECSYS="FK5", EQUINOX=2000.0, OBJECT="SN2026ob")
    header["NCOMBINE"] = 3
    header["PROV1"] = "SOXS.old"
    header["EXPTIME"] = 600.0

    # ACT
    stamped = with_frame_accounting(header, entries)

    # ASSERT
    assert stamped is not header
    assert not {"RA", "DEC", "RADESYS", "RADECSYS", "EQUINOX"} & set(stamped)
    assert (stamped["OBJECT"], stamped["NCOMBINE"], stamped["PROV1"]) == ("SN2026ob", 3, "SOXS.old")
    assert stamped["EXPTIME"] == 600.0
    assert header["RA"] == 7.58343


def test_programme_cards_give_the_one_id_as_prog_id() -> None:
    # ACT
    cards = programme_cards(["115.ABCD.001"])

    # ASSERT
    assert [(keyword, value) for keyword, value, _ in cards] == [("PROG_ID", "115.ABCD.001")]


def test_programme_cards_give_multi_and_a_progid_card_for_each_of_several_ids() -> None:
    # ACT
    cards = programme_cards(["115.ABCD.001", "115.WXYZ.002"])

    # ASSERT
    assert [(keyword, value) for keyword, value, _ in cards] == [
        ("PROG_ID", "MULTI"),
        ("PROGID1", "115.ABCD.001"),
        ("PROGID2", "115.WXYZ.002"),
    ]


def test_programme_cards_are_empty_for_no_programme() -> None:
    # ACT / ASSERT
    assert programme_cards([]) == []
