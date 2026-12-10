"""Unit tests for the frame types that `prep` groups into one set (DY-2704)."""

from __future__ import annotations

import pandas as pd
import pytest

from soxspipe.commonutils.instrument_identifier import SOXS_INSTRUMENT, XSH_INSTRUMENT
from soxspipe.commonutils.merged_frame_types import (
    FRAME_TYPES_COLUMN,
    drop_incomplete_merged_sets,
    joined_lamps,
    merged_arms,
    type_query_sets,
)
from tests.conftest import RecordingLogger

pytestmark = pytest.mark.unit

FLAT_TYPES = ["LAMP,FLAT", "LAMP,DFLAT", "LAMP,QFLAT"]
D2 = "LAMP,DFLAT"
QTH = "LAMP,QFLAT"


def test_the_xshooter_uvb_lamp_flat_types_are_queried_together_in_place_of_the_first() -> None:
    # ACT
    typeSets = type_query_sets(XSH_INSTRUMENT, FLAT_TYPES)

    # ASSERT
    assert typeSets == [("LAMP,FLAT",), ("LAMP,DFLAT", "LAMP,QFLAT")]


def test_the_merged_set_takes_the_place_of_whichever_of_its_types_the_map_lists_first() -> None:
    # ACT
    typeSets = type_query_sets(XSH_INSTRUMENT, ["LAMP,QFLAT", "LAMP,FLAT", "LAMP,DFLAT"])

    # ASSERT
    assert typeSets == [("LAMP,DFLAT", "LAMP,QFLAT"), ("LAMP,FLAT",)]


def test_a_map_entry_with_only_one_lamp_flat_type_queries_it_alone() -> None:
    # ACT
    typeSets = type_query_sets(XSH_INSTRUMENT, ["LAMP,FLAT", "LAMP,DFLAT"])

    # ASSERT
    assert typeSets == [("LAMP,FLAT",), ("LAMP,DFLAT",)]


def test_soxs_queries_every_type_alone() -> None:
    # ACT
    typeSets = type_query_sets(SOXS_INSTRUMENT, FLAT_TYPES)

    # ASSERT
    assert typeSets == [("LAMP,FLAT",), ("LAMP,DFLAT",), ("LAMP,QFLAT",)]


def test_the_lamps_of_a_merged_set_are_joined_once_each_in_frame_order() -> None:
    # ACT
    lamp = joined_lamps(["UVB_Low_D2", "UVB_Low_D2", "UVB_High", "UVB_High"])

    # ASSERT
    assert lamp == "UVB_Low_D2_UVB_High"


@pytest.mark.parametrize(
    ("instrument", "types", "arms"),
    [
        (XSH_INSTRUMENT, ("LAMP,DFLAT", "LAMP,QFLAT"), ("UVB",)),
        (XSH_INSTRUMENT, ("LAMP,QFLAT", "LAMP,DFLAT"), ("UVB",)),
        (XSH_INSTRUMENT, ("LAMP,FLAT",), ()),
        (SOXS_INSTRUMENT, ("LAMP,DFLAT", "LAMP,QFLAT"), ()),
    ],
)
def test_only_the_xshooter_uvb_arm_merges_the_lamp_flat_types(instrument, types, arms) -> None:
    # ACT
    mergedArms = merged_arms(instrument, types)

    # ASSERT
    assert mergedArms == arms


def _sets(*rows):
    """Return a `rawGroups` frame of sets, each (arm, SOF name, frame types)."""
    return pd.DataFrame(
        [
            {"eso seq arm": arm, "sof": sof, "counts": len(types), FRAME_TYPES_COLUMN: list(types)}
            for arm, sof, types in rows
        ]
    )


def test_a_uvb_set_is_kept_only_with_the_minimum_frames_of_each_lamp() -> None:
    # ARRANGE
    log = RecordingLogger()
    rawGroups = _sets(
        ("UVB", "both.sof", [D2] * 3 + [QTH] * 3),
        ("UVB", "short-qth.sof", [D2] * 3 + [QTH]),
        ("UVB", "no-qth.sof", [D2] * 5),
        ("VIS", "vis.sof", [D2] * 5),
    )

    # ACT
    kept = drop_incomplete_merged_sets(rawGroups, (D2, QTH), ("UVB",), 3, log)

    # ASSERT
    assert list(kept["sof"]) == ["both.sof", "vis.sof"]
    warnings = [message for level, message in log.messages if level == "warning"]
    assert len(warnings) == 2
    assert "short-qth.sof" in warnings[0] and "3 LAMP,DFLAT, 1 LAMP,QFLAT" in warnings[0]


def test_a_dropped_set_is_warned_about_once_per_session() -> None:
    # ARRANGE
    log = RecordingLogger()
    loggedSkips: set[tuple[str, int]] = set()
    rawGroups = _sets(("UVB", "no-qth.sof", [D2] * 5))

    # ACT
    for _ in range(2):
        drop_incomplete_merged_sets(rawGroups, (D2, QTH), ("UVB",), None, log, loggedSkips)

    # ASSERT
    assert len([message for level, message in log.messages if level == "warning"]) == 1
