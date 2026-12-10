"""Unit tests for the frame types that `prep` groups into one set (DY-2704)."""

from __future__ import annotations

import pytest

from soxspipe.commonutils.instrument_identifier import SOXS_INSTRUMENT, XSH_INSTRUMENT
from soxspipe.commonutils.merged_frame_types import joined_lamps, type_query_sets

pytestmark = pytest.mark.unit

FLAT_TYPES = ["LAMP,FLAT", "LAMP,DFLAT", "LAMP,QFLAT"]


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
