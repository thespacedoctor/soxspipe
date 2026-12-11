"""The join SOF sorts after every science SOF of a workspace prepared with a longer SOF map (DY-2729).

A plain `prep` keeps the `recipe_order` of the `raw_frame_sets` rows it already wrote. DY-2729 removed two entries
from the SOF maps, so a workspace prepared before it holds science sets numbered above the new map length. The
reducer runs the sets in `recipe_order`, so the join must still follow them.
"""

from __future__ import annotations

from importlib import import_module
from pathlib import Path
from typing import Any

import pytest

from soxspipe.commonutils.data_organiser import data_organiser
from tests.factories import workspace_organiser

pytestmark = pytest.mark.integration

# THE NUMBER OF SOF MAP ENTRIES DY-2729 REMOVED
REMOVED_ENTRIES = 2


def _organiser(tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch) -> tuple[data_organiser, list[int]]:
    """Return a SOXS organiser on a template database, and the list the join build's `recipeOrder` goes into."""
    organiser = workspace_organiser(tmp_path, log=log)
    organiser.conn, _ = organiser._get_or_create_db_connection()
    organiser._select_instrument(inst="soxs")
    monkeypatch.setattr(organiser, "_delete_sof_files", lambda *_: None)
    organiser.sessionPath = str(tmp_path / "session")
    orders: list[int] = []

    def build_join_sofs(
        conn: Any, log: Any, sofMapTable: str, recipeOrder: int, supersededFilepaths: frozenset[str] = frozenset()
    ) -> list[str]:
        orders.append(recipeOrder)
        return []

    monkeypatch.setattr(import_module("soxspipe.commonutils.join_sofs"), "build_join_sofs", build_join_sofs)
    return organiser, orders


def _add_set(organiser: data_organiser, sof: str, recipe: str, recipeOrder: int) -> None:
    organiser.conn.execute(
        "INSERT INTO raw_frame_sets (sof, recipe, recipe_order, complete) VALUES (?, ?, ?, 1)",
        (sof, recipe, recipeOrder),
    )
    organiser.conn.commit()


def test_the_join_follows_the_last_recipe_of_the_sof_map_in_a_new_workspace(tmp_path, log, monkeypatch) -> None:
    # ARRANGE
    organiser, orders = _organiser(tmp_path, log, monkeypatch)
    _add_set(organiser, "science.sof", "offset_obj", len(organiser.sofMapLookup) - 1)

    # ACT
    organiser._build_join_sofs("sof_map_base")

    # ASSERT
    organiser.conn.close()
    assert orders == [len(organiser.sofMapLookup)]


def test_the_join_sorts_after_an_unprocessed_science_set_numbered_by_the_longer_old_map(
    tmp_path, log, monkeypatch
) -> None:
    # ARRANGE: THE OLD MAP NUMBERED ITS LAST SCIENCE ENTRY ONE BELOW ITS OWN, LONGER, LENGTH
    organiser, orders = _organiser(tmp_path, log, monkeypatch)
    oldScienceOrder = len(organiser.sofMapLookup) + REMOVED_ENTRIES - 1
    _add_set(organiser, "old-science.sof", "offset_obj", oldScienceOrder)

    # ACT
    organiser._build_join_sofs("sof_map_base")
    _add_set(organiser, "join.sof", "join", orders[0])
    reducerOrder = [
        row[0]
        for row in organiser.conn.execute(
            "SELECT sof FROM raw_frame_sets WHERE recipe_order IS NOT NULL AND complete = 1 ORDER BY recipe_order, sof"
        )
    ]

    # ASSERT
    organiser.conn.close()
    assert orders[0] > oldScienceOrder
    assert reducerOrder == ["old-science.sof", "join.sof"]


def test_an_old_join_set_does_not_push_the_join_order_up(tmp_path, log, monkeypatch) -> None:
    # ARRANGE: THE OLD JOIN ROW HELD THE OLD MAP LENGTH; ONLY NON-JOIN SETS DECIDE THE ORDER
    organiser, orders = _organiser(tmp_path, log, monkeypatch)
    _add_set(organiser, "old-join.sof", "join", len(organiser.sofMapLookup) + REMOVED_ENTRIES)

    # ACT
    organiser._build_join_sofs("sof_map_base")

    # ASSERT
    organiser.conn.close()
    assert orders == [len(organiser.sofMapLookup)]
