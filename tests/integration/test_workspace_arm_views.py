"""Integration contracts for the per-arm views of the packaged workspace database template (DY-2669)."""

from __future__ import annotations

import re
import sqlite3
from contextlib import closing
from pathlib import Path

import pytest

import soxspipe
from soxspipe.commonutils.workspace_arm_views import ARMS, arm_view_sql
from tests.factories import insert_frames, raw_frame_table, workspace_organiser

pytestmark = pytest.mark.integration

TEMPLATE_DB = Path(soxspipe.__file__).parent / "resources" / "soxspipe.db"
ARM_VIEW_NAME = re.compile(r"^(?:raw|product)_\d\d_(vis|nir|uvb)_")


def _stored_views() -> dict[str, str]:
    with closing(sqlite3.connect(f"file:{TEMPLATE_DB}?mode=ro", uri=True)) as connection:
        return dict(connection.execute("SELECT name, sql FROM sqlite_master WHERE type = 'view'"))


def _arm_views(stored: dict[str, str], arm: str) -> dict[str, str]:
    return {
        name: sql for name, sql in stored.items() if (match := ARM_VIEW_NAME.match(name)) and match[1] == arm.lower()
    }


def _arm_free_names(views: dict[str, str], arm: str) -> set[str]:
    return {name.replace(f"_{arm.lower()}_", "_ARM_") for name in views}


def _collapse_whitespace(sql: str) -> str:
    return re.sub(r"\s+", " ", sql).strip()


def test_the_template_has_a_uvb_counterpart_of_every_vis_view() -> None:
    stored = _stored_views()

    visViews = _arm_views(stored, "VIS")

    assert visViews
    assert _arm_free_names(_arm_views(stored, "UVB"), "UVB") == _arm_free_names(visViews, "VIS")


@pytest.mark.parametrize("arm", ARMS)
def test_the_template_holds_every_view_that_the_definition_makes_for_each_arm(arm: str) -> None:
    stored = _arm_views(_stored_views(), arm)

    assert set(stored) == set(arm_view_sql(arm))


def test_the_template_uvb_views_are_the_generated_text() -> None:
    stored = _arm_views(_stored_views(), "UVB")

    assert stored == arm_view_sql("UVB")


@pytest.mark.parametrize("arm", ["VIS", "NIR"])
def test_the_definition_reproduces_the_hand_made_vis_and_nir_views_apart_from_spacing(arm: str) -> None:
    stored = _arm_views(_stored_views(), arm)

    reproduced = {name: _collapse_whitespace(sql) for name, sql in arm_view_sql(arm).items()}

    assert {name: _collapse_whitespace(sql) for name, sql in stored.items()} == reproduced


def test_the_template_has_no_arm_view_that_names_an_unknown_arm() -> None:
    names = [name for name in _stored_views() if re.match(r"^(raw|product)_\d\d_", name)]

    assert names
    assert all(ARM_VIEW_NAME.match(name) for name in names)


def _workspace_views(organiser) -> dict[str, str]:
    return dict(organiser.conn.execute("SELECT name, sql FROM sqlite_master WHERE type = 'view'"))


@pytest.fixture(name="oldWorkspace")
def old_workspace_fixture(tmp_path, log, monkeypatch):
    """A workspace made from a template that has no UVB view, ready to `prepare`."""
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    organiser = workspace_organiser(tmp_path, log=log)
    connection, _ = organiser._get_or_create_db_connection()
    organiser.conn = connection
    for name in arm_view_sql("UVB"):
        connection.execute(f"DROP VIEW IF EXISTS `{name}`")
    connection.commit()
    insert_frames(connection, raw_frame_table())
    organiser.session_create("science")
    monkeypatch.setattr(organiser, "_fits_files_exist", lambda: True)
    monkeypatch.setattr(organiser, "_move_misc_files", lambda: None)
    monkeypatch.setattr(organiser, "_sync_raw_frames", lambda: organiser._select_instrument(inst="SOXS"))
    yield organiser
    organiser.conn.close()


def test_prepare_adds_the_uvb_views_to_a_workspace_that_lacks_them_without_a_refresh(oldWorkspace) -> None:
    # ARRANGE
    assert _arm_views(_workspace_views(oldWorkspace), "UVB") == {}

    # ACT
    oldWorkspace.prepare(report=False)

    # ASSERT
    assert _arm_views(_workspace_views(oldWorkspace), "UVB") == arm_view_sql("UVB")
    assert oldWorkspace.conn.execute("SELECT count(*) FROM raw_frames").fetchone() == (2,)
