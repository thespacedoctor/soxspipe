"""Tests for the developer script that brings the per-arm views of the packaged workspace database template up to date
(DY-2669, DY-2684).

Every test changes a copy of the template under `tmp_path`, never the packaged file.
"""

from __future__ import annotations

import shutil
import sqlite3
import sys
from contextlib import closing
from pathlib import Path

import pytest

from soxspipe.commonutils.raw_frames_valid_view import raw_frames_valid_sql
from soxspipe.commonutils.workspace_arm_views import ARMS, arm_view_sql
from tests.unit._tools_loader import load_tool

pytestmark = pytest.mark.unit

update_tool = load_tool("update_workspace_template_views")


def _views(database: Path) -> dict[str, str]:
    with closing(sqlite3.connect(database)) as connection:
        return dict(connection.execute("SELECT name, sql FROM sqlite_master WHERE type = 'view'"))


@pytest.fixture(name="templateCopy")
def template_copy_fixture(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """A copy of the packaged template with its UVB views dropped."""
    # THE TOOL PUTS THE REPOSITORY ROOT AT THE FRONT OF `sys.path`, SO RESTORE THE LIST AFTER THE TEST
    monkeypatch.setattr(sys, "path", list(sys.path))
    copy = tmp_path / "soxspipe.db"
    shutil.copyfile(update_tool.TEMPLATE_DB, copy)
    with closing(sqlite3.connect(copy)) as connection:
        for name in arm_view_sql("UVB"):
            connection.execute(f"DROP VIEW IF EXISTS `{name}`")
        connection.commit()
    return copy


def test_the_tool_adds_the_uvb_views_to_a_template_that_lacks_them(templateCopy: Path, capsys) -> None:
    # ARRANGE
    before = _views(templateCopy)
    assert not set(arm_view_sql("UVB")) & set(before)

    # ACT
    update_tool.main(templateCopy)

    # ASSERT
    after = _views(templateCopy)
    assert {name: after[name] for name in arm_view_sql("UVB")} == arm_view_sql("UVB")
    armViews = {name for arm in ARMS for name in arm_view_sql(arm)}
    assert {name: after[name] for name in before if name not in armViews} == {
        name: sql for name, sql in before.items() if name not in armViews
    }
    assert f"{len(before)} views before, {len(after)} after" in capsys.readouterr().out


def test_the_tool_replaces_an_arm_view_that_sorts_by_the_string_mjd_obs(templateCopy: Path) -> None:
    # ARRANGE
    current = arm_view_sql("NIR")["raw_02_nir_mdark"]
    with closing(sqlite3.connect(templateCopy)) as connection:
        connection.execute("DROP VIEW `raw_02_nir_mdark`")
        connection.execute(current.replace('"mjd-obs"', "'mjd-obs'"))
        connection.commit()

    # ACT
    update_tool.main(templateCopy)

    # ASSERT
    assert _views(templateCopy)["raw_02_nir_mdark"] == current


def test_the_packaged_template_holds_the_current_view_of_every_arm() -> None:
    # ACT
    stored = _views(update_tool.TEMPLATE_DB)

    # ASSERT
    assert {name: stored.get(name) for arm in ARMS for name in arm_view_sql(arm)} == {
        name: sql for arm in ARMS for name, sql in arm_view_sql(arm).items()
    }


def test_the_tool_replaces_an_old_raw_frames_valid_view(templateCopy: Path) -> None:
    # ARRANGE
    with closing(sqlite3.connect(templateCopy)) as connection:
        connection.execute("DROP VIEW raw_frames_valid")
        connection.execute("CREATE VIEW raw_frames_valid AS SELECT * FROM raw_frames")
        connection.commit()

    # ACT
    update_tool.main(templateCopy)

    # ASSERT
    assert _views(templateCopy)["raw_frames_valid"] == raw_frames_valid_sql()


def test_a_second_run_of_the_tool_changes_no_view(templateCopy: Path) -> None:
    update_tool.main(templateCopy)
    afterFirstRun = _views(templateCopy)

    update_tool.main(templateCopy)

    assert _views(templateCopy) == afterFirstRun


def test_the_tool_refuses_a_template_that_does_not_exist_and_creates_no_file(tmp_path: Path) -> None:
    missing = tmp_path / "missing.db"

    with pytest.raises(FileNotFoundError, match="no template database"):
        update_tool.main(missing)

    assert not missing.exists()


def test_the_tool_refuses_a_view_definition_from_outside_its_repository(
    templateCopy: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    otherRepository = tmp_path / "other-repository"
    otherRepository.mkdir()
    monkeypatch.setattr(update_tool, "REPO_ROOT", otherRepository)
    before = _views(templateCopy)

    with pytest.raises(RuntimeError, match="not from"):
        update_tool.main(templateCopy)

    assert _views(templateCopy) == before
