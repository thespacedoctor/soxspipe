"""Integration contracts for the template workspaces that the data organiser tests copy, not rebuild (DY-2632)."""

from __future__ import annotations

import os
import sqlite3
from contextlib import closing
from pathlib import Path

import pytest

from tests.conftest import RecordingLogger
from tests.factories import (
    insert_frames,
    raw_frame_table,
    workspace_organiser,
)
from tests.factories.workspaces import WorkspaceTemplates, frames_digest, freeze_workspace, thaw_workspace

pytestmark = pytest.mark.integration

MBIAS = "20240102T030405_VIS_1X1_FAST_MBIAS_SOXS.sof"
PINS = {MBIAS: MBIAS}


def _build_alpha_workspace(scratch, log, patch):
    """Build a workspace that holds the two biases, has a session `alpha` and a pin held only in memory."""
    organiser = workspace_organiser(scratch, log=log)
    organiser.conn, _ = organiser._get_or_create_db_connection()
    insert_frames(organiser.conn, raw_frame_table())
    organiser.session_create("alpha")
    organiser.pinnedSofNames = dict(PINS)
    return organiser


def _build_empty_workspace(scratch, log, patch):
    organiser = workspace_organiser(scratch, log=log)
    organiser.conn, _ = organiser._get_or_create_db_connection()
    organiser.session_create("alpha")
    return organiser


def _raw_files(root):
    with closing(sqlite3.connect(Path(root) / "soxspipe.db")) as connection:
        return sorted(row[0] for row in connection.execute("SELECT file FROM raw_frames"))


@pytest.fixture(scope="module")
def templates(tmp_path_factory):
    return WorkspaceTemplates(tmp_path_factory.mktemp("template-tests"), logFactory=RecordingLogger)


@pytest.fixture(scope="module")
def alpha_template(templates):
    return templates.get("alpha", _build_alpha_workspace)


def test_a_thawed_workspace_holds_the_rows_and_the_sof_files_of_the_template(alpha_template, tmp_path, log) -> None:
    # ACT
    organiser = thaw_workspace(alpha_template, tmp_path, log=log)

    # ASSERT
    assert _raw_files(organiser.rootDir) == _raw_files(alpha_template.root) == ["bias-1.fits", "bias-2.fits"]
    assert organiser.conn.execute("SELECT count(*) FROM raw_frames").fetchone() == (2,)
    sofFiles = sorted(path.name for path in (Path(organiser.sessionPath) / "sof").glob("*.sof"))
    assert sofFiles == [MBIAS]


def test_every_link_of_a_thawed_workspace_points_into_the_copy(alpha_template, tmp_path, log) -> None:
    # ACT
    organiser = thaw_workspace(alpha_template, tmp_path, log=log)

    # ASSERT
    links = [path for path in Path(organiser.rootDir).iterdir() if path.is_symlink()]
    assert {path.name for path in links} == {"reduced", "qc", "sof", "soxspipe.yaml", "soxspipe.log"}
    for link in links:
        assert os.readlink(link).startswith(organiser.rootDir)
        assert Path(organiser.rootDir) in link.resolve().parents or link.name == "soxspipe.log"


def test_a_thawed_organiser_carries_the_in_memory_state_of_the_build(alpha_template, tmp_path, log) -> None:
    # ACT
    organiser = thaw_workspace(alpha_template, tmp_path, log=log)

    # ASSERT
    assert organiser.pinnedSofNames == PINS
    assert organiser.instrument == "SOXS"
    assert organiser.freshRun is True
    assert organiser.sofDir == str(Path(organiser.sessionPath) / "sof")
    assert callable(organiser.kw)
    assert log.messages == list(alpha_template.messages)


def test_writing_to_a_thawed_workspace_leaves_the_template_and_other_copies_alone(
    alpha_template, tmp_path_factory, log
) -> None:
    # ARRANGE
    first = thaw_workspace(alpha_template, tmp_path_factory.mktemp("first"), log=log)
    second = thaw_workspace(alpha_template, tmp_path_factory.mktemp("second"), log=RecordingLogger())

    # ACT
    first.conn.execute("DELETE FROM raw_frames")
    first.pinnedSofNames["other.sof"] = "other.sof"
    (Path(first.sessionPath) / "sof" / MBIAS).unlink()

    # ASSERT
    assert _raw_files(alpha_template.root) == ["bias-1.fits", "bias-2.fits"]
    assert second.conn.execute("SELECT count(*) FROM raw_frames").fetchone() == (2,)
    assert second.pinnedSofNames == PINS
    assert (Path(second.sessionPath) / "sof" / MBIAS).is_file()
    assert (Path(alpha_template.root) / "sessions" / "alpha" / "sof" / MBIAS).is_file()


def test_a_thawed_organiser_builds_the_same_sofs_as_the_organiser_that_was_frozen(templates, tmp_path, log) -> None:
    # ARRANGE
    template = templates.get("alpha", _build_alpha_workspace)
    organiser = thaw_workspace(template, tmp_path, log=log)
    sofBefore = organiser.conn.execute("SELECT file, sof FROM sof_map_alpha ORDER BY file").fetchall()

    # ACT
    organiser.build_sof_files()

    # ASSERT
    assert sofBefore
    assert organiser.conn.execute("SELECT file, sof FROM sof_map_alpha ORDER BY file").fetchall() == sofBefore


def test_the_cache_builds_a_template_once_for_each_key(tmp_path_factory) -> None:
    # ARRANGE
    cache = WorkspaceTemplates(tmp_path_factory.mktemp("cache-tests"), logFactory=RecordingLogger)
    built = []

    def build(scratch, log, patch):
        built.append(scratch)
        return _build_empty_workspace(scratch, log, patch)

    # ACT
    first = cache.get("empty", build)
    again = cache.get("empty", build)
    other = cache.get("other", build)

    # ASSERT
    assert again is first
    assert other is not first
    assert len(built) == 2
    assert first.root != other.root


def test_a_second_cache_over_the_same_folder_reuses_the_template_the_first_built_as_another_worker_would(
    tmp_path_factory, tmp_path, log
) -> None:
    # ARRANGE
    folder = tmp_path_factory.mktemp("shared-tests")
    built = []

    def build(scratch, templateLog, patch):
        built.append(scratch)
        return _build_alpha_workspace(scratch, templateLog, patch)

    first = WorkspaceTemplates(folder, logFactory=RecordingLogger).get("alpha", build)

    # ACT
    second = WorkspaceTemplates(folder, logFactory=RecordingLogger).get("alpha", build)
    organiser = thaw_workspace(second, tmp_path, log=log)

    # ASSERT
    assert len(built) == 1
    assert (second.root, second.messages) == (first.root, first.messages)
    assert organiser.pinnedSofNames == PINS
    assert organiser.kw.__self__.log is log
    assert organiser.conn.execute("SELECT count(*) FROM raw_frames").fetchone() == (2,)


def test_a_template_whose_database_holds_the_path_of_its_build_folder_is_refused(tmp_path_factory) -> None:
    # ARRANGE
    cache = WorkspaceTemplates(tmp_path_factory.mktemp("refuse-tests"), logFactory=RecordingLogger)

    def build(scratch, log, patch):
        organiser = _build_empty_workspace(scratch, log, patch)
        insert_frames(organiser.conn, raw_frame_table().assign(filepath=f"{scratch}/bias.fits"))
        return organiser

    # ACT
    with pytest.raises(ValueError, match="soxspipe.db"):
        cache.get("leaky", build)


def test_the_text_files_and_the_settings_of_a_thawed_workspace_name_the_copy_not_the_build_folder(
    alpha_template, tmp_path, log
) -> None:
    # ACT
    organiser = thaw_workspace(alpha_template, tmp_path, log=log)

    # ASSERT
    sessionYaml = (Path(organiser.sessionPath) / "soxspipe.yaml").read_text()
    assert str(tmp_path) in sessionYaml
    assert alpha_template.buildFolder not in sessionYaml
    assert alpha_template.buildFolder not in repr(organiser.settings)


def test_a_template_whose_state_holds_the_path_of_its_build_folder_is_refused(tmp_path_factory) -> None:
    # ARRANGE
    cache = WorkspaceTemplates(tmp_path_factory.mktemp("state-tests"), logFactory=RecordingLogger)

    def build(scratch, log, patch):
        organiser = _build_empty_workspace(scratch, log, patch)
        organiser.exportFolders = [Path(scratch) / "elsewhere"]
        return organiser

    # ACT
    with pytest.raises(ValueError, match="exportFolders"):
        cache.get("leaky", build)


def test_frames_digest_is_equal_for_equal_tables_and_differs_when_a_value_differs() -> None:
    # ARRANGE
    changed = raw_frame_table()
    changed.loc[0, "exptime"] = 99.0

    # ASSERT
    assert frames_digest(raw_frame_table(), raw_frame_table()) == frames_digest(raw_frame_table(), raw_frame_table())
    assert frames_digest(raw_frame_table()) != frames_digest(changed)
    assert frames_digest(raw_frame_table()) != frames_digest(raw_frame_table(), raw_frame_table())


def test_freeze_closes_the_connection_of_the_organiser(tmp_path, log) -> None:
    # ARRANGE
    organiser = _build_empty_workspace(tmp_path, log, None)
    connection = organiser.conn

    # ACT
    freeze_workspace(organiser)

    # ASSERT
    with pytest.raises(sqlite3.ProgrammingError):
        connection.execute("SELECT 1")
