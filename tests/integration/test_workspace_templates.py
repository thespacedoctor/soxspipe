"""Integration contracts for the template workspaces that the data organiser tests copy, not rebuild (DY-2632)."""

from __future__ import annotations

import builtins
import contextlib
import os
import pickle
import sqlite3
from contextlib import closing
from pathlib import Path
from typing import Any

import pytest

from soxspipe.commonutils import data_organiser
from tests.conftest import RecordingLogger
from tests.factories import (
    insert_frames,
    raw_frame_table,
    workspace_organiser,
)
from tests.factories.workspaces import (
    WorkspaceTemplate,
    WorkspaceTemplates,
    frames_digest,
    freeze_workspace,
    thaw_workspace,
)

pytestmark = pytest.mark.integration

MBIAS = "20240102T030405_VIS_1X1_FAST_MBIAS_SOXS.sof"
PINS = {MBIAS: MBIAS}


def _build_alpha_workspace(scratch: Path, log: Any, patch: pytest.MonkeyPatch) -> data_organiser:
    """Build a workspace that holds the two biases, has a session `alpha` and a pin held only in memory."""
    organiser = workspace_organiser(scratch, log=log)
    organiser.conn, _ = organiser._get_or_create_db_connection()
    insert_frames(organiser.conn, raw_frame_table())
    organiser.session_create("alpha")
    organiser.pinnedSofNames = dict(PINS)
    return organiser


def _build_empty_workspace(scratch: Path, log: Any, patch: pytest.MonkeyPatch) -> data_organiser:
    """Build a workspace that holds no frame and has a session `alpha`."""
    organiser = workspace_organiser(scratch, log=log)
    organiser.conn, _ = organiser._get_or_create_db_connection()
    organiser.session_create("alpha")
    return organiser


def _raw_files(root: Path) -> list[str]:
    with closing(sqlite3.connect(Path(root) / "soxspipe.db")) as connection:
        return sorted(row[0] for row in connection.execute("SELECT file FROM raw_frames"))


@pytest.fixture(scope="module")
def templates(tmp_path_factory: pytest.TempPathFactory) -> WorkspaceTemplates:
    return WorkspaceTemplates(tmp_path_factory.mktemp("template-tests"), logFactory=RecordingLogger)


@pytest.fixture(scope="module")
def alpha_template(templates: WorkspaceTemplates) -> WorkspaceTemplate:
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


def test_a_corrupt_stored_template_is_rebuilt_instead_of_failing(tmp_path_factory) -> None:
    # ARRANGE
    folder = tmp_path_factory.mktemp("corrupt-tests")
    built = []

    def build(scratch, log, patch):
        built.append(scratch)
        return _build_empty_workspace(scratch, log, patch)

    WorkspaceTemplates(folder, logFactory=RecordingLogger).get("empty", build)
    for stored in folder.glob("*.pickle"):
        stored.write_bytes(stored.read_bytes()[:10])

    # ACT
    template = WorkspaceTemplates(folder, logFactory=RecordingLogger).get("empty", build)

    # ASSERT
    assert len(built) == 2
    assert (template.root / "soxspipe.db").is_file()


def test_a_stored_template_is_private_and_leaves_no_temporary_file(tmp_path_factory) -> None:
    # ARRANGE
    folder = tmp_path_factory.mktemp("private-tests")

    # ACT
    WorkspaceTemplates(folder, logFactory=RecordingLogger).get("empty", _build_empty_workspace)

    # ASSERT
    stored = list(folder.glob("*.pickle"))
    assert len(stored) == 1
    assert stored[0].stat().st_mode & 0o077 == 0
    assert sorted(path.suffix for path in folder.iterdir() if path.is_file()) == [".lock", ".pickle"]


def test_a_failed_build_shows_its_own_error_every_time_and_leaves_no_build_folder(tmp_path_factory) -> None:
    # ARRANGE
    folder = tmp_path_factory.mktemp("failed-tests")
    cache = WorkspaceTemplates(folder, logFactory=RecordingLogger)

    def build(scratch, log, patch):
        raise RuntimeError("the build failed")

    # ACT
    with pytest.raises(RuntimeError, match="the build failed"):
        cache.get("failing", build)
    foldersAfterFirst = [path for path in folder.iterdir() if path.is_dir()]

    # ASSERT
    with pytest.raises(RuntimeError, match="the build failed"):
        cache.get("failing", build)
    assert foldersAfterFirst == []
    assert [path for path in folder.iterdir() if path.is_dir()] == []


def _fail_with(errorName):
    """Raise the built-in exception called ``errorName``: a stored template that does this when it is loaded."""
    raise getattr(builtins, errorName)("damaged store")


class _DamagedStore:
    """Pickles to a store that raises the named error when it is loaded."""

    def __init__(self, errorName):
        self.errorName = errorName

    def __reduce__(self):
        return _fail_with, (self.errorName,)


@pytest.mark.parametrize("errorName", ["ValueError", "AttributeError", "ImportError", "IndexError"])
def test_a_stored_template_that_raises_when_it_is_loaded_is_rebuilt(tmp_path_factory, errorName) -> None:
    # ARRANGE
    folder = tmp_path_factory.mktemp("damaged-tests")
    built = []

    def build(scratch, log, patch):
        built.append(scratch)
        return _build_empty_workspace(scratch, log, patch)

    WorkspaceTemplates(folder, logFactory=RecordingLogger).get("empty", build)
    for stored in folder.glob("*.pickle"):
        stored.write_bytes(pickle.dumps(_DamagedStore(errorName)))

    # ACT
    template = WorkspaceTemplates(folder, logFactory=RecordingLogger).get("empty", build)

    # ASSERT
    assert len(built) == 2
    assert (template.root / "soxspipe.db").is_file()


def test_a_failed_move_into_place_leaves_no_stored_template_and_no_temporary_file(
    tmp_path_factory, monkeypatch
) -> None:
    # ARRANGE
    folder = tmp_path_factory.mktemp("replace-tests")
    realReplace = os.replace

    def refuse_the_store(source, destination):
        if str(destination).endswith(".pickle"):
            raise OSError("disk full")
        return realReplace(source, destination)

    monkeypatch.setattr(os, "replace", refuse_the_store)

    # ACT
    with pytest.raises(OSError, match="disk full"):
        WorkspaceTemplates(folder, logFactory=RecordingLogger).get("empty", _build_empty_workspace)

    # ASSERT
    assert [path.name for path in folder.iterdir() if path.is_file() and path.suffix != ".lock"] == []


def test_a_failed_open_of_the_temporary_file_closes_its_descriptor_and_removes_it(
    tmp_path_factory, monkeypatch
) -> None:
    # ARRANGE
    folder = tmp_path_factory.mktemp("fdopen-tests")
    descriptors = []

    def refuse_to_open(descriptor, *args, **kwargs):
        descriptors.append(descriptor)
        raise OSError("too many open files")

    monkeypatch.setattr(os, "fdopen", refuse_to_open)

    # ACT
    with pytest.raises(OSError, match="too many open files"):
        WorkspaceTemplates(folder, logFactory=RecordingLogger).get("empty", _build_empty_workspace)

    # ASSERT
    try:
        with pytest.raises(OSError, match="Bad file descriptor"):
            os.fstat(descriptors[0])
    finally:
        with contextlib.suppress(OSError):
            os.close(descriptors[0])
    assert [path.name for path in folder.iterdir() if path.is_file() and path.suffix != ".lock"] == []


def test_a_cache_folder_that_is_not_a_directory_is_refused(tmp_path_factory) -> None:
    # ARRANGE
    notFolder = tmp_path_factory.mktemp("file-tests") / "templates"
    notFolder.write_text("not a folder")
    notFolder.chmod(0o600)

    # ACT
    with pytest.raises(PermissionError, match="not a directory"):
        WorkspaceTemplates(notFolder, logFactory=RecordingLogger).get("empty", _build_empty_workspace)


def test_two_builders_that_share_a_key_do_not_share_a_template(tmp_path_factory) -> None:
    # ARRANGE
    cache = WorkspaceTemplates(tmp_path_factory.mktemp("collision-tests"), logFactory=RecordingLogger)

    # ACT
    withPin = cache.get("same-key", _build_alpha_workspace)
    withoutPin = cache.get("same-key", _build_empty_workspace)

    # ASSERT
    assert withPin.root != withoutPin.root
    assert withPin.state["pinnedSofNames"] == PINS
    assert "pinnedSofNames" not in withoutPin.state


def test_a_cache_folder_that_others_can_write_to_is_refused(tmp_path_factory) -> None:
    # ARRANGE
    folder = tmp_path_factory.mktemp("open-tests")
    folder.chmod(0o770)

    # ACT
    with pytest.raises(PermissionError, match="write"):
        WorkspaceTemplates(folder, logFactory=RecordingLogger).get("empty", _build_empty_workspace)


def test_a_cache_folder_that_is_a_symlink_is_refused(tmp_path_factory) -> None:
    # ARRANGE
    real = tmp_path_factory.mktemp("real-tests")
    link = real.parent / "link-tests"
    link.symlink_to(real)

    # ACT
    with pytest.raises(PermissionError, match="symlink"):
        WorkspaceTemplates(link, logFactory=RecordingLogger).get("empty", _build_empty_workspace)


def test_a_cache_folder_owned_by_another_user_is_refused(tmp_path_factory, monkeypatch) -> None:
    # ARRANGE
    folder = tmp_path_factory.mktemp("owner-tests")
    monkeypatch.setattr(os, "geteuid", lambda: os.stat(folder).st_uid + 1)

    # ACT
    with pytest.raises(PermissionError, match="owned"):
        WorkspaceTemplates(folder, logFactory=RecordingLogger).get("empty", _build_empty_workspace)
