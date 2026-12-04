"""Factories for isolated data-organiser workspaces."""

from __future__ import annotations

import copy
import fcntl
import hashlib
import inspect
import os
import pickle
import shutil
import stat
import tempfile
from collections.abc import Callable, Hashable, Iterator
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from soxspipe.commonutils import data_organiser


@dataclass(frozen=True)
class WorkspaceLayout:
    """Paths belonging to one disposable reduction workspace."""

    root: Path
    raw: Path
    misc: Path
    sessions: Path


def workspace_layout(destination: Path) -> WorkspaceLayout:
    """Create and return a fresh, isolated workspace directory layout."""
    rootPath = destination / "workspace"
    rawPath = rootPath / "raw"
    miscPath = rootPath / "misc"
    sessionsPath = rootPath / "sessions"
    for path in (rawPath, miscPath, sessionsPath):
        path.mkdir(parents=True, exist_ok=True)
    return WorkspaceLayout(
        root=rootPath,
        raw=rawPath,
        misc=miscPath,
        sessions=sessionsPath,
    )


def workspace_organiser(destination: Path, *, log: Any) -> data_organiser:
    """Return an organizer rooted in a fresh workspace without opening SQLite."""
    layout = workspace_layout(destination)
    return data_organiser(log=log, rootDir=str(layout.root), dbConnect=False)


def stub_prepare_inputs(organiser: data_organiser, patch: Any, syncRawFrames: Callable[[], Any] | None = None) -> None:
    """Make `prepare` skip the FITS harvest and the misc-file move, and read the rows the test inserted.

    ``syncRawFrames`` replaces the harvest. By default it only selects the SOXS instrument.
    """
    patch.setattr(organiser, "_fits_files_exist", lambda: True)
    patch.setattr(organiser, "_move_misc_files", lambda: None)
    patch.setattr(organiser, "_sync_raw_frames", syncRawFrames or (lambda: organiser._select_instrument(inst="SOXS")))
    patch.setattr(organiser, "get_incomplete_sets_report", lambda: (None, None))


def session_workspace(destination: Path, sessionId: str) -> Path:
    """Create a workspace whose current reduction session is `sessionId` and return its root."""
    rootPath = destination / "workspace"
    (rootPath / "sessions" / sessionId).mkdir(parents=True)
    (rootPath / "sessions" / ".sessionid").write_text(sessionId, encoding="utf-8")
    return rootPath


@dataclass(frozen=True)
class WorkspaceTemplate:
    """A prepared workspace frozen on disk, with the in-memory state of the organiser that prepared it.

    The workspace and the state name the folder they were built in (``buildFolder``) in a few places, such as the
    absolute log path in the session settings. A copy rewrites each of these to the folder of the copy.
    """

    root: Path
    buildFolder: str
    state: dict[str, Any]
    textFiles: tuple[Path, ...]
    log: Any
    messages: tuple[tuple[str, str], ...]


# ATTRIBUTES THAT A COPY MUST BUILD FOR ITSELF: THE CONNECTION IS REOPENED AND THE LOG BELONGS TO THE TEST
_NOT_CARRIED = frozenset({"conn", "log"})
_DATABASE_SUFFIXES = frozenset({".db", ".sqlite"})


def frames_digest(*frames: pd.DataFrame) -> str:
    """Return a key that is equal for equal frame tables, so it can name a cached workspace."""
    digest = hashlib.sha256()
    for table in frames:
        digest.update(table.to_json(orient="split", double_precision=15, default_handler=str).encode())
    return digest.hexdigest()


def _rebase(value: Any, oldFolder: str, newFolder: str) -> Any:
    """Return a copy of ``value`` with ``oldFolder`` replaced by ``newFolder`` in every string it holds."""
    if isinstance(value, str):
        return value.replace(oldFolder, newFolder)
    if isinstance(value, dict):
        return {_rebase(key, oldFolder, newFolder): _rebase(item, oldFolder, newFolder) for key, item in value.items()}
    if isinstance(value, list | tuple | set):
        return type(value)(_rebase(item, oldFolder, newFolder) for item in value)
    return value


def _is_patched_in(value: Any, organiser: data_organiser) -> bool:
    """Return True for a function a test set on ``organiser`` to stub it, which the copy's test sets again."""
    return inspect.isfunction(value) or getattr(value, "__self__", None) is organiser


def _carried_state(organiser: data_organiser, buildFolder: str) -> dict[str, Any]:
    """Return what the build set on ``organiser`` beyond the state that a new organiser on the same root derives.

    Raise ValueError when a value holds the build folder in a way that ``_rebase`` cannot rewrite.
    """
    pristine = data_organiser(log=organiser.log, rootDir=organiser.rootDir, dbConnect=False)
    state = {}
    for name, value in vars(organiser).items():
        if name in _NOT_CARRIED or _is_patched_in(value, organiser):
            continue
        if name in vars(pristine) and repr(value) == repr(vars(pristine)[name]):
            continue
        if buildFolder in repr(_rebase(value, buildFolder, "")):
            raise ValueError(
                f"the attribute `{name}` holds the build folder `{buildFolder}` in a form a copy cannot move"
            )
        state[name] = value
    return state


def _text_files_naming(buildFolder: str, root: Path) -> tuple[Path, ...]:
    """Return the files under ``root`` whose bytes hold ``buildFolder``.

    Raise ValueError for a database that holds it, as a database cannot be rewritten.
    """
    needle = buildFolder.encode()
    found = []
    for folder, _, names in os.walk(root):
        for name in names:
            path = Path(folder) / name
            if path.is_symlink() or needle not in path.read_bytes():
                continue
            if path.suffix in _DATABASE_SUFFIXES:
                raise ValueError(
                    f"the database `{path}` holds the build folder `{buildFolder}`, so a copy would use it"
                )
            found.append(path.relative_to(root))
    return tuple(found)


def freeze_workspace(organiser: data_organiser) -> WorkspaceTemplate:
    """Close ``organiser`` and keep its workspace and in-memory state as a template.

    The organiser must not be used after this. Raise ValueError when a database or an attribute holds the folder the
    workspace was built in in a form that a copy cannot move to its own folder.
    """
    messages = tuple(organiser.log.messages)
    root = Path(organiser.rootDir)
    buildFolder = str(root.parent)
    state = _carried_state(organiser, buildFolder)
    organiser.conn.close()
    return WorkspaceTemplate(
        root=root,
        buildFolder=buildFolder,
        state=state,
        textFiles=_text_files_naming(buildFolder, root),
        log=organiser.log,
        messages=messages,
    )


def _move_links_and_text(template: WorkspaceTemplate, destination: Path) -> None:
    """Point every symlink and rewrite every text file of the copy at ``destination``, not at the build folder."""
    root = destination / "workspace"
    for folder, folderNames, names in os.walk(root):
        for name in folderNames + names:
            link = Path(folder) / name
            if link.is_symlink():
                target = _rebase(os.readlink(link), template.buildFolder, str(destination))
                link.unlink()
                link.symlink_to(target)
    for relativePath in template.textFiles:
        path = root / relativePath
        path.write_text(_rebase(path.read_text(), template.buildFolder, str(destination)))


def thaw_workspace(template: WorkspaceTemplate, destination: Path, *, log: Any) -> data_organiser:
    """Copy ``template`` into ``destination`` and return a connected organiser on the copy.

    The organiser holds a copy of the state the build set on the organiser that was frozen. The new ``log`` is reset
    to the messages of the build. The stubs that a test patched onto that organiser are not carried: patch them again.
    """
    root = workspace_layout(destination).root
    shutil.copytree(template.root, root, symlinks=True, dirs_exist_ok=True)
    _move_links_and_text(template, destination)

    organiser = data_organiser(log=log, rootDir=str(root), dbConnect=False)
    organiser.conn, _ = organiser._get_or_create_db_connection()
    for name, value in template.state.items():
        # THE MEMO KEEPS ANY OBJECT THAT HOLDS THE LOG OF THE BUILD FROM KEEPING IT IN THE COPY
        carried = copy.deepcopy(_rebase(value, template.buildFolder, str(destination)), {id(template.log): log})
        setattr(organiser, name, carried)
    # THE COPY LOGGED ITS OWN CREATION, WHICH THE BUILD HAS ALREADY RECORDED
    log.messages[:] = template.messages
    return organiser


def thaw_prepared(
    template: WorkspaceTemplate,
    destination: Path,
    *,
    log: Any,
    patch: pytest.MonkeyPatch,
    makeSyncRawFrames: Callable[[data_organiser], Callable[[], Any]] | None = None,
) -> data_organiser:
    """Copy ``template`` as `thaw_workspace` does, then give the copy the stubs that `prepare` needs.

    ``patch`` sets `HOME` below ``destination`` and the stubs on the copy. ``makeSyncRawFrames`` takes the copy and
    returns the harvest stand-in (see `stub_prepare_inputs`).
    """
    patch.setenv("HOME", str(destination / "home"))
    organiser = thaw_workspace(template, destination, log=log)
    stub_prepare_inputs(organiser, patch, makeSyncRawFrames(organiser) if makeSyncRawFrames else None)
    return organiser


@contextmanager
def _exclusive(lockPath: Path) -> Iterator[None]:
    """Hold an exclusive lock on ``lockPath``, which another process (or cache) waits for. The OS frees it on exit."""
    with open(lockPath, "w") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        yield


def _refuse_unsafe_folder(folder: Path) -> None:
    """Raise PermissionError unless ``folder`` is a real folder that only the current user can write to."""
    info = folder.lstat()
    if stat.S_ISLNK(info.st_mode):
        raise PermissionError(f"the template folder `{folder}` is a symlink")
    if not stat.S_ISDIR(info.st_mode):
        raise PermissionError(f"the template folder `{folder}` is not a directory")
    if info.st_uid != os.geteuid():
        raise PermissionError(f"the template folder `{folder}` is not owned by the current user")
    if info.st_mode & (stat.S_IWGRP | stat.S_IWOTH):
        raise PermissionError(f"the template folder `{folder}` allows write access to its group or to others")


def _write_atomically(path: Path, content: bytes) -> None:
    """Write ``content`` to ``path`` so that a reader sees all of it or none, in a file only the user can read."""
    descriptor, temporaryName = tempfile.mkstemp(dir=path.parent, prefix=f"{path.name}.")
    try:
        try:
            handle = os.fdopen(descriptor, "wb")
        except BaseException:
            # THE DESCRIPTOR IS OURS UNTIL A FILE OBJECT TAKES IT OVER
            os.close(descriptor)
            raise
        with handle:
            handle.write(content)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporaryName, path)
    except BaseException:
        Path(temporaryName).unlink(missing_ok=True)
        raise


class WorkspaceTemplates:
    """Build each distinct prepared workspace once and hand out the frozen template.

    Every cache over one ``baseDir`` shares its templates, so the pytest-xdist workers of one run, which build in the
    same folder, build each template once between them. The folder must be private to the run and to the current
    user: a custom `--basetemp` or `PYTEST_DEBUG_TEMPROOT` that several runs share is not supported, and a folder
    that is a symlink, belongs to another user or is writable by others is refused, as the templates are pickles.
    """

    def __init__(self, baseDir: Path, logFactory: Callable[[], Any]) -> None:
        self._baseDir = baseDir
        self._logFactory = logFactory
        self._templates: dict[Hashable, WorkspaceTemplate] = {}

    def get(self, key: Hashable, build: Callable[[Path, Any, Any], data_organiser]) -> WorkspaceTemplate:
        """Return the template for ``key`` and ``build``, calling ``build(scratch, log, patch)`` only the first time.

        ``key`` must have the same ``repr`` in every process. Two builders that share a key keep separate templates.
        ``build`` returns the prepared organiser. It builds in the empty folder ``scratch``, logs to ``log`` and sets
        every environment variable and every stub through ``patch``, which is undone when the build returns.
        """
        identity = (getattr(build, "__module__", ""), getattr(build, "__qualname__", ""), key)
        if identity not in self._templates:
            _refuse_unsafe_folder(self._baseDir)
            name = hashlib.sha256(repr(identity).encode()).hexdigest()[:16]
            frozenPath = self._baseDir / f"{name}.pickle"
            with _exclusive(self._baseDir / f"{name}.lock"):
                template = self._load(frozenPath)
                if template is None:
                    template = self._build(name, build)
                    _write_atomically(frozenPath, pickle.dumps(template))
            self._templates[identity] = template
        return self._templates[identity]

    @staticmethod
    def _load(frozenPath: Path) -> WorkspaceTemplate | None:
        """Return the template stored at ``frozenPath``, or None when there is none or it is damaged."""
        try:
            # WRITTEN BY THIS RUN, INTO ITS OWN PRIVATE FOLDER, WHICH `_refuse_unsafe_folder` HAS CHECKED
            return pickle.loads(frozenPath.read_bytes())  # noqa: S301
        except (
            FileNotFoundError,
            EOFError,
            pickle.UnpicklingError,
            ValueError,
            AttributeError,
            ImportError,
            IndexError,
        ):
            return None

    def _build(self, name: str, build: Callable[[Path, Any, Any], data_organiser]) -> WorkspaceTemplate:
        """Build and freeze one template in a new private folder, which is removed again when the build fails.

        A failure to remove the folder is ignored, so that the error of the build stays the one that is raised.
        """
        scratch = Path(tempfile.mkdtemp(dir=self._baseDir, prefix=f"{name}-"))
        try:
            with pytest.MonkeyPatch.context() as patch:
                organiser = build(scratch, self._logFactory(), patch)
            return freeze_workspace(organiser)
        except BaseException:
            shutil.rmtree(scratch, ignore_errors=True)
            raise
