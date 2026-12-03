"""A killed `reduce all -m` parent takes its workers and its log-queue manager with it (DY-2515).

The parent runs in its own process, with a spawn pool and the log-queue manager (see ``_orphan_pool_parent``). The test
kills it with SIGKILL, so no clean-up code of the parent runs, and checks that no child lives on.
"""

from __future__ import annotations

import contextlib
import os
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from collections.abc import Callable
from pathlib import Path

import pytest

pytestmark = pytest.mark.unit

REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
# LONG ENOUGH FOR THE SPAWNED WORKERS TO IMPORT THE PACKAGE ON A LOADED CI RUNNER
START_SECONDS = 90
# THE ACCEPTANCE LIMIT OF DY-2515
EXIT_SECONDS = 10
POLL_SECONDS = 0.1


def _is_alive(pid: int) -> bool:
    """Say whether a process exists and is not a zombie (an orphan whose parent has not reaped it is dead)."""
    psResult = subprocess.run(  # noqa: S603
        ["ps", "-o", "stat=", "-p", str(pid)],  # noqa: S607
        capture_output=True,
        text=True,
        check=False,
    )
    state = psResult.stdout
    return bool(state.strip()) and not state.strip().startswith("Z")


def _read_pids(pidDirectory: Path) -> list[int]:
    """Return the pids the parent and its workers have recorded so far.

    A pid of 1 or below would make ``os.kill`` hit init or a whole process group, so none is accepted.
    """
    pids = []
    for pidFile in pidDirectory.glob("*.pid"):
        pids.extend(int(token) for token in pidFile.read_text().split())
    assert all(pid > 1 for pid in pids), f"a recorded pid is not a worker pid: {pids}"
    return pids


def _wait_until(condition: Callable[[], bool], seconds: float) -> bool:
    """Poll ``condition`` until it is true or ``seconds`` have passed, and return its last value."""
    deadline = time.monotonic() + seconds
    while time.monotonic() < deadline:
        if condition():
            return True
        time.sleep(POLL_SECONDS)
    return bool(condition())


def test_workers_and_the_log_manager_exit_soon_after_their_parent_is_killed(tmp_path: Path) -> None:
    # ARRANGE
    pidDirectory = tmp_path / "pids"
    pidDirectory.mkdir()
    # THE MANAGER'S UNIX SOCKET LIVES UNDER TMPDIR AND ITS PATH HAS A SHORT LIMIT, SO THIS CANNOT BE UNDER `tmp_path`
    shortRoot = "/tmp" if os.path.isdir("/tmp") else None  # noqa: S108
    scratchDirectory = Path(tempfile.mkdtemp(prefix="dy2515-", dir=shortRoot))
    environment = {**os.environ, "TMPDIR": str(scratchDirectory)}
    parent = subprocess.Popen(  # noqa: S603
        [sys.executable, "-m", "tests.unit._orphan_pool_parent", str(pidDirectory)],
        cwd=REPOSITORY_ROOT,
        env=environment,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        start_new_session=True,
    )
    try:
        # MANAGER PID FILE PLUS ONE PID FILE PER WORKER
        hasStarted = _wait_until(lambda: len(list(pidDirectory.glob("*.pid"))) >= 3, START_SECONDS)
        assert hasStarted, "the parent never started its manager and workers"
        children = [pid for pid in _read_pids(pidDirectory) if pid != parent.pid]
        assert len(children) >= 3
        assert all(_is_alive(pid) for pid in children)

        # ACT
        os.kill(parent.pid, signal.SIGKILL)
        parent.wait()

        # ASSERT
        hasExited = _wait_until(lambda: not any(_is_alive(pid) for pid in children), EXIT_SECONDS)
        survivors = [pid for pid in children if _is_alive(pid)]
        assert hasExited, f"processes still alive {EXIT_SECONDS} s after their parent was killed: {survivors}"
    finally:
        # NO TEST MAY LEAVE A PROCESS BEHIND, WHATEVER THE OUTCOME. THE PARENT LEADS ITS OWN PROCESS GROUP, BUT ONLY A
        # PARENT THAT IS NOT YET REAPED STILL OWNS ITS GROUP ID, SO THE GROUP IS KILLED BEFORE THE WAIT
        if parent.poll() is None:
            with contextlib.suppress(ProcessLookupError, PermissionError):
                os.killpg(parent.pid, signal.SIGKILL)
        parent.wait()
        for pid in _read_pids(pidDirectory):
            if _is_alive(pid):
                with contextlib.suppress(ProcessLookupError, PermissionError):
                    os.kill(pid, signal.SIGKILL)
        shutil.rmtree(scratchDirectory, ignore_errors=True)


def test_the_log_manager_does_not_import_the_package(monkeypatch: pytest.MonkeyPatch) -> None:
    """The manager only serves a queue, so importing `soxspipe` would cost it about 200 MB for nothing."""
    from importlib import import_module
    from multiprocessing.managers import SyncManager

    from tests.unit._orphan_pool_parent import manager_probe

    reducerModule = import_module("soxspipe.commonutils.reducer")
    monkeypatch.setattr(SyncManager, "_registry", dict(SyncManager._registry))
    # `register` ADDS A `probe` METHOD TO THE CLASS: MONKEYPATCH SETS THE NAME FIRST, SO IT IS REMOVED AT THE END
    monkeypatch.setattr(SyncManager, "probe", None, raising=False)
    SyncManager.register("probe", callable=manager_probe)
    manager = reducerModule._start_log_manager()
    try:
        hasSoxspipe = manager.probe().get("hasSoxspipe")
    finally:
        manager.shutdown()

    assert hasSoxspipe is False
