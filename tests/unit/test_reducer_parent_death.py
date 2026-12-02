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
    """Return the pids the parent and its workers have recorded so far."""
    pids = []
    for pidFile in pidDirectory.glob("*.pid"):
        pids.extend(int(token) for token in pidFile.read_text().split())
    return pids


def _wait_until(condition, seconds: float) -> bool:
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
    scratchDirectory = Path(tempfile.mkdtemp(prefix="dy2515-"))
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
        # NO TEST MAY LEAVE A PROCESS BEHIND, WHATEVER THE OUTCOME: THE PARENT LEADS ITS OWN PROCESS GROUP
        with contextlib.suppress(ProcessLookupError, PermissionError):
            os.killpg(parent.pid, signal.SIGKILL)
        parent.wait()
        for pid in _read_pids(pidDirectory):
            with contextlib.suppress(ProcessLookupError, PermissionError):
                os.kill(pid, signal.SIGKILL)
        shutil.rmtree(scratchDirectory, ignore_errors=True)
