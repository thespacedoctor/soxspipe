"""*tests that the watch daemon starts as a fresh detached process and reports its own death*

The daemon used to be a fork of the CLI process. Apple Accelerate is not fork-safe once its threads have
started, so a forked daemon could die from a segfault in `lstsq` (DY-2516). These tests pin the start path:
a new interpreter is launched with `subprocess.Popen`, and nothing forks.
"""

from __future__ import annotations

import os
import signal
import subprocess
import sys
import time
from importlib import import_module
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pytest

from soxspipe.commonutils import watch_daemon

pytestmark = pytest.mark.unit

CHILD_COMMAND = [sys.executable, "-c", "pass", "watch", "start"]
DEAD_PID = 2**22 + 12345


class FakeLog:
    """Swallow the logging calls the daemon makes."""

    def info(self, message: object) -> None:
        return None

    def error(self, message: object) -> None:
        return None


def _make_daemon(tmp_path: Path, **overrides: Any) -> SimpleNamespace:
    """*a stand-in for the `fundamentals.daemonise` object, with every path inside `tmp_path`*"""
    rootDir = tmp_path / "config"
    rootDir.mkdir(exist_ok=True)
    daemon = SimpleNamespace(
        name="soxspipe",
        log=FakeLog(),
        rootDir=str(rootDir) + "/",
        pidFile=str(rootDir / "daemon.pid"),
        outLog=str(rootDir / "daemon.log"),
        errLog=str(rootDir / "daemon.log"),
        akws={"pwd": str(tmp_path)},
        actionCalls=[],
        cleanupCalls=[],
    )
    daemon.action = lambda **kwargs: daemon.actionCalls.append(kwargs)
    daemon.cleanup = lambda signum, frame: daemon.cleanupCalls.append(signum)
    for key, value in overrides.items():
        setattr(daemon, key, value)
    return daemon


class FakePopen:
    """Record the launch of a child process instead of starting one."""

    launches: list[tuple[list[str], dict[str, Any]]] = []
    nextPid = 4242

    def __init__(self, command: list[str], **kwargs: Any) -> None:
        self.launches.append((command, kwargs))
        self.pid = self.nextPid


@pytest.fixture(name="fakePopen")
def _fake_popen(monkeypatch: pytest.MonkeyPatch) -> type[FakePopen]:
    """Replace `subprocess.Popen` as the watch daemon module sees it."""
    FakePopen.launches = []
    monkeypatch.setattr(watch_daemon.subprocess, "Popen", FakePopen)
    return FakePopen


def test_start_launches_a_new_interpreter_in_its_own_session(tmp_path: Path, fakePopen: type[FakePopen]) -> None:
    """The daemon is a new detached process, not a copy of the CLI process."""
    daemon = _make_daemon(tmp_path)

    watch_daemon.start_watch_daemon(daemon, CHILD_COMMAND)

    command, kwargs = fakePopen.launches[0]
    assert command == CHILD_COMMAND
    assert kwargs["start_new_session"] is True
    assert kwargs["stdin"] == subprocess.DEVNULL
    assert kwargs["env"][watch_daemon.WATCH_CHILD_ENV] == "1"


def test_start_never_forks_or_uses_a_daemon_context(
    tmp_path: Path, fakePopen: type[FakePopen], monkeypatch: pytest.MonkeyPatch
) -> None:
    """Starting the daemon does not fork the CLI process, directly or through `daemon.DaemonContext`."""
    pythonDaemon = import_module("daemon")

    def refuse(*args: object, **kwargs: object) -> None:
        pytest.fail("the daemon start path forked the CLI process")

    monkeypatch.setattr(os, "fork", refuse)
    monkeypatch.setattr(pythonDaemon, "DaemonContext", refuse)

    watch_daemon.start_watch_daemon(_make_daemon(tmp_path), CHILD_COMMAND)

    assert len(fakePopen.launches) == 1


def test_start_writes_the_pid_of_the_new_process_to_the_pid_file(tmp_path: Path, fakePopen: type[FakePopen]) -> None:
    """`watch stop` and `watch status` find the daemon through the pid file at its usual path."""
    daemon = _make_daemon(tmp_path)

    watch_daemon.start_watch_daemon(daemon, CHILD_COMMAND)

    assert Path(daemon.pidFile).read_text().strip() == str(fakePopen.nextPid)


def test_start_sends_both_output_streams_to_the_daemon_log(tmp_path: Path, fakePopen: type[FakePopen]) -> None:
    """The child's stdout and stderr land in the daemon log file, as they did before."""
    daemon = _make_daemon(tmp_path)

    watch_daemon.start_watch_daemon(daemon, CHILD_COMMAND)

    _, kwargs = fakePopen.launches[0]
    assert kwargs["stdout"].name == daemon.outLog
    assert kwargs["stderr"].name == daemon.errLog
    assert kwargs["stdout"].closed


def test_start_replaces_the_log_of_the_previous_daemon(tmp_path: Path, fakePopen: type[FakePopen]) -> None:
    """Each start begins a fresh log file."""
    daemon = _make_daemon(tmp_path)
    Path(daemon.outLog).write_text("old daemon output\n")

    watch_daemon.start_watch_daemon(daemon, CHILD_COMMAND)

    assert Path(daemon.outLog).read_text() == ""


def test_start_does_not_launch_a_second_daemon_when_one_is_running(
    tmp_path: Path, fakePopen: type[FakePopen], capsys: pytest.CaptureFixture[str]
) -> None:
    """A live pid in the pid file means the daemon already runs."""
    daemon = _make_daemon(tmp_path)
    Path(daemon.pidFile).write_text(f"{os.getpid()}\n")

    watch_daemon.start_watch_daemon(daemon, CHILD_COMMAND)

    assert fakePopen.launches == []
    assert f"soxspipe daemon is already running (PID = {os.getpid()})." in capsys.readouterr().out


def test_start_replaces_the_pid_file_of_a_dead_daemon(tmp_path: Path, fakePopen: type[FakePopen]) -> None:
    """A pid file whose process is gone does not block a new start."""
    daemon = _make_daemon(tmp_path)
    Path(daemon.pidFile).write_text(f"{DEAD_PID}\n")

    watch_daemon.start_watch_daemon(daemon, CHILD_COMMAND)

    assert len(fakePopen.launches) == 1
    assert Path(daemon.pidFile).read_text().strip() == str(fakePopen.nextPid)


def test_start_tells_the_user_where_the_log_is(
    tmp_path: Path, fakePopen: type[FakePopen], capsys: pytest.CaptureFixture[str]
) -> None:
    """The start message keeps the wording of the old daemon."""
    daemon = _make_daemon(tmp_path)

    watch_daemon.start_watch_daemon(daemon, CHILD_COMMAND)

    output = capsys.readouterr().out
    assert "soxspipe daemon has been started." in output
    assert f"The daemon logs can be found here: {daemon.rootDir}" in output


def test_start_launches_a_real_detached_process_that_stops_cleanly(tmp_path: Path) -> None:
    """A real child leads its own session and ends when it gets SIGTERM."""
    daemon = _make_daemon(tmp_path)
    sleeper = [sys.executable, "-c", "import time; time.sleep(60)"]

    watch_daemon.start_watch_daemon(daemon, sleeper)
    pid = int(Path(daemon.pidFile).read_text())
    try:
        assert os.getsid(pid) == pid
        assert os.getsid(pid) != os.getsid(0)
    finally:
        os.kill(pid, signal.SIGTERM)
        deadline = time.monotonic() + 10
        while time.monotonic() < deadline:
            try:
                reapedPid, _ = os.waitpid(pid, os.WNOHANG)
            except ChildProcessError:
                break
            if reapedPid:
                break
            time.sleep(0.05)

    with pytest.raises(ProcessLookupError):
        os.kill(pid, 0)


def test_is_watch_child_is_true_only_when_the_launch_flag_is_set(monkeypatch: pytest.MonkeyPatch) -> None:
    """The flag that start sets in the child's environment marks the process that runs the action."""
    monkeypatch.delenv(watch_daemon.WATCH_CHILD_ENV, raising=False)
    assert watch_daemon.is_watch_child() is False

    monkeypatch.setenv(watch_daemon.WATCH_CHILD_ENV, "1")
    assert watch_daemon.is_watch_child() is True


def test_run_calls_the_action_with_the_daemon_keywords(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """The child runs `action` in place with the keywords given to the daemon."""
    monkeypatch.setattr(watch_daemon.os, "umask", lambda mask: 0)
    monkeypatch.setattr(watch_daemon.signal, "signal", lambda signum, handler: None)
    daemon = _make_daemon(tmp_path)

    watch_daemon.run_watch_daemon(daemon)

    assert daemon.actionCalls == [{"pwd": str(tmp_path)}]


def test_run_sets_the_daemon_umask_and_the_sigterm_handler(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """The child keeps the old umask and still shuts down on SIGTERM through `cleanup`."""
    masks: list[int] = []
    handlers: dict[int, Any] = {}
    monkeypatch.setattr(watch_daemon.os, "umask", lambda mask: masks.append(mask) or 0)
    monkeypatch.setattr(watch_daemon.signal, "signal", lambda signum, handler: handlers.update({signum: handler}))
    daemon = _make_daemon(tmp_path)

    watch_daemon.run_watch_daemon(daemon)

    assert masks == [0o002]
    assert handlers[signal.SIGTERM] == daemon.cleanup


def test_run_removes_its_own_pid_file_when_the_action_ends(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A clean stop leaves no pid file behind."""
    monkeypatch.setattr(watch_daemon.os, "umask", lambda mask: 0)
    monkeypatch.setattr(watch_daemon.signal, "signal", lambda signum, handler: None)
    daemon = _make_daemon(tmp_path)
    Path(daemon.pidFile).write_text(f"{os.getpid()}\n")

    watch_daemon.run_watch_daemon(daemon)

    assert not Path(daemon.pidFile).exists()


def test_run_removes_its_pid_file_when_the_action_exits(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A SystemExit from SIGTERM or a refused rebuild still clears the pid file."""
    monkeypatch.setattr(watch_daemon.os, "umask", lambda mask: 0)
    monkeypatch.setattr(watch_daemon.signal, "signal", lambda signum, handler: None)

    def exit_action(**kwargs: object) -> None:
        raise SystemExit(1)

    daemon = _make_daemon(tmp_path, action=exit_action)
    Path(daemon.pidFile).write_text(f"{os.getpid()}\n")

    with pytest.raises(SystemExit):
        watch_daemon.run_watch_daemon(daemon)

    assert not Path(daemon.pidFile).exists()


def test_run_leaves_the_pid_file_of_another_process(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A pid file that names a different process belongs to a newer daemon and stays."""
    monkeypatch.setattr(watch_daemon.os, "umask", lambda mask: 0)
    monkeypatch.setattr(watch_daemon.signal, "signal", lambda signum, handler: None)
    daemon = _make_daemon(tmp_path)
    Path(daemon.pidFile).write_text(f"{os.getpid() + 1}\n")

    watch_daemon.run_watch_daemon(daemon)

    assert Path(daemon.pidFile).exists()


def test_status_says_not_running_when_there_is_no_pid_file(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """No pid file means the daemon was never started or was stopped."""
    watch_daemon.watch_daemon_status(_make_daemon(tmp_path))

    assert capsys.readouterr().out.strip() == "soxspipe daemon is not running."


def test_status_reports_the_pid_of_a_running_daemon(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """A live process in the pid file is reported with its pid."""
    daemon = _make_daemon(tmp_path)
    Path(daemon.pidFile).write_text(f"{os.getpid()}\n")

    watch_daemon.watch_daemon_status(daemon)

    assert capsys.readouterr().out.strip() == f"soxspipe daemon is running (PID = {os.getpid()})."


def test_status_reports_a_daemon_that_died_and_how_to_restart_it(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """A pid file whose process is gone is reported as a dead daemon, with the restart command and the log."""
    daemon = _make_daemon(tmp_path)
    Path(daemon.pidFile).write_text(f"{DEAD_PID}\n")

    watch_daemon.watch_daemon_status(daemon)

    output = capsys.readouterr().out
    assert f"soxspipe daemon has died (PID = {DEAD_PID} is no longer running)." in output
    assert "soxspipe watch start" in output
    assert daemon.outLog in output
    assert "is not running" not in output


def test_status_clears_the_pid_file_of_a_dead_daemon(tmp_path: Path) -> None:
    """The report is made once and the stale pid file is removed, as before."""
    daemon = _make_daemon(tmp_path)
    Path(daemon.pidFile).write_text(f"{DEAD_PID}\n")

    watch_daemon.watch_daemon_status(daemon)

    assert not Path(daemon.pidFile).exists()


def test_status_reports_a_process_of_another_user_as_running(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """A PermissionError from the liveness check means the process exists."""

    def deny(pid: int, signum: int) -> None:
        raise PermissionError

    monkeypatch.setattr(watch_daemon.os, "kill", deny)
    daemon = _make_daemon(tmp_path)
    Path(daemon.pidFile).write_text("77\n")

    watch_daemon.watch_daemon_status(daemon)

    assert "soxspipe daemon is running (PID = 77, owned by another user)." in capsys.readouterr().out


def test_status_keeps_the_pid_file_when_the_process_cannot_be_checked(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """An unexpected OSError from the liveness check is reported, and the pid file stays."""

    def fail(pid: int, signum: int) -> None:
        raise OSError

    monkeypatch.setattr(watch_daemon.os, "kill", fail)
    daemon = _make_daemon(tmp_path)
    Path(daemon.pidFile).write_text("77\n")

    watch_daemon.watch_daemon_status(daemon)

    assert "soxspipe daemon status could not be determined (PID = 77)." in capsys.readouterr().out
    assert Path(daemon.pidFile).exists()
