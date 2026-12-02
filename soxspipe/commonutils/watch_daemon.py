#!/usr/bin/env python
"""
*start, run and report on the `soxspipe watch` daemon without forking the CLI process*

`fundamentals.daemonise` makes a daemon by forking the CLI process. Apple Accelerate is not safe after a fork
once its threads have started, so a forked daemon could die from a segfault in `lstsq` and leave its pid file
behind (DY-2516). Here the CLI launches a new interpreter in its own session. That process runs the daemon
action in place, so no code forks a process that has used Accelerate.

The helpers take the `fundamentals.daemonise` object, so `stop` and `cleanup` stay as they were.
"""

import contextlib
import os
import signal
import subprocess

WATCH_CHILD_ENV = "SOXSPIPE_WATCH_DAEMON_CHILD"
DAEMON_UMASK = 0o002


def is_watch_child():
    """*True in the process that `start_watch_daemon` launched to run the daemon action*

    **Return:**

    - ``isChild`` -- True when the launch flag is set in this process's environment
    """
    return os.environ.get(WATCH_CHILD_ENV) == "1"


def _read_pid(pidFile):
    """*the pid in a pid file, or None when there is no file*

    **Key Arguments:**

    - ``pidFile`` -- path to the pid file

    **Return:**

    - ``pid`` -- the pid as an integer, or None
    """
    if not os.path.exists(pidFile):
        return None
    with open(pidFile) as handle:
        return int(handle.read().strip())


def _process_state(pid):
    """*the state of a process: "running", "foreign" (alive, owned by another user), "gone" or "unknown"*

    **Key Arguments:**

    - ``pid`` -- the process id to check

    **Return:**

    - ``state`` -- one of the four state names
    """
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return "gone"
    except PermissionError:
        return "foreign"
    except OSError:
        return "unknown"
    return "running"


def _write_pid_file(pidFile, pid):
    """*write the pid file in one step, so `watch status` never reads a half-written file*

    **Key Arguments:**

    - ``pidFile`` -- path to the pid file
    - ``pid`` -- the pid to record
    """
    temporaryFile = f"{pidFile}.{os.getpid()}.tmp"
    with open(temporaryFile, "w") as handle:
        handle.write(f"{pid}\n")
    os.replace(temporaryFile, pidFile)


def _remove_if_present(path):
    """*delete a file and ignore its absence*

    **Key Arguments:**

    - ``path`` -- path of the file to delete
    """
    with contextlib.suppress(FileNotFoundError):
        os.remove(path)


def start_watch_daemon(daemon, command):
    """*launch the daemon as a new detached process, unless one is already running*

    **Key Arguments:**

    - ``daemon`` -- the `fundamentals.daemonise` object (name, pid file, log files, root directory)
    - ``command`` -- the argument list that starts a fresh interpreter running the CLI `watch start` command

    **Return:**

    - ``pid`` -- the pid of the new daemon, or None when a daemon was already running
    """
    daemon.log.info("starting the ``start_watch_daemon`` function")

    pid = _read_pid(daemon.pidFile)
    if pid is not None:
        if _process_state(pid) != "gone":
            print(f"{daemon.name} daemon is already running (PID = {pid}).")
            return None
        os.remove(daemon.pidFile)

    print(f"{daemon.name} daemon has been started.")
    print(f"The daemon logs can be found here: {daemon.rootDir}")

    _remove_if_present(daemon.outLog)
    _remove_if_present(daemon.errLog)

    with open(daemon.outLog, "a") as outStream, open(daemon.errLog, "a") as errStream:
        process = subprocess.Popen(  # noqa: S603
            command,
            stdin=subprocess.DEVNULL,
            stdout=outStream,
            stderr=errStream,
            start_new_session=True,
            env={**os.environ, WATCH_CHILD_ENV: "1"},
        )
    _write_pid_file(daemon.pidFile, process.pid)

    daemon.log.info("completed the ``start_watch_daemon`` function")
    return process.pid


def run_watch_daemon(daemon):
    """*run the daemon action in this process, which `start_watch_daemon` launched, until it ends*

    **Key Arguments:**

    - ``daemon`` -- the `fundamentals.daemonise` object whose `action` method does the work
    """
    os.umask(DAEMON_UMASK)
    signal.signal(signal.SIGTERM, daemon.cleanup)
    try:
        daemon.action(**daemon.akws)
    finally:
        if _read_pid(daemon.pidFile) == os.getpid():
            os.remove(daemon.pidFile)


def watch_daemon_status(daemon):
    """*print whether the daemon runs, and say so when it died and left its pid file*

    **Key Arguments:**

    - ``daemon`` -- the `fundamentals.daemonise` object (name, pid file, log file)
    """
    pid = _read_pid(daemon.pidFile)
    if pid is None:
        print(f"{daemon.name} daemon is not running.")
        return

    state = _process_state(pid)
    if state == "gone":
        os.remove(daemon.pidFile)
        print(
            f"{daemon.name} daemon has died (PID = {pid} is no longer running).\n"
            f"Read the daemon log to see why: {daemon.outLog}\n"
            f"Restart it from the workspace with: soxspipe watch start"
        )
    elif state == "foreign":
        print(f"{daemon.name} daemon is running (PID = {pid}, owned by another user).")
    elif state == "unknown":
        print(f"{daemon.name} daemon status could not be determined (PID = {pid}).")
    else:
        print(f"{daemon.name} daemon is running (PID = {pid}).")
