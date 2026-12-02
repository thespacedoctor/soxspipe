#!/usr/bin/env python
"""
*start, run and report on the `soxspipe watch` daemon without forking the CLI process*

`fundamentals.daemonise` makes a daemon by forking the CLI process. Apple Accelerate is not safe after a fork
once its threads have started, so a forked daemon could die from a segfault in `lstsq` and leave its pid file
behind (DY-2516). Here the CLI launches a new interpreter in its own session. That process runs the daemon
action in place, so no code forks a process that has used Accelerate.

The helpers take the `fundamentals.daemonise` object, so `cleanup` stays as it was. `stop` and `status` are here
too, because they must read the pid file with the same parser as `start`.

The daemon starts in the workspace directory where you ran `soxspipe watch start`. It used to start in
`~/.config/soxspipe/` and change into the workspace when the action began.

There is no lock between two `watch start` commands that run at the same moment. One soxspipe process per
workspace is the supported use (DY-1129), so that race is not handled.

A SIGTERM that reaches the child while the new interpreter starts, before `main` installs its early handler,
kills it with the default action and leaves the pid file. `watch status` and `watch start` then treat the file
as stale. The window is the interpreter start-up only.
"""

import contextlib
import os
import signal
import subprocess
import sys

WATCH_CHILD_ENV = "SOXSPIPE_WATCH_DAEMON_CHILD"
DAEMON_UMASK = 0o002
# THE LARGEST VALUE A pid_t HOLDS; A LARGER NUMBER MAKES os.kill RAISE OverflowError
MAX_PID = 2**31 - 1


def is_watch_child():
    """*True in the process that `start_watch_daemon` launched to run the daemon action*

    **Return:**

    - ``isChild`` -- True when the launch flag is set in this process's environment
    """
    return os.environ.get(WATCH_CHILD_ENV) == "1"


def _read_pid(pidFile):
    """*the pid in a pid file, or None when there is no file or it does not hold a positive integer*

    Pid 0 and negative pids are never returned: `os.kill` would signal a whole process group or every process.

    **Key Arguments:**

    - ``pidFile`` -- path to the pid file

    **Return:**

    - ``pid`` -- the pid as an integer, or None
    """
    try:
        with open(pidFile) as handle:
            content = handle.read().strip()
    except FileNotFoundError:
        return None
    if not (content.isascii() and content.isdigit()):
        return None
    pid = int(content)
    if pid <= 0 or pid > MAX_PID:
        return None
    return pid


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


@contextlib.contextmanager
def _daemon_umask():
    """*apply the daemon umask while files are created, then restore the umask of the CLI*

    **Return:**

    - ``None`` -- a context manager that yields nothing
    """
    previousMask = os.umask(DAEMON_UMASK)
    try:
        yield
    finally:
        os.umask(previousMask)


def _write_pid_file(pidFile, pid):
    """*write the pid file in one step, so `watch status` never reads a half-written file*

    **Key Arguments:**

    - ``pidFile`` -- path to the pid file
    - ``pid`` -- the pid to record
    """
    temporaryFile = f"{pidFile}.{os.getpid()}.tmp"
    try:
        with open(temporaryFile, "w") as handle:
            handle.write(f"{pid}\n")
        os.replace(temporaryFile, pidFile)
    finally:
        _remove_if_present(temporaryFile)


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
        _remove_if_present(daemon.pidFile)

    _remove_if_present(daemon.outLog)
    _remove_if_present(daemon.errLog)

    with _daemon_umask():
        with open(daemon.outLog, "a") as outStream, open(daemon.errLog, "a") as errStream:
            process = subprocess.Popen(  # noqa: S603
                command,
                stdin=subprocess.DEVNULL,
                stdout=outStream,
                stderr=errStream,
                start_new_session=True,
                env={**os.environ, WATCH_CHILD_ENV: "1"},
            )
        try:
            _write_pid_file(daemon.pidFile, process.pid)
        except BaseException:
            process.terminate()
            raise

    print(f"{daemon.name} daemon has been started.")
    print(f"The daemon logs can be found here: {daemon.rootDir}")

    daemon.log.info("completed the ``start_watch_daemon`` function")
    return process.pid


def install_early_sigterm_handler(pidFile):
    """*make a SIGTERM during the slow CLI start-up clear the pid file and exit 0*

    The launched child calls this first, before it reads the workspace. `run_watch_daemon` replaces the handler
    with the daemon's `cleanup` once the action starts.

    **Key Arguments:**

    - ``pidFile`` -- path to the pid file that the parent wrote for this process
    """

    def _handler(signum, frame):
        _remove_pid_file_of_this_process(pidFile)
        sys.exit(0)

    signal.signal(signal.SIGTERM, _handler)


def _remove_pid_file_of_this_process(pidFile):
    """*delete the pid file only when it names this process, so a newer daemon's file stays*

    **Key Arguments:**

    - ``pidFile`` -- path to the pid file
    """
    if _read_pid(pidFile) == os.getpid():
        _remove_if_present(pidFile)


def run_watch_daemon(daemon):
    """*run the daemon action in this process, which `start_watch_daemon` launched, until it ends*

    **Key Arguments:**

    - ``daemon`` -- the `fundamentals.daemonise` object whose `action` method does the work
    """
    os.environ.pop(WATCH_CHILD_ENV, None)
    os.umask(DAEMON_UMASK)
    signal.signal(signal.SIGTERM, daemon.cleanup)
    try:
        daemon.action(**daemon.akws)
    finally:
        _remove_pid_file_of_this_process(daemon.pidFile)


def stop_watch_daemon(daemon):
    """*send SIGTERM to the daemon in the pid file; a missing or invalid pid file means it is not running*

    **Key Arguments:**

    - ``daemon`` -- the `fundamentals.daemonise` object (name, pid file, log)
    """
    pid = _read_pid(daemon.pidFile)
    if pid is None:
        _remove_if_present(daemon.pidFile)
        print(f"{daemon.name} daemon is not running.")
        return

    try:
        os.kill(pid, signal.SIGTERM)
    except ProcessLookupError:
        _remove_if_present(daemon.pidFile)
    except OSError as error:
        daemon.log.error(f"could not stop {daemon.name} daemon (PID = {pid}): {error}")
        print(f"{daemon.name} daemon could not be stopped: {error}")
        return
    print(f"{daemon.name} daemon has been stopped.")


def watch_daemon_status(daemon):
    """*print whether the daemon runs, and say so when it died and left its pid file*

    **Key Arguments:**

    - ``daemon`` -- the `fundamentals.daemonise` object (name, pid file, log file)
    """
    pid = _read_pid(daemon.pidFile)
    if pid is None:
        _remove_if_present(daemon.pidFile)
        print(f"{daemon.name} daemon is not running.")
        return

    state = _process_state(pid)
    if state == "gone":
        _remove_if_present(daemon.pidFile)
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
