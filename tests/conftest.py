"""Deterministic, isolated defaults for the required test suite."""

from __future__ import annotations

import hashlib
import logging
import os
import shutil
import socket
import tempfile
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from typing import NoReturn

import pytest

_SESSION_RUNTIME = tempfile.TemporaryDirectory(prefix="soxspipe-tests-")
_SESSION_ROOT = Path(_SESSION_RUNTIME.name)
_CATEGORY_MARKERS = frozenset({"unit", "integration", "real_data"})
_CHECKOUT_ID_LENGTH = 12
# THE PER-TEST TIMEOUT OF THE OFFLINE SUITE, A SAFETY NET AGAINST A HUNG TEST (DY-2645); THE LONGEST TEST TAKES FAR LESS
DEFAULT_TEST_TIMEOUT_SECONDS = 300
_ORIGINAL_CREATE_CONNECTION = socket.create_connection
_ORIGINAL_SOCKET_CONNECT = socket.socket.connect
_ORIGINAL_SOCKET_CONNECT_EX = socket.socket.connect_ex
_ORIGINAL_SOCKET_SENDTO = socket.socket.sendto
_ORIGINAL_SOCKET_SENDMSG = getattr(socket.socket, "sendmsg", None)
_RESOLVER_NAMES = (
    "getaddrinfo",
    "getfqdn",
    "gethostbyaddr",
    "gethostbyname",
    "gethostbyname_ex",
    "getnameinfo",
)
_ORIGINAL_RESOLVERS = {
    resolverName: getattr(socket, resolverName) for resolverName in _RESOLVER_NAMES if hasattr(socket, resolverName)
}
_ENVIRONMENT_OVERRIDES = {
    "BLAS_NUM_THREADS": "1",
    "HOME": str(_SESSION_ROOT / "home"),
    "MKL_NUM_THREADS": "1",
    "MPLBACKEND": "Agg",
    "MPLCONFIGDIR": str(_SESSION_ROOT / "matplotlib"),
    "NUMBA_CACHE_DIR": str(_SESSION_ROOT / "numba"),
    "NUMEXPR_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
    "PYTHONDONTWRITEBYTECODE": "1",
    "TERM": "vt100",
    "VECLIB_MAXIMUM_THREADS": "1",
    "XDG_CACHE_HOME": str(_SESSION_ROOT / "cache"),
    "XDG_CONFIG_HOME": str(_SESSION_ROOT / "config"),
}
_ORIGINAL_ENVIRONMENT = {variableName: os.environ.get(variableName) for variableName in _ENVIRONMENT_OVERRIDES}


def _deny_network(*args: object, **kwargs: object) -> NoReturn:
    raise RuntimeError("Network access is disabled in required tests")


def _guarded_connect(socketObject: socket.SocketType, address: object) -> None:
    if socketObject.family in {socket.AF_INET, socket.AF_INET6}:
        _deny_network()
    _ORIGINAL_SOCKET_CONNECT(socketObject, address)


def _guarded_connect_ex(socketObject: socket.SocketType, address: object) -> int:
    if socketObject.family in {socket.AF_INET, socket.AF_INET6}:
        _deny_network()
    return _ORIGINAL_SOCKET_CONNECT_EX(socketObject, address)


def _guarded_sendto(
    socketObject: socket.SocketType,
    data: bytes,
    *args: object,
) -> int:
    if socketObject.family in {socket.AF_INET, socket.AF_INET6}:
        _deny_network()
    return _ORIGINAL_SOCKET_SENDTO(socketObject, data, *args)


def _guarded_sendmsg(
    socketObject: socket.SocketType,
    buffers: object,
    ancdata: object = (),
    flags: int = 0,
    address: object | None = None,
) -> int:
    if socketObject.family in {socket.AF_INET, socket.AF_INET6}:
        _deny_network()
    if _ORIGINAL_SOCKET_SENDMSG is None:
        raise AttributeError("socket.sendmsg is unavailable")
    if address is None:
        return _ORIGINAL_SOCKET_SENDMSG(socketObject, buffers, ancdata, flags)
    return _ORIGINAL_SOCKET_SENDMSG(socketObject, buffers, ancdata, flags, address)


for variableName, value in _ENVIRONMENT_OVERRIDES.items():
    os.environ[variableName] = value

socket.create_connection = _deny_network
for resolverName in _ORIGINAL_RESOLVERS:
    setattr(socket, resolverName, _deny_network)
socket.socket.connect = _guarded_connect
socket.socket.connect_ex = _guarded_connect_ex
socket.socket.sendto = _guarded_sendto
if _ORIGINAL_SOCKET_SENDMSG is not None:
    socket.socket.sendmsg = _guarded_sendmsg


class RecordingLogger:
    """Small logger compatible with the interfaces exercised by unit tests."""

    def __init__(self) -> None:
        self.messages: list[tuple[str, str]] = []
        self.handlers: list[object] = []

    def _record(self, level: str, message: object) -> None:
        self.messages.append((level, str(message)))

    def debug(self, message: object) -> None:
        self._record("debug", message)

    def info(self, message: object) -> None:
        self._record("info", message)

    def warning(self, message: object, **_: object) -> None:
        self._record("warning", message)

    def error(self, message: object) -> None:
        self._record("error", message)

    def critical(self, message: object) -> None:
        self._record("critical", message)

    def print(self, message: object) -> None:
        self._record("print", message)

    def log(self, level: int, message: object) -> None:
        """Record a message at a numeric level under its ``logging`` level name, in lower case (``level 21``)."""
        self._record(logging.getLevelName(level).lower(), message)


def default_basetemp(rootPath: Path, processId: int | None = None) -> Path:
    """Return the base temporary directory for one run of one checkout."""
    # PYTEST PRUNES THE NUMBERED FOLDERS OF THE SHARED pytest-of-<user> DIRECTORY, SO ONE RUN CAN
    # DELETE THE LIVE ONE OF ANOTHER. THE CHECKOUT HASH KEEPS WORKTREES APART AND THE PROCESS ID
    # KEEPS TWO RUNS IN ONE CHECKOUT APART, SINCE --basetemp WIPES ITS DIRECTORY AT START
    runId = os.getpid() if processId is None else processId

    return Path(tempfile.gettempdir()) / f"{_basetemp_prefix(rootPath)}{runId}"


def _basetemp_prefix(rootPath: Path) -> str:
    """Return the name prefix shared by every base temporary directory of one checkout."""
    checkoutId = hashlib.sha1(str(rootPath).encode()).hexdigest()[:_CHECKOUT_ID_LENGTH]  # noqa: S324

    return f"soxspipe-pytest-{checkoutId}-"


def _is_process_alive(processId: int) -> bool:
    """Return False only when no process has this id, and True when the id cannot be checked."""
    try:
        os.kill(processId, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        # A PROCESS OF ANOTHER USER STILL EXISTS
        return True
    except (OverflowError, ValueError):
        # A NUMBER BEYOND THE PLATFORM'S PID RANGE IS NOT A RUN OF OURS, SO KEEP ITS FOLDER
        return True

    return True


def remove_stale_basetemps(rootPath: Path) -> None:
    """Remove this checkout's base temporary directories left by runs that have ended."""
    prefix = _basetemp_prefix(rootPath)
    for folder in Path(tempfile.gettempdir()).glob(f"{prefix}*"):
        runId = folder.name.removeprefix(prefix)
        # A NAME THAT DOES NOT PARSE, OR ANYTHING BUT A REAL DIRECTORY, IS NOT OURS TO REMOVE
        if not runId.isdecimal() or folder.is_symlink() or not folder.is_dir():
            continue
        if not _is_process_alive(int(runId)):
            shutil.rmtree(folder, ignore_errors=True)


def _has_timeout_plugin(config: pytest.Config) -> bool:
    """Return True when pytest-timeout is installed, which some local environments lack."""
    return config.pluginmanager.hasplugin("timeout")


def apply_default_timeout(config: pytest.Config) -> None:
    """Give every test the default timeout, unless the caller chose one or pytest-timeout is not installed."""
    # A RUN WITHOUT THE PLUGIN (THE SHARED LOCAL ENVIRONMENT) MUST NOT BREAK, SO THE DEFAULT IS SET HERE AND NOT IN
    # pyproject.toml, WHERE AN UNKNOWN `timeout` KEY FAILS UNDER --strict-config. --timeout, THE `timeout` MARKER AND
    # PYTEST_TIMEOUT STILL OVERRIDE IT
    if not _has_timeout_plugin(config):
        return
    if config.option.timeout is None and "PYTEST_TIMEOUT" not in os.environ:
        config.option.timeout = DEFAULT_TEST_TIMEOUT_SECONDS


def exempt_real_data_from_timeout(config: pytest.Config, items: list[pytest.Item]) -> None:
    """Switch the timeout off for real-data tests, whose reductions take longer than the default."""
    if not _has_timeout_plugin(config):
        return
    for item in items:
        if item.get_closest_marker("real_data") and not item.get_closest_marker("timeout"):
            item.add_marker(pytest.mark.timeout(0))


@pytest.hookimpl(tryfirst=True)
def pytest_configure(config: pytest.Config) -> None:
    """Set the default test timeout and, unless the caller chose one, a base temporary directory of the run's own."""
    # THE TIMEOUT PLUGIN READS ITS OPTION IN ITS OWN pytest_configure, SO THIS HOOK MUST RUN FIRST. AN XDIST WORKER
    # GETS THE CONTROLLER'S OPTIONS, SO THE DEFAULT REACHES IT TOO
    apply_default_timeout(config)
    # THIS MUST RUN BEFORE PYTEST'S OWN pytest_configure BUILDS THE TEMPORARY PATH FACTORY, WHICH
    # READS --basetemp ONCE. AN XDIST WORKER IS SKIPPED: THE CONTROLLER HANDS EACH WORKER A
    # popen-gwN SUBFOLDER OF ITS OWN BASE TEMPORARY DIRECTORY
    if config.option.basetemp is not None or hasattr(config, "workerinput"):
        return

    remove_stale_basetemps(config.rootpath)
    config.option.basetemp = default_basetemp(config.rootpath)


def _category_error(item: pytest.Item) -> str | None:
    """Return the failure message for a test without exactly one category, else None."""
    categories = {marker.name for marker in item.iter_markers() if marker.name in _CATEGORY_MARKERS}
    if len(categories) == 1:
        return None

    return f"{item.nodeid} must declare exactly one execution category"


def pytest_collection_modifyitems(config: pytest.Config, items: list[pytest.Item]) -> None:
    """Require one execution category on every collected test, and exempt real-data tests from the timeout."""
    # THE MARK IS ADDED ON A WORKER TOO, BECAUSE THE WORKER RUNS THE TEST
    exempt_real_data_from_timeout(config, items)

    # AN XDIST WORKER MUST NOT RAISE HERE: IT WOULD DIE AND THE CONTROLLER WOULD HIDE THE CAUSE
    # BEHIND AN UNRELATED INTERNALERROR. pytest_runtest_setup FAILS THE OFFENDING TESTS INSTEAD
    if hasattr(config, "workerinput"):
        return

    for item in items:
        message = _category_error(item)
        if message is not None:
            raise pytest.UsageError(message)


@pytest.hookimpl(tryfirst=True)
def pytest_runtest_setup(item: pytest.Item) -> None:
    """Fail a test without exactly one execution category, as the worker-side usage error."""
    # SETUP, NOT CALL: A skip OR xfail MARK, OR A FIXTURE THAT SKIPS, WOULD HIDE THE FAILURE IN THE
    # CALL PHASE. THIS HOOK RUNS BEFORE THE SKIPPING PLUGIN READS THE MARKS, SO NOTHING CAN SWALLOW IT
    message = _category_error(item)
    if message is not None:
        pytest.fail(message, pytrace=False)


def pytest_unconfigure() -> None:
    """Restore process-wide state and release the session runtime directory."""
    socket.create_connection = _ORIGINAL_CREATE_CONNECTION
    for resolverName, originalResolver in _ORIGINAL_RESOLVERS.items():
        setattr(socket, resolverName, originalResolver)
    socket.socket.connect = _ORIGINAL_SOCKET_CONNECT
    socket.socket.connect_ex = _ORIGINAL_SOCKET_CONNECT_EX
    socket.socket.sendto = _ORIGINAL_SOCKET_SENDTO
    if _ORIGINAL_SOCKET_SENDMSG is not None:
        socket.socket.sendmsg = _ORIGINAL_SOCKET_SENDMSG
    for variableName, originalValue in _ORIGINAL_ENVIRONMENT.items():
        if originalValue is None:
            os.environ.pop(variableName, None)
        else:
            os.environ[variableName] = originalValue
    _SESSION_RUNTIME.cleanup()


@pytest.fixture(autouse=True)
def isolated_runtime(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Keep runtime state out of the real home and package directories."""
    homePath = tmp_path / "home"
    configPath = tmp_path / "config"
    cachePath = tmp_path / "cache"
    matplotlibPath = cachePath / "matplotlib"
    numbaPath = cachePath / "numba"
    for path in (homePath, configPath, cachePath, matplotlibPath, numbaPath):
        path.mkdir(parents=True, exist_ok=True)

    monkeypatch.setenv("HOME", str(homePath))
    monkeypatch.setenv("XDG_CONFIG_HOME", str(configPath))
    monkeypatch.setenv("XDG_CACHE_HOME", str(cachePath))
    monkeypatch.setenv("MPLCONFIGDIR", str(matplotlibPath))
    monkeypatch.setenv("NUMBA_CACHE_DIR", str(numbaPath))
    monkeypatch.setenv("PYTHONDONTWRITEBYTECODE", "1")
    monkeypatch.chdir(tmp_path)


@pytest.fixture(autouse=True)
def restore_multiprocess_start_method() -> Iterator[None]:
    """Undo any global `multiprocess` start-method change made by a test."""
    import multiprocess

    originalMethod = multiprocess.get_start_method(allow_none=True)
    yield
    multiprocess.set_start_method(originalMethod, force=True)


@pytest.fixture(autouse=True)
def block_network(monkeypatch: pytest.MonkeyPatch) -> None:
    """Reject accidental network access from required tests."""
    monkeypatch.setattr(socket, "create_connection", _deny_network)
    for resolverName in _ORIGINAL_RESOLVERS:
        monkeypatch.setattr(socket, resolverName, _deny_network)
    monkeypatch.setattr(socket.socket, "connect", _guarded_connect)
    monkeypatch.setattr(socket.socket, "connect_ex", _guarded_connect_ex)
    monkeypatch.setattr(socket.socket, "sendto", _guarded_sendto)
    if _ORIGINAL_SOCKET_SENDMSG is not None:
        monkeypatch.setattr(socket.socket, "sendmsg", _guarded_sendmsg)


@pytest.fixture
def log() -> RecordingLogger:
    """Return a fresh in-memory logger."""
    return RecordingLogger()


@pytest.fixture
def colour_allowed(monkeypatch: pytest.MonkeyPatch) -> None:
    """Unset NO_COLOR, so a colour test does not depend on the environment of the run."""
    monkeypatch.delenv("NO_COLOR", raising=False)


@pytest.fixture
def file_logger(tmp_path: Path) -> Iterator[tuple[logging.Logger, Path]]:
    """Return a logger with a file handler and the path of the file, with the `print` level that soxspipe adds."""
    from fundamentals.logs import addLoggingLevel

    addLoggingLevel("PRINT", logging.INFO + 5)
    logger = logging.getLogger(f"file-logger-{tmp_path.name}")
    logger.setLevel(logging.INFO)
    logger.propagate = False
    filePath = tmp_path / "soxspipe.log"
    fileHandler = logging.FileHandler(filePath, encoding="utf-8")
    fileHandler.setFormatter(logging.Formatter("%(message)s"))
    logger.addHandler(fileHandler)
    yield logger, filePath
    fileHandler.close()
    logger.handlers.clear()


def _is_pytest_handler(handler: logging.Handler) -> bool:
    """Return True for a handler that pytest's logging plugin attaches to root and replaces in each test phase."""
    return type(handler).__module__ == "_pytest.logging"


def _restore_handlers(logger: logging.Logger, handlersBefore: list[logging.Handler]) -> None:
    """Remove the handlers added to ``logger`` since ``handlersBefore`` was taken, and put back the ones removed."""
    for handler in list(logger.handlers):
        if handler not in handlersBefore and not _is_pytest_handler(handler):
            logger.removeHandler(handler)
    for handler in handlersBefore:
        if handler not in logger.handlers and not _is_pytest_handler(handler):
            logger.addHandler(handler)


def _remove_added_logging_levels(levelNamesBefore: set[str], levelToNameBefore: dict[int, str]) -> None:
    """Undo `fundamentals.logs.addLoggingLevel`: the level names, the ``logging`` attributes and the Logger methods.

    The ``logging`` module has no public API to remove a level, so this edits its private name and number tables.
    """
    loggerClasses = {logging.Logger, logging.getLoggerClass()}
    for levelName in set(logging.getLevelNamesMapping()) - levelNamesBefore:
        methodName = levelName.lower()
        for owner in (logging, *loggerClasses):
            for attributeName in (levelName, methodName):
                if attributeName in vars(owner):
                    delattr(owner, attributeName)
        logging._nameToLevel.pop(levelName, None)
    logging._levelToName.clear()
    logging._levelToName.update(levelToNameBefore)


@contextmanager
def restored_logging_state() -> Iterator[None]:
    """Restore the process-wide logging state a test can change, when the block ends (DY-2708).

    The handlers of the root and ``py.warnings`` loggers, the root level, and any custom logging level (such as the
    ``print`` level that soxspipe adds) go back to how they were. The handlers that pytest's logging plugin attaches
    to root are left alone, because pytest swaps them in each test phase.
    """
    rootLogger = logging.getLogger()
    warningsLogger = logging.getLogger("py.warnings")
    rootHandlersBefore = list(rootLogger.handlers)
    warningsHandlersBefore = list(warningsLogger.handlers)
    rootLevelBefore = rootLogger.level
    levelNamesBefore = set(logging.getLevelNamesMapping())
    levelToNameBefore = dict(logging._levelToName)
    try:
        yield
    finally:
        _restore_handlers(rootLogger, rootHandlersBefore)
        _restore_handlers(warningsLogger, warningsHandlersBefore)
        rootLogger.setLevel(rootLevelBefore)
        _remove_added_logging_levels(levelNamesBefore, levelToNameBefore)


@pytest.fixture(autouse=True)
def restore_process_wide_logging_state() -> Iterator[None]:
    """Stop one test's logging handlers and custom levels from leaking into the next test on the same worker."""
    with restored_logging_state():
        yield


# REQUESTS `restore_process_wide_logging_state` SO IT TEARS DOWN FIRST: THE RESTORE WOULD OTHERWISE REMOVE THE LEAK
@pytest.fixture(autouse=True)
def detach_recipe_handlers_from_the_warnings_logger(restore_process_wide_logging_state: None) -> Iterator[None]:
    """Fail a test that leaves a recipe log handler on the process-wide ``py.warnings`` logger.

    The handler is removed first, so one leak does not spread into later tests.
    """
    yield
    warningsLogger = logging.getLogger("py.warnings")
    leaked = [handler for handler in warningsLogger.handlers if handler.get_name() in ("recipeLog", "recipeErr")]
    for handler in leaked:
        warningsLogger.removeHandler(handler)
        handler.close()
    if leaked:
        pytest.fail(f"the test left recipe log handlers on `py.warnings`: {[h.get_name() for h in leaked]}")
