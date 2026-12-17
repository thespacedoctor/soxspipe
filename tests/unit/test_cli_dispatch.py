"""Characterization tests for the command-line dispatch boundary."""

from __future__ import annotations

import sys
from collections.abc import Callable
from importlib import import_module
from pathlib import Path
from typing import Any, ClassVar

import pytest

from tests.factories import TerminalStream, add_console_handler

pytestmark = pytest.mark.unit


class CliLogger:
    """Record logging calls made by the command-line adapter."""

    instances: ClassVar[list[CliLogger]] = []

    def __init__(self) -> None:
        self.messages: list[tuple[str, str]] = []
        self.handlers: list[object] = []
        self.keywordArguments: list[dict[str, object]] = []
        self.instances.append(self)

    def _record(self, level: str, message: object, **kwargs: object) -> None:
        self.messages.append((level, str(message)))
        self.keywordArguments.append(kwargs)

    def debug(self, message: object, **kwargs: object) -> None:
        self._record("debug", message, **kwargs)

    def info(self, message: object, **kwargs: object) -> None:
        self._record("info", message, **kwargs)

    def error(self, message: object, **kwargs: object) -> None:
        self._record("error", message, **kwargs)

    def print(self, message: object, **kwargs: object) -> None:
        self._record("print", message, **kwargs)


class RecordingOrganiser:
    """Record data-organizer commands without touching a real workspace."""

    calls: ClassVar[list[tuple[str, object]]] = []
    rawPaths: ClassVar[list[str]] = []
    currentSession: ClassVar[str | None] = None

    def __init__(self, **kwargs: object) -> None:
        self.calls.append(("init", kwargs))

    def session_list(self, **kwargs: object) -> tuple[str | None, list[str]]:
        self.calls.append(("session_list", kwargs))
        sessions = [self.currentSession] if self.currentSession else []
        return self.currentSession, sessions

    def prepare(self, **kwargs: object) -> None:
        self.calls.append(("prepare", kwargs))

    def session_switch(self, sessionId: str) -> None:
        self.calls.append(("session_switch", sessionId))

    def session_create(self, sessionId: str | None) -> str:
        self.calls.append(("session_create", sessionId))
        return sessionId or "generated"

    def list_obs(self) -> None:
        self.calls.append(("list_obs", None))

    def list_sofs(self) -> None:
        self.calls.append(("list_sofs", None))

    def list_raw(self, sofFile: str) -> tuple[list[str], Any]:
        import pandas as pd

        self.calls.append(("list_raw", sofFile))
        table = pd.DataFrame(
            [{"file": Path(path).name, "tag": "RAW"} for path in self.rawPaths],
            columns=["file", "tag"],
        )
        return list(self.rawPaths), table

    def close(self) -> None:
        self.calls.append(("close", None))


class RecordingDaemon:
    """Prevent daemonization while recording lifecycle commands."""

    calls: ClassVar[list[tuple[str, object]]] = []
    instances: ClassVar[list[RecordingDaemon]] = []

    def __init__(self, **kwargs: object) -> None:
        self.log = kwargs["log"]
        self.calls.append(("init", kwargs))
        self.instances.append(self)


def _run_cli(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    argv: list[str],
    *,
    suppliedArguments: object = None,
    argumentOverrides: dict[str, object] | None = None,
    rawPaths: list[str] | None = None,
    currentSession: str | None = None,
    allowSleep: bool = False,
    settings: dict[str, object] | None = None,
    logger: Any = None,
    parseArgv: list[str] | None = None,
) -> tuple[CliLogger, list[dict[str, object]]]:
    clUtils = import_module("soxspipe.cl_utils")
    commonutilsModule = import_module("soxspipe.commonutils")
    fundamentalsModule = import_module("fundamentals")
    watchDaemonModule = import_module("soxspipe.commonutils.watch_daemon")
    parsedArguments = clUtils.parse_command_line(argv[1:] if parseArgv is None else parseArgv)
    if argumentOverrides:
        parsedArguments = {**parsedArguments, **argumentOverrides}
    parserCalls: list[dict[str, object]] = []
    CliLogger.instances = []
    logger = logger if logger is not None else CliLogger()

    def fake_parse_command_line(argv: list[str], **kwargs: object) -> dict[str, object]:
        parserCalls.append(kwargs)
        return dict(parsedArguments)

    class RecordingTools:
        def __init__(self, **kwargs: object) -> None:
            self.arguments = kwargs["arguments"]

        def setup(self) -> tuple[dict[str, object], dict[str, object], CliLogger, None]:
            return (
                dict(parsedArguments),
                settings if settings is not None else {"workspace-root-dir": str(tmp_path)},
                logger,
                parsedArguments.get("--dbConn"),
            )

    class FixedTimes:
        @staticmethod
        def get_now_sql_datetime() -> str:
            return "2026-09-10 00:00:00"

        @staticmethod
        def calculate_time_difference(start: str, end: str) -> str:
            return "0s"

    RecordingOrganiser.calls = []
    RecordingOrganiser.rawPaths = list(rawPaths or [])
    RecordingOrganiser.currentSession = currentSession
    RecordingDaemon.calls = []
    RecordingDaemon.instances = []
    monkeypatch.setattr(sys, "argv", argv.copy())
    monkeypatch.setattr(clUtils, "parse_command_line", fake_parse_command_line)
    monkeypatch.setattr(clUtils, "soxspipe_tools", RecordingTools)
    monkeypatch.setattr(clUtils, "times", FixedTimes)
    monkeypatch.setattr(commonutilsModule, "data_organiser", RecordingOrganiser)
    monkeypatch.setattr(fundamentalsModule, "daemonise", RecordingDaemon)
    monkeypatch.setattr(
        watchDaemonModule,
        "start_watch_daemon",
        lambda daemon, command: RecordingDaemon.calls.append(("start", command)),
    )
    monkeypatch.setattr(
        watchDaemonModule,
        "stop_watch_daemon",
        lambda daemon: RecordingDaemon.calls.append(("stop", None)),
    )
    monkeypatch.setattr(
        watchDaemonModule,
        "install_early_sigterm_handler",
        lambda pidFile: RecordingDaemon.calls.append(("early_handler", (pidFile, list(RecordingOrganiser.calls)))),
    )
    monkeypatch.setattr(
        watchDaemonModule,
        "run_watch_daemon",
        lambda daemon: RecordingDaemon.calls.append(("run", None)),
    )
    monkeypatch.setattr(
        watchDaemonModule,
        "watch_daemon_status",
        lambda daemon: RecordingDaemon.calls.append(("status", None)),
    )
    monkeypatch.setattr(
        clUtils.pickle,
        "dump",
        lambda *args, **kwargs: pytest.fail("CLI attempted to write a pickle"),
    )
    originalChdir = clUtils.os.chdir

    def guarded_chdir(path: str) -> None:
        resolvedPath = (Path.cwd() / path).resolve()
        if not resolvedPath.is_relative_to(tmp_path.resolve()):
            pytest.fail(f"CLI attempted to leave the test workspace: {resolvedPath}")
        originalChdir(path)

    monkeypatch.setattr(clUtils.os, "chdir", guarded_chdir)
    monkeypatch.setattr(
        clUtils.time,
        "sleep",
        (lambda seconds: None) if allowSleep else (lambda seconds: pytest.fail("CLI attempted to sleep")),
    )

    clUtils.main(arguments=suppliedArguments)
    return logger, parserCalls


def test_the_readline_tab_completer_is_gone() -> None:
    """No prompt reads input, and shell completion covers the command line, so the readline helper went (DY-2614)."""
    clUtils = import_module("soxspipe.cl_utils")

    assert not hasattr(clUtils, "tab_complete")


@pytest.mark.parametrize(
    ("argv", "recipeAttribute", "extraArguments"),
    [
        (["soxspipe", "mbias", "frames"], "soxs_mbias", {}),
        (["soxspipe", "mdark", "frames"], "soxs_mdark", {}),
        (
            ["soxspipe", "disp_solution", "frames", "--poly=1234"],
            "soxs_disp_solution",
            {"polyOrders": "1234"},
        ),
        (
            ["soxspipe", "order_centres", "frames", "--poly=12"],
            "soxs_order_centres",
            {"polyOrders": "12"},
        ),
        (["soxspipe", "mflat", "frames"], "soxs_mflat", {}),
        (
            ["soxspipe", "spat_solution", "frames", "--poly=123456"],
            "soxs_spatial_solution",
            {"polyOrders": "123456"},
        ),
        (["soxspipe", "stare_std", "frames"], "soxs_stare", {}),
        (["soxspipe", "nod_std", "frames"], "soxs_nod", {}),
        (["soxspipe", "offset", "frames"], "soxs_offset", {}),
        (["soxspipe", "join", "frames"], "soxs_join", {}),
    ],
)
def test_main_dispatches_recipe_commands_to_recording_adapters(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    argv: list[str],
    recipeAttribute: str,
    extraArguments: dict[str, object],
) -> None:
    """Pass CLI recipe inputs and flags to the matching recipe constructor."""
    recipesModule = import_module("soxspipe.recipes")
    constructorCalls: list[dict[str, object]] = []
    produceCalls = 0

    class RecordingRecipe:
        def __init__(self, **kwargs: object) -> None:
            constructorCalls.append(kwargs)

        def produce_product(self) -> str:
            nonlocal produceCalls
            produceCalls += 1
            return "product.fits"

    monkeypatch.setattr(recipesModule, recipeAttribute, RecordingRecipe)

    _run_cli(monkeypatch, tmp_path, argv)

    assert produceCalls == 1
    assert len(constructorCalls) == 1
    assert constructorCalls[0] == {
        "log": constructorCalls[0]["log"],
        "settings": {"workspace-root-dir": str(tmp_path)},
        "inputFrames": "frames",
        "verbose": False,
        "overwrite": False,
        "command": " ".join(argv),
        "debug": False,
        **extraArguments,
    }
    assert not any(call[0] in {"start", "stop", "status"} for call in RecordingDaemon.calls)


def test_main_installs_the_console_colour_on_the_logger_it_sets_up(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """The command line sets up the colour formatter of the terminal handler once, for every command."""
    import logging

    from fundamentals.logs import CONSOLE_HANDLER_NAME

    from soxspipe.commonutils.cli_colour import _StyledConsoleFormatter

    recipesModule = import_module("soxspipe.recipes")
    monkeypatch.setattr(
        recipesModule, "soxs_mbias", lambda **kwargs: type("R", (), {"produce_product": lambda self: ""})()
    )
    logger = CliLogger()
    consoleHandler = logging.StreamHandler()
    consoleHandler.set_name(CONSOLE_HANDLER_NAME)
    logger.handlers.append(consoleHandler)

    _run_cli(monkeypatch, tmp_path, ["soxspipe", "mbias", "frames"], logger=logger)

    assert isinstance(consoleHandler.formatter, _StyledConsoleFormatter)


def test_main_ignores_supplied_arguments_and_reparses_process_argv(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """Characterize the current ``arguments`` parameter behavior."""
    recipesModule = import_module("soxspipe.recipes")
    inputs: list[str] = []

    class RecordingRecipe:
        def __init__(self, **kwargs: object) -> None:
            inputs.append(str(kwargs["inputFrames"]))

        def produce_product(self) -> None:
            return None

    monkeypatch.setattr(recipesModule, "soxs_mbias", RecordingRecipe)

    _, parserCalls = _run_cli(
        monkeypatch,
        tmp_path,
        ["soxspipe", "mbias", "from-argv"],
        suppliedArguments={"mbias": False, "inputFrames": "from-parameter"},
    )

    assert inputs == ["from-argv"]
    assert parserCalls == [{}]


def test_main_reduce_all_converts_batch_and_forwards_flags(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """Construct the reducer and forward normalized batch and multiprocessing flags."""
    commonutilsModule = import_module("soxspipe.commonutils")
    (tmp_path / "soxspipe.db").touch()
    initCalls: list[dict[str, object]] = []
    reduceCalls: list[dict[str, object]] = []

    class RecordingReducer:
        def __init__(self, **kwargs: object) -> None:
            initCalls.append(kwargs)

        def reduce(self, **kwargs: object) -> None:
            reduceCalls.append(kwargs)

    monkeypatch.setattr(commonutilsModule, "reducer", RecordingReducer)

    _run_cli(
        monkeypatch,
        tmp_path,
        ["soxspipe", "-qm", "reduce", "all"],
        argumentOverrides={"<batchSize>": "2", "--batch": True},
    )

    assert initCalls == [
        {
            "log": initCalls[0]["log"],
            "workspaceDirectory": ".",
            "reductionTarget": "all",
            "settings": {"workspace-root-dir": str(tmp_path)},
            "pathToSettings": "./soxspipe.yaml",
            "quitOnFail": True,
            "overwrite": False,
            "verbose": False,
            "refreshWorkspace": False,
        }
    ]
    assert reduceCalls == [{"batch": 2, "multiprocess": True, "poolSize": None}]


def _record_reducer(monkeypatch: pytest.MonkeyPatch) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    """Replace the reducer with a recorder and return its constructor and `reduce` calls."""
    initCalls: list[dict[str, object]] = []
    reduceCalls: list[dict[str, object]] = []

    class RecordingReducer:
        def __init__(self, **kwargs: object) -> None:
            initCalls.append(kwargs)

        def reduce(self, **kwargs: object) -> None:
            reduceCalls.append(kwargs)

    monkeypatch.setattr(import_module("soxspipe.commonutils"), "reducer", RecordingReducer)
    return initCalls, reduceCalls


@pytest.mark.parametrize(
    "argv",
    [
        ["soxspipe", "-m", "reduce", "all", "--cores", "2"],
        ["soxspipe", "-m", "reduce", "all", "-c", "2"],
        ["soxspipe", "-m", "reduce", "all", "-c2"],
    ],
)
def test_main_reduce_all_forwards_the_user_pool_size(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    argv: list[str],
) -> None:
    """`--cores` sets the worker-pool size for multiprocessing mode."""
    # ARRANGE
    monkeypatch.setattr(import_module("soxspipe.cl_utils").os, "cpu_count", lambda: 4)
    (tmp_path / "soxspipe.db").touch()
    _, reduceCalls = _record_reducer(monkeypatch)

    # ACT
    _run_cli(monkeypatch, tmp_path, argv)

    # ASSERT
    assert reduceCalls == [{"batch": None, "multiprocess": True, "poolSize": 2}]


def test_main_reduce_all_accepts_a_pool_size_equal_to_the_cpu_count(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """The logical CPU count is the largest accepted `--cores` value."""
    # ARRANGE
    monkeypatch.setattr(import_module("soxspipe.cl_utils").os, "cpu_count", lambda: 4)
    (tmp_path / "soxspipe.db").touch()
    _, reduceCalls = _record_reducer(monkeypatch)

    # ACT
    _run_cli(monkeypatch, tmp_path, ["soxspipe", "-m", "reduce", "all", "--cores", "4"])

    # ASSERT
    assert reduceCalls == [{"batch": None, "multiprocess": True, "poolSize": 4}]


def test_main_reduce_all_rejects_a_pool_size_above_the_cpu_count(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """A pool larger than the logical CPU count is refused, naming the limit."""
    # ARRANGE
    monkeypatch.setattr(import_module("soxspipe.cl_utils").os, "cpu_count", lambda: 4)
    (tmp_path / "soxspipe.db").touch()
    initCalls, _ = _record_reducer(monkeypatch)

    # ACT
    with pytest.raises(SystemExit) as excinfo:
        _run_cli(monkeypatch, tmp_path, ["soxspipe", "-m", "reduce", "all", "--cores", "5"])

    # ASSERT
    assert excinfo.value.code not in (0, None)
    assert "at most 4" in capsys.readouterr().err
    assert initCalls == []


@pytest.mark.parametrize(
    ("argv", "expectedMessage"),
    [
        (["soxspipe", "-m", "reduce", "all", "--cores", "0"], "positive whole number"),
        (["soxspipe", "-m", "reduce", "all", "--cores=-1"], "positive whole number"),
        (["soxspipe", "-m", "reduce", "all", "--cores", "abc"], "positive whole number"),
        (["soxspipe", "-m", "reduce", "all", "--cores", "2.5"], "positive whole number"),
        (["soxspipe", "-m", "reduce", "all", "--cores", "+2"], "positive whole number"),
        (["soxspipe", "-m", "reduce", "all", "--cores", " 2"], "positive whole number"),
        (["soxspipe", "-m", "reduce", "all", "--cores", "2_0"], "positive whole number"),
        (["soxspipe", "-m", "reduce", "all", "--cores", ""], "positive whole number"),
        (["soxspipe", "-m", "reduce", "all", "--cores", str(10**9)], "at most"),
        (["soxspipe", "reduce", "all", "--cores", "2"], "-m"),
    ],
)
def test_main_reduce_all_rejects_an_invalid_pool_size_before_any_reduction(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    argv: list[str],
    expectedMessage: str,
) -> None:
    """A bad `--cores` value, or `--cores` without `-m`, exits non-zero and never builds the reducer."""
    # ARRANGE
    (tmp_path / "soxspipe.db").touch()
    initCalls, reduceCalls = _record_reducer(monkeypatch)

    # ACT
    with pytest.raises(SystemExit) as excinfo:
        _run_cli(monkeypatch, tmp_path, argv)

    # ASSERT
    assert excinfo.value.code not in (0, None)
    assert expectedMessage in capsys.readouterr().err
    assert initCalls == []
    assert reduceCalls == []


def test_main_reduce_returns_before_dispatch_when_workspace_is_unprepared(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Reject reduction when the workspace database is absent."""
    _run_cli(monkeypatch, tmp_path, ["soxspipe", "reduce", "all"])

    assert "Please run the 'soxspipe prep" in capsys.readouterr().out
    assert RecordingDaemon.calls == []


@pytest.mark.parametrize(
    ("argv", "expectedCall"),
    [
        (["soxspipe", "prep"], ("prepare", {"refresh": False})),
        (["soxspipe", "prep", "--refresh"], ("prepare", {"refresh": True})),
        (["soxspipe", "session", "ls"], ("session_list", {})),
        (["soxspipe", "session", "new", "night1"], ("session_create", "night1")),
        (["soxspipe", "session", "night1"], ("session_switch", "night1")),
        (["soxspipe", "list", "ob"], ("list_obs", None)),
        (["soxspipe", "list", "sof"], ("list_sofs", None)),
    ],
)
def test_main_dispatches_workspace_commands_to_data_organiser(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    argv: list[str],
    expectedCall: tuple[str, object],
) -> None:
    """Delegate workspace and session commands to the organizer adapter."""
    _run_cli(monkeypatch, tmp_path, argv)

    assert expectedCall in RecordingOrganiser.calls


@pytest.mark.parametrize("rawPaths", [[], ["raw-one.fits", "raw-two.fits"]])
def test_main_raw_reports_inventory_and_exports_available_files(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    rawPaths: list[str],
) -> None:
    """Report an empty raw inventory or copy its files into the workspace export."""
    resolvedPaths: list[str] = []
    for rawName in rawPaths:
        rawPath = tmp_path / "raw" / rawName
        rawPath.parent.mkdir(exist_ok=True)
        rawPath.write_text(rawName)
        resolvedPaths.append(str(rawPath))

    _run_cli(
        monkeypatch,
        tmp_path,
        ["soxspipe", "raw", "sof", "science.sof"],
        rawPaths=resolvedPaths,
    )

    output = capsys.readouterr().out
    assert ("list_raw", "science.sof") in RecordingOrganiser.calls
    if resolvedPaths:
        assert "Exported 2 raw frames" in output
        assert (tmp_path / "exported" / "raw-one.fits").read_text() == "raw-one.fits"
        assert (tmp_path / "exported" / "raw-two.fits").read_text() == "raw-two.fits"
    else:
        assert "No raw frames found" in output
        assert not (tmp_path / "exported").exists()


def test_main_raw_rejects_frame_outside_workspace_raw_directory(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """Do not export a database-supplied path outside the raw-frame directory."""
    sourcePath = tmp_path / "source" / "not-a-raw-frame.fits"
    sourcePath.parent.mkdir()
    sourcePath.write_text("private", encoding="utf-8")

    with pytest.raises(SystemExit) as error:
        _run_cli(
            monkeypatch,
            tmp_path,
            ["soxspipe", "raw", "sof", "science.sof"],
            rawPaths=[str(sourcePath)],
        )

    assert error.value.code == 1
    assert not (tmp_path / "exported" / sourcePath.name).exists()


def test_main_exits_cleanly_when_initial_session_lookup_is_unsafe(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Translate unsafe paths encountered before normal CLI setup into exit 1."""
    from soxspipe.commonutils.data_organiser import _UnsafePathError

    def reject_unsafe_workspace(self: object, **kwargs: object) -> None:
        raise _UnsafePathError("Unsafe sessions directory")

    monkeypatch.setattr(RecordingOrganiser, "__init__", reject_unsafe_workspace)

    with pytest.raises(SystemExit) as error:
        _run_cli(monkeypatch, tmp_path, ["soxspipe", "prep"])

    assert error.value.code == 1
    assert "Unsafe sessions directory" in capsys.readouterr().err


def test_main_raw_rejects_export_directory_symlink_outside_workspace(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Do not export raw frames through a directory symlink outside the workspace."""
    workspacePath = tmp_path / "workspace"
    workspacePath.mkdir()
    rawPath = tmp_path / "source" / "raw-one.fits"
    rawPath.parent.mkdir()
    rawPath.write_text("raw", encoding="utf-8")
    outsidePath = tmp_path / "outside"
    outsidePath.mkdir()
    (workspacePath / "exported").symlink_to(outsidePath, target_is_directory=True)

    with pytest.raises(SystemExit) as error:
        _run_cli(
            monkeypatch,
            tmp_path,
            ["soxspipe", "raw", "sof", "science.sof", str(workspacePath)],
            rawPaths=[str(rawPath)],
        )

    assert error.value.code == 1
    assert "Unsafe export directory" in capsys.readouterr().err
    assert not (outsidePath / rawPath.name).exists()


def test_main_raw_rejects_destination_symlink_outside_workspace(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """Do not overwrite or accept a raw-export symlink targeting another directory."""
    workspacePath = tmp_path / "workspace"
    workspacePath.mkdir()
    rawPath = tmp_path / "source" / "raw-one.fits"
    rawPath.parent.mkdir()
    rawPath.write_text("raw", encoding="utf-8")
    exportPath = workspacePath / "exported"
    exportPath.mkdir()
    outsidePath = tmp_path / "outside.fits"
    outsidePath.write_text("outside", encoding="utf-8")
    (exportPath / rawPath.name).symlink_to(outsidePath)

    with pytest.raises(SystemExit) as error:
        _run_cli(
            monkeypatch,
            tmp_path,
            ["soxspipe", "raw", "sof", "science.sof", str(workspacePath)],
            rawPaths=[str(rawPath)],
        )

    assert error.value.code == 1
    assert outsidePath.read_text(encoding="utf-8") == "outside"


def test_main_changes_only_into_requested_test_workspace(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """Honor an explicit workspace before normalizing CLI paths to the current directory."""
    workspacePath = tmp_path / "workspace"
    workspacePath.mkdir()

    _run_cli(
        monkeypatch,
        tmp_path,
        ["soxspipe", "prep", str(workspacePath)],
    )

    assert Path.cwd() == workspacePath


def test_main_uses_current_session_settings_when_no_path_is_supplied(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """Append the active session settings file to the process command."""
    recipesModule = import_module("soxspipe.recipes")

    class RecordingRecipe:
        def __init__(self, **kwargs: object) -> None:
            pass

        def produce_product(self) -> None:
            return None

    monkeypatch.setattr(recipesModule, "soxs_mbias", RecordingRecipe)

    _run_cli(
        monkeypatch,
        tmp_path,
        ["soxspipe", "mbias", "frames"],
        currentSession="night1",
    )

    assert sys.argv[-2:] == ["-s", "./sessions/night1/soxspipe.yaml"]


@pytest.mark.parametrize("settingsWords", [["--settings", "mine.yaml"], ["--settings=mine.yaml"], ["-smine.yaml"]])
def test_main_keeps_a_settings_file_given_in_any_form_instead_of_the_session_file(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    settingsWords: list[str],
) -> None:
    """A settings file named on the command line, in any spelling, is never replaced by the session file (DY-2612)."""
    recipesModule = import_module("soxspipe.recipes")

    class RecordingRecipe:
        def __init__(self, **kwargs: object) -> None:
            pass

        def produce_product(self) -> None:
            return None

    monkeypatch.setattr(recipesModule, "soxs_mbias", RecordingRecipe)

    _run_cli(
        monkeypatch,
        tmp_path,
        ["soxspipe", "mbias", "frames", *settingsWords],
        currentSession="night1",
    )

    assert sys.argv[1:] == ["mbias", "frames", *settingsWords]


@pytest.mark.parametrize("daemonCommand", ["stop", "status"])
def test_main_watch_dispatches_daemon_lifecycle_without_starting_action(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    daemonCommand: str,
) -> None:
    """Delegate watch lifecycle commands to the daemon adapter."""
    _run_cli(monkeypatch, tmp_path, ["soxspipe", "watch", daemonCommand])

    assert (daemonCommand, None) in RecordingDaemon.calls


def test_main_watch_start_launches_a_fresh_interpreter_with_the_same_arguments(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """`watch start` re-runs the CLI in a new interpreter instead of forking the running one (DY-2516)."""
    monkeypatch.delenv("SOXSPIPE_WATCH_DAEMON_CHILD", raising=False)

    _run_cli(monkeypatch, tmp_path, ["soxspipe", "watch", "start", "-s", "my.yaml"])

    startCalls = [call for call in RecordingDaemon.calls if call[0] == "start"]
    assert startCalls == [
        (
            "start",
            [
                sys.executable,
                "-P",
                "-c",
                "from soxspipe.cl_utils import main; main()",
                "watch",
                "start",
                "-s",
                "my.yaml",
            ],
        )
    ]
    assert ("run", None) not in RecordingDaemon.calls


def test_main_watch_start_in_the_launched_child_runs_the_action_in_place(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """The process that `watch start` launched runs the daemon action and does not launch another daemon."""
    monkeypatch.setenv("SOXSPIPE_WATCH_DAEMON_CHILD", "1")

    _run_cli(monkeypatch, tmp_path, ["soxspipe", "watch", "start"])

    assert ("run", None) in RecordingDaemon.calls
    assert [call for call in RecordingDaemon.calls if call[0] == "start"] == []


def test_main_existing_product_exits_successfully(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """Preserve the CLI's successful exit status for a recipe whose product already exists."""
    from soxspipe.recipes.base_recipe import RecipeProductExistsError

    recipesModule = import_module("soxspipe.recipes")

    class ExistingRecipe:
        def __init__(self, **kwargs: object) -> None:
            pass

        def produce_product(self) -> None:
            raise RecipeProductExistsError("already exists")

    monkeypatch.setattr(recipesModule, "soxs_mbias", ExistingRecipe)

    with pytest.raises(SystemExit) as error:
        _run_cli(monkeypatch, tmp_path, ["soxspipe", "mbias", "frames"])

    assert error.value.code == 0


@pytest.mark.parametrize(
    ("argv", "failingMethod"),
    [
        (["soxspipe", "prep"], "prepare"),
        (["soxspipe", "session", "new"], "session_create"),
    ],
)
def test_main_unexpected_file_exists_error_logs_and_exits_non_zero(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    argv: list[str],
    failingMethod: str,
) -> None:
    """A `FileExistsError` that is not an existing recipe product is an error, not a success (DY-2109)."""

    def fail_command(self: object, *args: object, **kwargs: object) -> None:
        raise FileExistsError("database backup `/workspace/backups/x.db` already exists")

    monkeypatch.setattr(RecordingOrganiser, failingMethod, fail_command)

    with pytest.raises(SystemExit) as error:
        _run_cli(monkeypatch, tmp_path, argv)

    assert error.value.code == 1
    assert "database backup `/workspace/backups/x.db` already exists" in capsys.readouterr().err
    logger = CliLogger.instances[-1]
    assert any(
        level == "error" and "database backup `/workspace/backups/x.db` already exists" in message
        for level, message in logger.messages
    )


def test_main_unexpected_file_exists_error_exits_non_zero_with_the_verbose_flag(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """The error path does not rely on the session lookup that the verbose flag skips (DY-2109)."""

    def fail_command(self: object, *args: object, **kwargs: object) -> None:
        raise FileExistsError("output already in place")

    monkeypatch.setattr(RecordingOrganiser, "prepare", fail_command)

    with pytest.raises(SystemExit) as error:
        _run_cli(monkeypatch, tmp_path, ["soxspipe", "prep", "-v"], parseArgv=["prep"])

    assert error.value.code == 1
    assert "output already in place" in capsys.readouterr().err


def test_main_recipe_failure_exits_with_error_without_success_output(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """Log unexpected recipe errors and stop before reporting success."""
    recipesModule = import_module("soxspipe.recipes")

    class FailingRecipe:
        def __init__(self, **kwargs: object) -> None:
            raise RuntimeError("recipe failed")

    monkeypatch.setattr(recipesModule, "soxs_mbias", FailingRecipe)

    with pytest.raises(SystemExit) as error:
        _run_cli(monkeypatch, tmp_path, ["soxspipe", "mbias", "frames"])

    assert error.value.code == 1
    assert error.value.__cause__ is not None
    assert str(error.value.__cause__) == "recipe failed"
    logger = CliLogger.instances[-1]
    assert ("error", "recipe failed\nsoxspipe mbias frames") in logger.messages
    errorIndex = logger.messages.index(("error", "recipe failed\nsoxspipe mbias frames"))
    assert logger.keywordArguments[errorIndex] == {"exc_info": True}
    assert not any(
        level == "print" and ("Recipe Command:" in message or "Recipe Run Time:" in message)
        for level, message in logger.messages
    )
    assert RecordingDaemon.calls == []


@pytest.mark.parametrize(
    ("argv", "failingMethod"),
    [
        (["soxspipe", "prep"], "prepare"),
        (["soxspipe", "list", "ob"], "list_obs"),
        (["soxspipe", "raw", "sof", "science.sof"], "list_raw"),
    ],
)
def test_main_workspace_command_failure_logs_and_exits_with_error(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    argv: list[str],
    failingMethod: str,
) -> None:
    """Return exit status 1 when a data-organizer command fails."""

    def fail_command(self: object, *args: object, **kwargs: object) -> None:
        raise RuntimeError("organizer failed")

    monkeypatch.setattr(RecordingOrganiser, failingMethod, fail_command)

    with pytest.raises(SystemExit) as error:
        _run_cli(monkeypatch, tmp_path, argv)

    assert error.value.code == 1
    assert error.value.__cause__ is not None
    assert str(error.value.__cause__) == "organizer failed"
    logger = CliLogger.instances[-1]
    assert any(
        level == "error" and f"organizer failed\n{' '.join(argv)}" in message for level, message in logger.messages
    )
    assert RecordingDaemon.calls == []


def test_main_prep_exits_non_zero_when_a_refresh_is_refused(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """A refresh that could not preserve the database must fail loudly, on stderr and with exit 1."""
    from soxspipe.commonutils.data_organiser import DatabasePreservationError

    def refuse_refresh(self: object, **kwargs: object) -> None:
        raise DatabasePreservationError("could not preserve `/workspace/soxspipe.db`")

    monkeypatch.setattr(RecordingOrganiser, "prepare", refuse_refresh)

    with pytest.raises(SystemExit) as error:
        _run_cli(monkeypatch, tmp_path, ["soxspipe", "prep", "--refresh"])

    assert error.value.code == 1
    assert "could not preserve `/workspace/soxspipe.db`" in capsys.readouterr().err


def test_main_exits_non_zero_when_the_session_lookup_cannot_rebuild_the_database(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """A refused automatic rebuild while reading the current session exits 1 with the message on stderr."""
    from soxspipe.commonutils.data_organiser import DatabasePreservationError

    def refuse_rebuild(self: object, **kwargs: object) -> None:
        raise DatabasePreservationError("the database `/workspace/soxspipe.db` is locked or busy")

    monkeypatch.setattr(RecordingOrganiser, "__init__", refuse_rebuild)

    with pytest.raises(SystemExit) as error:
        _run_cli(monkeypatch, tmp_path, ["soxspipe", "prep"])

    assert error.value.code == 1
    assert "is locked or busy" in capsys.readouterr().err


def test_watch_daemon_exits_non_zero_when_its_prepare_refuses_a_rebuild(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """The watch daemon's automatic prepare stops with exit 1 and the reason on stderr."""
    from soxspipe.commonutils.data_organiser import DatabasePreservationError

    def refuse_rebuild(self: object, **kwargs: object) -> None:
        raise DatabasePreservationError("could not preserve `/workspace/soxspipe.db`")

    monkeypatch.setattr(RecordingOrganiser, "prepare", refuse_rebuild)
    _run_cli(monkeypatch, tmp_path, ["soxspipe", "watch", "start"])
    daemon = RecordingDaemon.instances[0]

    with pytest.raises(SystemExit) as error:
        daemon.action(pwd=str(tmp_path))

    assert error.value.code == 1
    assert "could not preserve `/workspace/soxspipe.db`" in capsys.readouterr().err
    assert RecordingOrganiser.calls[-1] == ("init", {"log": daemon.log, "rootDir": str(tmp_path), "vlt": False})
    assert ("error", "could not preserve `/workspace/soxspipe.db`") in daemon.log.messages


def test_reduce_watch_exits_non_zero_when_its_re_prepare_refuses_a_rebuild(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """`reduce --watch` re-prepares the workspace between passes; a refused rebuild there exits 1 on stderr."""
    from soxspipe.commonutils.data_organiser import DatabasePreservationError

    commonutilsModule = import_module("soxspipe.commonutils")
    (tmp_path / "soxspipe.db").touch()

    class RecordingReducer:
        def __init__(self, **kwargs: object) -> None:
            pass

        def reduce(self, **kwargs: object) -> None:
            pass

    def refuse_rebuild(self: object, **kwargs: object) -> None:
        raise DatabasePreservationError("could not preserve `/workspace/soxspipe.db`")

    monkeypatch.setattr(commonutilsModule, "reducer", RecordingReducer)
    monkeypatch.setattr(RecordingOrganiser, "prepare", refuse_rebuild)

    with pytest.raises(SystemExit) as error:
        _run_cli(monkeypatch, tmp_path, ["soxspipe", "reduce", "all", "--watch"], allowSleep=True)

    assert error.value.code == 1
    assert "could not preserve `/workspace/soxspipe.db`" in capsys.readouterr().err
    initKwargs = RecordingOrganiser.calls[-1][1]
    assert set(initKwargs) == {"log", "rootDir", "vlt"}
    assert initKwargs["rootDir"] == "."
    assert initKwargs["vlt"] is False


def test_main_prep_exits_non_zero_with_the_refresh_advice_for_an_outdated_workspace(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """A workspace made from an older template is refused with the advice on stderr, not a traceback."""
    from soxspipe.commonutils.data_organiser import OutdatedWorkspaceError

    def refuse_outdated(self: object, **kwargs: object) -> None:
        raise OutdatedWorkspaceError()

    monkeypatch.setattr(RecordingOrganiser, "prepare", refuse_outdated)

    with pytest.raises(SystemExit) as error:
        _run_cli(monkeypatch, tmp_path, ["soxspipe", "prep"])

    assert error.value.code == 1
    assert "soxspipe prep --refresh" in capsys.readouterr().err


def test_main_reduce_exits_non_zero_with_the_refresh_advice_for_an_outdated_workspace(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """`reduce` refreshes the session's SOFs first, so an outdated workspace is refused there too."""
    from soxspipe.commonutils.data_organiser import OutdatedWorkspaceError

    commonutilsModule = import_module("soxspipe.commonutils")
    (tmp_path / "soxspipe.db").touch()

    class OutdatedReducer:
        def __init__(self, **kwargs: object) -> None:
            pass

        def reduce(self, **kwargs: object) -> None:
            raise OutdatedWorkspaceError()

    monkeypatch.setattr(commonutilsModule, "reducer", OutdatedReducer)

    with pytest.raises(SystemExit) as error:
        _run_cli(monkeypatch, tmp_path, ["soxspipe", "reduce", "all"])

    assert error.value.code == 1
    assert "soxspipe prep --refresh" in capsys.readouterr().err


STACKING_SETTINGS = {
    "workspace-root-dir": "workspace",
    "soxs-stare": {"stack_before_extraction": True},
    "soxs-stare-std": {"stack_before_extraction": True},
    "soxs-nod": {"stack_before_extraction": True},
    "soxs-nod-std": {"stack_before_extraction": True},
    "soxs-offset": {"stack_before_extraction": True},
}


def _stacking_off(settings: dict[str, object]) -> dict[str, object]:
    """Return the settings the `--no-stack` option must produce, written out without the production helper."""
    return {
        **{
            key: ({**value, "stack_before_extraction": False} if isinstance(value, dict) else value)
            for key, value in settings.items()
        },
        "no-stack": True,
    }


@pytest.mark.parametrize(
    "argv",
    [
        ["soxspipe", "stare", "frames", "--no-stack"],
        ["soxspipe", "stare_std", "frames", "--no-stack"],
        ["soxspipe", "nod", "frames", "--no-stack"],
        ["soxspipe", "nod_std", "frames", "--no-stack"],
        ["soxspipe", "offset", "frames", "--no-stack"],
        ["soxspipe", "reduce", "all", "--no-stack"],
        ["soxspipe", "-m", "reduce", "all", "--no-stack", "-c", "2"],
        ["soxspipe", "reduce", "sof", "my.sof", "--no-stack"],
        ["soxspipe", "-x", "reduce", "sof", "my.sof", "--no-stack"],
    ],
)
def test_usage_accepts_no_stack_on_stare_nod_offset_and_reduce(argv: list[str]) -> None:
    """The command line lets `--no-stack` through on every command that reduces stare, nod or offset data."""
    clUtils = import_module("soxspipe.cl_utils")

    parsed = clUtils.parse_command_line(argv[1:])

    assert parsed["--no-stack"] is True


@pytest.mark.parametrize(
    "argv",
    [
        # ONLY THE STACKING RECIPES TAKE `--no-stack`
        ["mbias", "frames", "--no-stack"],
        ["mdark", "frames", "--no-stack"],
        ["mflat", "frames", "--no-stack"],
        ["prep", "--no-stack"],
        ["list", "ob", "--no-stack"],
        # ONLY THE NODDING COMMANDS TAKE `--stare`. THE REDUCER FOLLOWS THE SETTINGS KEY INSTEAD
        ["stare", "frames", "--stare"],
        ["stare_std", "frames", "--stare"],
        ["offset", "frames", "--stare"],
        ["reduce", "all", "--stare"],
        ["reduce", "sof", "my.sof", "--stare"],
        ["mbias", "frames", "--stare"],
        ["prep", "--stare"],
    ],
)
def test_usage_rejects_no_stack_or_stare_on_a_command_that_does_not_take_it(argv: list[str]) -> None:
    """`--no-stack` and `--stare` are refused on every command that does not take them."""
    clUtils = import_module("soxspipe.cl_utils")

    with pytest.raises(SystemExit):
        clUtils.parse_command_line(argv)


def test_usage_leaves_no_stack_off_by_default() -> None:
    clUtils = import_module("soxspipe.cl_utils")

    parsed = clUtils.parse_command_line(["stare", "frames"])

    assert parsed["--no-stack"] is False


@pytest.mark.parametrize(
    ("command", "recipeAttribute"),
    [
        ("stare", "soxs_stare"),
        ("stare_std", "soxs_stare"),
        ("nod", "soxs_nod"),
        ("nod_std", "soxs_nod"),
        ("offset", "soxs_offset"),
    ],
)
def test_main_gives_the_recipe_the_stacking_off_settings_when_no_stack_is_set(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, command: str, recipeAttribute: str
) -> None:
    """The recipe is built with a copy of the settings that has stacking off and the override marked."""
    # ARRANGE
    constructorCalls: list[dict[str, object]] = []

    class RecordingRecipe:
        def __init__(self, **kwargs: object) -> None:
            constructorCalls.append(kwargs)

        def produce_product(self) -> str:
            return "product.fits"

    monkeypatch.setattr(import_module("soxspipe.recipes"), recipeAttribute, RecordingRecipe)
    baseSettings = dict(STACKING_SETTINGS)

    # ACT
    _run_cli(monkeypatch, tmp_path, ["soxspipe", command, "frames", "--no-stack"], settings=baseSettings)

    # ASSERT
    assert len(constructorCalls) == 1
    assert constructorCalls[0]["settings"] == _stacking_off(STACKING_SETTINGS)
    assert baseSettings["soxs-stare"] == {"stack_before_extraction": True}


@pytest.mark.parametrize("command", ["stare", "nod", "offset"])
def test_main_leaves_the_settings_alone_without_no_stack(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, command: str
) -> None:
    # ARRANGE
    constructorCalls: list[dict[str, object]] = []

    class RecordingRecipe:
        def __init__(self, **kwargs: object) -> None:
            constructorCalls.append(kwargs)

        def produce_product(self) -> str:
            return "product.fits"

    monkeypatch.setattr(import_module("soxspipe.recipes"), f"soxs_{command}", RecordingRecipe)

    # ACT
    _run_cli(monkeypatch, tmp_path, ["soxspipe", command, "frames"], settings=dict(STACKING_SETTINGS))

    # ASSERT
    assert constructorCalls[0]["settings"] == STACKING_SETTINGS


@pytest.mark.parametrize(
    "argv",
    [
        ["soxspipe", "reduce", "all", "--no-stack"],
        ["soxspipe", "-m", "reduce", "all", "--no-stack"],
        ["soxspipe", "reduce", "sof", "my.sof", "--no-stack"],
    ],
)
def test_main_gives_the_reducer_the_stacking_off_settings_when_no_stack_is_set(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, argv: list[str]
) -> None:
    """The reducer, and so every recipe it runs (also in worker processes), gets the overridden settings."""
    # ARRANGE
    (tmp_path / "soxspipe.db").touch()
    initCalls, reduceCalls = _record_reducer(monkeypatch)

    # ACT
    _run_cli(monkeypatch, tmp_path, argv, settings=dict(STACKING_SETTINGS))

    # ASSERT
    assert len(initCalls) == 1
    assert initCalls[0]["settings"] == _stacking_off(STACKING_SETTINGS)
    assert len(reduceCalls) == 1


def test_main_gives_the_reducer_unchanged_settings_without_no_stack(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    # ARRANGE
    (tmp_path / "soxspipe.db").touch()
    initCalls, _ = _record_reducer(monkeypatch)

    # ACT
    _run_cli(monkeypatch, tmp_path, ["soxspipe", "reduce", "all"], settings=dict(STACKING_SETTINGS))

    # ASSERT
    assert initCalls[0]["settings"] == STACKING_SETTINGS


@pytest.mark.parametrize(
    "argv",
    [
        ["nod", "frames", "--stare"],
        ["nod_std", "frames", "--stare"],
        ["nod", "frames", "--stare", "--no-stack"],
        ["nod_std", "frames", "--no-stack", "--stare"],
        ["-V", "nod", "frames", "-o", "out", "--stare"],
    ],
)
def test_usage_accepts_stare_on_nod_and_nod_std(argv: list[str]) -> None:
    """The command line lets `--stare` through on the nodding commands, with or without `--no-stack`."""
    clUtils = import_module("soxspipe.cl_utils")

    parsed = clUtils.parse_command_line(argv)

    assert parsed["--stare"] is True


def test_usage_leaves_stare_off_by_default() -> None:
    clUtils = import_module("soxspipe.cl_utils")

    parsed = clUtils.parse_command_line(["nod", "frames"])

    assert parsed["--stare"] is False


@pytest.mark.parametrize("command", ["nod", "nod_std"])
def test_main_builds_the_stare_recipe_in_nod_mode_when_stare_is_set(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, command: str
) -> None:
    # ARRANGE
    stareCalls: list[dict[str, object]] = []
    nodCalls: list[dict[str, object]] = []

    class RecordingStare:
        def __init__(self, **kwargs: object) -> None:
            stareCalls.append(kwargs)

        def produce_product(self) -> str:
            return "product.fits"

    class RecordingNod(RecordingStare):
        def __init__(self, **kwargs: object) -> None:
            nodCalls.append(kwargs)

    recipes = import_module("soxspipe.recipes")
    monkeypatch.setattr(recipes, "soxs_stare", RecordingStare)
    monkeypatch.setattr(recipes, "soxs_nod", RecordingNod)

    # ACT
    _run_cli(monkeypatch, tmp_path, ["soxspipe", command, "frames", "--stare"], settings=dict(STACKING_SETTINGS))

    # ASSERT
    assert nodCalls == []
    assert len(stareCalls) == 1
    assert stareCalls[0]["reduceNodAsStare"] is True
    assert stareCalls[0]["inputFrames"] == "frames"
    assert stareCalls[0]["settings"] == STACKING_SETTINGS


def test_main_gives_the_stare_recipe_the_stacking_off_settings_for_stare_with_no_stack(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    # ARRANGE
    stareCalls: list[dict[str, object]] = []

    class RecordingStare:
        def __init__(self, **kwargs: object) -> None:
            stareCalls.append(kwargs)

        def produce_product(self) -> str:
            return "product.fits"

    monkeypatch.setattr(import_module("soxspipe.recipes"), "soxs_stare", RecordingStare)

    # ACT
    _run_cli(
        monkeypatch,
        tmp_path,
        ["soxspipe", "nod", "frames", "--stare", "--no-stack"],
        settings=dict(STACKING_SETTINGS),
    )

    # ASSERT
    assert stareCalls[0]["reduceNodAsStare"] is True
    assert stareCalls[0]["settings"] == _stacking_off(STACKING_SETTINGS)


@pytest.mark.parametrize(
    ("command", "settingsBlock", "expectsStare"),
    [
        ("nod", "soxs-nod", True),
        ("nod_std", "soxs-nod-std", True),
        ("nod", "soxs-nod-std", False),
        ("nod_std", "soxs-nod", False),
    ],
)
def test_main_follows_the_reduce_as_stare_key_without_the_flag(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, command: str, settingsBlock: str, expectsStare: bool
) -> None:
    # ARRANGE
    calls: dict[str, list[dict[str, object]]] = {"stare": [], "nod": []}

    def recorder(name: str) -> type:
        class Recording:
            def __init__(self, **kwargs: object) -> None:
                calls[name].append(kwargs)

            def produce_product(self) -> str:
                return "product.fits"

        return Recording

    recipes = import_module("soxspipe.recipes")
    monkeypatch.setattr(recipes, "soxs_stare", recorder("stare"))
    monkeypatch.setattr(recipes, "soxs_nod", recorder("nod"))
    # THE CLI TREATS A "_STD_" INPUT AS A STANDARD, SO THE COMMAND NAME ALONE DOES NOT PICK THE BLOCK
    inputFrames = "20251212T045200_VIS_NOD_STD_SOXS.sof" if command == "nod_std" else "20251212T045200_VIS_NOD_OBJ.sof"
    settings = {**STACKING_SETTINGS, settingsBlock: {"reduce-as-stare": True}}

    # ACT
    _run_cli(monkeypatch, tmp_path, ["soxspipe", command, inputFrames], settings=settings)

    # ASSERT
    assert (len(calls["stare"]), len(calls["nod"])) == ((1, 0) if expectsStare else (0, 1))


def test_main_writes_the_run_trailer_to_the_recipe_log_then_detaches_its_handlers(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """A programmatic ``main()`` caller must not keep the recipe's log handlers after the trailer is written."""
    import logging

    recipesModule = import_module("soxspipe.recipes")
    toolkitModule = import_module("soxspipe.commonutils.toolkit")
    sharedLog = logging.Logger("dy1704-cli", level=logging.DEBUG)
    sharedLog.print = lambda message, **kwargs: sharedLog.log(logging.INFO + 5, message, **kwargs)
    monkeypatch.delenv("NO_COLOR", raising=False)
    console = TerminalStream(isTerminal=True)
    consoleHandler = add_console_handler(sharedLog, console)
    attached: list[logging.Handler] = []

    class AttachingRecipe:
        def __init__(self, **kwargs: Any) -> None:
            toolkitModule.add_recipe_logger(kwargs["log"], str(tmp_path / "A" / "A.fits"))
            attached.extend(kwargs["log"].handlers)

        def produce_product(self) -> None:
            # `main` SETS UP ITS LOGGER AGAIN AFTER THE RECIPE, WHICH REPLACES THE CONSOLE HANDLER
            sharedLog.removeHandler(consoleHandler)
            add_console_handler(sharedLog, console)

    monkeypatch.setattr(recipesModule, "soxs_mbias", AttachingRecipe)

    try:
        _run_cli(monkeypatch, tmp_path, ["soxspipe", "mbias", "frames"], logger=sharedLog)
        sharedLog.error("a later error")
    finally:
        for handler in list(sharedLog.handlers):
            handler.close()
            sharedLog.removeHandler(handler)

    recipeLogText = (tmp_path / "A" / "A.log").read_text()
    assert "Recipe Command: soxspipe mbias frames" in recipeLogText
    assert "Recipe Run Time: 0s" in recipeLogText
    assert "\x1b" not in recipeLogText
    assert "\n\x1b[33mRecipe Command:\x1b[0m \x1b[1;36msoxspipe mbias frames\x1b[0m\n" in console.getvalue()
    assert not (tmp_path / "A" / "A_ERROR.log").exists()
    assert attached


def test_a_single_recipe_run_ends_with_a_rule_on_the_console_and_none_in_the_log(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    # ARRANGE (DY-2724)
    recipesModule = import_module("soxspipe.recipes")

    class QuietRecipe:
        def __init__(self, **kwargs: Any) -> None:
            pass

        def produce_product(self) -> None:
            return None

    monkeypatch.setattr(recipesModule, "soxs_mbias", QuietRecipe)
    monkeypatch.setenv("COLUMNS", "33")

    # ACT
    cliLog, _ = _run_cli(monkeypatch, tmp_path, ["soxspipe", "mbias", "frames"])

    # ASSERT
    consoleLines = capsys.readouterr().out.splitlines()
    assert consoleLines.count("─" * 33) == 1
    assert any("Recipe Run Time" in message for _, message in cliLog.messages)
    assert not any("─" in message for _, message in cliLog.messages)


def test_main_detaches_the_recipe_log_handlers_even_when_writing_the_trailer_fails(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """A failure while the run trailer is written must not leave the recipe's log handlers on the shared logger."""
    import logging

    recipesModule = import_module("soxspipe.recipes")
    toolkitModule = import_module("soxspipe.commonutils.toolkit")
    sharedLog = logging.Logger("dy2284-cli", level=logging.DEBUG)

    def failing_print(message: object, **kwargs: object) -> None:
        raise OSError("the terminal went away")

    sharedLog.print = failing_print

    class AttachingRecipe:
        def __init__(self, **kwargs: Any) -> None:
            toolkitModule.add_recipe_logger(kwargs["log"], str(tmp_path / "A" / "A.fits"))

        def produce_product(self) -> None:
            return None

    monkeypatch.setattr(recipesModule, "soxs_mbias", AttachingRecipe)

    try:
        with pytest.raises(OSError, match="the terminal went away"):
            _run_cli(monkeypatch, tmp_path, ["soxspipe", "mbias", "frames"], logger=sharedLog)
        recipeHandlers = [handler for handler in sharedLog.handlers if handler.get_name() in ("recipeLog", "recipeErr")]
    finally:
        for handler in list(sharedLog.handlers):
            handler.close()
            sharedLog.removeHandler(handler)

    assert recipeHandlers == []


def _predict_by_marker(monkeypatch: pytest.MonkeyPatch, tmp_path: Path, existing: set[str]) -> list[tuple[object, ...]]:
    """Make `predict_product_path` name a file in `tmp_path` by recipe and marker, and create those in ``existing``."""
    calls: list[tuple[object, ...]] = []

    def predict(*args: object, **kwargs: object) -> tuple[str, str]:
        calls.append(args)
        path = tmp_path / f"{args[1]}{args[2] if len(args) > 2 else ''}.fits"
        if path.name in existing:
            path.touch()
        return str(path), "2025-12-11"

    monkeypatch.setattr(import_module("soxspipe.commonutils.toolkit"), "predict_product_path", predict)
    return calls


def _recording_recipes(monkeypatch: pytest.MonkeyPatch) -> dict[str, list[dict[str, object]]]:
    calls: dict[str, list[dict[str, object]]] = {"stare": [], "nod": []}

    def recorder(name: str) -> type:
        class Recording:
            def __init__(self, **kwargs: object) -> None:
                calls[name].append(kwargs)

            def produce_product(self) -> str:
                return "product.fits"

        return Recording

    recipes = import_module("soxspipe.recipes")
    monkeypatch.setattr(recipes, "soxs_stare", recorder("stare"))
    monkeypatch.setattr(recipes, "soxs_nod", recorder("nod"))
    return calls


@pytest.mark.parametrize(
    ("argv", "settings", "existing", "expectsRun"),
    [
        # THE KEY MAKES THE RUN A STARE-MODE RUN, SO AN EXISTING NOD PRODUCT IS NOT ITS PRODUCT
        (
            ["soxspipe", "nod", "x_NOD_OBJ.sof", "-s", "soxspipe.yaml"],
            {"soxs-nod": {"reduce-as-stare": True}},
            {"soxs-nod.fits"},
            True,
        ),
        (
            ["soxspipe", "nod", "x_NOD_OBJ.sof", "-s", "soxspipe.yaml"],
            {"soxs-nod": {"reduce-as-stare": True}},
            {"soxs-stare_STAREMODE.fits"},
            False,
        ),
        (["soxspipe", "nod", "x_NOD_OBJ.sof", "-s", "soxspipe.yaml"], {}, {"soxs-nod.fits"}, False),
        (["soxspipe", "nod", "x_NOD_OBJ.sof", "-s", "soxspipe.yaml"], {}, {"soxs-stare_STAREMODE.fits"}, True),
        (["soxspipe", "nod", "x_NOD_OBJ.sof", "--stare"], {}, {"soxs-nod.fits"}, True),
        (["soxspipe", "nod_std", "x_NOD_STD_FLUX.sof", "--stare"], {}, {"soxs-stare-std_STAREMODE.fits"}, False),
    ],
)
def test_main_skips_a_nod_command_only_when_the_product_of_its_own_mode_exists(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    argv: list[str],
    settings: dict[str, object],
    existing: set[str],
    expectsRun: bool,
) -> None:
    # ARRANGE
    _predict_by_marker(monkeypatch, tmp_path, existing)
    calls = _recording_recipes(monkeypatch)

    # ACT
    try:
        _run_cli(monkeypatch, tmp_path, argv, settings={"workspace-root-dir": str(tmp_path), **settings})
    except SystemExit as error:
        assert error.code == 0

    # ASSERT
    assert (len(calls["nod"]) + len(calls["stare"]) == 1) is expectsRun
    assert ("already exists" in capsys.readouterr().out) is not expectsRun


def test_main_does_not_skip_a_nod_command_with_an_existing_product_when_overwrite_is_set(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    # ARRANGE
    _predict_by_marker(monkeypatch, tmp_path, {"soxs-nod.fits"})
    calls = _recording_recipes(monkeypatch)

    # ACT
    _run_cli(monkeypatch, tmp_path, ["soxspipe", "-x", "nod", "x_NOD_OBJ.sof", "-s", "soxspipe.yaml"])

    # ASSERT
    assert len(calls["nod"]) == 1


OUTPUT_DIR_CASES = [
    pytest.param(
        "nod",
        "soxs_nod",
        "soxs-nod",
        "20251211T123456_NOD_OBJ",
        "20251211T123456_NOD_OBJ_SPECTRUM.fits",
        id="nod",
    ),
    pytest.param(
        "mbias", "soxs_mbias", "soxs-mbias", "20251211T123456_MBIAS", "20251211T123456_MBIAS.fits", id="mbias"
    ),
]


def _touch_product(root: Path, layout: str, recipeDir: str, productName: str) -> Path:
    """Create an empty product under ``root`` in the ``layout`` directory and return its path."""
    path = root / layout / "2025-12-10" / recipeDir / productName
    path.parent.mkdir(parents=True)
    path.touch()
    return path


def _run_with_recorded_recipe(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    argv: list[str],
    recipeAttribute: str,
    settings: dict[str, object] | None = None,
) -> list[dict[str, object]]:
    """Run the CLI in a ``tmp_path/workspace`` working directory, and return the constructor calls of the recipe."""
    constructorCalls: list[dict[str, object]] = []

    class RecordingRecipe:
        def __init__(self, **kwargs: object) -> None:
            constructorCalls.append(kwargs)

        def produce_product(self) -> str:
            return "product.fits"

    monkeypatch.setattr(import_module("soxspipe.recipes"), recipeAttribute, RecordingRecipe)
    try:
        _run_cli(monkeypatch, tmp_path, argv, currentSession="S1", settings=settings)
    except SystemExit as error:
        assert error.code == 0
    return constructorCalls


@pytest.mark.parametrize(("command", "recipeAttribute", "recipeDir", "sofStem", "productName"), OUTPUT_DIR_CASES)
def test_main_skips_a_command_whose_product_exists_only_under_the_output_directory(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    command: str,
    recipeAttribute: str,
    recipeDir: str,
    sofStem: str,
    productName: str,
) -> None:
    # ARRANGE
    workspace = tmp_path / "workspace"
    workspace.mkdir()
    monkeypatch.chdir(workspace)
    outputDir = tmp_path / "output"
    _touch_product(outputDir, "reduced", recipeDir, productName)

    # ACT
    calls = _run_with_recorded_recipe(
        monkeypatch, tmp_path, ["soxspipe", command, f"{sofStem}.sof", "-o", str(outputDir)], recipeAttribute
    )

    # ASSERT
    assert calls == []
    assert "already exists" in capsys.readouterr().out


@pytest.mark.parametrize(("command", "recipeAttribute", "recipeDir", "sofStem", "productName"), OUTPUT_DIR_CASES)
def test_main_runs_a_command_whose_product_exists_only_in_the_working_directory_when_output_is_given(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    command: str,
    recipeAttribute: str,
    recipeDir: str,
    sofStem: str,
    productName: str,
) -> None:
    # ARRANGE
    workspace = tmp_path / "workspace"
    workspace.mkdir()
    monkeypatch.chdir(workspace)
    _touch_product(workspace, "sessions/S1/reduced", recipeDir, productName)
    outputDir = tmp_path / "output"
    outputDir.mkdir()

    # ACT
    calls = _run_with_recorded_recipe(
        monkeypatch, tmp_path, ["soxspipe", command, f"{sofStem}.sof", "-o", str(outputDir)], recipeAttribute
    )

    # ASSERT
    assert len(calls) == 1
    assert "already exists" not in capsys.readouterr().out


@pytest.mark.parametrize("extraArguments", [[], ["-s", "soxspipe.yaml"]], ids=["sof-only", "with-settings"])
@pytest.mark.parametrize(("command", "recipeAttribute", "recipeDir", "sofStem", "productName"), OUTPUT_DIR_CASES)
def test_main_skips_a_command_whose_product_exists_in_the_working_directory_session_without_output(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    extraArguments: list[str],
    command: str,
    recipeAttribute: str,
    recipeDir: str,
    sofStem: str,
    productName: str,
) -> None:
    # ARRANGE
    workspace = tmp_path / "workspace"
    workspace.mkdir()
    monkeypatch.chdir(workspace)
    _touch_product(workspace, "sessions/S1/reduced", recipeDir, productName)

    # ACT
    calls = _run_with_recorded_recipe(
        monkeypatch,
        tmp_path,
        ["soxspipe", command, f"{sofStem}.sof", *extraArguments],
        recipeAttribute,
        settings={},
    )

    # ASSERT
    assert calls == []
    assert "already exists" in capsys.readouterr().out


OUTPUT_ARGV_FORMS = [
    pytest.param(lambda sof, out: ["soxspipe", "mbias", sof, "-o", out], id="output-after-the-sof"),
    pytest.param(lambda sof, out: ["soxspipe", "mbias", "-o", out, sof], id="output-before-the-sof"),
    pytest.param(lambda sof, out: ["soxspipe", "mbias", sof, f"--output={out}"], id="long-option-with-equals"),
    pytest.param(lambda sof, out: ["soxspipe", "-d", "mbias", sof, "-o", out], id="a-flag-before-the-command"),
    pytest.param(lambda sof, out: ["soxspipe", "mbias", sof, "-o", out, "-s", "soxspipe.yaml"], id="with-settings"),
]


@pytest.mark.parametrize("makeArgv", OUTPUT_ARGV_FORMS)
def test_main_skips_a_recipe_command_in_every_argument_form_when_the_product_exists_under_the_output_directory(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    makeArgv: Callable[[str, str], list[str]],
) -> None:
    # ARRANGE
    workspace = tmp_path / "workspace"
    workspace.mkdir()
    monkeypatch.chdir(workspace)
    outputDir = tmp_path / "output"
    _touch_product(outputDir, "reduced", "soxs-mbias", "20251211T123456_MBIAS.fits")

    # ACT
    calls = _run_with_recorded_recipe(
        monkeypatch, tmp_path, makeArgv("20251211T123456_MBIAS.sof", str(outputDir)), "soxs_mbias"
    )

    # ASSERT
    assert calls == []
    assert "already exists" in capsys.readouterr().out


def test_main_runs_a_recipe_command_over_an_existing_product_when_overwrite_is_set(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # ARRANGE
    workspace = tmp_path / "workspace"
    workspace.mkdir()
    monkeypatch.chdir(workspace)
    outputDir = tmp_path / "output"
    _touch_product(outputDir, "reduced", "soxs-mbias", "20251211T123456_MBIAS.fits")

    # ACT
    calls = _run_with_recorded_recipe(
        monkeypatch,
        tmp_path,
        ["soxspipe", "-x", "mbias", "20251211T123456_MBIAS.sof", "-o", str(outputDir)],
        "soxs_mbias",
    )

    # ASSERT
    assert len(calls) == 1
    assert "already exists" not in capsys.readouterr().out


def test_main_skips_a_nod_command_whose_product_exists_under_the_settings_workspace_root(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # ARRANGE
    workspace = tmp_path / "workspace"
    workspace.mkdir()
    monkeypatch.chdir(workspace)
    workspaceRoot = tmp_path / "root"
    _touch_product(workspaceRoot, "reduced", "soxs-nod", "20251211T123456_NOD_OBJ_SPECTRUM.fits")

    # ACT
    calls = _run_with_recorded_recipe(
        monkeypatch,
        tmp_path,
        ["soxspipe", "nod", "20251211T123456_NOD_OBJ.sof", "-s", "soxspipe.yaml"],
        "soxs_nod",
        settings={"workspace-root-dir": str(workspaceRoot)},
    )

    # ASSERT
    assert calls == []
    assert "already exists" in capsys.readouterr().out


def test_main_installs_the_sigterm_handler_first_in_the_launched_child(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """A `watch stop` during the slow CLI start-up must find a handler that clears the pid file."""
    monkeypatch.setenv("SOXSPIPE_WATCH_DAEMON_CHILD", "1")
    monkeypatch.setenv("HOME", str(tmp_path))

    _run_cli(monkeypatch, tmp_path, ["soxspipe", "watch", "start"])

    handlerCalls = [call for call in RecordingDaemon.calls if call[0] == "early_handler"]
    assert handlerCalls == [("early_handler", (str(tmp_path / ".config/soxspipe/daemon.pid"), []))]


def test_main_does_not_install_the_early_handler_outside_the_launched_child(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """A normal CLI run keeps its default SIGTERM behaviour."""
    monkeypatch.delenv("SOXSPIPE_WATCH_DAEMON_CHILD", raising=False)

    _run_cli(monkeypatch, tmp_path, ["soxspipe", "watch", "status"])

    assert [call for call in RecordingDaemon.calls if call[0] == "early_handler"] == []
