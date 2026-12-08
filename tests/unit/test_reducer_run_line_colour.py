"""*tests for the colour of the multiprocess run line and the progress bar of `reduce` (DY-2655, DY-2660)*"""

from __future__ import annotations

import io
import logging
import sqlite3
from collections.abc import Iterator
from importlib import import_module
from pathlib import Path
from typing import Any

import pytest
from fundamentals.logs import CONSOLE_HANDLER_NAME, addLoggingLevel

from tests.factories import logging_settings

pytestmark = pytest.mark.unit

ESCAPE = "\x1b"
CYAN_BOLD = "\x1b[1;36m"
RESET = "\x1b[0m"
PLAIN_LINE = (
    "Running 1 reductions for the MFLAT recipe in multiprocessing mode with a pool size of 3 to avoid memory issues..."
)


class _Stream(io.StringIO):
    """*a text stream that says whether it is a terminal*"""

    def __init__(self, isTerminal: bool) -> None:
        super().__init__()
        self._isTerminal = isTerminal

    def isatty(self) -> bool:
        return self._isTerminal


@pytest.fixture
def logger_with_file(tmp_path: Path) -> Iterator[tuple[logging.Logger, Path]]:
    """Return a logger with a file handler, as soxspipe sets up its logger, and the path of the file."""
    addLoggingLevel("PRINT", logging.INFO + 5)
    logger = logging.getLogger("test_reducer_run_line_colour_logger")
    logger.setLevel(logging.DEBUG)
    logger.propagate = False
    filePath = tmp_path / "soxspipe.log"
    fileHandler = logging.FileHandler(filePath, encoding="utf-8")
    fileHandler.setFormatter(logging.Formatter("%(message)s"))
    logger.addHandler(fileHandler)
    yield logger, filePath
    fileHandler.close()
    logger.handlers.clear()


def _add_console(logger: logging.Logger, stream: io.StringIO) -> None:
    consoleHandler = logging.StreamHandler(stream)
    consoleHandler.set_name(CONSOLE_HANDLER_NAME)
    consoleHandler.setFormatter(logging.Formatter("%(message)s"))
    logger.addHandler(consoleHandler)


def _run_bulk(monkeypatch: pytest.MonkeyPatch, tmp_path: Path, log: Any, recipe: str = "mflat") -> None:
    """Run `run_recipe_bulk` for one SOF against a pool that returns nothing."""
    reducerModule = import_module("soxspipe.commonutils.reducer")
    monkeypatch.setattr(reducerModule, "_run_in_spawn_pool", lambda **kwargs: [])
    connection = sqlite3.connect(":memory:")
    connection.execute("create table product_frames (sof text, status_night1 text, error_message text)")
    reducerModule.run_recipe_bulk(
        log=log,
        recipe=recipe,
        sofList=[str(tmp_path / "sof" / "first.sof")],
        commandList=[f"soxspipe {recipe} first.sof"],
        settings=logging_settings(tmp_path / "x.log"),
        overwrite=False,
        workspaceDirectory=str(tmp_path),
        conn=connection,
        sessionId="night1",
    )


@pytest.fixture(autouse=True)
def colour_allowed(monkeypatch: pytest.MonkeyPatch) -> None:
    """Start every test with NO_COLOR unset, whatever the environment of the run."""
    monkeypatch.delenv("NO_COLOR", raising=False)


def test_the_recipe_name_in_the_run_line_is_coloured_on_a_terminal(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, logger_with_file
) -> None:
    # ARRANGE
    logger, _ = logger_with_file
    console = _Stream(isTerminal=True)
    _add_console(logger, console)

    # ACT
    _run_bulk(monkeypatch, tmp_path, logger)

    # ASSERT
    assert f"Running 1 reductions for the {CYAN_BOLD}MFLAT{RESET} recipe in multiprocessing mode" in console.getvalue()


def test_the_run_line_in_the_log_file_is_plain_text_on_a_terminal(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, logger_with_file
) -> None:
    # ARRANGE
    logger, filePath = logger_with_file
    _add_console(logger, _Stream(isTerminal=True))

    # ACT
    _run_bulk(monkeypatch, tmp_path, logger)

    # ASSERT
    fileText = filePath.read_text(encoding="utf-8")
    assert PLAIN_LINE in fileText
    assert ESCAPE not in fileText


def test_the_run_line_is_plain_text_off_a_terminal(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, logger_with_file
) -> None:
    # ARRANGE
    logger, _ = logger_with_file
    console = _Stream(isTerminal=False)
    _add_console(logger, console)

    # ACT
    _run_bulk(monkeypatch, tmp_path, logger)

    # ASSERT
    assert PLAIN_LINE in console.getvalue()
    assert ESCAPE not in console.getvalue()


def test_the_run_line_is_plain_text_on_a_terminal_when_no_color_is_set(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, logger_with_file
) -> None:
    # ARRANGE
    monkeypatch.setenv("NO_COLOR", "1")
    logger, _ = logger_with_file
    console = _Stream(isTerminal=True)
    _add_console(logger, console)

    # ACT
    _run_bulk(monkeypatch, tmp_path, logger)

    # ASSERT
    assert PLAIN_LINE in console.getvalue()
    assert ESCAPE not in console.getvalue()


class _RecordingBar:
    """*a stand-in for tqdm that records the keyword arguments it is built with*"""

    builds: list[dict[str, Any]] = []

    def __init__(self, **kwargs: Any) -> None:
        self.builds.append(kwargs)

    def __enter__(self) -> _RecordingBar:
        return self

    def __exit__(self, *exceptionInfo: object) -> None:
        return None


@pytest.mark.parametrize(
    ("isTerminal", "noColor", "expectedColour"),
    [(True, False, "cyan"), (False, False, None), (True, True, None)],
    ids=["terminal", "not a terminal", "NO_COLOR"],
)
def test_the_reduce_progress_bar_is_cyan_only_where_colour_is_allowed(
    monkeypatch: pytest.MonkeyPatch, log: Any, isTerminal: bool, noColor: bool, expectedColour: str | None
) -> None:
    # ARRANGE
    _RecordingBar.builds = []
    monkeypatch.setattr("tqdm.tqdm", _RecordingBar)
    monkeypatch.setattr("sys.stderr", _Stream(isTerminal=isTerminal))
    if noColor:
        monkeypatch.setenv("NO_COLOR", "1")
    reducerModule = import_module("soxspipe.commonutils.reducer")

    # ACT
    reducerModule._run_in_spawn_pool(function=lambda inputDict, **kwargs: {}, inputDicts=[], poolSize=1, log=log)

    # ASSERT
    assert [build["colour"] for build in _RecordingBar.builds] == [expectedColour]
