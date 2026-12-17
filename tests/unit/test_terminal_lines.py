"""The in-place rewrite of a terminal line and the rule between recipe reductions (DY-2724).

A recipe rewrites its "# VERIFYING INPUT FRAMES" line in place with a cursor-up and erase-line escape. A bulk worker
must never write it: on a shared terminal it erases a line the parent printed, such as "Running N reductions...".
"""

from __future__ import annotations

import logging
from importlib import import_module
from pathlib import Path
from typing import Any

import pytest

from soxspipe.commonutils import terminal_lines
from tests.factories.console_logging import TerminalStream

pytestmark = pytest.mark.unit

ERASE_ESCAPE = "\x1b[1A\x1b[2K"
RECIPES_DIRECTORY = Path(terminal_lines.__file__).resolve().parent.parent / "recipes"
POOL_TIMEOUT_SECONDS = 120


@pytest.fixture(autouse=True)
def serial_process(monkeypatch: pytest.MonkeyPatch) -> None:
    """Start each test in a process that is not a bulk worker."""
    monkeypatch.setattr(terminal_lines, "_isBulkWorker", False)


def erase_in_a_bulk_worker(inputDict: dict[str, Any], log: Any, **kwargs: Any) -> dict[str, Any]:
    """Ask for an erase on a terminal stdout inside a spawned pool worker, and report what was written."""
    import sys

    terminal = TerminalStream(isTerminal=True)
    sys.stdout = terminal
    terminal_lines.erase_previous_line()
    return {
        "status": "pass",
        "sof": inputDict["sof"],
        "error_message": None,
        "isBulkWorker": terminal_lines.is_bulk_worker(),
        "written": terminal.getvalue(),
    }


def test_the_previous_line_is_erased_on_a_terminal_in_a_serial_run(monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE
    terminal = TerminalStream(isTerminal=True)
    monkeypatch.setattr("sys.stdout", terminal)

    # ACT
    terminal_lines.erase_previous_line()

    # ASSERT
    assert terminal.getvalue() == ERASE_ESCAPE


def test_nothing_is_written_when_stdout_is_not_a_terminal(monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE
    piped = TerminalStream(isTerminal=False)
    monkeypatch.setattr("sys.stdout", piped)

    # ACT
    terminal_lines.erase_previous_line()

    # ASSERT
    assert piped.getvalue() == ""


def test_nothing_is_written_in_a_bulk_worker_even_on_a_terminal(monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE
    terminal = TerminalStream(isTerminal=True)
    monkeypatch.setattr("sys.stdout", terminal)
    terminal_lines.mark_bulk_worker()

    # ACT
    terminal_lines.erase_previous_line()

    # ASSERT
    assert terminal.getvalue() == ""


def test_a_spawned_bulk_worker_is_marked_and_writes_no_erase_escape(log: Any) -> None:
    # ARRANGE
    reducerModule = import_module("soxspipe.commonutils.reducer")

    # ACT
    results = reducerModule._run_in_spawn_pool(erase_in_a_bulk_worker, [{"sof": "a.sof", "command": "ok"}], 1, log)

    # ASSERT
    assert results[0]["isBulkWorker"] is True
    assert results[0]["written"] == ""


def test_the_rule_is_as_wide_as_the_terminal_and_ends_with_a_blank_line(monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE
    terminal = TerminalStream(isTerminal=True)
    monkeypatch.setattr("sys.stdout", terminal)
    monkeypatch.setenv("COLUMNS", "37")
    monkeypatch.setenv("NO_COLOR", "1")

    # ACT
    terminal_lines.print_rule()

    # ASSERT
    assert terminal.getvalue() == "─" * 37 + "\n\n"


@pytest.mark.usefixtures("colour_allowed")
def test_the_rule_is_bold_cyan_on_a_terminal(monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE
    terminal = TerminalStream(isTerminal=True)
    monkeypatch.setattr("sys.stdout", terminal)
    monkeypatch.setenv("COLUMNS", "37")

    # ACT
    terminal_lines.print_rule()

    # ASSERT
    assert terminal.getvalue() == "\x1b[1;36m" + "─" * 37 + "\x1b[0m\n\n"


@pytest.mark.usefixtures("colour_allowed")
def test_the_rule_has_no_escape_codes_off_a_terminal(monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE
    piped = TerminalStream(isTerminal=False)
    monkeypatch.setattr("sys.stdout", piped)
    monkeypatch.setenv("COLUMNS", "37")

    # ACT
    terminal_lines.print_rule()

    # ASSERT
    assert piped.getvalue() == "─" * 37 + "\n\n"


def test_the_rule_never_reaches_a_log_file(monkeypatch: pytest.MonkeyPatch, file_logger) -> None:
    # ARRANGE
    logger, logPath = file_logger
    monkeypatch.setattr("sys.stdout", TerminalStream(isTerminal=True))

    # ACT
    logger.print("the last line of a recipe")
    terminal_lines.print_rule()

    # ASSERT
    assert logPath.read_text(encoding="utf-8") == "the last line of a recipe\n"


def test_no_recipe_module_writes_the_raw_erase_escape() -> None:
    # ARRANGE
    recipeSources = {path.name: path.read_text() for path in RECIPES_DIRECTORY.glob("*.py")}

    # ACT
    offenders = [name for name, source in recipeSources.items() if "\\x1b[1A" in source]

    # ASSERT
    assert recipeSources
    assert offenders == []


def test_log_lines_beside_progress_bars_wraps_only_terminal_handlers_and_restores_them(tmp_path: Path) -> None:
    # ARRANGE
    logger = logging.getLogger("dy2734.beside_bars")
    terminalHandler = logging.StreamHandler(TerminalStream(isTerminal=True))
    fileHandler = logging.FileHandler(tmp_path / "beside_bars.log")
    logger.addHandler(terminalHandler)
    logger.addHandler(fileHandler)

    # ACT
    try:
        with terminal_lines.log_lines_beside_progress_bars():
            insideTerminal = "emit" in terminalHandler.__dict__
            insideFile = "emit" in fileHandler.__dict__
            logger.error("a line inside the block")
    finally:
        logger.removeHandler(terminalHandler)
        logger.removeHandler(fileHandler)
        fileHandler.close()

    # ASSERT
    assert insideTerminal
    assert not insideFile
    assert "emit" not in terminalHandler.__dict__
    assert "a line inside the block" in terminalHandler.stream.getvalue()


def test_log_lines_beside_progress_bars_restores_the_handlers_when_the_block_raises() -> None:
    # ARRANGE
    logger = logging.getLogger("dy2734.beside_bars_raise")
    handler = logging.StreamHandler(TerminalStream(isTerminal=True))
    logger.addHandler(handler)

    # ACT
    try:
        with pytest.raises(RuntimeError), terminal_lines.log_lines_beside_progress_bars():
            raise RuntimeError("raised inside the block")
    finally:
        logger.removeHandler(handler)

    # ASSERT
    assert "emit" not in handler.__dict__


def test_log_lines_beside_progress_bars_wraps_a_shared_handler_once_and_restores_an_earlier_instance_emit() -> None:
    # ARRANGE: ONE HANDLER ON TWO LOGGERS, AND A SECOND HANDLER WHOSE EMIT WAS ALREADY SET ON THE INSTANCE
    firstLogger = logging.getLogger("dy2734.beside_bars_first")
    secondLogger = logging.getLogger("dy2734.beside_bars_second")
    sharedHandler = logging.StreamHandler(TerminalStream(isTerminal=True))
    patchedHandler = logging.StreamHandler(TerminalStream(isTerminal=True))
    earlierEmit = patchedHandler.emit
    patchedHandler.emit = earlierEmit
    firstLogger.addHandler(sharedHandler)
    secondLogger.addHandler(sharedHandler)
    secondLogger.addHandler(patchedHandler)

    # ACT
    try:
        with terminal_lines.log_lines_beside_progress_bars():
            firstLogger.error("shared line")
            patchedInside = patchedHandler.__dict__["emit"]
    finally:
        firstLogger.removeHandler(sharedHandler)
        secondLogger.removeHandler(sharedHandler)
        secondLogger.removeHandler(patchedHandler)

    # ASSERT: A SHARED HANDLER WRAPPED TWICE WOULD BE LEFT WITH THE FIRST WRAPPER ON ITS INSTANCE
    assert sharedHandler.stream.getvalue().count("shared line") == 1
    assert patchedInside is not earlierEmit
    assert "emit" not in sharedHandler.__dict__
    assert patchedHandler.__dict__["emit"] is earlierEmit
