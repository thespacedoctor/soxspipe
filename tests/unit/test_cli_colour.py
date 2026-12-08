"""*tests for the colour that the soxspipe command line puts on its reports and progress (DY-2655)*"""

from __future__ import annotations

import io
import logging
from collections.abc import Iterator
from pathlib import Path

import pytest
from fundamentals.logs import CONSOLE_HANDLER_NAME, ColorFormatter, addLoggingLevel
from rich_click.rich_help_configuration import RichHelpConfiguration
from rich_click.rich_help_formatter import RichHelpFormatter

from soxspipe.commonutils import cli_colour

pytestmark = pytest.mark.unit

ESCAPE = "\x1b"
CYAN_BOLD = "\x1b[1;36m"
YELLOW = "\x1b[33m"
RESET = "\x1b[0m"


class _Stream(io.StringIO):
    """*a text stream that says whether it is a terminal*"""

    def __init__(self, isTerminal: bool) -> None:
        super().__init__()
        self._isTerminal = isTerminal

    def isatty(self) -> bool:
        return self._isTerminal


@pytest.fixture(autouse=True)
def colour_allowed(monkeypatch: pytest.MonkeyPatch) -> None:
    """Start every test with NO_COLOR unset, whatever the environment of the run."""
    monkeypatch.delenv("NO_COLOR", raising=False)


@pytest.fixture
def logger_with_console_and_file(tmp_path: Path) -> Iterator[tuple[logging.Logger, Path]]:
    """Return a logger with a terminal-style console handler and a file handler, as soxspipe sets up its logger."""
    addLoggingLevel("PRINT", logging.INFO + 5)
    logger = logging.getLogger("test_cli_colour_logger")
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


def test_the_header_and_name_styles_are_the_ones_the_help_uses() -> None:
    # ARRANGE
    helpStyles = RichHelpFormatter(config=RichHelpConfiguration.load_from_globals()).config

    # ASSERT
    assert helpStyles.style_usage == cli_colour.HEADER_STYLE
    assert helpStyles.style_option == cli_colour.NAME_STYLE


def test_paint_wraps_the_text_in_its_style_on_a_terminal() -> None:
    # ACT
    painted = cli_colour.paint("raw/", cli_colour.NAME_STYLE, _Stream(isTerminal=True))

    # ASSERT
    assert painted == f"{CYAN_BOLD}raw/{RESET}"


def test_paint_returns_plain_text_off_a_terminal() -> None:
    # ACT
    painted = cli_colour.paint("raw/", cli_colour.NAME_STYLE, _Stream(isTerminal=False))

    # ASSERT
    assert painted == "raw/"


def test_paint_returns_plain_text_on_a_terminal_when_no_color_is_set(monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE
    monkeypatch.setenv("NO_COLOR", "1")

    # ACT
    painted = cli_colour.paint("raw/", cli_colour.NAME_STYLE, _Stream(isTerminal=True))

    # ASSERT
    assert painted == "raw/"


def test_paint_reads_the_standard_output_when_no_stream_is_given(monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE
    monkeypatch.setattr("sys.stdout", _Stream(isTerminal=True))

    # ACT
    painted = cli_colour.paint("PREPARING", cli_colour.HEADER_STYLE)

    # ASSERT
    assert painted == f"{YELLOW}PREPARING{RESET}"


def test_the_progress_bar_is_cyan_on_a_terminal_and_unset_otherwise(monkeypatch: pytest.MonkeyPatch) -> None:
    # ASSERT
    assert cli_colour.progress_bar_colour(_Stream(isTerminal=True)) == "cyan"
    assert cli_colour.progress_bar_colour(_Stream(isTerminal=False)) is None
    monkeypatch.setenv("NO_COLOR", "1")
    assert cli_colour.progress_bar_colour(_Stream(isTerminal=True)) is None


PARTS = [("Running 2 reductions for the ", None), ("STARE_OBJ", cli_colour.NAME_STYLE), (" recipe", None)]
PLAIN_LINE = "Running 2 reductions for the STARE_OBJ recipe"


def test_a_styled_log_print_colours_the_console_line_on_a_terminal(logger_with_console_and_file) -> None:
    # ARRANGE
    logger, _ = logger_with_console_and_file
    console = _Stream(isTerminal=True)
    _add_console(logger, console)

    # ACT
    cli_colour.log_print_styled(logger, PARTS)

    # ASSERT
    assert console.getvalue() == f"Running 2 reductions for the {CYAN_BOLD}STARE_OBJ{RESET} recipe\n"


def test_a_styled_log_print_colours_the_line_of_the_fundamentals_console_formatter(
    logger_with_console_and_file,
) -> None:
    # ARRANGE
    logger, _ = logger_with_console_and_file
    console = _Stream(isTerminal=True)
    _add_console(logger, console)
    fundamentalsFormatter = ColorFormatter()
    fundamentalsFormatter.setFormat()
    logger.handlers[-1].setFormatter(fundamentalsFormatter)

    # ACT
    cli_colour.log_print_styled(logger, PARTS)

    # ASSERT
    assert console.getvalue() == f"Running 2 reductions for the {CYAN_BOLD}STARE_OBJ{RESET} recipe\n"


def test_a_styled_log_print_writes_plain_text_to_the_log_file_on_a_terminal(logger_with_console_and_file) -> None:
    # ARRANGE
    logger, filePath = logger_with_console_and_file
    _add_console(logger, _Stream(isTerminal=True))

    # ACT
    cli_colour.log_print_styled(logger, PARTS)

    # ASSERT
    assert filePath.read_text(encoding="utf-8") == f"{PLAIN_LINE}\n"


def test_a_styled_log_print_is_plain_on_the_console_off_a_terminal(logger_with_console_and_file) -> None:
    # ARRANGE
    logger, filePath = logger_with_console_and_file
    console = _Stream(isTerminal=False)
    _add_console(logger, console)

    # ACT
    cli_colour.log_print_styled(logger, PARTS)

    # ASSERT
    assert console.getvalue() == f"{PLAIN_LINE}\n"
    assert ESCAPE not in filePath.read_text(encoding="utf-8")


def test_a_styled_log_print_is_plain_on_a_terminal_when_no_color_is_set(
    logger_with_console_and_file, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    monkeypatch.setenv("NO_COLOR", "1")
    logger, _ = logger_with_console_and_file
    console = _Stream(isTerminal=True)
    _add_console(logger, console)

    # ACT
    cli_colour.log_print_styled(logger, PARTS)

    # ASSERT
    assert console.getvalue() == f"{PLAIN_LINE}\n"


def test_a_styled_log_print_does_not_wrap_the_console_formatter_twice(logger_with_console_and_file) -> None:
    # ARRANGE
    logger, _ = logger_with_console_and_file
    console = _Stream(isTerminal=True)
    _add_console(logger, console)

    # ACT
    cli_colour.log_print_styled(logger, PARTS)
    cli_colour.log_print_styled(logger, PARTS)

    # ASSERT
    assert console.getvalue().count(CYAN_BOLD) == 2


def test_a_styled_log_print_sends_the_plain_line_to_a_logger_with_no_console_handler(log) -> None:
    # ACT
    cli_colour.log_print_styled(log, PARTS)

    # ASSERT
    assert log.messages == [("print", PLAIN_LINE)]
