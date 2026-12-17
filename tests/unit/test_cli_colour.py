"""*tests for the colour that the soxspipe command line puts on its reports and progress (DY-2655)*"""

from __future__ import annotations

import pytest
from fundamentals.logs import ColorFormatter
from rich_click.rich_help_configuration import RichHelpConfiguration
from rich_click.rich_help_formatter import RichHelpFormatter

from soxspipe.commonutils import cli_colour
from tests.factories import TerminalStream, add_console_handler

pytestmark = [pytest.mark.unit, pytest.mark.usefixtures("colour_allowed")]

ESCAPE = "\x1b"
CYAN_BOLD = "\x1b[1;36m"
YELLOW = "\x1b[33m"
RESET = "\x1b[0m"


def test_the_header_and_name_styles_are_the_ones_the_help_uses() -> None:
    # ARRANGE
    helpStyles = RichHelpFormatter(config=RichHelpConfiguration.load_from_globals()).config

    # ASSERT
    assert helpStyles.style_usage == cli_colour.HEADER_STYLE
    assert helpStyles.style_option == cli_colour.NAME_STYLE


def test_paint_wraps_the_text_in_its_style_on_a_terminal() -> None:
    # ACT
    painted = cli_colour.paint("raw/", cli_colour.NAME_STYLE, TerminalStream(isTerminal=True))

    # ASSERT
    assert painted == f"{CYAN_BOLD}raw/{RESET}"


def test_paint_returns_plain_text_off_a_terminal() -> None:
    # ACT
    painted = cli_colour.paint("raw/", cli_colour.NAME_STYLE, TerminalStream(isTerminal=False))

    # ASSERT
    assert painted == "raw/"


def test_paint_returns_plain_text_on_a_terminal_when_no_color_is_set(monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE
    monkeypatch.setenv("NO_COLOR", "1")

    # ACT
    painted = cli_colour.paint("raw/", cli_colour.NAME_STYLE, TerminalStream(isTerminal=True))

    # ASSERT
    assert painted == "raw/"


def test_paint_reads_the_standard_output_when_no_stream_is_given(monkeypatch: pytest.MonkeyPatch) -> None:
    # ARRANGE
    monkeypatch.setattr("sys.stdout", TerminalStream(isTerminal=True))

    # ACT
    painted = cli_colour.paint("PREPARING", cli_colour.HEADER_STYLE)

    # ASSERT
    assert painted == f"{YELLOW}PREPARING{RESET}"


def test_the_progress_bar_is_cyan_on_a_terminal_and_unset_otherwise(monkeypatch: pytest.MonkeyPatch) -> None:
    # ASSERT
    assert cli_colour.progress_bar_colour(TerminalStream(isTerminal=True)) == "cyan"
    assert cli_colour.progress_bar_colour(TerminalStream(isTerminal=False)) is None
    monkeypatch.setenv("NO_COLOR", "1")
    assert cli_colour.progress_bar_colour(TerminalStream(isTerminal=True)) is None


PARTS = [("Running 2 reductions for the ", None), ("STARE_OBJ", cli_colour.NAME_STYLE), (" recipe", None)]
PLAIN_LINE = "Running 2 reductions for the STARE_OBJ recipe"


def test_a_styled_log_print_colours_the_console_line_on_a_terminal(file_logger) -> None:
    # ARRANGE
    logger, _ = file_logger
    console = TerminalStream(isTerminal=True)
    add_console_handler(logger, console)
    cli_colour.install_console_colour(logger)

    # ACT
    cli_colour.log_print_styled(logger, PARTS)

    # ASSERT
    assert console.getvalue() == f"Running 2 reductions for the {CYAN_BOLD}STARE_OBJ{RESET} recipe\n"


def test_a_styled_log_print_colours_the_line_of_the_fundamentals_console_formatter(file_logger) -> None:
    # ARRANGE
    logger, _ = file_logger
    console = TerminalStream(isTerminal=True)
    fundamentalsFormatter = ColorFormatter()
    fundamentalsFormatter.setFormat()
    add_console_handler(logger, console).setFormatter(fundamentalsFormatter)
    cli_colour.install_console_colour(logger)

    # ACT
    cli_colour.log_print_styled(logger, PARTS)

    # ASSERT
    assert console.getvalue() == f"Running 2 reductions for the {CYAN_BOLD}STARE_OBJ{RESET} recipe\n"


def test_a_styled_log_print_writes_plain_text_to_the_log_file_on_a_terminal(file_logger) -> None:
    # ARRANGE
    logger, filePath = file_logger
    add_console_handler(logger, TerminalStream(isTerminal=True))
    cli_colour.install_console_colour(logger)

    # ACT
    cli_colour.log_print_styled(logger, PARTS)

    # ASSERT
    assert filePath.read_text(encoding="utf-8") == f"{PLAIN_LINE}\n"


def test_a_styled_log_print_is_plain_on_the_console_off_a_terminal(file_logger) -> None:
    # ARRANGE
    logger, filePath = file_logger
    console = TerminalStream(isTerminal=False)
    add_console_handler(logger, console)
    cli_colour.install_console_colour(logger)

    # ACT
    cli_colour.log_print_styled(logger, PARTS)

    # ASSERT
    assert console.getvalue() == f"{PLAIN_LINE}\n"
    assert ESCAPE not in filePath.read_text(encoding="utf-8")


def test_a_styled_log_print_is_plain_on_a_terminal_when_no_color_is_set(
    file_logger, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    monkeypatch.setenv("NO_COLOR", "1")
    logger, _ = file_logger
    console = TerminalStream(isTerminal=True)
    add_console_handler(logger, console)
    cli_colour.install_console_colour(logger)

    # ACT
    cli_colour.log_print_styled(logger, PARTS)

    # ASSERT
    assert console.getvalue() == f"{PLAIN_LINE}\n"


def test_installing_the_console_colour_twice_wraps_the_console_formatter_once(file_logger) -> None:
    # ARRANGE
    logger, _ = file_logger
    console = TerminalStream(isTerminal=True)
    handler = add_console_handler(logger, console)
    originalFormatter = handler.formatter

    # ACT
    cli_colour.install_console_colour(logger)
    cli_colour.install_console_colour(logger)
    cli_colour.log_print_styled(logger, PARTS)

    # ASSERT
    assert handler.formatter._innerFormatter is originalFormatter
    assert console.getvalue().count(CYAN_BOLD) == 1


def test_a_styled_log_print_leaves_the_console_handler_alone_and_prints_plain_until_the_colour_is_installed(
    file_logger,
) -> None:
    # ARRANGE
    logger, _ = file_logger
    console = TerminalStream(isTerminal=True)
    handler = add_console_handler(logger, console)
    originalFormatter = handler.formatter

    # ACT
    cli_colour.log_print_styled(logger, PARTS)

    # ASSERT
    assert handler.formatter is originalFormatter
    assert console.getvalue() == f"{PLAIN_LINE}\n"


def test_a_styled_log_print_sends_the_plain_line_to_a_logger_with_no_console_handler(log) -> None:
    # ACT
    cli_colour.log_print_styled(log, PARTS)

    # ASSERT
    assert log.messages == [("print", PLAIN_LINE)]


def test_a_styled_log_print_sends_the_plain_line_to_a_log_whose_print_takes_only_the_message() -> None:
    # ARRANGE
    printed = []

    class _MessageOnlyLog:
        def print(self, message: object) -> None:
            printed.append(message)

    # ACT
    cli_colour.log_print_styled(_MessageOnlyLog(), PARTS)

    # ASSERT
    assert printed == [PLAIN_LINE]


COMMAND = "soxspipe mdark sof/dark.sof -s ./soxspipe.yaml"
PLAIN_COMMAND_LINE = f"\nRecipe Command: {COMMAND}\n"


def test_the_recipe_command_line_is_yellow_then_cyan_on_a_terminal_and_plain_in_the_log_file(file_logger) -> None:
    # ARRANGE
    logger, filePath = file_logger
    console = TerminalStream(isTerminal=True)
    add_console_handler(logger, console)
    cli_colour.install_console_colour(logger)

    # ACT
    cli_colour.log_recipe_command(logger, COMMAND)

    # ASSERT
    assert console.getvalue() == f"\n{YELLOW}Recipe Command:{RESET} {CYAN_BOLD}{COMMAND}{RESET}\n"
    assert filePath.read_text(encoding="utf-8") == PLAIN_COMMAND_LINE


@pytest.mark.parametrize(("isTerminal", "noColor"), [(False, False), (True, True)], ids=["not a terminal", "NO_COLOR"])
def test_the_recipe_command_line_is_plain_where_colour_is_not_allowed(
    file_logger, monkeypatch: pytest.MonkeyPatch, isTerminal: bool, noColor: bool
) -> None:
    # ARRANGE
    if noColor:
        monkeypatch.setenv("NO_COLOR", "1")
    logger, _ = file_logger
    console = TerminalStream(isTerminal=isTerminal)
    add_console_handler(logger, console)
    cli_colour.install_console_colour(logger)

    # ACT
    cli_colour.log_recipe_command(logger, COMMAND)

    # ASSERT
    assert console.getvalue() == PLAIN_COMMAND_LINE
