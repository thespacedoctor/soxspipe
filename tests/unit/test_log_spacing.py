"""One blank line before every WARNING, ERROR and CRITICAL message, in the terminal and all log files (DY-2781)."""

from __future__ import annotations

import io
import logging
import os
import re
import subprocess
import sys
import textwrap
import warnings
from collections.abc import Iterator
from importlib import import_module
from pathlib import Path
from typing import Any

import pytest
import yaml
from fundamentals.logs import CONSOLE_HANDLER_NAME, setup_dryx_logging

import soxspipe
from soxspipe.commonutils import toolkit
from soxspipe.commonutils.cli_colour import NAME_STYLE, install_console_colour, log_print_styled
from soxspipe.commonutils.log_spacing import install_log_spacing
from tests.unit.test_cli_dispatch import _run_cli

pytestmark = pytest.mark.unit

COLOUR_CODE = re.compile(r"\x1b\[[0-9;]*m")
SHIPPED_SETTINGS = Path(soxspipe.__file__).with_name("soxs_default_settings.yaml")
REPOSITORY_ROOT = Path(soxspipe.__file__).resolve().parents[1]
WATCH_TIMEOUT_SECONDS = 120

# THE PREFIX OF A RECORD IN EACH OUTPUT, FROM THE SHIPPED SETTINGS AND `add_recipe_logger`
TERMINAL_PREFIX = r'{level}: "[^"]+", line \d+, in \w+ > '
FILE_PREFIX = r"\d{{4}}/\d\d/\d\d \d\d:\d\d:\d\d " + TERMINAL_PREFIX
ERROR_FILE_PREFIX = r"\d{{4}}-\d\d-\d\d \d\d:\d\d:\d\d " + TERMINAL_PREFIX


class Outputs:
    """The logger of a soxspipe command and the text that its four outputs hold."""

    def __init__(self, log: logging.Logger, terminal: io.StringIO, directory: Path) -> None:
        self.log = log
        self._terminal = terminal
        self._directory = directory

    def terminal(self) -> str:
        return COLOUR_CODE.sub("", self._terminal.getvalue())

    def workspace_log(self) -> str:
        return (self._directory / "soxspipe.log").read_text()

    def recipe_log(self) -> str:
        return (self._directory / "A.log").read_text()

    def error_log(self) -> str:
        return (self._directory / "A_ERROR.log").read_text()


def _shipped_logging_settings(directory: Path) -> Path:
    """Write the shipped settings, as an existing workspace holds them, with the log file in ``directory``."""
    settings = yaml.safe_load(SHIPPED_SETTINGS.read_text())
    settings["logging settings"]["handlers"]["file"]["filename"] = str(directory / "soxspipe.log")
    settingsPath = directory / "soxspipe.yaml"
    settingsPath.write_text(yaml.safe_dump(settings))
    return settingsPath


def _console_handler(log: logging.Logger) -> logging.StreamHandler:
    return next(handler for handler in log.handlers if handler.get_name() == CONSOLE_HANDLER_NAME)


@pytest.fixture(name="outputs")
def command_outputs(tmp_path: Path) -> Iterator[Outputs]:
    """Set up the logging of a soxspipe command and of a recipe, as `main` and the recipe constructor do."""
    wasCapturing = warnings.showwarning is logging._showwarning
    log = setup_dryx_logging(yaml_file=str(_shipped_logging_settings(tmp_path)))
    terminal = io.StringIO()
    consoleHandler = _console_handler(log)
    consoleHandler.setStream(terminal)
    toolkit.route_warnings_to_console(log)
    install_log_spacing(log)
    install_console_colour(log)
    toolkit.add_recipe_logger(log, str(tmp_path / "A.fits"))
    # A LIBRARY WARNING RAISED BY A LATE IMPORT MUST NOT JOIN THE TEXT UNDER TEST
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        yield Outputs(log, terminal, tmp_path)
    toolkit.remove_recipe_logger(log)
    logging.getLogger(toolkit.WARNINGS_LOGGER_NAME).removeHandler(consoleHandler)
    log.removeHandler(consoleHandler)
    logging.captureWarnings(wasCapturing)


def _assert_text(text: str, pattern: str) -> None:
    assert re.fullmatch(pattern, text), text


def test_one_blank_line_comes_before_each_warning_in_the_terminal_and_both_logs_that_hold_warnings(
    outputs: Outputs,
) -> None:
    # ACT
    outputs.log.print("progress")
    outputs.log.warning("first")
    outputs.log.warning("second")

    # ASSERT
    terminalPrefix, filePrefix = TERMINAL_PREFIX.format(level="WARNING"), FILE_PREFIX.format(level="WARNING")
    _assert_text(outputs.terminal(), f"progress\n\n{terminalPrefix}first\n\n{terminalPrefix}second\n")
    _assert_text(outputs.recipe_log(), "progress\n\nfirst\n\nsecond\n")
    _assert_text(outputs.workspace_log(), f"\n{filePrefix}first\n\n{filePrefix}second\n")


@pytest.mark.parametrize("level", ["ERROR", "CRITICAL"])
def test_one_blank_line_comes_before_each_error_in_the_terminal_and_both_logs_that_hold_errors(
    outputs: Outputs, level: str
) -> None:
    # ACT
    outputs.log.print("progress")
    outputs.log.log(getattr(logging, level), "first")
    outputs.log.log(getattr(logging, level), "second")

    # ASSERT
    terminalPrefix, filePrefix = TERMINAL_PREFIX.format(level=level), FILE_PREFIX.format(level=level)
    errorPrefix = ERROR_FILE_PREFIX.format(level=level)
    _assert_text(outputs.terminal(), f"progress\n\n{terminalPrefix}first\n\n{terminalPrefix}second\n")
    _assert_text(outputs.workspace_log(), f"\n{filePrefix}first\n\n{filePrefix}second\n")
    _assert_text(outputs.error_log(), f"\n{errorPrefix}first\n\n{errorPrefix}second\n")


def test_info_and_print_messages_are_unchanged(outputs: Outputs) -> None:
    # ACT
    outputs.log.info("not shown")
    outputs.log.log(logging.INFO + 1, "a recipe detail")
    outputs.log.print("\na header\n")
    outputs.log.print("a line")

    # ASSERT
    assert outputs.terminal() == "\na header\n\na line\n"
    assert outputs.recipe_log() == "a recipe detail\n\na header\n\na line\n"


def test_a_message_that_starts_or_ends_with_newlines_gets_one_blank_line(outputs: Outputs) -> None:
    # ACT: THE TWO MESSAGES OF A FAILED RECIPE, THEN A WARNING
    outputs.log.error("\n\nRecipe failed with the following error:\n\n%s", "a traceback\n")
    outputs.log.error("\nRecipe Command: soxspipe mbias\n\n")
    outputs.log.warning("\na warning")

    # ASSERT
    prefix, warningPrefix = ERROR_FILE_PREFIX.format(level="ERROR"), TERMINAL_PREFIX.format(level="WARNING")
    failure = "Recipe failed with the following error:\n\na traceback"
    _assert_text(outputs.error_log(), f"\n{prefix}{failure}\n\n{prefix}Recipe Command: soxspipe mbias\n")
    assert outputs.recipe_log() == "\na warning\n"
    terminalPrefix = TERMINAL_PREFIX.format(level="ERROR")
    _assert_text(
        outputs.terminal(),
        f"\n{terminalPrefix}{failure}\n\n{terminalPrefix}Recipe Command: soxspipe mbias\n\n{warningPrefix}a warning\n",
    )


def test_one_blank_line_comes_before_each_of_two_python_warnings(outputs: Outputs) -> None:
    # ACT: A CAPTURED PYTHON WARNING ENDS WITH A NEWLINE
    with warnings.catch_warnings():
        warnings.simplefilter("always")
        warnings.warn("first python warning", stacklevel=1)
        warnings.warn("second python warning", stacklevel=1)

    # ASSERT
    for text in (outputs.recipe_log(), outputs.terminal(), outputs.workspace_log()):
        assert re.match(r"\n[^\n]", text)
        assert len(re.findall(r"[^\n]\n\n[^\n]", text)) == 1
        assert "\n\n\n" not in text


def test_a_traceback_stays_with_its_message(outputs: Outputs) -> None:
    # ACT
    try:
        raise ValueError("the cause")
    except ValueError:
        outputs.log.error("it failed", exc_info=True)

    # ASSERT
    assert re.match(r"\n[^\n]*it failed\nTraceback \(most recent call last\):\n", outputs.error_log())
    assert outputs.error_log().endswith("ValueError: the cause\n")


def test_installing_the_spacing_again_after_the_colour_adds_no_second_blank_line(outputs: Outputs) -> None:
    # ACT
    install_log_spacing(outputs.log)
    install_console_colour(outputs.log)
    outputs.log.warning("once")

    # ASSERT
    _assert_text(outputs.terminal(), f"\n{TERMINAL_PREFIX.format(level='WARNING')}once\n")


def test_the_spacing_keeps_the_colour_of_a_styled_line(
    outputs: Outputs, monkeypatch: pytest.MonkeyPatch, colour_allowed: None
) -> None:
    # ARRANGE
    monkeypatch.setattr(outputs._terminal, "isatty", lambda: True, raising=False)

    # ACT
    log_print_styled(outputs.log, [("Running ", None), ("MFLAT", NAME_STYLE)])

    # ASSERT
    assert outputs._terminal.getvalue() == "Running \x1b[1;36mMFLAT\x1b[0m\n"


@pytest.mark.parametrize("replacesHandlers", [False, True], ids=["first setup", "second setup"])
def test_main_installs_the_spacing_after_each_of_its_logger_setups(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, replacesHandlers: bool
) -> None:
    # ARRANGE
    log = logging.Logger("dy2781-cli", level=logging.INFO)
    log.print = lambda message, **kwargs: log.log(logging.INFO + 5, message, **kwargs)
    stream = io.StringIO()

    def attach_console_handler() -> None:
        log.handlers.clear()
        handler = logging.StreamHandler(stream)
        handler.set_name(CONSOLE_HANDLER_NAME)
        log.addHandler(handler)

    class WarningRecipe:
        def __init__(self, **kwargs: Any) -> None:
            kwargs["log"].warning("from the recipe")

        def produce_product(self) -> None:
            if replacesHandlers:
                attach_console_handler()

    attach_console_handler()
    monkeypatch.setattr(import_module("soxspipe.recipes"), "soxs_mbias", WarningRecipe)

    # ACT
    _run_cli(monkeypatch, tmp_path, ["soxspipe", "mbias", "frames"], logger=log)
    log.print("progress")
    log.warning("after the recipe")

    # ASSERT
    assert stream.getvalue().startswith("\nfrom the recipe\n")
    assert stream.getvalue().endswith("progress\n\nafter the recipe\n")


WATCH_SCRIPT = textwrap.dedent(
    """
    import sys
    from types import SimpleNamespace

    import soxspipe.commonutils as commonutils
    from soxspipe import cl_utils


    class OneReduction:
        def __init__(self, log, **kwargs):
            self.log = log

        def reduce(self):
            self.log.print("progress")
            self.log.warning("first")
            self.log.warning("second")
            raise SystemExit(0)


    organiser = SimpleNamespace(session_list=lambda **kwargs: ("base", ["base"]), close=lambda: None)
    commonutils.data_organiser = lambda **kwargs: organiser
    commonutils.reducer = OneReduction
    cl_utils._prepared_organiser = lambda *args, **kwargs: organiser
    sys.argv = ["soxspipe", "watch", "start"]
    cl_utils.main()
    """
)


def test_the_watch_daemon_writes_the_blank_lines_after_it_reloads_its_logging(tmp_path: Path) -> None:
    """`watch` reloads `logging` and sets its logger up again once it finds a session, so it runs in a new process."""
    # ARRANGE
    session = tmp_path / "sessions" / "base"
    session.mkdir(parents=True)
    (session / "soxspipe.yaml").write_text(_shipped_logging_settings(tmp_path).read_text())
    environment = {**os.environ, "HOME": str(tmp_path), "SOXSPIPE_WATCH_DAEMON_CHILD": "1"}
    environment["PYTHONPATH"] = str(REPOSITORY_ROOT)

    # ACT
    result = subprocess.run(  # noqa: S603
        [sys.executable, "-c", WATCH_SCRIPT],
        cwd=tmp_path,
        env=environment,
        capture_output=True,
        text=True,
        timeout=WATCH_TIMEOUT_SECONDS,
        check=False,
    )

    # ASSERT
    assert result.returncode == 0, result.stderr
    prefix, filePrefix = TERMINAL_PREFIX.format(level="WARNING"), FILE_PREFIX.format(level="WARNING")
    terminalText = COLOUR_CODE.sub("", result.stderr)
    assert re.search(f"progress\n\n{prefix}first\n\n{prefix}second\n", terminalText), terminalText
    _assert_text((tmp_path / "soxspipe.log").read_text(), f"\n{filePrefix}first\n\n{filePrefix}second\n")
