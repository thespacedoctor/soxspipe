"""Factories for loggers that write to a stand-in terminal and to a log file."""

from __future__ import annotations

import io
import logging

from fundamentals.logs import CONSOLE_HANDLER_NAME


class TerminalStream(io.StringIO):
    """A text stream that says whether it is a terminal."""

    def __init__(self, isTerminal: bool) -> None:
        super().__init__()
        self._isTerminal = isTerminal

    def isatty(self) -> bool:
        return self._isTerminal


def add_console_handler(logger: logging.Logger, stream: io.StringIO) -> logging.Handler:
    """Attach a handler named as fundamentals names its console handler, writing the bare message to ``stream``."""
    consoleHandler = logging.StreamHandler(stream)
    consoleHandler.set_name(CONSOLE_HANDLER_NAME)
    consoleHandler.setFormatter(logging.Formatter("%(message)s"))
    logger.addHandler(consoleHandler)
    return consoleHandler
