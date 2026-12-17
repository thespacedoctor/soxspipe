"""
*Put a blank line before every WARNING, ERROR and CRITICAL message, in the terminal and in the log files*

The blank line is added by the formatter of each handler and not by the logging settings, so a workspace with an older
settings file gets it too (DY-2781).

Author
: David Young
"""

from __future__ import annotations

import copy
import logging
from typing import Any


class _SpacedFormatter(logging.Formatter):
    """*format a record of WARNING level and above with one blank line before it, and leave the others alone*"""

    def __init__(self, innerFormatter: logging.Formatter) -> None:
        super().__init__()
        self._innerFormatter = innerFormatter

    def format(self, record: logging.LogRecord) -> str:
        if record.levelno < logging.WARNING:
            return self._innerFormatter.format(record)
        # A COPY, SO THE OTHER HANDLERS FORMAT THE MESSAGE AS IT WAS LOGGED. THE NEWLINES AROUND THE MESSAGE GO, OR THEY
        # WOULD ADD MORE BLANK LINES: A LEADING ONE WITH NO PREFIX, A TRAILING ONE (EVERY PYTHON WARNING HAS ONE)
        # BEFORE THE NEXT WARNING
        spaced = copy.copy(record)
        spaced.msg = record.getMessage().strip("\n")
        spaced.args = ()
        return f"\n{self._innerFormatter.format(spaced)}"


def spaced_formatter(formatter: logging.Formatter | None) -> logging.Formatter:
    """*return ``formatter`` wrapped so that one blank line comes before each WARNING, ERROR and CRITICAL record*

    The blank line comes before the whole record, the level prefix included. Newlines at the start and end of such a
    message are removed, so it never gets two.

    **Key Arguments:**

    - ``formatter`` -- the formatter to wrap, or None for the default one

    **Return:**

    - ``spaced`` -- the wrapped formatter

    **Usage:**

    ```python
    from soxspipe.commonutils.log_spacing import spaced_formatter

    handler.setFormatter(spaced_formatter(logging.Formatter("%(message)s")))
    ```
    """
    return _SpacedFormatter(formatter or logging.Formatter())


def install_log_spacing(log: Any) -> None:
    """*put a blank line before each WARNING, ERROR and CRITICAL record of the handlers that ``log`` writes to*

    These are the handlers of ``log`` and of its parents: the shipped settings put the terminal handler on the
    ``fundamentals.logs`` logger and the ``soxspipe.log`` handler on the root logger. Call it after each logger setup,
    because a setup replaces both handlers, and before `install_console_colour`, which wraps this formatter. A handler
    that already has the blank line is left alone.

    **Key Arguments:**

    - ``log`` -- the logger that `soxspipe_tools` set up

    **Usage:**

    ```python
    from soxspipe.commonutils.log_spacing import install_log_spacing

    install_log_spacing(log)
    ```
    """
    logger = log
    while isinstance(logger, logging.Logger):
        for handler in logger.handlers:
            handler.acquire()
            try:
                if not _is_spaced(handler.formatter):
                    handler.setFormatter(spaced_formatter(handler.formatter))
            finally:
                handler.release()
        logger = logger.parent if logger.propagate else None


def _is_spaced(formatter: logging.Formatter | None) -> bool:
    """*return True when ``formatter``, or a formatter it wraps, adds the blank line*"""
    while formatter is not None:
        if isinstance(formatter, _SpacedFormatter):
            return True
        formatter = getattr(formatter, "_innerFormatter", None)
    return False
