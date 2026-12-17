"""
*Colour for the reports and progress of the soxspipe command line*

The colours are the ones `soxspipe --help` uses: the usage-heading style for the all-caps headers that start a
section, and the option style for the names of paths, files, folders and recipes. Colour goes to a terminal only.
It is never written when output is not a terminal or when ``NO_COLOR`` is set, and never reaches a log file.

Author
: David Young
"""

from __future__ import annotations

import copy
import logging
import os
import sys
from collections.abc import Sequence
from typing import IO, Any

from fundamentals.logs import CONSOLE_HANDLER_NAME
from rich.color import ColorSystem
from rich.style import Style
from rich_click.rich_click_theme import COLORS

# THE HELP TAKES ITS COLOURS FROM THE DEFAULT RICH-CLICK THEME, SO THIS IS THE SINGLE SOURCE OF THE PALETTE
_HELP_STYLES = COLORS["default"].styles
HEADER_STYLE = _HELP_STYLES["style_usage"]
NAME_STYLE = _HELP_STYLES["style_option"]

# THE ATTRIBUTE OF A LOG RECORD THAT HOLDS THE STYLED PARTS OF ITS MESSAGE, FOR THE CONSOLE HANDLER TO PAINT
STYLED_PARTS_ATTRIBUTE = "styledParts"

# A STYLED PART OF A LINE: ITS TEXT AND ITS STYLE (None FOR PLAIN TEXT)
StyledPart = tuple[str, "str | None"]


def is_plain_output(stream: IO[str] | None = None) -> bool:
    """*return True when output to ``stream`` must be plain text: it is not a terminal, or ``NO_COLOR`` is set*

    **Key Arguments:**

    - ``stream`` -- the stream the output goes to. Default *sys.stdout*.

    **Return:**

    - ``isPlain`` -- True when no colour may be written
    """
    stream = stream if stream is not None else sys.stdout
    isTerminal = hasattr(stream, "isatty") and stream.isatty()
    return not isTerminal or bool(os.environ.get("NO_COLOR"))


def _render(text: str, style: str | None) -> str:
    """*return ``text`` wrapped in the escape codes of ``style``*"""
    if not style or not text:
        return text
    return Style.parse(style).render(text, color_system=ColorSystem.STANDARD)


def paint(text: str, style: str | None, stream: IO[str] | None = None) -> str:
    """*return ``text`` in ``style`` when ``stream`` can show colour, and the plain text otherwise*

    **Key Arguments:**

    - ``text`` -- the text to colour
    - ``style`` -- a rich style such as ``HEADER_STYLE`` or ``NAME_STYLE``
    - ``stream`` -- the stream the text is printed to. Default *sys.stdout*.

    **Return:**

    - ``painted`` -- the text, with colour codes when ``stream`` is a terminal and ``NO_COLOR`` is not set

    **Usage:**

    ```python
    from soxspipe.commonutils.cli_colour import NAME_STYLE, paint

    print(f"The raw frames are in {paint('raw/', NAME_STYLE)}")
    ```
    """
    if is_plain_output(stream):
        return text
    return _render(text, style)


def progress_bar_colour(stream: IO[str] | None = None) -> str | None:
    """*return the colour name for a tqdm progress bar, or None when ``stream`` must stay plain*

    **Key Arguments:**

    - ``stream`` -- the stream the bar is drawn on. Default *sys.stderr*, where tqdm draws.

    **Return:**

    - ``colour`` -- the colour word of ``NAME_STYLE``, or None when no colour may be written
    """
    if is_plain_output(stream if stream is not None else sys.stderr):
        return None
    return Style.parse(NAME_STYLE).color.name


class _StyledConsoleFormatter(logging.Formatter):
    """*format a record that carries styled parts with their colour, when the handler's stream can show it*"""

    def __init__(self, innerFormatter: logging.Formatter, handler: logging.Handler) -> None:
        super().__init__()
        self._innerFormatter = innerFormatter
        self._handler = handler

    def format(self, record: logging.LogRecord) -> str:
        parts = getattr(record, STYLED_PARTS_ATTRIBUTE, None)
        if parts and not is_plain_output(getattr(self._handler, "stream", None)):
            # A COPY, SO THE FILE HANDLERS STILL FORMAT THE PLAIN MESSAGE
            record = copy.copy(record)
            record.msg = "".join(_render(text, style) for text, style in parts)
            record.args = ()
        return self._innerFormatter.format(record)


def _console_handlers(log: Any) -> list[logging.Handler]:
    """*return the terminal handlers of ``log``, the ones that fundamentals names ``consoleLog``*"""
    handlers = getattr(log, "handlers", [])
    return [handler for handler in handlers if handler.get_name() == CONSOLE_HANDLER_NAME]


def install_console_colour(log: Any) -> None:
    """*let the terminal handlers of ``log`` paint the styled parts of a message*

    Call it once where the command line sets up its logger. A handler that is already set up is left alone, so a
    second call does not wrap the formatter twice. Until it is called, `log_print_styled` prints plain text.

    **Key Arguments:**

    - ``log`` -- the logger whose `consoleLog` handlers get the colour formatter

    **Usage:**

    ```python
    from soxspipe.commonutils.cli_colour import install_console_colour

    install_console_colour(log)
    ```
    """
    for handler in _console_handlers(log):
        handler.acquire()
        try:
            if not isinstance(handler.formatter, _StyledConsoleFormatter):
                handler.setFormatter(_StyledConsoleFormatter(handler.formatter or logging.Formatter(), handler))
        finally:
            handler.release()


def log_print_styled(log: Any, parts: Sequence[StyledPart]) -> None:
    """*``log.print`` a line whose parts are coloured on the terminal and plain in every log file*

    The colour shows only on a console handler that `install_console_colour` has set up. Without one, the line goes
    to `log.print` as plain text with no `extra` argument.

    **Key Arguments:**

    - ``log`` -- the logger
    - ``parts`` -- the line as `(text, style)` pairs, where the style is None for plain text

    **Usage:**

    ```python
    from soxspipe.commonutils.cli_colour import NAME_STYLE, log_print_styled

    log_print_styled(log, [("Running the ", None), ("MFLAT", NAME_STYLE), (" recipe", None)])
    ```
    """
    plainLine = "".join(text for text, _ in parts)
    # SEND `extra` ONLY WHEN A COLOUR HANDLER WILL READ IT; SOME LOG OBJECTS (E.G. TEST DOUBLES) TAKE ONLY THE MESSAGE
    if not any(isinstance(handler.formatter, _StyledConsoleFormatter) for handler in _console_handlers(log)):
        log.print(plainLine)
        return
    log.print(plainLine, extra={STYLED_PARTS_ATTRIBUTE: list(parts)})


def log_recipe_command(log: Any, command: str) -> None:
    """*``log.print`` the "Recipe Command:" line, with the label in the header style and the command in the name style*

    The line starts with a blank line. The colour shows on a terminal only, as for `log_print_styled`.

    **Key Arguments:**

    - ``log`` -- the logger
    - ``command`` -- the command that reruns the recipe

    **Usage:**

    ```python
    from soxspipe.commonutils.cli_colour import log_recipe_command

    log_recipe_command(log, "soxspipe mbias sof/bias.sof")
    ```
    """
    log_print_styled(log, [("\n", None), ("Recipe Command:", HEADER_STYLE), (" ", None), (command, NAME_STYLE)])
