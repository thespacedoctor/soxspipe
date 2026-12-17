"""
*Rewrite a terminal line in place, and draw the rule between recipe reductions*

A recipe replaces its "# VERIFYING INPUT FRAMES" line with "... - ALL GOOD" by moving the cursor up one line and
erasing it. That escape is safe only on a terminal that this process alone writes to. A bulk worker of
``reduce all -m`` shares the terminal with the parent and the other workers, so an erase there removes a line
another process printed, such as "Running N reductions..." (DY-2724).

Author
: David Young
"""

from __future__ import annotations

import contextlib
import logging
import sys
from collections.abc import Iterator

# CURSOR UP ONE LINE, THEN ERASE THAT LINE
ERASE_PREVIOUS_LINE_ESCAPE = "\x1b[1A\x1b[2K"
# THE CHARACTER OF THE RULE BETWEEN RECIPE REDUCTIONS
RULE_CHARACTER = "─"

# MARKS A HANDLER THAT HAD NO INSTANCE-LEVEL `emit` BEFORE `log_lines_beside_progress_bars` WRAPPED IT
_ABSENT = object()

# SET ONCE, BY THE INITIALIZER OF A BULK WORKER PROCESS (SEE `reducer._start_worker`); NEVER RESET IN THAT PROCESS
_isBulkWorker = False


def mark_bulk_worker() -> None:
    """*record that this process is a bulk reduction worker, so it never rewrites a terminal line*"""
    global _isBulkWorker  # noqa: PLW0603
    _isBulkWorker = True


def is_bulk_worker() -> bool:
    """*return True when this process is a bulk reduction worker*

    **Return:**

    - ``isBulkWorker`` -- True after `mark_bulk_worker` has run in this process
    """
    return _isBulkWorker


def erase_previous_line() -> None:
    """*erase the line above the cursor, so the next line printed replaces it*

    The escape is written only when stdout is a terminal and this process is not a bulk worker. Otherwise nothing
    is written, and the next line is printed below the old one.

    **Usage:**

    ```python
    from soxspipe.commonutils.terminal_lines import erase_previous_line

    log.print("\\n# VERIFYING INPUT FRAMES")
    erase_previous_line()
    log.print("# VERIFYING INPUT FRAMES - ALL GOOD")
    ```
    """
    stream = sys.stdout
    isTerminal = hasattr(stream, "isatty") and stream.isatty()
    if _isBulkWorker or not isTerminal:
        return
    stream.flush()
    stream.write(ERASE_PREVIOUS_LINE_ESCAPE)
    stream.flush()


def print_rule() -> None:
    """*print a horizontal rule as wide as the terminal on stdout, then a blank line*

    The rule goes to stdout only, never to a log file. It is bold cyan on a terminal, and plain when stdout is not a
    terminal or ``NO_COLOR`` is set. Its width is the terminal width, or 80 characters when stdout is not a terminal.

    **Usage:**

    ```python
    from soxspipe.commonutils.terminal_lines import print_rule

    log.print(f"Recipe Run Time: {runningTime}")
    print_rule()
    ```
    """
    from rich.console import Console

    from soxspipe.commonutils.cli_colour import NAME_STYLE, paint

    # `paint` AND NOT A RICH STYLE, BECAUSE RICH STILL WRITES THE CODE FOR BOLD WHEN `NO_COLOR` IS SET
    width = Console(file=sys.stdout).width
    print(f"{paint(RULE_CHARACTER * width, NAME_STYLE)}\n")


def _terminal_log_handlers() -> list[logging.Handler]:
    """*return every stream handler of every logger that is not a file handler: the ones that write to a terminal*"""
    # A SNAPSHOT, SO A LOGGER CREATED ON ANOTHER THREAD CANNOT CHANGE THE DICTIONARY WHILE IT IS READ
    registered = list(logging.Logger.manager.loggerDict.values())
    loggers = [logging.getLogger()] + [logger for logger in registered if isinstance(logger, logging.Logger)]
    handlers = {}
    for logger in loggers:
        for handler in logger.handlers:
            if isinstance(handler, logging.StreamHandler) and not isinstance(handler, logging.FileHandler):
                handlers[id(handler)] = handler
    return list(handlers.values())


@contextlib.contextmanager
def log_lines_beside_progress_bars() -> Iterator[None]:
    """*make every terminal log handler clear the open tqdm bars before it writes a line, and redraw them after*

    A log line written while a bar is drawn lands on the bar's line, and the next redraw draws the bar again below it.
    Inside this block each terminal handler writes through ``tqdm.external_write_mode``, so the line starts on a
    cleared line and the bar is redrawn under it (DY-2734). File handlers are left alone. The handlers are restored
    when the block ends, so output outside it is unchanged.

    Only the handlers present when the block opens are wrapped; a handler added inside the block writes as before.
    The block is not safe for overlapping use from several threads, because each use replaces and restores the same
    handler attribute. One bulk pool runs at a time in one soxspipe process, and concurrent runs are unsupported.

    **Usage:**

    ```python
    from tqdm import tqdm

    from soxspipe.commonutils.terminal_lines import log_lines_beside_progress_bars

    with tqdm(total=3) as bar, log_lines_beside_progress_bars():
        log.error("a line that does not break the bar")
        bar.update(1)
    ```
    """
    from tqdm import tqdm

    wrapped = []
    try:
        for handler in _terminal_log_handlers():
            # AN EMIT SET ON THE INSTANCE (FOR EXAMPLE BY AN OUTER BLOCK) IS PUT BACK; OTHERWISE THE CLASS EMIT RETURNS
            previousEmit = handler.__dict__.get("emit", _ABSENT)
            handler.emit = _emit_beside_bars(handler, handler.emit, tqdm)
            wrapped.append((handler, previousEmit))
        yield
    finally:
        for handler, previousEmit in wrapped:
            if previousEmit is _ABSENT:
                del handler.emit
            else:
                handler.emit = previousEmit


def _emit_beside_bars(handler, emit, tqdmClass):
    """*return ``emit`` wrapped so the tqdm bars on the handler's stream are cleared before it and redrawn after*"""

    def emit_beside_bars(record):
        with tqdmClass.external_write_mode(file=getattr(handler, "stream", None)):
            emit(record)

    return emit_beside_bars
