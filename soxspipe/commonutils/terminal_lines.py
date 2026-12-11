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

import sys

# CURSOR UP ONE LINE, THEN ERASE THAT LINE
ERASE_PREVIOUS_LINE_ESCAPE = "\x1b[1A\x1b[2K"
# THE CHARACTER OF THE RULE BETWEEN RECIPE REDUCTIONS
RULE_CHARACTER = "─"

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

    log.print("# VERIFYING INPUT FRAMES")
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

    The rule goes to stdout only, never to a log file. Its width is the terminal width, or 80 characters when
    stdout is not a terminal.

    **Usage:**

    ```python
    from soxspipe.commonutils.terminal_lines import print_rule

    log.print(f"Recipe Run Time: {runningTime}")
    print_rule()
    ```
    """
    from rich.console import Console

    console = Console(file=sys.stdout, highlight=False)
    console.rule(characters=RULE_CHARACTER, style="none")
    console.print()
