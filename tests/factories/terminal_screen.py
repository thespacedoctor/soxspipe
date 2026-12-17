"""What a person sees on a terminal after the cursor escapes that soxspipe writes."""

from __future__ import annotations

import re

# CURSOR UP ONE LINE, ERASE THE LINE, ANY COLOUR CODE, A NEWLINE, OR A RUN OF PLAIN TEXT
_TOKEN = re.compile(r"\x1b\[1A|\x1b\[2K|\x1b\[[0-9;]*m|\n|[^\x1b\n]+")


def screen_lines(written: str) -> list[str]:
    """Return the lines on a terminal after ``written``, with the in-place rewrites applied and no colour codes."""
    lines = [""]
    row = 0
    for piece in _TOKEN.findall(written):
        if piece == "\x1b[1A":
            row = max(row - 1, 0)
        elif piece == "\x1b[2K":
            lines[row] = ""
        elif piece == "\n":
            row += 1
            if row == len(lines):
                lines.append("")
        elif not piece.startswith("\x1b"):
            lines[row] += piece
    return lines
