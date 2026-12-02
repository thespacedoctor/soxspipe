#!/usr/bin/env python
"""
*the marker that tells a recipe run that was cut off from a recipe run that recorded a verdict*

A recipe writes ``fail`` to its ``status_<session>`` column when it starts, and writes ``pass`` or ``fail`` again
in ``clean_up`` once it has a verdict. A run killed in between leaves ``fail`` with no verdict, and that looks the
same as a run that failed its QC. The marker removes the doubt. At the start of a run the recipe stores
``INTERRUPTED_MESSAGE`` in the ``error_message`` column of the SOF's ``product_frames`` rows. Every verdict
replaces it. A SOF is *interrupted* when its session status is ``fail`` and its ``error_message`` starts with
``INTERRUPTED_PREFIX``.

To read the marker in SQL, test ``error_message LIKE INTERRUPTED_PATTERN`` together with the session status.
To read it in Python, call ``interrupted_sofs``.

This module imports nothing from soxspipe except ``sql_identifiers``, so any module can import it without creating
an import cycle.

Author
: David Young

Date Created
: December 2, 2026
"""

from __future__ import annotations

import sqlite3
from collections.abc import Iterable

from soxspipe.commonutils.sql_identifiers import validate_sql_identifier

# EVERY INTERRUPTED MESSAGE STARTS WITH THIS PREFIX, SO NO RECIPE EXCEPTION OR QC MESSAGE CAN BE TAKEN FOR ONE
INTERRUPTED_PREFIX = "Interrupted run:"

# THE `LIKE` PATTERN THAT SELECTS THE PREFIX (THE PREFIX HAS NO WILDCARD CHARACTER)
INTERRUPTED_PATTERN = f"{INTERRUPTED_PREFIX}%"

# THE TEXT THE REPORT OF `reduce all` SHOWS IN ITS DETAIL COLUMN FOR A SOF THAT STAYS INTERRUPTED
INTERRUPTED_MESSAGE = (
    f"{INTERRUPTED_PREFIX} the recipe started but never recorded a result "
    "(it was killed or cancelled). Run `soxspipe reduce all` again to rebuild it."
)


def is_interrupted_message(message: str | None) -> bool:
    """*say whether an* ``error_message`` *value is the interrupted-run marker*

    **Key Arguments:**

    - ``message`` -- the stored ``error_message``, or *None*

    **Return:**

    - ``isInterrupted`` -- *True* when the message starts with ``INTERRUPTED_PREFIX``
    """
    return bool(message) and str(message).startswith(INTERRUPTED_PREFIX)


def write_interrupted_marker(cursor: sqlite3.Cursor, statusColumn: str, sofName: str) -> None:
    """*write* ``fail`` *and the interrupted marker to every product row of a SOF*

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    - ``statusColumn`` -- the ``status_<session>`` column
    - ``sofName`` -- the SOF file name, with its ``.sof`` suffix
    """
    statusColumn = validate_sql_identifier(statusColumn, "session status column")
    sqlQuery = f"update product_frames set {statusColumn} = 'fail', error_message = ? where sof = ?"  # noqa: S608
    cursor.execute(sqlQuery, (INTERRUPTED_MESSAGE, sofName))


def clear_interrupted_marker(cursor: sqlite3.Cursor, sofNames: Iterable[str]) -> None:
    """*clear the interrupted marker from the product rows of the named SOFs*

    A message that is not the marker (an exception text, say) is left as it is.

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    - ``sofNames`` -- the SOF file names, with their ``.sof`` suffixes
    """
    for sofName in sofNames:
        cursor.execute(
            "update product_frames set error_message = null where sof = ? and error_message like ?",
            (sofName, INTERRUPTED_PATTERN),
        )


def interrupted_sofs(connection: sqlite3.Connection, sessionId: str) -> frozenset[str]:
    """*list the SOFs of a session whose last run was cut off before it recorded a verdict*

    **Key Arguments:**

    - ``connection`` -- an open connection to the workspace database
    - ``sessionId`` -- the session whose status column is read

    **Return:**

    - ``sofNames`` -- the SOF file names, with their ``.sof`` suffixes. Empty when the database has no
      ``error_message`` or no ``status_<session>`` column, so an old workspace reads as having none
    """
    statusColumn = validate_sql_identifier(f"status_{sessionId}", "session status column")
    columns = {row[1] for row in connection.execute("PRAGMA table_info(product_frames);")}
    if not {statusColumn, "error_message"} <= columns:
        return frozenset()
    sqlQuery = (
        f"select distinct sof from product_frames where {statusColumn} = 'fail' "  # noqa: S608
        "and error_message like ? and sof is not null"
    )
    return frozenset(row[0] for row in connection.execute(sqlQuery, (INTERRUPTED_PATTERN,)))
