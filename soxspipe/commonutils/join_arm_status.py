#!/usr/bin/env python
"""
*The verdicts on an arm that only the workspace database holds, for the failed-arm rules of the join*

A failed SOF (the session status of its ``product_frames`` row is ``fail``) and a failing ``quality_control`` verdict
(any QC row of the SOF flagged ``fail``) make an arm a failed arm. Without a database connection, as in a recipe run
without it, the arm has no database verdict.

Author
: David Young

Date Created
: December 1, 2026
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from soxspipe.commonutils.sql_identifiers import validate_sql_identifier

if TYPE_CHECKING:
    import sqlite3

FAIL_STATUS = "fail"
FAIL_FLAG = "fail"


def database_failure(conn: sqlite3.Connection | None, session: str | None, armFile: str) -> str | None:
    """*say why the database makes an arm a failed arm*

    **Key Arguments:**

    - ``conn`` -- a connection to the workspace database, or *None* for no database verdict
    - ``session`` -- the name of the session, which gives the status column
    - ``armFile`` -- the file name of the arm's merged spectrum, which names its ``product_frames`` row

    **Return:**

    - ``reason`` -- text that says the SOF of the arm failed or has a failing QC verdict, or *None* when the database
      has no such verdict or does not know the arm

    **Usage:**

    ```python
    reason = database_failure(conn, self.currentSession, os.path.basename(entry.path))
    ```
    """
    if conn is None or not session:
        return None
    statusColumn = validate_sql_identifier(f"status_{session}", "session status column")
    row = conn.execute(
        f"SELECT sof, {statusColumn} FROM product_frames WHERE file = ? AND recipe != 'join'",  # noqa: S608
        (armFile,),
    ).fetchone()
    if row is None:
        return None
    sof, status = row[0], row[1]
    if status == FAIL_STATUS:
        return f"The SOF {sof} of the merged spectrum {armFile} failed."
    failing = conn.execute(
        "SELECT COUNT(*) FROM quality_control WHERE sof_name = ? AND qc_flag = ?", (sof, FAIL_FLAG)
    ).fetchone()[0]
    if failing:
        return f"The SOF {sof} of the merged spectrum {armFile} has a failing quality-control verdict."
    return None
