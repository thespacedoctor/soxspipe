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

from soxspipe.commonutils.join_sofs import JOIN_RECIPE
from soxspipe.commonutils.sql_identifiers import validate_sql_identifier

if TYPE_CHECKING:
    import sqlite3

    import pandas as pd

FAIL_STATUS = "fail"
FAIL_FLAG = "fail"


def arm_sof(conn: sqlite3.Connection, armFile: str) -> str | None:
    """*the SOF whose product is the merged spectrum* ``armFile``, *or* None *when the database does not know it*

    **Key Arguments:**

    - ``conn`` -- a connection to the workspace database
    - ``armFile`` -- the file name of the arm's merged spectrum, which names its ``product_frames`` row

    **Return:**

    - ``sof`` -- the name of the SOF of the row, or *None* when no row of a recipe other than the join has the file

    **Usage:**

    ```python
    sof = arm_sof(conn, os.path.basename(entry.path))
    ```
    """
    row = conn.execute(
        "SELECT sof FROM product_frames WHERE file = ? AND recipe != ?", (armFile, JOIN_RECIPE)
    ).fetchone()
    return None if row is None else row[0]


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
    sof = arm_sof(conn, armFile)
    if sof is None:
        return None
    statusColumn = validate_sql_identifier(f"status_{session}", "session status column")
    status = conn.execute(
        f"SELECT {statusColumn} FROM product_frames WHERE sof = ? LIMIT 1",  # noqa: S608
        (sof,),
    ).fetchone()[0]
    if status == FAIL_STATUS:
        return f"The SOF {sof} of the merged spectrum {armFile} failed."
    failing = conn.execute(
        "SELECT COUNT(*) FROM quality_control WHERE sof_name = ? AND qc_flag = ?", (sof, FAIL_FLAG)
    ).fetchone()[0]
    if failing:
        return f"The SOF {sof} of the merged spectrum {armFile} has a failing quality-control verdict."
    return None


def arm_qc_table(conn: sqlite3.Connection | None, armFile: str) -> pd.DataFrame | None:
    """*read the QC rows of an arm's SOF, which give an uncalibrated stare spectrum its* ``BGFLUX``

    **Key Arguments:**

    - ``conn`` -- a connection to the workspace database, or *None*
    - ``armFile`` -- the file name of the arm's merged spectrum, which names its ``product_frames`` row

    **Return:**

    - ``table`` -- a data frame with the columns ``qc_name`` and ``qc_value``, or *None* when there is no connection or
      the database does not know the arm

    **Usage:**

    ```python
    qc = arm_qc_table(conn, os.path.basename(entry.path))
    ```
    """
    import pandas as pd

    if conn is None:
        return None
    sof = arm_sof(conn, armFile)
    if sof is None:
        return None
    return pd.read_sql_query("SELECT qc_name, qc_value FROM quality_control WHERE sof_name = ?", conn, params=(sof,))
