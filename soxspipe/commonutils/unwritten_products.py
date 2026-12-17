#!/usr/bin/env python
"""
*Take the* ``pass`` *off the product files that a passing recipe did not write*

A recipe's verdict is stored on every ``product_frames`` row of its SOF. A SOF can pass although one of its predicted
files was not written, such as the rectified 2D spectrum of a good 1D spectrum. The row of that file gets no status. It
does not get ``fail``, because one ``fail`` row makes the whole SOF count as failed (DY-2778).

Author
: David Young

Date Created
: December 17, 2026
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from soxspipe.commonutils.sql_identifiers import validate_sql_identifier

if TYPE_CHECKING:
    import sqlite3
    from collections.abc import Sequence


def clear_unwritten_statuses(cursor: sqlite3.Cursor, statusColumn: str, sofName: str, fileNames: Sequence[str]) -> None:
    """*set the session status of the product files that a SOF did not write to null*

    Call it after the ``pass`` of the SOF is written. The other rows of the SOF keep their status.

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    - ``statusColumn`` -- the ``status_<session>`` column of ``product_frames``
    - ``sofName`` -- the SOF file name, with its ``.sof`` suffix
    - ``fileNames`` -- the names of the files that were not written. Nothing is changed when it is empty

    **Usage:**

    ```python
    clear_unwritten_statuses(cursor, "status_base", "my.sof", ("my_2D.fits",))
    ```
    """
    if not fileNames:
        return
    statusColumn = validate_sql_identifier(statusColumn, "session status column")
    cursor.executemany(
        f"update product_frames set {statusColumn} = null where sof = ? and file = ?",  # noqa: S608
        [(sofName, fileName) for fileName in fileNames],
    )
