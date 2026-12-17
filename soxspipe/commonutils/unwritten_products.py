#!/usr/bin/env python
"""
*Record the product files that a passing recipe did not write, and delete the ones an earlier run left behind*

A recipe's verdict is stored on every ``product_frames`` row of its SOF. A SOF can pass although one of its predicted
files was not written, such as the rectified 2D spectrum of a good 1D spectrum. The row of that file gets the status
``unwritten`` beside the ``pass`` of the other rows (DY-2778). It is not ``fail``, because one ``fail`` row makes the
whole SOF count as failed. It is not empty either, because an empty status means that no run has recorded a verdict for
the row, and such a SOF must run. A SOF has passed when it has a ``pass`` row and every other row is ``pass`` or
``unwritten``. The start of a run stores ``fail`` on every row, so a run that is cut off leaves no ``unwritten`` row.

Author
: David Young

Date Created
: December 17, 2026
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import TYPE_CHECKING

from soxspipe.commonutils.sql_identifiers import validate_sql_identifier

if TYPE_CHECKING:
    import logging
    import sqlite3
    from collections.abc import Collection, Iterable, Sequence

UNWRITTEN_STATUS = "unwritten"


def has_passed(statuses: Collection[str | None]) -> bool:
    """*say whether the statuses of the product rows of one SOF make it a passed SOF*

    **Key Arguments:**

    - ``statuses`` -- the session status of each ``product_frames`` row of the SOF

    **Return:**

    - ``isPassed`` -- *True* when a row is ``pass`` and every other row is ``pass`` or ``unwritten``

    **Usage:**

    ```python
    has_passed(["pass", "unwritten"])
    # True
    ```
    """
    return "pass" in statuses and all(status in ("pass", UNWRITTEN_STATUS) for status in statuses)


def record_unwritten_products(
    cursor: sqlite3.Cursor, statusColumn: str, sofName: str, fileNames: Sequence[str]
) -> None:
    """*store* ``unwritten`` *as the session status of the product files that a passing SOF did not write*

    Call it after the ``pass`` of the SOF is written. The other rows of the SOF keep their status.

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    - ``statusColumn`` -- the ``status_<session>`` column of ``product_frames``
    - ``sofName`` -- the SOF file name, with its ``.sof`` suffix
    - ``fileNames`` -- the names of the files that were not written. Nothing is changed when it is empty

    **Usage:**

    ```python
    record_unwritten_products(cursor, "status_base", "my.sof", ("my_2D.fits",))
    ```
    """
    if not fileNames:
        return
    statusColumn = validate_sql_identifier(statusColumn, "session status column")
    cursor.executemany(
        f"update product_frames set {statusColumn} = ? where sof = ? and file = ?",  # noqa: S608
        [(UNWRITTEN_STATUS, sofName, fileName) for fileName in fileNames],
    )


def delete_earlier_products(
    paths: Iterable[str | os.PathLike[str]], workspaceRoot: str, session: str | None, log: logging.Logger
) -> None:
    """*delete the files an earlier run wrote at the paths of products that this run did not write*

    Without this, a recipe that reads them (``soxs-join``) pairs the old file with the new spectrum. A path is deleted
    only when it is not a link and it resolves to a file below the ``reduced`` folder of the workspace or the session,
    the rule ``soxspipe prep --refresh`` follows. Never raises: a file that is kept is logged as a warning.

    **Key Arguments:**

    - ``paths`` -- the predicted paths of the products. A path with no file is left out
    - ``workspaceRoot`` -- the workspace root
    - ``session`` -- the name of the session whose ``reduced`` folder holds the products, or *None*
    - ``log`` -- logger

    **Usage:**

    ```python
    delete_earlier_products([f"{self.productDir}/{name}"], self.workspaceRootPath, self.currentSession, self.log)
    ```
    """
    from soxspipe.commonutils.join_product_rows import reduced_folders
    from soxspipe.commonutils.late_frame_rejoin import delete_stale_files
    from soxspipe.commonutils.workspace_paths import path_within

    owners = reduced_folders(workspaceRoot, session)
    for path in map(Path, paths):
        if not os.path.lexists(path):
            continue
        ownedPath = None if path.is_symlink() else path_within(path, owners)
        if ownedPath is None:
            log.warning(
                f"`{path}` is from an earlier run and was not deleted, because it is a link or is not below the "
                "`reduced` folder of the workspace."
            )
            continue
        if not delete_stale_files([ownedPath], log):
            log.info(f"Deleted `{path}` of an earlier run, because this run did not write the file.")
