#!/usr/bin/env python
"""
*Record the products that a workspace refresh leaves behind for a SOF whose calibration match changed*

A refresh rebuilds the database and matches every SOF to its calibrations again. A SOF that was reduced before the
refresh, and that now holds other frames (it was built on a fallback calibration that has since recovered, for
example), has its status cleared and is queued to be built again. Its old product is still on disk, and so is the
product of every SOF built from it, so the recipe would refuse to run over it. This module writes those products into
``stale_files_pending`` (see ``stale_files_pending``) and clears the status of the SOFs built from the changed SOF.
The caller deletes the recorded files after the commit (DY-2644).

Author
: David Young

Date Created
: December 8, 2026
"""

from __future__ import annotations

import logging
import os
import sqlite3
from collections.abc import Callable, Iterable
from contextlib import closing
from pathlib import Path

from soxspipe.commonutils.late_frame_rejoin import (
    clear_session_status,
    find_consumer_sofs,
    stale_product_paths,
)
from soxspipe.commonutils.sql_identifiers import validate_sql_identifier
from soxspipe.commonutils.sqlite_dataframe_writer import write_transaction
from soxspipe.commonutils.stale_files_pending import write_stale_files_pending


def record_stale_products_of_changed_sofs(
    connection: sqlite3.Connection,
    sessionId: str,
    changedSofs: Iterable[str],
    workspaceRoot: str | os.PathLike,
    validateOwnedPath: Callable[[Path, Path, str], Path],
    log: logging.Logger,
    sofDirectory: str | os.PathLike | None = None,
) -> list[str]:
    """*record the products of the SOFs whose calibration match changed, and of the SOFs built from them, as stale*

    The consumers of the changed SOFs are found in the session's SOF map, at every level. Their `status` and
    `status_<id>` are cleared, so they are reduced again, and their products and `_ERROR.log` files are written into
    `stale_files_pending` with the products of the changed SOFs, in one transaction. With ``sofDirectory`` the SOF
    files of the changed SOFs and the consumers are recorded there too, so a process killed after the commit still
    deletes them and the next SOF build writes them again from the SOF map: a SOF file that exists is never
    overwritten, so one left behind would keep naming the old calibrations. Nothing is deleted from disk: the caller
    runs `delete_pending_stale_files` after this returns. Does nothing when no SOF changed.

    **Key Arguments:**

    - ``connection`` -- open connection to the workspace database, not inside a transaction
    - ``sessionId`` -- the current session
    - ``changedSofs`` -- the SOFs that were reduced before the refresh and now hold other frames
    - ``workspaceRoot`` -- the workspace root; no file outside its `reduced` directory is recorded
    - ``validateOwnedPath`` -- `data_organiser._validate_owned_path`, passed in to avoid a circular import
    - ``log`` -- logger
    - ``sofDirectory`` -- the session's `sof` directory, whose files for the changed SOFs and the consumers are
      recorded as stale. Default *None*, which records none

    **Return:**

    - ``consumers`` -- the sorted names of the SOFs built from the changed SOFs, whose status was cleared

    **Raises:**

    - ``SqliteTransactionOpenError`` -- if the connection is inside a transaction when there is something to record
    """
    changed = sorted(set(changedSofs))
    if not changed:
        return []
    sofMapTable = validate_sql_identifier(f"sof_map_{sessionId}", "sof map table name")
    consumers = sorted(find_consumer_sofs(connection, sofMapTable, changed, log))
    affected = [*changed, *consumers]
    stalePaths = stale_product_paths(connection, affected, workspaceRoot, validateOwnedPath, log)
    if sofDirectory is not None:
        stalePaths += _sof_file_paths(Path(sofDirectory), affected, Path(workspaceRoot) / "sof", validateOwnedPath, log)
    with write_transaction(connection):
        clear_session_status(connection, sofMapTable, consumers)
        with closing(connection.cursor()) as cursor:
            write_stale_files_pending(cursor, sessionId, stalePaths)
    return consumers


def _sof_file_paths(
    sofDirectory: Path,
    sofs: list[str],
    sofRoot: Path,
    validateOwnedPath: Callable[[Path, Path, str], Path],
    log: logging.Logger,
) -> list[Path]:
    """*list the validated paths of the SOF files of ``sofs``, leaving out a name that is not a plain file name or a
    path that is a symlink or outside the workspace `sof` directory (each is logged as a warning)*"""
    paths: list[Path] = []
    for sof in sofs:
        candidate = sofDirectory / sof
        if Path(sof).name != sof or candidate.is_symlink():
            log.warning(f"refresh_stale_products: the SOF file `{sof}` is not a plain file and was not recorded")
            continue
        try:
            paths.append(validateOwnedPath(candidate, sofRoot, "stale SOF path"))
        except (OSError, ValueError) as error:
            log.warning(f"refresh_stale_products: `{candidate}` is not a safe path and was not recorded: {error}")
    return paths
