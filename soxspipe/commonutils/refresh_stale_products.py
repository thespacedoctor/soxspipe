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
    MAX_BOUND_VALUES,
    find_consumer_sofs,
    stale_product_paths,
    status_columns,
)
from soxspipe.commonutils.sql_identifiers import validate_sql_identifier
from soxspipe.commonutils.stale_files_pending import write_stale_files_pending


def record_stale_products_of_changed_sofs(
    connection: sqlite3.Connection,
    sessionId: str,
    changedSofs: Iterable[str],
    workspaceRoot: str | os.PathLike,
    validateOwnedPath: Callable[[Path, Path, str], Path],
    log: logging.Logger,
) -> list[str]:
    """*record the products of the SOFs whose calibration match changed, and of the SOFs built from them, as stale*

    The consumers of the changed SOFs are found in the session's SOF map, at every level. Their `status` and
    `status_<id>` are cleared, so they are reduced again, and their products and `_ERROR.log` files are written into
    `stale_files_pending` with the products of the changed SOFs, in one transaction. Nothing is deleted from disk:
    the caller runs `delete_pending_stale_files` after this returns. Does nothing when no SOF changed.

    **Key Arguments:**

    - ``connection`` -- open connection to the workspace database, not inside a transaction
    - ``sessionId`` -- the current session
    - ``changedSofs`` -- the SOFs that were reduced before the refresh and now hold other frames
    - ``workspaceRoot`` -- the workspace root; no file outside its `reduced` directory is recorded
    - ``validateOwnedPath`` -- `data_organiser._validate_owned_path`, passed in to avoid a circular import
    - ``log`` -- logger

    **Return:**

    - ``consumers`` -- the sorted names of the SOFs built from the changed SOFs, whose status was cleared
    """
    changed = sorted(set(changedSofs))
    if not changed:
        return []
    sofMapTable = validate_sql_identifier(f"sof_map_{sessionId}", "sof map table name")
    consumers = sorted(find_consumer_sofs(connection, sofMapTable, changed, log))
    affected = [*changed, *consumers]
    stalePaths = stale_product_paths(connection, affected, workspaceRoot, validateOwnedPath, log)
    with closing(connection.cursor()) as cursor:
        _clear_statuses(cursor, sessionId, consumers)
        write_stale_files_pending(cursor, sessionId, stalePaths)
    connection.commit()
    return consumers


def _clear_statuses(cursor: sqlite3.Cursor, sessionId: str, sofs: list[str]) -> None:
    """*clear `status` and this session's `status_<id>` for the SOFs, leaving the other sessions' columns alone*"""
    wanted = {"status", f"status_{sessionId}"}
    columns = [column for column in status_columns(cursor.connection) if column in wanted]
    assignments = ", ".join(f"{column} = NULL" for column in columns)
    for start in range(0, len(sofs), MAX_BOUND_VALUES):
        chunk = sofs[start : start + MAX_BOUND_VALUES]
        placeholders = ", ".join("?" for _ in chunk)
        # COLUMN NAMES CANNOT BE BOUND; EACH IS CHECKED BY validate_sql_identifier IN status_columns
        cursor.execute(
            f"UPDATE product_frames SET {assignments} WHERE sof IN ({placeholders});",  # noqa: S608
            tuple(chunk),
        )
