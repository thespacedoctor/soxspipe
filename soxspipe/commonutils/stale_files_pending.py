#!/usr/bin/env python
"""
*the record of a stale product file that a requeue must still delete*

A requeue resets the SOFs built on a fallback in one transaction and deletes their stale product files after the
commit, so a failed commit never leaves the database pointing at deleted files. A process killed between the commit
and the delete, or a delete that fails, would leave the stale product on disk with nothing to say it is stale, and
the recipe would then refuse to run over it. A row ``(session_id, filepath, inode, mtime_ns)`` in the
``stale_files_pending`` table is written in the same transaction as the reset and deleted once the file is gone, so
the next SOF build deletes the file instead.

The inode and modification time say which file the row is for. A file at that path with another inode or time was
written after the reset (a rebuild), so it is not stale and is never deleted.

This module imports nothing from soxspipe, so any module can import it without creating an import cycle.

Author
: David Young

Date Created
: December 3, 2026
"""

from __future__ import annotations

import sqlite3
from collections.abc import Iterable
from pathlib import Path
from typing import NamedTuple

# THE TABLE THAT HOLDS ONE ROW FOR EACH STALE PRODUCT FILE THAT A REQUEUE HAS NOT YET DELETED
STALE_FILES_PENDING_TABLE = "stale_files_pending"

_CREATE_TABLE = (
    f"create table if not exists {STALE_FILES_PENDING_TABLE} "
    "(session_id text not null, filepath text not null, inode integer not null, mtime_ns integer not null, "
    "primary key (session_id, filepath))"
)


class StaleFile(NamedTuple):
    """*a stale product file, and the inode and modification time it had when it was found stale*"""

    filepath: str
    inode: int
    mtimeNs: int


def ensure_stale_files_pending_table(cursor: sqlite3.Cursor) -> None:
    """*create the* ``stale_files_pending`` *table when the workspace database has none*

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    """
    cursor.execute(_CREATE_TABLE)


def write_stale_files_pending(cursor: sqlite3.Cursor, sessionId: str, paths: Iterable[Path]) -> None:
    """*record the stale files that are on disk, so a later SOF build deletes them if this process does not*

    A path with no file is left out: there is nothing to delete. A row that is already there is replaced.

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    - ``sessionId`` -- the session the files belong to
    - ``paths`` -- the validated paths of the stale files
    """
    rows = []
    for path in paths:
        try:
            stat = path.lstat()
        except FileNotFoundError:
            continue
        rows.append((sessionId, str(path), stat.st_ino, stat.st_mtime_ns))
    if not rows:
        return
    ensure_stale_files_pending_table(cursor)
    cursor.executemany(
        f"insert or replace into {STALE_FILES_PENDING_TABLE} "  # noqa: S608
        "(session_id, filepath, inode, mtime_ns) values (?, ?, ?, ?)",
        rows,
    )


def clear_stale_files_pending(cursor: sqlite3.Cursor, sessionId: str, filepaths: Iterable[str]) -> None:
    """*delete the rows of the named files in one session, because the files are gone or are no longer stale*

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    - ``sessionId`` -- the session the rows belong to
    - ``filepaths`` -- the file paths, as stored
    """
    ensure_stale_files_pending_table(cursor)
    cursor.executemany(
        f"delete from {STALE_FILES_PENDING_TABLE} where session_id = ? and filepath = ?",  # noqa: S608
        [(sessionId, filepath) for filepath in filepaths],
    )


def read_every_stale_file_row(connection: sqlite3.Connection) -> list[tuple[str, str, int, int]] | None:
    """*read every row of every session, to carry them into a rebuilt database*

    **Key Arguments:**

    - ``connection`` -- an open connection to the database to read, such as a preserved copy

    **Return:**

    - ``rows`` -- the ``(session_id, filepath, inode, mtime_ns)`` rows, or *None* when the database has no
      ``stale_files_pending`` table
    """
    if not _has_stale_files_pending_table(connection):
        return None
    sqlQuery = f"select session_id, filepath, inode, mtime_ns from {STALE_FILES_PENDING_TABLE}"  # noqa: S608
    return [tuple(row) for row in connection.execute(sqlQuery)]


def insert_stale_file_rows(cursor: sqlite3.Cursor, rows: Iterable[tuple[str, str, int, int]]) -> None:
    """*write rows read by* `read_every_stale_file_row` *into a database, replacing a row that is already there*

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    - ``rows`` -- the ``(session_id, filepath, inode, mtime_ns)`` rows
    """
    ensure_stale_files_pending_table(cursor)
    cursor.executemany(
        f"insert or replace into {STALE_FILES_PENDING_TABLE} "  # noqa: S608
        "(session_id, filepath, inode, mtime_ns) values (?, ?, ?, ?)",
        list(rows),
    )


def _has_stale_files_pending_table(connection: sqlite3.Connection) -> bool:
    """*test whether the database has a* ``stale_files_pending`` *table*"""
    hasTable = connection.execute(
        "select 1 from sqlite_master where type = 'table' and name = ?", (STALE_FILES_PENDING_TABLE,)
    ).fetchone()
    return hasTable is not None


def pending_stale_files(connection: sqlite3.Connection, sessionId: str) -> list[StaleFile]:
    """*list the stale files of a session that are not yet deleted*

    **Key Arguments:**

    - ``connection`` -- an open connection to the workspace database
    - ``sessionId`` -- the session whose rows are read

    **Return:**

    - ``staleFiles`` -- the rows, sorted by path. Empty when the database has no ``stale_files_pending`` table
    """
    if not _has_stale_files_pending_table(connection):
        return []
    sqlQuery = (
        f"select filepath, inode, mtime_ns from {STALE_FILES_PENDING_TABLE} "  # noqa: S608
        "where session_id = ? order by filepath"
    )
    return [StaleFile(*row) for row in connection.execute(sqlQuery, (sessionId,))]


def is_same_file(path: Path, staleFile: StaleFile) -> bool:
    """*test whether the file at* ``path`` *is still the stale file the row was written for*

    **Key Arguments:**

    - ``path`` -- the path to look at
    - ``staleFile`` -- the row

    **Return:**

    - ``isSame`` -- *False* when there is no file, or the file has another inode or modification time
    """
    try:
        stat = path.lstat()
    except FileNotFoundError:
        return False
    return (stat.st_ino, stat.st_mtime_ns) == (staleFile.inode, staleFile.mtimeNs)
