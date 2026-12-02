#!/usr/bin/env python
"""
*the record of a recipe that passed after a failure, kept until the SOFs built without its products are rebuilt*

A recipe that passes after it failed (or was interrupted) may leave SOFs that were built on a fallback for its
products (see ``calibration_recovery``). The pass and the rebuild are two steps, and a process killed between them
would lose the event. A row ``(session_id, sof)`` in the ``recovered_pending`` table is written with the ``pass``
and deleted after the rebuild has been committed, so the next SOF build finishes the job.

This module imports nothing from soxspipe, so any module can import
it without creating an import cycle.

Author
: David Young

Date Created
: December 2, 2026
"""

from __future__ import annotations

import sqlite3
from collections.abc import Iterable

# THE TABLE THAT HOLDS ONE ROW FOR EACH RECOVERED SOF WHOSE DEPENDENTS ARE NOT YET CHECKED
RECOVERED_PENDING_TABLE = "recovered_pending"

_CREATE_TABLE = (
    f"create table if not exists {RECOVERED_PENDING_TABLE} "
    "(session_id text not null, sof text not null, primary key (session_id, sof))"
)


def ensure_recovered_pending_table(cursor: sqlite3.Cursor) -> None:
    """*create the* ``recovered_pending`` *table when the workspace database has none*

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    """
    cursor.execute(_CREATE_TABLE)


def write_recovered_pending(cursor: sqlite3.Cursor, sessionId: str, sofNames: Iterable[str]) -> None:
    """*record that the named SOFs recovered in a session and their dependents are not yet checked*

    A row that is already there stays.

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    - ``sessionId`` -- the session the recovery belongs to
    - ``sofNames`` -- the SOF file names, with their ``.sof`` suffixes
    """
    ensure_recovered_pending_table(cursor)
    for sofName in sofNames:
        cursor.execute(
            f"insert or ignore into {RECOVERED_PENDING_TABLE} (session_id, sof) values (?, ?)",  # noqa: S608
            (sessionId, sofName),
        )


def clear_recovered_pending(cursor: sqlite3.Cursor, sessionId: str, sofNames: Iterable[str]) -> None:
    """*delete the rows of the named SOFs in one session, because their dependents have been rebuilt*

    Other sessions keep theirs.

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    - ``sessionId`` -- the session the rows belong to
    - ``sofNames`` -- the SOF file names, with their ``.sof`` suffixes
    """
    ensure_recovered_pending_table(cursor)
    for sofName in sofNames:
        cursor.execute(
            f"delete from {RECOVERED_PENDING_TABLE} where session_id = ? and sof = ?",  # noqa: S608
            (sessionId, sofName),
        )


def pending_recoveries(connection: sqlite3.Connection, sessionId: str) -> frozenset[str]:
    """*list the SOFs of a session that recovered and whose dependents are not yet checked*

    **Key Arguments:**

    - ``connection`` -- an open connection to the workspace database
    - ``sessionId`` -- the session whose rows are read

    **Return:**

    - ``sofNames`` -- the SOF file names. Empty when the database has no ``recovered_pending`` table
    """
    hasTable = connection.execute(
        "select 1 from sqlite_master where type = 'table' and name = ?", (RECOVERED_PENDING_TABLE,)
    ).fetchone()
    if not hasTable:
        return frozenset()
    sqlQuery = f"select sof from {RECOVERED_PENDING_TABLE} where session_id = ?"  # noqa: S608
    return frozenset(row[0] for row in connection.execute(sqlQuery, (sessionId,)))


def prune_recovered_pending(cursor: sqlite3.Cursor) -> None:
    """*delete the rows of SOFs that* ``product_frames`` *no longer holds*

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    """
    ensure_recovered_pending_table(cursor)
    cursor.execute(
        f"delete from {RECOVERED_PENDING_TABLE} "  # noqa: S608
        "where sof not in (select sof from product_frames where sof is not null)"
    )
