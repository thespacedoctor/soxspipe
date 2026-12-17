#!/usr/bin/env python
"""
*the marker that tells a recipe run that was cut off from a recipe run that recorded a verdict*

A recipe writes ``fail`` to its ``status_<session>`` column when it starts, and writes ``pass`` or ``fail`` again
in ``clean_up`` once it has a verdict. A run killed in between leaves ``fail`` with no verdict, and that looks the
same as a run that failed its QC. The marker removes the doubt.

The marker is a row ``(session_id, sof)`` in the ``interrupted_runs`` table of the workspace database. A run
inserts it when it starts and every verdict deletes it. A SOF is *interrupted* in a session when its
``status_<session>`` is ``fail`` and the table has a row for that session and SOF. The table is keyed by session,
as the statuses are, so a run in one session never changes how another session reads a SOF.

To read the marker in SQL, join ``interrupted_runs`` to ``product_frames`` on ``sof`` and test the session's status
column. To read it in Python, call ``interrupted_sofs``. The table is created by ``prepare`` and, for a workspace
that has none, by the first write.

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
from soxspipe.commonutils.unwritten_products import UNWRITTEN_STATUS

# THE TABLE THAT HOLDS ONE ROW FOR EACH RUN THAT STARTED AND HAS NOT YET RECORDED A VERDICT
INTERRUPTED_RUNS_TABLE = "interrupted_runs"

_CREATE_TABLE = (
    f"create table if not exists {INTERRUPTED_RUNS_TABLE} "
    "(session_id text not null, sof text not null, primary key (session_id, sof))"
)

# THE TEXT THE `reduce all` REPORT SHOWS IN ITS DETAIL COLUMN FOR A SOF THAT IS STILL INTERRUPTED
INTERRUPTED_MESSAGE = (
    "Interrupted run: the recipe started but never recorded a result (it was killed or cancelled). "
    "Run `soxspipe reduce all` again to rebuild it."
)


def ensure_interrupted_runs_table(cursor: sqlite3.Cursor) -> None:
    """*create the* ``interrupted_runs`` *table when the workspace database has none*

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    """
    cursor.execute(_CREATE_TABLE)


def write_interrupted_marker(cursor: sqlite3.Cursor, sessionId: str, sofName: str) -> None:
    """*record that a run of a SOF has started and has not yet recorded a verdict*

    The caller writes ``fail`` to the session status itself. A marker that is already there stays.

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    - ``sessionId`` -- the session the run belongs to
    - ``sofName`` -- the SOF file name, with its ``.sof`` suffix
    """
    ensure_interrupted_runs_table(cursor)
    cursor.execute(
        f"insert or ignore into {INTERRUPTED_RUNS_TABLE} (session_id, sof) values (?, ?)",  # noqa: S608
        (sessionId, sofName),
    )


def clear_interrupted_marker(cursor: sqlite3.Cursor, sessionId: str, sofNames: Iterable[str]) -> None:
    """*delete the markers of the named SOFs in one session, because each has recorded a verdict*

    Other sessions keep theirs. A workspace that has no table gets an empty one, as the first write would make.

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    - ``sessionId`` -- the session the verdicts belong to
    - ``sofNames`` -- the SOF file names, with their ``.sof`` suffixes
    """
    ensure_interrupted_runs_table(cursor)
    for sofName in sofNames:
        cursor.execute(
            f"delete from {INTERRUPTED_RUNS_TABLE} where session_id = ? and sof = ?",  # noqa: S608
            (sessionId, sofName),
        )


def interrupted_sofs(connection: sqlite3.Connection, sessionId: str) -> frozenset[str]:
    """*list the SOFs of a session whose last run was cut off before it recorded a verdict*

    **Key Arguments:**

    - ``connection`` -- an open connection to the workspace database
    - ``sessionId`` -- the session whose status column and markers are read

    **Return:**

    - ``sofNames`` -- the SOF file names, with their ``.sof`` suffixes. Empty when the database has no
      ``interrupted_runs`` table or no ``status_<session>`` column, so an old workspace reads as having none
    """
    statusColumn = validate_sql_identifier(f"status_{sessionId}", "session status column")
    hasTable = connection.execute(
        "select 1 from sqlite_master where type = 'table' and name = ?", (INTERRUPTED_RUNS_TABLE,)
    ).fetchone()
    columns = {row[1] for row in connection.execute("PRAGMA table_info(product_frames);")}
    if not hasTable or statusColumn not in columns:
        return frozenset()
    sqlQuery = (
        f"select distinct r.sof from {INTERRUPTED_RUNS_TABLE} r "  # noqa: S608
        f"join product_frames p on p.sof = r.sof where r.session_id = ? and p.{statusColumn} = 'fail'"
    )
    return frozenset(row[0] for row in connection.execute(sqlQuery, (sessionId,)))


def prune_interrupted_runs(cursor: sqlite3.Cursor) -> None:
    """*delete the markers of SOFs that* ``product_frames`` *no longer holds*

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    """
    ensure_interrupted_runs_table(cursor)
    cursor.execute(
        f"delete from {INTERRUPTED_RUNS_TABLE} "  # noqa: S608
        "where sof not in (select sof from product_frames where sof is not null)"
    )


def passed_sofs(connection: sqlite3.Connection, sessionId: str) -> frozenset[str]:
    """*list the SOFs of a session that have passed*

    A SOF has passed when it has a ``pass`` row and every other row is ``pass`` or ``unwritten``, a file its passing run
    did not write (see ``unwritten_products``). A SOF with a ``fail`` row or a row with no status is left out.

    **Key Arguments:**

    - ``connection`` -- an open connection to the workspace database
    - ``sessionId`` -- the session whose status column is read

    **Return:**

    - ``sofNames`` -- the SOF file names, with their ``.sof`` suffixes. Empty when the database has no
      ``status_<session>`` column
    """
    statusColumn = validate_sql_identifier(f"status_{sessionId}", "session status column")
    columns = {row[1] for row in connection.execute("PRAGMA table_info(product_frames);")}
    if statusColumn not in columns:
        return frozenset()
    sqlQuery = (
        "select sof from product_frames where sof is not null "  # noqa: S608
        f"group by sof having max({statusColumn} is 'pass') = 1 "
        f"and min({statusColumn} is 'pass' or {statusColumn} is '{UNWRITTEN_STATUS}') = 1"
    )
    return frozenset(row[0] for row in connection.execute(sqlQuery))
