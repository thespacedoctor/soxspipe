#!/usr/bin/env python
"""
*Queue the SOFs that were built without a calibration which has since recovered, and the SOFs built from them*

A calibration that failed its QC makes its dependents fall back to the next nearest calibration. When the calibration
passes later (its settings were fixed and it ran again), the dependents it should have served are still built on the
fallback, and so is everything built from them. This module finds them, queues them to be built again from the
recovered calibration, and says which product is rebuilt and which calibration it now uses.

A recipe that passes after a failure writes a ``recovered_pending`` row (see ``recovered_pending``) with its ``pass``.
The row is deleted in the same transaction that queues the dependents, so a process killed between the pass and the
rebuild loses nothing, and a failed rebuild changes nothing. A dependent that is running (it has an interrupted
marker) is left alone and the row stays, so a later SOF build handles it. A dependent that failed its QC is rebuilt.

Author
: David Young

Date Created
: December 2, 2026
"""

from __future__ import annotations

import os
import sqlite3
from collections.abc import Callable, Iterable
from contextlib import closing
from pathlib import Path
from typing import Protocol

from soxspipe.commonutils.calibration_matching import FallbackUse, find_fallback_dependents
from soxspipe.commonutils.interrupted_run import interrupted_sofs
from soxspipe.commonutils.late_frame_rejoin import (
    MAX_BOUND_VALUES,
    PLACEHOLDER_PRODUCT_FILE,
    SetClaim,
    delete_stale_files,
    find_consumer_sofs,
    read_set_members,
    reset_rejoined_sofs,
)
from soxspipe.commonutils.recovered_pending import clear_recovered_pending, pending_recoveries
from soxspipe.commonutils.sql_identifiers import validate_sql_identifier
from soxspipe.commonutils.sqlite_dataframe_writer import write_transaction


class PrintingLogger(Protocol):
    """*the part of the soxspipe logger that the requeue uses: the standard levels and* ``print``"""

    def debug(self, message: str) -> None: ...

    def warning(self, message: str) -> None: ...

    def print(self, message: str) -> None: ...


def recovered_products(connection: sqlite3.Connection, recoveredSofs: Iterable[str]) -> dict[str, list[str]]:
    """*read the `filepath` of every passing product of the SOFs that recovered, leaving out placeholder rows*

    **Key Arguments:**

    - ``connection`` -- open connection to the workspace database
    - ``recoveredSofs`` -- the SOF names that went from a failed run to a pass

    **Return:**

    - ``productsBySof`` -- SOF name to its sorted product paths. A SOF with no passing product is left out
    """
    sofs = sorted(set(recoveredSofs))
    filepaths: dict[str, set[str]] = {}
    for start in range(0, len(sofs), MAX_BOUND_VALUES):
        chunk = sofs[start : start + MAX_BOUND_VALUES]
        placeholders = ", ".join("?" for _ in chunk)
        # THE PLACEHOLDERS ARE LITERAL `?` MARKS; THE VALUES ARE BOUND
        sqlQuery = (
            f"SELECT DISTINCT sof, filepath FROM product_frames WHERE sof IN ({placeholders}) "  # noqa: S608
            "AND filepath IS NOT NULL AND file != ? AND status = 'pass'"
        )
        for sof, filepath in connection.execute(sqlQuery, (*chunk, PLACEHOLDER_PRODUCT_FILE)):
            filepaths.setdefault(sof, set()).add(filepath)
    return {sof: sorted(paths) for sof, paths in sorted(filepaths.items())}


def format_rebuild_message(use: FallbackUse) -> str:
    """*return the line that says which SOF is rebuilt and which calibration it now uses*

    **Key Arguments:**

    - ``use`` -- the SOF and the recovered calibration it did not use

    **Return:**

    - ``message`` -- the line
    """
    return (
        f"Rebuilding `{use.sof}`: the {use.calType} calibration `{', '.join(use.recovered)}` passes now, "
        f"so it now uses `{', '.join(use.nowUses)}`."
    )


def _partition_uses(
    uses: list[FallbackUse], members: dict[str, SetClaim], interruptedSofs: frozenset[str]
) -> tuple[list[FallbackUse], list[FallbackUse], list[FallbackUse]]:
    """*split the fallback uses into those to queue, those blocked by a running SOF, and those with no raw frames*

    **Key Arguments:**

    - ``uses`` -- the SOFs built without a calibration that recovered
    - ``members`` -- SOF name to (recipe, raw frame filepaths), from the SOF map
    - ``interruptedSofs`` -- the SOFs of the session that have an interrupted marker and the status `fail`: a run that
      is running now or was cut off

    **Return:**

    - ``(queued, blocked, memberless)`` -- the uses to rebuild, the uses of a SOF that is running, and the uses of a
      SOF that has no raw frame in the SOF map
    """
    queued: list[FallbackUse] = []
    blocked: list[FallbackUse] = []
    memberless: list[FallbackUse] = []
    for use in uses:
        if use.sof in interruptedSofs:
            blocked.append(use)
        elif use.sof in members:
            queued.append(use)
        else:
            memberless.append(use)
    return queued, blocked, memberless


def requeue_fallback_dependents(
    connection: sqlite3.Connection,
    sessionId: str,
    recoveredSofs: Iterable[str],
    workspaceRoot: str | os.PathLike,
    validateOwnedPath: Callable[[Path, Path, str], Path],
    log: PrintingLogger,
) -> tuple[dict[str, SetClaim], dict[str, SetClaim]]:
    """*queue the SOFs built on a fallback for a recovered calibration, and the SOFs built from them, to be built again*

    The recovered SOFs are ``recoveredSofs`` and the session's ``recovered_pending`` rows. Each queued SOF has its
    status cleared and its rows dropped from the SOF map, so the next SOF build matches it again. Those writes, and
    the delete of the pending rows of the SOFs that passed, are one transaction: a failure rolls all of them back.
    The product and `_ERROR.log` of each queued SOF are deleted after the commit. A dependent that is running (it has
    an interrupted marker) is skipped with a warning, and then every row stays pending so a later build tries again.
    A dependent with no raw frames in the SOF map is warned about and not queued: it cannot be grouped again. The log
    says which SOF is rebuilt and which calibration it uses now.

    The connection must not be inside a transaction.

    **Key Arguments:**

    - ``connection`` -- open connection to the workspace database
    - ``sessionId`` -- the current session
    - ``recoveredSofs`` -- the SOF names that went from a failed run to a pass in this session
    - ``workspaceRoot`` -- the workspace root; no file outside it is deleted
    - ``validateOwnedPath`` -- `data_organiser._validate_owned_path`, passed in to avoid a circular import
    - ``log`` -- logger

    **Return:**

    - ``fallbackSofs`` -- SOF name to (recipe, frozenset of raw frame filepaths) for the SOFs built on a fallback
    - ``consumers`` -- the same for the SOFs built from their products

    **Raises:**

    - ``SqliteTransactionOpenError`` -- if the connection is inside a transaction when there is something to queue
    """
    sofMapTable = validate_sql_identifier(f"sof_map_{sessionId}", "sof map table name")
    recovered = sorted(set(recoveredSofs) | pending_recoveries(connection, sessionId))
    if not recovered:
        return {}, {}
    products = recovered_products(connection, recovered)
    if not products:
        log.debug(f"No passing product rows match the recovered SOFs {', '.join(recovered)}.")
        return {}, {}
    interruptedSofs = interrupted_sofs(connection, sessionId)
    uses = find_fallback_dependents(
        connection,
        sofMapTable,
        [filepath for filepaths in products.values() for filepath in filepaths],
        interruptedSofs,
    )
    members = read_set_members(connection, sofMapTable) if uses else {}
    queued, blocked, memberless = _partition_uses(uses, members, interruptedSofs)
    fallbackSofs = {use.sof: members[use.sof] for use in queued}
    consumers = find_consumer_sofs(connection, sofMapTable, fallbackSofs, log) if fallbackSofs else {}

    with write_transaction(connection):
        stalePaths = reset_rejoined_sofs(
            connection,
            sofMapTable,
            {**fallbackSofs, **consumers},
            workspaceRoot,
            validateOwnedPath,
            log,
            keepSetRows=True,
        )
        # A BLOCKED DEPENDENT KEEPS EVERY ROW PENDING; A RECOVERED SOF THAT HAS NOT PASSED YET KEEPS ITS OWN
        if not blocked:
            with closing(connection.cursor()) as cursor:
                clear_recovered_pending(cursor, sessionId, sorted(products))
    # DELETE ONLY AFTER THE COMMIT, SO A FAILED COMMIT NEVER LEAVES A PRODUCT THE DATABASE STILL EXPECTS DELETED
    delete_stale_files(stalePaths, log)
    _report(log, queued, consumers, blocked, memberless)
    return fallbackSofs, consumers


def _report(
    log: PrintingLogger,
    queued: list[FallbackUse],
    consumers: dict[str, SetClaim],
    blocked: list[FallbackUse],
    memberless: list[FallbackUse],
) -> None:
    """*say which SOFs are rebuilt, and warn about the uses that are not queued, and why*"""
    for use in queued:
        log.print(format_rebuild_message(use))
    for sof in sorted(consumers):
        log.print(f"Rebuilding `{sof}`: it uses a product of a SOF that is rebuilt from a recovered calibration.")
    for use in blocked:
        log.warning(
            f"Not rebuilding `{use.sof}` yet: it is running or was interrupted, and it did not use the "
            f"recovered {use.calType} calibration `{', '.join(use.recovered)}`. A later refresh tries again."
        )
    for use in memberless:
        log.warning(
            f"Not rebuilding `{use.sof}`: it did not use the recovered {use.calType} calibration "
            f"`{', '.join(use.recovered)}`, but the SOF map holds none of its raw frames, so it cannot be built again."
        )
