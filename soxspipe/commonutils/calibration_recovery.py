#!/usr/bin/env python
"""
*Queue the SOFs that were built without a calibration which has since recovered, and the SOFs built from them*

A calibration that failed its QC makes its dependents fall back to the next nearest calibration. When the calibration
passes later (its settings were fixed and it ran again), the dependents it should have served are still built on the
fallback, and so is everything built from them. This module finds them, queues them to be built again from the
recovered calibration, and says which product is rebuilt and which calibration it now uses.

A recipe that passes after a failure writes a ``recovered_pending`` row (see ``recovered_pending``) with its ``pass``.
The row is deleted in the same commit that queues the dependents, so a process killed between the pass and the
rebuild loses nothing. A dependent that is running (or failed) is left alone and the row stays, so a later SOF build
handles it.

Author
: David Young

Date Created
: December 2, 2026
"""

from __future__ import annotations

import logging
import os
import sqlite3
from collections.abc import Callable, Iterable
from pathlib import Path

from soxspipe.commonutils.calibration_matching import FallbackUse, find_fallback_dependents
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


def _failed_sofs(connection: sqlite3.Connection, sessionId: str) -> frozenset[str]:
    """*list the SOFs whose status in the session is* ``fail`` *(a QC failure, or a run that is running or cut off)*"""
    statusColumn = validate_sql_identifier(f"status_{sessionId}", "session status column")
    columns = {row[1] for row in connection.execute("PRAGMA table_info(product_frames);")}
    if statusColumn not in columns:
        return frozenset()
    sqlQuery = f"SELECT DISTINCT sof FROM product_frames WHERE {statusColumn} = 'fail'"  # noqa: S608
    return frozenset(row[0] for row in connection.execute(sqlQuery))


def requeue_fallback_dependents(
    connection: sqlite3.Connection,
    sofMapTable: str,
    sessionId: str,
    recoveredSofs: Iterable[str],
    interruptedSofs: frozenset[str],
    workspaceRoot: str | os.PathLike,
    validateOwnedPath: Callable[[Path, Path, str], Path],
    log: logging.Logger,
) -> tuple[dict[str, SetClaim], dict[str, SetClaim]]:
    """*queue the SOFs built on a fallback for a recovered calibration, and the SOFs built from them, to be built again*

    The recovered SOFs are ``recoveredSofs`` and the session's ``recovered_pending`` rows. Each queued SOF has its
    status cleared, its product and `_ERROR.log` deleted after the commit, and its rows dropped from the SOF map, so
    the next SOF build matches it again. The pending rows of the SOFs that passed are deleted in the same commit,
    unless a dependent was skipped because it is running or failed: then every row stays, so a later build tries
    again. A dependent with no raw frames in the SOF map is warned about and not queued: it cannot be grouped again.
    The log says which SOF is rebuilt and which calibration it uses now.

    **Key Arguments:**

    - ``connection`` -- open connection to the workspace database
    - ``sofMapTable`` -- the current session's validated `sof_map_<id>` table
    - ``sessionId`` -- the current session
    - ``recoveredSofs`` -- the SOF names that went from a failed run to a pass in this session
    - ``interruptedSofs`` -- the SOFs of the session whose last run was cut off
    - ``workspaceRoot`` -- the workspace root; no file outside it is deleted
    - ``validateOwnedPath`` -- `data_organiser._validate_owned_path`, passed in to avoid a circular import
    - ``log`` -- logger

    **Return:**

    - ``fallbackSofs`` -- SOF name to (recipe, frozenset of raw frame filepaths) for the SOFs built on a fallback
    - ``consumers`` -- the same for the SOFs built from their products
    """
    sofMapTable = validate_sql_identifier(sofMapTable, "sof map table name")
    recovered = sorted(set(recoveredSofs) | pending_recoveries(connection, sessionId))
    if not recovered:
        return {}, {}
    products = recovered_products(connection, recovered)
    if not products:
        log.debug(f"No passing product rows match the recovered SOFs {', '.join(recovered)}.")
        return {}, {}
    uses = find_fallback_dependents(
        connection,
        sofMapTable,
        [filepath for filepaths in products.values() for filepath in filepaths],
        interruptedSofs,
    )
    if not uses:
        clear_recovered_pending(connection.cursor(), sessionId, sorted(products))
        connection.commit()
        return {}, {}
    members = read_set_members(connection, sofMapTable)
    failed = _failed_sofs(connection, sessionId) | interruptedSofs
    running = [use for use in uses if use.sof in failed]
    queued = [use for use in uses if use.sof not in failed and use.sof in members]
    memberless = [use for use in uses if use.sof not in failed and use.sof not in members]

    fallbackSofs = {use.sof: members[use.sof] for use in queued}
    consumers = find_consumer_sofs(connection, sofMapTable, fallbackSofs, log) if fallbackSofs else {}
    stalePaths = reset_rejoined_sofs(
        connection,
        sofMapTable,
        {**fallbackSofs, **consumers},
        workspaceRoot,
        validateOwnedPath,
        log,
        keepSetRows=True,
    )
    # A SKIPPED RUNNING DEPENDENT KEEPS EVERY ROW PENDING; A RECOVERED SOF THAT HAS NOT PASSED YET KEEPS ITS OWN
    if not running:
        clear_recovered_pending(connection.cursor(), sessionId, sorted(products))
    connection.commit()
    # DELETE ONLY AFTER THE COMMIT, SO A FAILED COMMIT NEVER LEAVES A PRODUCT THE DATABASE STILL EXPECTS DELETED
    delete_stale_files(stalePaths, log)
    _report(log, queued, consumers, running, memberless)
    return fallbackSofs, consumers


def _report(log, queued, consumers, running, memberless) -> None:
    """*say which SOFs are rebuilt, and warn about the uses that are not queued, and why*"""
    for use in queued:
        log.print(format_rebuild_message(use))
    for sof in sorted(consumers):
        log.print(f"Rebuilding `{sof}`: it uses a product of a SOF that is rebuilt from a recovered calibration.")
    for use in running:
        log.warning(
            f"Not rebuilding `{use.sof}` yet: it is running, was interrupted or failed, and it did not use the "
            f"recovered {use.calType} calibration `{', '.join(use.recovered)}`. A later refresh tries again."
        )
    for use in memberless:
        log.warning(
            f"Not rebuilding `{use.sof}`: it did not use the recovered {use.calType} calibration "
            f"`{', '.join(use.recovered)}`, but the SOF map holds none of its raw frames, so it cannot be built again."
        )
