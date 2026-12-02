#!/usr/bin/env python
"""
*Queue the SOFs that were built without a calibration which has since recovered, and the SOFs built from them*

A calibration that failed its QC makes its dependents fall back to the next nearest calibration. When the calibration
passes later (its settings were fixed and it ran again), the dependents it should have served are still built on the
fallback, and so is everything built from them. This module finds them, queues them to be built again from the
recovered calibration, and says which product is rebuilt and which calibration it now uses.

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
from soxspipe.commonutils.sql_identifiers import validate_sql_identifier


def recovered_product_paths(connection: sqlite3.Connection, recoveredSofs: Iterable[str]) -> list[str]:
    """*read the `filepath` of every product of the SOFs that recovered, leaving out placeholder rows*

    **Key Arguments:**

    - ``connection`` -- open connection to the workspace database
    - ``recoveredSofs`` -- the SOF names that went from a failed run to a pass

    **Return:**

    - ``filepaths`` -- the product paths, sorted
    """
    sofs = sorted(set(recoveredSofs))
    filepaths: set[str] = set()
    for start in range(0, len(sofs), MAX_BOUND_VALUES):
        chunk = sofs[start : start + MAX_BOUND_VALUES]
        placeholders = ", ".join("?" for _ in chunk)
        # THE PLACEHOLDERS ARE LITERAL `?` MARKS; THE VALUES ARE BOUND
        sqlQuery = (
            f"SELECT DISTINCT filepath FROM product_frames WHERE sof IN ({placeholders}) "  # noqa: S608
            "AND filepath IS NOT NULL AND file != ? AND status = 'pass'"
        )
        filepaths.update(row[0] for row in connection.execute(sqlQuery, (*chunk, PLACEHOLDER_PRODUCT_FILE)))
    return sorted(filepaths)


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


def requeue_fallback_dependents(
    connection: sqlite3.Connection,
    sofMapTable: str,
    recoveredSofs: Iterable[str],
    interruptedSofs: frozenset[str],
    workspaceRoot: str | os.PathLike,
    validateOwnedPath: Callable[[Path, Path, str], Path],
    log: logging.Logger,
) -> tuple[dict[str, SetClaim], dict[str, SetClaim]]:
    """*queue the SOFs built on a fallback for a recovered calibration, and the SOFs built from them, to be built again*

    Each queued SOF has its status cleared, its product and `_ERROR.log` deleted after the commit, and its rows
    dropped from the SOF map, so the next SOF build matches it again. The log says which SOF is rebuilt and which
    calibration it uses now.

    **Key Arguments:**

    - ``connection`` -- open connection to the workspace database
    - ``sofMapTable`` -- the current session's validated `sof_map_<id>` table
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
    uses = find_fallback_dependents(
        connection, sofMapTable, recovered_product_paths(connection, recoveredSofs), interruptedSofs
    )
    if not uses:
        return {}, {}
    members = read_set_members(connection, sofMapTable)
    fallbackSofs = {use.sof: members[use.sof] for use in uses if use.sof in members}
    consumers = find_consumer_sofs(connection, sofMapTable, fallbackSofs, log)

    stalePaths = reset_rejoined_sofs(
        connection,
        sofMapTable,
        {**fallbackSofs, **consumers},
        workspaceRoot,
        validateOwnedPath,
        log,
        keepSetRows=True,
    )
    connection.commit()
    # DELETE ONLY AFTER THE COMMIT, SO A FAILED COMMIT NEVER LEAVES A PRODUCT THE DATABASE STILL EXPECTS DELETED
    delete_stale_files(stalePaths, log)
    for use in uses:
        log.print(format_rebuild_message(use))
    for sof in sorted(consumers):
        log.print(f"Rebuilding `{sof}`: it uses a product of a SOF that is rebuilt from a recovered calibration.")
    return fallbackSofs, consumers
