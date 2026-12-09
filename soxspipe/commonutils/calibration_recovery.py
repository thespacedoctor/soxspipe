#!/usr/bin/env python
"""
*Queue the SOFs that were built without a calibration which has since recovered, and the SOFs built from them*

A calibration that failed its QC makes its dependents fall back to the next nearest calibration. When the calibration
passes later (its settings were fixed and it ran again), the dependents it should have served are still built on the
fallback, and so is everything built from them. This module finds them, queues them to be built again from the
recovered calibration, and says which product is rebuilt and which calibration it now uses.

A recipe that passes after a failure writes a ``recovered_pending`` row (see ``recovered_pending``) with its ``pass``.
The row is deleted in the same transaction that queues the dependents, so a process killed between the pass and the
rebuild loses nothing, and a failed rebuild changes nothing. The same transaction records the stale product files of
the queued SOFs (see ``stale_files_pending``), which are deleted after the commit. A process killed before the delete,
or a file that cannot be deleted, leaves its row, and the next SOF build deletes the file (DY-2597). A dependent that
is running (it has an interrupted marker) is left alone and the row stays, so a later SOF build handles it. A
dependent that failed its QC is rebuilt.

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
from soxspipe.commonutils.stale_files_pending import (
    StaleFile,
    clear_stale_files_pending,
    is_same_file,
    pending_stale_files,
    write_stale_files_pending,
)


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
    *,
    supersededFilepaths: frozenset[str] = frozenset(),
    instrument: str,
) -> tuple[dict[str, SetClaim], dict[str, SetClaim]]:
    """*queue the SOFs built on a fallback for a recovered calibration, and the SOFs built from them, to be built again*

    The recovered SOFs are ``recoveredSofs`` and the session's ``recovered_pending`` rows. Each queued SOF has its
    status cleared and its rows dropped from the SOF map, so the next SOF build matches it again. Those writes, and
    the delete of the pending rows of the SOFs that passed, are one transaction: a failure rolls all of them back.
    The product and `_ERROR.log` of each queued SOF are recorded in the same transaction and deleted after the commit;
    a file that a killed run or a failed delete left behind is deleted by the next call (`delete_pending_stale_files`).
    A dependent that is running (it has an interrupted marker) is skipped with a warning, and then every row stays
    pending so a later build tries again.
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
    - ``supersededFilepaths`` -- the product rows the session never writes, which are never matched (see
      `calibration_matching.refresh_calibration_matches`)
    - ``instrument`` -- the instrument identifier (`soxs` or `xsh`) of the workspace

    **Return:**

    - ``fallbackSofs`` -- SOF name to (recipe, frozenset of raw frame filepaths) for the SOFs built on a fallback
    - ``consumers`` -- the same for the SOFs built from their products

    **Raises:**

    - ``SqliteTransactionOpenError`` -- if the connection is inside a transaction when there is something to queue
      or a stale file to delete
    """
    sofMapTable = validate_sql_identifier(f"sof_map_{sessionId}", "sof map table name")
    # A RUN KILLED BEFORE IT DELETED ITS STALE FILES, OR A DELETE THAT FAILED, LEFT THEM RECORDED
    delete_pending_stale_files(connection, sessionId, workspaceRoot, validateOwnedPath, log)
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
        supersededFilepaths=supersededFilepaths,
        instrument=instrument,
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
        with closing(connection.cursor()) as cursor:
            write_stale_files_pending(cursor, sessionId, stalePaths)
        # A BLOCKED DEPENDENT KEEPS EVERY ROW PENDING; A RECOVERED SOF THAT HAS NOT PASSED YET KEEPS ITS OWN
        if not blocked:
            with closing(connection.cursor()) as cursor:
                clear_recovered_pending(cursor, sessionId, sorted(products))
    # DELETE ONLY AFTER THE COMMIT, SO A FAILED COMMIT NEVER LEAVES A PRODUCT THE DATABASE STILL EXPECTS DELETED;
    # THE RECORDED ROWS LET THE NEXT CALL FINISH THE DELETE IF THIS PROCESS DIES OR A FILE CANNOT BE DELETED
    delete_pending_stale_files(connection, sessionId, workspaceRoot, validateOwnedPath, log)
    _report(log, queued, consumers, blocked, memberless)
    return fallbackSofs, consumers


def _validate_stale_path(
    path: Path, allowedRoots: tuple[Path, ...], validateOwnedPath: Callable[[Path, Path, str], Path]
) -> Path:
    """*validate ``path`` against each allowed root in turn and return it resolved by the first that accepts it*

    A root accepts a path only when the path is written below the resolved root (not as the root itself), with no `..`
    and no link between them, and its resolved target is below the same root. A path recorded below one root that
    leads into the other, or out of both, is refused. Recorded paths are resolved when they are written, so a path
    that is not is not ours.

    **Raises:**

    - ``ValueError`` or ``OSError`` -- the error of the last root, when none accepts the path
    """
    error: Exception = ValueError("no directory may hold a stale file")
    for root in allowedRoots:
        try:
            resolvedRoot = root.resolve()
            if (
                ".." in path.parts
                or len(path.parts) <= len(resolvedRoot.parts)
                or path.parts[: len(resolvedRoot.parts)] != resolvedRoot.parts
            ):
                raise ValueError(f"it is not written below `{resolvedRoot}`")
            validated = validateOwnedPath(path, root, "stale product path")
            if validated == resolvedRoot:
                raise ValueError(f"it leads to `{resolvedRoot}` itself")
            return validated
        except (OSError, ValueError) as rootError:
            error = rootError
    raise error


def _settle_stale_file(
    staleFile: StaleFile,
    allowedRoots: tuple[Path, ...],
    validateOwnedPath: Callable[[Path, Path, str], Path],
    log: PrintingLogger,
) -> tuple[Path | None, bool]:
    """*decide what to do with one recorded stale file*

    **Return:**

    - ``(path, isSettled)`` -- the validated path to delete, or *None*; and whether the row can be dropped now. An
      unsafe path, a missing file, and a file written after the reset (another inode or modification time) are
      settled without a delete. A file that cannot be read keeps its row, so a later call tries again
    """
    path = Path(staleFile.filepath)
    try:
        if path.is_symlink():
            raise ValueError("it is a symlink")
        validated = _validate_stale_path(path, allowedRoots, validateOwnedPath)
    except (OSError, ValueError) as error:
        log.warning(f"calibration_recovery: `{path}` is not a safe path and was not removed: {error}")
        return None, True
    try:
        isStale = is_same_file(validated, staleFile)
    except OSError as error:
        log.warning(f"calibration_recovery: stale file `{path}` could not be read, so it was not removed: {error}")
        return None, False
    return (validated, False) if isStale else (None, True)


def delete_pending_stale_files(
    connection: sqlite3.Connection,
    sessionId: str,
    workspaceRoot: str | os.PathLike,
    validateOwnedPath: Callable[[Path, Path, str], Path],
    log: PrintingLogger,
) -> list[Path]:
    """*delete the stale product files a requeue recorded, and drop the rows of the files that are gone*

    A file written after its row (a rebuild) is not stale and is kept. A file that cannot be deleted keeps its row and
    is warned about, so the next SOF build tries again. Does nothing when no file is recorded.

    **Key Arguments:**

    - ``connection`` -- open connection to the workspace database, not inside a transaction
    - ``sessionId`` -- the current session
    - ``workspaceRoot`` -- the workspace root; no file outside its `reduced` and `sof` directories is deleted
    - ``validateOwnedPath`` -- `data_organiser._validate_owned_path`
    - ``log`` -- logger

    **Return:**

    - ``undeleted`` -- the stale files that are still on disk
    """
    staleFiles = pending_stale_files(connection, sessionId)
    if not staleFiles:
        return []
    # A PRODUCT IS IN `reduced`, AND A SOF FILE (DY-2644) IN `sof`: BOTH ARE LINKS TO THE CURRENT SESSION'S FOLDERS
    allowedRoots = (Path(workspaceRoot) / "reduced", Path(workspaceRoot) / "sof")
    settled: list[str] = []
    toDelete: dict[Path, str] = {}
    for staleFile in staleFiles:
        path, isSettled = _settle_stale_file(staleFile, allowedRoots, validateOwnedPath, log)
        if isSettled:
            settled.append(staleFile.filepath)
        elif path is not None:
            toDelete[path] = staleFile.filepath
    undeleted = delete_stale_files(list(toDelete), log)
    settled.extend(filepath for path, filepath in toDelete.items() if path not in undeleted)
    if settled:
        with write_transaction(connection), closing(connection.cursor()) as cursor:
            clear_stale_files_pending(cursor, sessionId, settled)
    if undeleted:
        log.warning(
            f"{len(undeleted)} stale product file(s) could not be deleted, so the SOFs that made them cannot be "
            f"rebuilt yet. The next SOF build tries again: {', '.join(f'`{path.name}`' for path in undeleted)}."
        )
    return undeleted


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
