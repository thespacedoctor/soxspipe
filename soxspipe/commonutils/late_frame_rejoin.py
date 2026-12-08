#!/usr/bin/env python
"""
*Find the sets a late frame belongs to and the sets built from them, reset them, and keep their names*

Author
: David Young

Date Created
: September 30, 2026
"""

from __future__ import annotations

import logging
import os
import re
import sqlite3
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from pathlib import Path
from typing import TYPE_CHECKING

from soxspipe.commonutils.group_minimum_frames import SetupAndNightFrames
from soxspipe.commonutils.join_sofs import JOIN_RECIPE
from soxspipe.commonutils.offset_frames import OFFSET_TECHNIQUES, SKY_TYPE, offset_run_match_sql
from soxspipe.commonutils.spectrum_names import FAILED_SUFFIX, PHASE3_STEM_SUFFIX, ancillary_file_names
from soxspipe.commonutils.sql_identifiers import validate_sql_identifier

if TYPE_CHECKING:
    import pandas as pd

# NO IMPORTS FROM OTHER SOXSPIPE MODULES EXCEPT sql_identifiers, offset_frames, spectrum_names, join_sofs AND
# group_minimum_frames (NONE OF THEM IMPORTS late_frame_rejoin OR data_organiser AT LOAD TIME): THE PACKAGE `__init__`
# IMPORT ORDER IS LOAD-BEARING, AND THIS MODULE MUST STAY SAFE TO IMPORT FROM ANYWHERE.

# THESE TECHNIQUES ARE GROUPED ONE EXPOSURE AT A TIME, SO A LATE FRAME NEVER JOINS AN EXISTING SET. STARE FRAMES
# ARE GROUPED BY OB SINCE DY-1611, SO A LATE STARE FRAME REJOINS ITS OB'S SET
PER_EXPOSURE_TECHS = ("ECHELLE,PINHOLE", "ECHELLE,MULTI-PINHOLE")

# THESE TECHNIQUES ARE GROUPED BY OB, NOT BY TEMPLATE RUN, SO A LATE FRAME REJOINS WHATEVER ITS `eso tpl start`
OB_GROUPED_TECHS = ("ECHELLE,SLIT,STARE",)

# PRODUCTS WITH NO FILE OF THEIR OWN CARRY THIS PLACEHOLDER NAME
PLACEHOLDER_PRODUCT_FILE = "XXXX"

# A SET OF RAW FRAMES AS A SESSION HOLDS IT: THE RECIPE THAT PRODUCES IT AND THE FILEPATHS OF ITS RAW FRAMES
type SetClaim = tuple[str, frozenset[str]]

# THE TABLE EACH SESSION OWNS: `sof_map_` AND A SESSION ID (`[0-9A-Za-z_]{1,16}`)
_SESSION_MAP_TABLE = re.compile(r"sof_map_[0-9A-Za-z_]{1,16}")

# THE MOST VALUES BOUND TO ONE STATEMENT (SQLITE BUILDS OLDER THAN 3.32 ALLOW ONLY 999)
MAX_BOUND_VALUES = 500

# NIR IMAGE FRAMES THAT ARE NOT DARKS ARE "OFF" FRAMES, WHICH THE GROUPING LEAVES OUT (SEE get_raw_frames_and_groups)
# A NULL ARM OR TECHNIQUE IS "--" IN THE GROUPING, SO IT IS "--" HERE TOO AND THE FRAME STAYS IN
_NOT_AN_OFF_FRAME = (
    "NOT (COALESCE(r.`eso dpr tech`, '--') = 'IMAGE' AND COALESCE(r.`eso seq arm`, '--') = 'NIR' "
    "AND COALESCE(r.`eso dpr type`, '--') != 'DARK')"
)


# NO FRAME GROUPS BY SETUP AND NIGHT (SOXS, AND A CALL THAT PASSES NONE)
_NO_SETUP_AND_NIGHT_FRAMES = SetupAndNightFrames()


def _placeholders(count: int) -> str:
    return ", ".join("?" for _ in range(count))


def _chunks(values: Sequence[str]) -> Iterator[Sequence[str]]:
    for start in range(0, len(values), MAX_BOUND_VALUES):
        yield values[start : start + MAX_BOUND_VALUES]


def _late_frame_exists(connection: sqlite3.Connection, setupAndNight: SetupAndNightFrames) -> bool:
    """*check whether any unprocessed frame could be a late member of an existing set*

    A frame of ``setupAndNight`` needs no `eso tpl start`; any other frame needs one, and must not be of a technique
    that is grouped one exposure at a time.
    """
    setupSql, setupParams = setupAndNight.sql_condition("r")
    sqlQuery = (
        "SELECT 1 FROM raw_frames_valid AS r WHERE r.processed = 0 AND ("  # noqa: S608
        "(r.`eso tpl start` IS NOT NULL "
        f"AND COALESCE(r.`eso dpr tech`, '--') NOT IN ({_placeholders(len(PER_EXPOSURE_TECHS))})) "
        f"OR {setupSql}) LIMIT 1;"
    )
    return connection.execute(sqlQuery, (*PER_EXPOSURE_TECHS, *setupParams)).fetchone() is not None


def _setup_and_night_load(setupAndNight: SetupAndNightFrames) -> tuple[str, list[str]]:
    """*build the condition that loads the setup-and-night frames of the nights that hold an unprocessed one*

    Frames of other nights cannot rejoin a SOF of this pass, so they are neither loaded nor regrouped.
    """
    if not setupAndNight.entries:
        return "0", []
    unprocessedSql, unprocessedParams = setupAndNight.sql_condition("u")
    setupSql, setupParams = setupAndNight.sql_condition("r")
    # THE CONDITIONS HOLD ONLY LITERAL ? PLACEHOLDERS; ALL VALUES ARE BOUND
    sqlClause = (
        f"({setupSql} AND r.`night start date` IN "  # noqa: S608
        f"(SELECT u.`night start date` FROM raw_frames_valid AS u WHERE u.processed = 0 AND {unprocessedSql}))"
    )
    return sqlClause, [*setupParams, *unprocessedParams]


def find_rejoined_sofs(
    connection: sqlite3.Connection,
    sofMapTable: str,
    groupingKeys: Sequence[str],
    setupAndNight: SetupAndNightFrames | None = None,
) -> dict[str, SetClaim]:
    """*find the SOFs that a frame added after they were grouped now belongs to*

    A late frame is unprocessed and in no SOF. It joins a SOF when it matches that SOF's frames on every grouping
    key and on `eso tpl start`. A frame with no `eso tpl start` never joins, and neither do frames of a technique
    that is grouped one exposure at a time. Stare frames are grouped by OB, so for them `eso tpl start` need not
    match. The frames of ``setupAndNight`` (X-Shooter mbias, mdark and mflat) are grouped by setup and night, so for
    them neither `eso tpl start` nor the keys it names need match.

    **Key Arguments:**

    - ``connection`` -- open connection to the workspace database
    - ``sofMapTable`` -- the current session's `sof_map_<id>` table (checked again by `validate_sql_identifier`)
    - ``groupingKeys`` -- the `raw_frames` columns the frames of one SOF share; they never enter the SQL text
    - ``setupAndNight`` -- the frame types that group by setup and night (see `setup_and_night_frames`), or ``None``
      for none

    **Return:**

    - ``rejoined`` -- SOF name to (recipe, frozenset of the raw frame filepaths the SOF held), for every SOF that
      gained a late frame
    """
    import pandas as pd

    sofMapTable = validate_sql_identifier(sofMapTable, "sof map table name")
    # NO FRAME CAN REJOIN A SET WHEN THE MAP HOLDS NO SET, SO THE FRAMES ARE NOT READ
    # TABLE NAME CANNOT BE BOUND; CHECKED BY validate_sql_identifier ABOVE
    if connection.execute(f"SELECT 1 FROM {sofMapTable} LIMIT 1;").fetchone() is None:  # noqa: S608
        return {}
    # THE FRAMES OF A SETUP AND NIGHT JOIN WHATEVER TEMPLATE RUN THEY CAME FROM (`0` WHEN THERE ARE NONE)
    setupAndNight = setupAndNight or _NO_SETUP_AND_NIGHT_FRAMES
    if not _late_frame_exists(connection, setupAndNight):
        return {}

    techPlaceholders = _placeholders(len(PER_EXPOSURE_TECHS))
    obTechPlaceholders = _placeholders(len(OB_GROUPED_TECHS))
    offsetTechPlaceholders = _placeholders(len(OFFSET_TECHNIQUES))
    # AN OFFSET SKY FRAME IS GROUPED WITH THE FRAMES OF ITS RUN, SO IT TAKES THE RUN'S DPR TYPE (SEE
    # `get_raw_frames_and_groups`); `offset_run_match_sql` HOLDS THE RULE THAT TIES IT TO THAT RUN
    runMatch = offset_run_match_sql("r", "run")
    setupSql, setupParams = _setup_and_night_load(setupAndNight)
    # TABLE NAME CANNOT BE BOUND; CHECKED BY validate_sql_identifier ABOVE
    sqlQuery = f"""SELECT r.*, s.sof AS member_sof,
        CASE WHEN r.`eso dpr type` = ? AND COALESCE(r.`eso dpr tech`, '') IN ({offsetTechPlaceholders})
            THEN (SELECT run.`eso dpr type` FROM raw_frames_valid AS run
                  WHERE run.`eso dpr type` != ? AND {runMatch} LIMIT 1)
        END AS offset_run_type
        FROM raw_frames_valid r
        LEFT JOIN (SELECT DISTINCT sof, filepath FROM {sofMapTable}) s ON s.filepath = r.filepath
        WHERE COALESCE(r.`eso dpr tech`, '--') NOT IN ({techPlaceholders})
        AND {_NOT_AN_OFF_FRAME}
        AND (
            COALESCE(r.`eso dpr tech`, '--') IN ({obTechPlaceholders})
            OR r.`eso tpl start` IN (
                SELECT `eso tpl start` FROM raw_frames_valid
                WHERE processed = 0 AND `eso tpl start` IS NOT NULL
            )
            OR {setupSql}
        );"""  # noqa: S608
    frames = pd.read_sql(
        sqlQuery,
        con=connection,
        params=(SKY_TYPE, *OFFSET_TECHNIQUES, SKY_TYPE, *PER_EXPOSURE_TECHS, *OB_GROUPED_TECHS, *setupParams),
    )
    frames = frames.assign(**{"eso dpr type": frames["offset_run_type"].fillna(frames["eso dpr type"])})
    # OB-GROUPED AND SETUP-AND-NIGHT FRAMES SHARE ONE TEMPLATE KEY, SO ANY TEMPLATE RUN MATCHES
    isSetupAndNight = setupAndNight.mask(frames)
    frames = frames.assign(
        rejoin_template=frames["eso tpl start"].where(
            ~(frames["eso dpr tech"].isin(OB_GROUPED_TECHS) | isSetupAndNight), ""
        )
    )

    membersBySof: dict[str, set[str]] = {}
    _add_members(frames[~isSetupAndNight], list(groupingKeys), membersBySof)
    looseKeys = set(setupAndNight.keys)
    _add_members(frames[isSetupAndNight], [key for key in groupingKeys if key not in looseKeys], membersBySof)

    recipes = _recipes_of(connection, list(membersBySof))
    return {sof: (recipes[sof], frozenset(members)) for sof, members in sorted(membersBySof.items()) if sof in recipes}


def _add_members(frames: pd.DataFrame, groupingKeys: Sequence[str], membersBySof: dict[str, set[str]]) -> None:
    """*add to ``membersBySof`` the grouped frames of each SOF that gained a late frame*"""
    for _, group in frames.groupby([*groupingKeys, "rejoin_template"], dropna=False):
        isLate = (group["processed"] == 0) & group["member_sof"].isna()
        if not isLate.any():
            continue
        for sof, filepath in group.loc[group["member_sof"].notna(), ["member_sof", "filepath"]].itertuples(index=False):
            membersBySof.setdefault(sof, set()).add(filepath)


def _recipes_of(connection: sqlite3.Connection, sofs: Sequence[str]) -> dict[str, str]:
    """*read the recipe that produces each SOF from `product_frames`*"""
    recipes: dict[str, str] = {}
    for chunk in _chunks(sofs):
        # `_placeholders` IS ALWAYS LITERAL `?` MARKS; THE VALUES ARE BOUND
        sqlQuery = f"SELECT DISTINCT sof, recipe FROM product_frames WHERE sof IN ({_placeholders(len(chunk))});"  # noqa: S608
        for sof, recipe in connection.execute(sqlQuery, tuple(chunk)):
            recipes.setdefault(sof, recipe)
    return recipes


def session_map_tables(connection: sqlite3.Connection) -> list[str]:
    """*list the `sof_map_<id>` table of every session in the workspace database*

    **Key Arguments:**

    - ``connection`` -- open connection to the workspace database

    **Return:**

    - ``tables`` -- the validated table names, sorted
    """
    names = [row[0] for row in connection.execute("SELECT name FROM sqlite_master WHERE type = 'table';")]
    return sorted(
        validate_sql_identifier(name, "sof map table name") for name in names if _SESSION_MAP_TABLE.fullmatch(name)
    )


def read_set_members(connection: sqlite3.Connection, sofMapTable: str) -> dict[str, SetClaim]:
    """*read the raw frames of every SOF in one session's SOF map*

    The calibration products a SOF map lists next to the raw frames are left out. A SOF with no raw frame, or no
    row in `product_frames` to name its recipe, is left out too.

    **Key Arguments:**

    - ``connection`` -- open connection to the workspace database
    - ``sofMapTable`` -- a session's `sof_map_<id>` table (checked again by `validate_sql_identifier`)

    **Return:**

    - ``members`` -- SOF name to (recipe, frozenset of the raw frame filepaths the SOF holds)
    """
    sofMapTable = validate_sql_identifier(sofMapTable, "sof map table name")
    # TABLE NAME CANNOT BE BOUND; CHECKED BY validate_sql_identifier ABOVE
    sqlQuery = (
        f"SELECT DISTINCT sof, filepath FROM {sofMapTable} "  # noqa: S608
        "WHERE sof IS NOT NULL AND filepath IN (SELECT filepath FROM raw_frames);"
    )
    membersBySof: dict[str, set[str]] = {}
    for sof, filepath in connection.execute(sqlQuery):
        membersBySof.setdefault(sof, set()).add(filepath)

    recipes = _recipes_of(connection, list(membersBySof))
    return {sof: (recipes[sof], frozenset(members)) for sof, members in sorted(membersBySof.items()) if sof in recipes}


def collect_sof_name_pins(
    connection: sqlite3.Connection,
    sofMapTable: str,
    pinned: Mapping[str, SetClaim],
) -> dict[str, SetClaim]:
    """*gather the SOF names a regroup of one session must keep*

    A name is claimed first by ``pinned`` (sets that gained a late frame in this run), then by the session's own SOF
    map, then by the map of every other session. When two sources claim one name, the earlier source keeps it. So a
    regroup names a set as it was named before, in this session and in the sessions that share its product rows.

    **Key Arguments:**

    - ``connection`` -- open connection to the workspace database
    - ``sofMapTable`` -- the regrouped session's `sof_map_<id>` table
    - ``pinned`` -- the result of `find_rejoined_sofs` for this run, and for earlier runs of this instance

    **Return:**

    - ``pins`` -- SOF name to (recipe, frozenset of raw frame filepaths), ready for `pin_rejoined_sof_names`
    """
    sofMapTable = validate_sql_identifier(sofMapTable, "sof map table name")
    otherTables = [table for table in session_map_tables(connection) if table != sofMapTable]
    pins = dict(pinned)
    for table in [sofMapTable, *otherTables]:
        for sof, (recipe, members) in read_set_members(connection, table).items():
            # SESSIONS CAN HOLD A SET AT DIFFERENT STAGES (A LATE FRAME JOINED IT IN ONE), SO THE FRAMES ARE JOINED
            knownRecipe, knownMembers = pins.get(sof, (recipe, frozenset()))
            if knownRecipe == recipe:
                pins[sof] = (recipe, knownMembers | members)
    return pins


def partition_labels(pins: Mapping[str, SetClaim], recipe: str, excludedSofs: Iterable[str] = ()) -> dict[str, str]:
    """*name the known set each raw frame belongs to, for one recipe*

    Grouping alone cannot tell two template runs apart when they share every grouping key (for example, two flat
    runs on one night), so the sets that are already known are kept apart by these labels.

    **Key Arguments:**

    - ``pins`` -- the result of `collect_sof_name_pins`
    - ``recipe`` -- the recipe whose frames are grouped
    - ``excludedSofs`` -- SOF names to leave out: the sets that gained a late frame, whose old members must group
      with the new frame

    **Return:**

    - ``labels`` -- raw frame filepath to the SOF name of its known set
    """
    excluded = set(excludedSofs)
    labels: dict[str, str] = {}
    for sof, (pinRecipe, members) in pins.items():
        if pinRecipe != recipe or sof in excluded:
            continue
        for filepath in members:
            labels.setdefault(filepath, sof)
    return labels


def status_columns(connection: sqlite3.Connection) -> list[str]:
    """*list `status` and every per-session `status_<id>` column of `product_frames`*

    **Key Arguments:**

    - ``connection`` -- open connection to the workspace database

    **Return:**

    - ``columns`` -- the validated column names
    """
    names = [row[1] for row in connection.execute("PRAGMA table_info(product_frames);")]
    return [
        validate_sql_identifier(name, "status column")
        for name in names
        if name == "status" or name.startswith("status_")
    ]


def reset_rejoined_sofs(
    connection: sqlite3.Connection,
    sofMapTable: str,
    sofsToReset: Mapping[str, SetClaim],
    workspaceRoot: str | os.PathLike,
    validateOwnedPath: Callable[[Path, Path, str], Path],
    log: logging.Logger,
    *,
    keepSetRows: bool = False,
) -> list[Path]:
    """*queue rejoined SOFs, and the SOFs built from them, to be grouped and reduced again*

    Marks each SOF's products incomplete with this session's status and `set_first_file` cleared, frees its raw
    frames to be grouped again, and drops its rows from the SOF map and the raw frame sets. The `product_frames`
    rows themselves are kept. With ``keepSetRows`` the raw frame set rows stay, marked incomplete, so the SOF can
    complete in the same SOF build. Nothing is deleted from disk: the caller records the returned paths in
    `stale_files_pending` in the same transaction, commits, then deletes them, so a failed commit never leaves a product
    deleted that the database still expects, and a process killed before the delete leaves the paths recorded.

    **Key Arguments:**

    - ``connection`` -- open connection to the workspace database
    - ``sofMapTable`` -- the current session's `sof_map_<id>` table
    - ``sofsToReset`` -- the SOFs to queue: the result of `find_rejoined_sofs`, with the result of `find_consumer_sofs`
    - ``workspaceRoot`` -- the workspace root; no file outside it is deleted
    - ``validateOwnedPath`` -- `data_organiser._validate_owned_path`, passed in to avoid a circular import
    - ``log`` -- logger
    - ``keepSetRows`` -- keep the SOFs' rows in `raw_frame_sets`, with `complete` set to 0

    **Return:**

    - ``stalePaths`` -- the validated product and `_ERROR.log` paths to delete once the changes are committed
    """
    sofMapTable = validate_sql_identifier(sofMapTable, "sof map table name")
    sofs = sorted(sofsToReset)
    if not sofs:
        return []

    _clear_product_state(connection, sofMapTable, sofs)
    filepaths = sorted({filepath for _, members in sofsToReset.values() for filepath in members})
    for chunk in _chunks(filepaths):
        # `_placeholders` IS ALWAYS LITERAL `?` MARKS; THE VALUES ARE BOUND
        connection.execute(
            f"UPDATE raw_frames SET processed = 0 WHERE filepath IN ({_placeholders(len(chunk))});",  # noqa: S608
            tuple(chunk),
        )
    for chunk in _chunks(sofs):
        # TABLE NAME CANNOT BE BOUND; CHECKED BY validate_sql_identifier ABOVE
        connection.execute(
            f"DELETE FROM {sofMapTable} WHERE sof IN ({_placeholders(len(chunk))});",  # noqa: S608
            tuple(chunk),
        )
        if keepSetRows:
            connection.execute(
                f"UPDATE raw_frame_sets SET complete = 0 WHERE sof IN ({_placeholders(len(chunk))});",  # noqa: S608
                tuple(chunk),
            )
        else:
            connection.execute(
                f"DELETE FROM raw_frame_sets WHERE sof IN ({_placeholders(len(chunk))});",  # noqa: S608
                tuple(chunk),
            )
    return stale_product_paths(connection, sofs, workspaceRoot, validateOwnedPath, log)


def _session_status_columns(connection: sqlite3.Connection, sofMapTable: str) -> list[str]:
    """*list the `status` column and the `status_<id>` column of the session that owns ``sofMapTable``*

    A column the table does not have (for example, a session that was never prepared) is left out.
    """
    sessionId = validate_sql_identifier(sofMapTable, "sof map table name").removeprefix("sof_map_")
    wanted = {"status", f"status_{sessionId}"}
    return [column for column in status_columns(connection) if column in wanted]


def _update_product_rows(connection: sqlite3.Connection, assignments: str, sofs: Sequence[str]) -> None:
    """*run `UPDATE product_frames SET <assignments>` for the rows of ``sofs``, in chunks of bound values*"""
    for chunk in _chunks(sofs):
        # COLUMN NAMES CANNOT BE BOUND; EACH IS CHECKED BY validate_sql_identifier IN status_columns
        connection.execute(
            f"UPDATE product_frames SET {assignments} WHERE sof IN ({_placeholders(len(chunk))});",  # noqa: S608
            tuple(chunk),
        )


def clear_session_status(connection: sqlite3.Connection, sofMapTable: str, sofs: Sequence[str]) -> None:
    """*clear `status` and the `status_<id>` of the session that owns ``sofMapTable`` for the rows of ``sofs``*

    The `status_<id>` columns of the other sessions, and every other column, are kept.

    **Key Arguments:**

    - ``connection`` -- open connection to the workspace database
    - ``sofMapTable`` -- the current session's `sof_map_<id>` table
    - ``sofs`` -- the SOF names whose status is cleared
    """
    assignments = ", ".join(f"{column} = NULL" for column in _session_status_columns(connection, sofMapTable))
    _update_product_rows(connection, assignments, sofs)


def _clear_product_state(connection: sqlite3.Connection, sofMapTable: str, sofs: Sequence[str]) -> None:
    """*mark the products of ``sofs`` incomplete and clear `set_first_file`, `status` and this session's `status_<id>`*

    The `status_<id>` columns of the other sessions are kept: each session resets a set when it groups its own frames.
    """
    assignments = ", ".join(
        ["complete = 0", "set_first_file = NULL"]
        + [f"{column} = NULL" for column in _session_status_columns(connection, sofMapTable)]
    )
    _update_product_rows(connection, assignments, sofs)


def _stale_candidates(
    productPath: Path,
    reducedPath: Path,
    validateOwnedPath: Callable[[Path, Path, str], Path],
) -> list[Path]:
    """*list the files a stale product leaves behind: itself, its `_ERROR.log` and, for a Phase 3 product, its
    ancillary and `_FAILED` files*

    The product folder is listed only when it is inside `reducedPath`; a missing folder gives no ancillary files. The
    candidates themselves are not checked, and some may not exist.
    """
    candidates = [productPath, productPath.with_name(productPath.stem + "_ERROR.log")]
    stem = productPath.stem
    if not stem.endswith(PHASE3_STEM_SUFFIX):
        return candidates
    failedStem = stem + FAILED_SUFFIX
    try:
        validateOwnedPath(productPath.parent, reducedPath, "stale product folder")
        names = os.listdir(productPath.parent)
    except (OSError, ValueError):
        names = []
    candidates.append(productPath.with_name(f"{failedStem}{productPath.suffix}"))
    for ancillaryStem in (stem, failedStem):
        candidates.extend(productPath.with_name(name) for name in ancillary_file_names(ancillaryStem, names))
    return candidates


def stale_product_paths(
    connection: sqlite3.Connection,
    sofs: Sequence[str],
    workspaceRoot: str | os.PathLike,
    validateOwnedPath: Callable[[Path, Path, str], Path],
    log: logging.Logger,
) -> list[Path]:
    """*list the product file and `_ERROR.log` of each SOF, so a new reduction does not skip over them*

    The product of a join SOF is a Phase 3 product (a stem ending `_ph3`). Its preview, its 2D files, its `_FAILED`
    file and the ancillary files of that `_FAILED` stem are listed too.

    Never raises: a path outside the workspace `reduced` directory, or a symlink, is left out and logged as a
    warning.

    **Key Arguments:**

    - ``connection`` -- open connection to the workspace database
    - ``sofs`` -- the SOF names whose products are stale
    - ``workspaceRoot`` -- the workspace root; only paths inside its `reduced` directory are returned
    - ``validateOwnedPath`` -- `data_organiser._validate_owned_path`
    - ``log`` -- logger

    **Return:**

    - ``stalePaths`` -- the validated paths; some may not exist
    """
    rootPath = Path(workspaceRoot)
    # `reduced` IS A SYMLINK TO THE CURRENT SESSION'S DIRECTORY; `validateOwnedPath` COMPARES RESOLVED PATHS
    reducedPath = rootPath / "reduced"
    stalePaths: list[Path] = []
    for chunk in _chunks(sofs):
        # `_placeholders` IS ALWAYS LITERAL `?` MARKS; THE VALUES ARE BOUND
        sqlQuery = (
            f"SELECT filepath FROM product_frames WHERE sof IN ({_placeholders(len(chunk))}) "  # noqa: S608
            "AND filepath IS NOT NULL AND file != ?;"
        )
        for (filepath,) in connection.execute(sqlQuery, (*chunk, PLACEHOLDER_PRODUCT_FILE)).fetchall():
            productPath = rootPath / filepath
            for candidate in _stale_candidates(productPath, reducedPath, validateOwnedPath):
                if candidate.is_symlink():
                    log.warning(f"late_frame_rejoin: `{candidate}` is a symlink and was not removed")
                    continue
                try:
                    stalePaths.append(validateOwnedPath(candidate, reducedPath, "stale product path"))
                except (OSError, ValueError) as error:
                    log.warning(f"late_frame_rejoin: `{candidate}` is not a safe path and was not removed: {error}")
    return stalePaths


def delete_stale_files(paths: Iterable[Path], log: logging.Logger) -> list[Path]:
    """*delete the stale product files found by `reset_rejoined_sofs`*

    Never raises: a file that is already gone is fine, and any other failure is logged as a warning.

    **Key Arguments:**

    - ``paths`` -- the validated paths to delete
    - ``log`` -- logger

    **Return:**

    - ``undeleted`` -- the paths that could not be deleted
    """
    undeleted = []
    for path in paths:
        try:
            path.unlink(missing_ok=True)
        except OSError as error:
            log.warning(f"late_frame_rejoin: stale file `{path}` could not be removed: {error}")
            undeleted.append(path)
    return undeleted


def pin_rejoined_sof_names(rawGroups, rejoined: Mapping[str, SetClaim]):
    """*give each regrouped set the SOF name it had before its late frame arrived*

    A group takes an old name only when its recipe matches and it holds every frame the old SOF held.

    **Key Arguments:**

    - ``rawGroups`` -- the grouped raw frames, with `sof`, `recipe` and `filepaths` columns; never changed
    - ``rejoined`` -- the result of `find_rejoined_sofs`

    **Return:**

    - ``pinnedGroups`` -- a new dataframe, with the old SOF names where they apply
    """
    pinnedGroups = rawGroups.copy()
    if not len(pinnedGroups.index) or not rejoined:
        return pinnedGroups

    def pinned_name(group) -> str:
        groupFilepaths = set(group["filepaths"])
        for sof, (recipe, members) in rejoined.items():
            # A JOIN SOF HAS NO RAW FRAMES, SO ITS EMPTY SET MATCHES ANY GROUP; NO RAW GROUP HAS THE JOIN RECIPE
            if group["recipe"] == recipe and groupFilepaths >= members:
                return sof
        return group["sof"]

    pinnedGroups["sof"] = pinnedGroups.apply(pinned_name, axis=1)
    return pinnedGroups


def _format_summary(sofs: Iterable[str], description: str) -> str:
    """*return the one-line message that counts the SOFs, says what happened to them, and names them in order*"""
    names = sorted(sofs)
    return f"{len(names)} SOF(S) {description}: {', '.join(names)}"


def format_rejoin_summary(sofs: Iterable[str]) -> str:
    """*return the one-line message naming the SOFs that were regrouped*

    **Key Arguments:**

    - ``sofs`` -- the SOF names that gained a late frame

    **Return:**

    - ``summary`` -- the message
    """
    return _format_summary(sofs, "GAINED LATE-ARRIVING FRAMES AND WILL BE REDUCED AGAIN")


def _product_filepaths(connection: sqlite3.Connection, sofs: Sequence[str]) -> list[str]:
    """*read the filepaths of the products that each SOF in ``sofs`` makes, leaving out placeholder rows*"""
    filepaths: set[str] = set()
    for chunk in _chunks(sofs):
        # `_placeholders` IS ALWAYS LITERAL `?` MARKS; THE VALUES ARE BOUND
        sqlQuery = (
            f"SELECT DISTINCT filepath FROM product_frames WHERE sof IN ({_placeholders(len(chunk))}) "  # noqa: S608
            "AND filepath IS NOT NULL AND file != ?;"
        )
        filepaths.update(row[0] for row in connection.execute(sqlQuery, (*chunk, PLACEHOLDER_PRODUCT_FILE)))
    return sorted(filepaths)


def _sofs_that_list(connection: sqlite3.Connection, sofMapTable: str, filepaths: Sequence[str]) -> set[str]:
    """*read the SOFs of one session's SOF map that list any of ``filepaths`` as an input*"""
    sofs: set[str] = set()
    for chunk in _chunks(filepaths):
        # TABLE NAME CANNOT BE BOUND; CHECKED BY validate_sql_identifier BY THE CALLER. THE VALUES ARE BOUND
        sqlQuery = (
            f"SELECT DISTINCT sof FROM {sofMapTable} "  # noqa: S608
            f"WHERE sof IS NOT NULL AND filepath IN ({_placeholders(len(chunk))});"
        )
        sofs.update(row[0] for row in connection.execute(sqlQuery, tuple(chunk)))
    return sofs


def find_consumer_sofs(
    connection: sqlite3.Connection, sofMapTable: str, rootSofs: Iterable[str], log: logging.Logger
) -> dict[str, SetClaim]:
    """*find every SOF that took a product of ``rootSofs`` as an input, directly or through other products*

    A consumer lists the product of the SOF it takes in its own rows of the session's SOF map. The search repeats for
    the products of each consumer found, until no new consumer turns up. Only the session that owns ``sofMapTable``
    is searched. A join SOF lists only products, never a raw frame, so it is returned with an empty set of raw
    frames: the next SOF build writes it again from the science products. Any other consumer with no raw frame in the
    map, or with no row in `product_frames` to name its recipe, is left out and logged as a warning, because it cannot
    be grouped again.

    **Key Arguments:**

    - ``connection`` -- open connection to the workspace database
    - ``sofMapTable`` -- the current session's `sof_map_<id>` table, or a copy of it taken before the build dropped
      the SOFs that use a failed product (checked again by `validate_sql_identifier`)
    - ``rootSofs`` -- the SOF names to start from, for example the result of `find_rejoined_sofs`; they are never
      returned
    - ``log`` -- logger

    **Return:**

    - ``consumers`` -- SOF name to (recipe, frozenset of the raw frame filepaths the SOF holds), sorted by name
    """
    sofMapTable = validate_sql_identifier(sofMapTable, "sof map table name")
    roots = set(rootSofs)
    found: set[str] = set()
    frontier = sorted(roots)
    while frontier:
        consumers = _sofs_that_list(connection, sofMapTable, _product_filepaths(connection, frontier)) - roots - found
        found |= consumers
        frontier = sorted(consumers)
    if not found:
        return {}

    members = read_set_members(connection, sofMapTable)
    memberless = sorted(found - members.keys())
    # A JOIN SOF LISTS ONLY PRODUCTS; `build_join_sofs` WRITES ITS SOF MAP LINES AND ITS ROWS AGAIN AT EVERY BUILD
    joins = {
        sof: (recipe, frozenset())
        for sof, recipe in _recipes_of(connection, memberless).items()
        if recipe == JOIN_RECIPE
    }
    for sof in (sof for sof in memberless if sof not in joins):
        log.warning(
            f"late_frame_rejoin: `{sof}` uses a product that will be rebuilt, but it has no raw frame in the SOF map "
            "or no row in `product_frames`, so it was not queued again"
        )
    claims = {**members, **joins}
    return {sof: claims[sof] for sof in sorted(found) if sof in claims}


def format_requeue_summary(sofs: Iterable[str]) -> str:
    """*return the one-line message naming the SOFs that are reduced again because a product they use was rebuilt*

    **Key Arguments:**

    - ``sofs`` -- the names of the consumer SOFs that were queued again

    **Return:**

    - ``summary`` -- the message
    """
    return _format_summary(sofs, "USE A PRODUCT THAT WILL BE REBUILT AND WILL BE REDUCED AGAIN")
