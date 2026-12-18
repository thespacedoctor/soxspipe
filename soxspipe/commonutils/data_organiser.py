#!/usr/bin/env python
"""
*The SOXSPIPE Data Organiser*

Author
: David Young

Date Created
: March  9, 2023
"""

import json
import math
import os
import shutil
import sqlite3
import stat
import sys
import traceback
from collections.abc import Callable, Iterable
from contextlib import closing, suppress
from pathlib import Path
from typing import TYPE_CHECKING, NamedTuple

from fundamentals import tools

from soxspipe.commonutils.calibration_matching import has_calibration_matches_table, refresh_calibration_matches
from soxspipe.commonutils.calibration_recovery import delete_pending_stale_files, requeue_fallback_dependents
from soxspipe.commonutils.cli_colour import HEADER_STYLE, NAME_STYLE, paint
from soxspipe.commonutils.fits_frame_names import is_fits_frame, superseded_frame_names
from soxspipe.commonutils.harvest_fill_values import HARVEST_FILL_NUMBER, HARVEST_FILL_TEXT
from soxspipe.commonutils.group_minimum_frames import (
    drop_small_groups,
    entry_minimum_frames,
    loose_keys,
    setup_and_night_frames,
)
from soxspipe.commonutils.instrument_identifier import (
    SOXS_INSTRUMENT,
    XSH_INSTRUMENT,
    instrument_identifier,
    settings_with_identifier,
)
from soxspipe.commonutils.interrupted_run import (
    INTERRUPTED_MESSAGE,
    ensure_interrupted_runs_table,
    interrupted_sofs,
    prune_interrupted_runs,
    write_interrupted_marker,
)
from soxspipe.commonutils.keyword_lookup import AbsentKeywordError
from soxspipe.commonutils.late_frame_rejoin import (
    collect_sof_name_pins,
    find_consumer_sofs,
    find_rejoined_sofs,
    format_rejoin_summary,
    format_requeue_summary,
    partition_labels,
    pin_rejoined_sof_names,
    reset_rejoined_sofs,
)
from soxspipe.commonutils.merged_frame_types import (
    FRAME_TYPES_COLUMN,
    MERGED_TYPE_LOOSE_KEYS,
    delete_product_rows,
    drop_incomplete_merged_sets,
    find_split_merged_sofs,
    joined_lamps,
    merged_arms,
    type_query_sets,
)
from soxspipe.commonutils.missing_calibrations import (
    CALIBRATION_RECIPES,
    FAILED_QC,
    FAILED_RUN,
    NOT_YET_REDUCED,
    QC_FAILURE_MESSAGE_PREFIX,
    calibration_match_clause,
    describe_missing,
    find_missing_calibrations,
    interrupted_reasons,
    interrupted_waits,
    missing_reasons,
)
from soxspipe.commonutils.nod_exposure_split import warn_of_split_nod_templates
from soxspipe.commonutils.offset_frames import OFFSET_TECHNIQUES, SKY_TYPE, offset_run_match_sql
from soxspipe.commonutils.offset_standard_frames import reject_offset_standard_frames
from soxspipe.commonutils.raw_frames_valid_view import ensure_raw_frames_valid_view
from soxspipe.commonutils.recovered_pending import prune_recovered_pending
from soxspipe.commonutils.refresh_stale_products import record_stale_products_of_changed_sofs
from soxspipe.commonutils.session_status_restore import (
    classify_session_sofs,
    format_session_summary,
    open_backup_read_only,
    read_frame_sets,
    read_session_snapshots,
)
from soxspipe.commonutils.sql_identifiers import validate_sql_identifier
from soxspipe.commonutils.sqlite_dataframe_writer import write_dataframe_to_sqlite
from soxspipe.commonutils.stale_files_pending import (
    insert_stale_file_rows,
    read_every_stale_file_row,
    write_stale_files_pending,
)
from soxspipe.commonutils.terminal_lines import erase_previous_line
from soxspipe.commonutils.workspace_arm_views import ensure_arm_views
from soxspipe.commonutils.workspace_paths import path_under_root

if TYPE_CHECKING:
    import logging
    from collections.abc import Sequence

    import pandas as pd
    from astropy.table import Table

os.environ["TERM"] = "vt100"

# THE TEMPORARY GROUPING KEY THAT KEEPS THE FRAMES OF DIFFERENT KNOWN SETS APART
KNOWN_SET_COLUMN = "known set"

# THE TEMPORARY COPY OF A SESSION'S SOF MAP THAT THE SEARCH FOR THE SETS BUILT FROM A REJOINED SET READS
MAP_SNAPSHOT_TABLE = "late_frame_map_snapshot"

# THE MOST WORKSPACE-ROOT FITS ENTRIES ONE PASS OF THE RAW-FRAME SYNC READS, TO BOUND MEMORY USE
ROOT_SCAN_WINDOW = 10000
# FRAME TYPES THAT DO NOT NEED THE SLIT, SO THE SLIT WHEEL CANNOT MAKE THEM SIMULATED OR UNUSABLE (DY-2394)
SLIT_FREE_DPR_TYPES = ("BIAS", "DARK")
# THE SHORTEST NIR DIT (S; NIR `EXPTIME` IS ONE DIT) AT WHICH A DARK WITH `ESO INS NISE SWSIM = T` IS KEPT OUT OF THE
# MASTER DARKS, BECAUSE IT CARRIES A STEADY BAND OF LIGHT ALONG ORDER 10 (DY-2714)
NIR_LIGHT_BAND_MIN_DIT_SECONDS = 60.0
# SETTING THAT HOLDS THE WARMEST NIR DETECTOR TEMPERATURE (K) AT WHICH A NIR FRAME IS USED, AND ITS DEFAULT (DY-2394)
NIR_MAX_DETECTOR_TEMP_SETTING = "nir-max-detector-temp-k"
NIR_MAX_DETECTOR_TEMP_DEFAULT_K = 80.0
# VALUES OF `ESO DET SOFW MODE` (UPPERCASE) THAT MEAN THE DETECTOR IS NOT SIMULATED, A MISSING CARD INCLUDED
NORMAL_DETECTOR_MODES = ("NORMAL", HARVEST_FILL_TEXT, str(HARVEST_FILL_NUMBER))
# A FLUX-STANDARD SET IN THE "CANNOT BE REDUCED" REPORT: ITS RECIPES, ITS DPR TYPES (AS IN THE SOF MAP) AND THE MARK
# APPENDED TO ITS `eso dpr type` CELL (DY-2517). NO OFFSET FLUX STANDARDS EXIST (DY-2500)
FLUX_STANDARD_RECIPES = ("nod_std", "stare_std")
FLUX_STANDARD_DPR_TYPES = ("STD,FLUX", "STD")
FLUX_STANDARD_MARK = " (flux standard)"

# THE PACKAGE RESOURCE THAT `prepare` COPIES INTO THE REDUCED-PRODUCTS FOLDER (DY-1329)
REDUCED_README_RESOURCE = "reduced_readme.md"


def _fits_entries(pathToDirectory: str, skipNames: frozenset[str] = frozenset()) -> list[os.DirEntry]:
    """*list the FITS entries of a directory in sorted name order*

    **Key Arguments:**

    - ``pathToDirectory`` -- the directory to list
    - ``skipNames`` -- entry names to leave out

    **Return:**

    - ``entries`` -- the ``os.DirEntry`` of each visible FITS file or link to one, sorted by name
    """
    # SORTED, BECAUSE THE FIRST FRAMES DECIDE THE INSTRUMENT CHECK AND THE `limit`
    # CUT, AND RAW LISTING ORDER VARIES BETWEEN FILESYSTEMS (DY-48)
    return [
        entry
        for entry in sorted(os.scandir(pathToDirectory), key=lambda entry: entry.name)
        if not entry.name.startswith(".")
        and entry.name not in skipNames
        and entry.is_file()
        and is_fits_frame(entry.name)
    ]


def _fits_entry_path(entry: os.DirEntry, pathToDirectory: str) -> str:
    """*return the path a directory entry is indexed under: a link by its resolved target, a file by its name*

    **Key Arguments:**

    - ``entry`` -- the ``os.DirEntry`` of a FITS file or link
    - ``pathToDirectory`` -- the directory that holds the entry

    **Return:**

    - ``path`` -- the path relative to ``pathToDirectory``, starting with ``./`` for a link
    """
    if os.path.islink(entry.path):
        return "./" + os.path.relpath(os.path.realpath(entry.path), pathToDirectory)
    return os.path.relpath(entry.path, pathToDirectory)


def print_incomplete_sets_report(incompleteSets, blockingSets=None):
    """*print the "cannot be reduced" report shared by `data_organiser.prepare` and `reducer.reduce`*

    **Key Arguments:**

    - ``incompleteSets`` -- dataframe from `data_organiser.get_incomplete_raw_frames_set`
    - ``blockingSets`` -- optional dataframe from `data_organiser.get_blocking_calibration_sets`. Printed as a
      second table when given and non-empty.
    """
    if incompleteSets is None or not len(incompleteSets.index):
        return

    from tabulate import tabulate

    incompleteHeader = (
        "SOME CALIBRATION FRAMES ARE NOT PRESENT (OR FAILED TO BE BUILT) FOR THE FOLLOWING DATA SETS "
        "AND THEY CANNOT BE REDUCED:"
    )
    print(f"\n{paint(incompleteHeader, HEADER_STYLE)}")
    print(
        tabulate(
            incompleteSets,
            headers="keys",
            tablefmt="pretty",
            showindex=False,
        )
    )

    if blockingSets is not None and len(blockingSets.index):
        print(f"\n{paint('CALIBRATIONS BLOCKING THESE DATA SETS:', HEADER_STYLE)}")
        print(
            tabulate(
                blockingSets,
                headers="keys",
                tablefmt="pretty",
                showindex=False,
            )
        )


class _ReportEntry(NamedTuple):
    """A line of the `prep` report: a workspace item, what it holds, and a note that follows its name."""

    name: str
    description: str
    note: str = ""


class _UnsafePathError(ValueError):
    """Report an unsafe path or workspace identifier at a trust boundary."""


class DatabasePreservationError(sqlite3.DatabaseError):
    """The workspace database could not be copied into `backups/`, so it was left in place and not rebuilt."""


class LooseRawFrameError(RuntimeError):
    """A FITS frame sits directly in the VLT raw folder, where `prep` cannot file it into a dated subfolder."""


class _UnreadableDatabaseError(sqlite3.DatabaseError):
    """A database that opens but whose SQLite snapshot fails its `quick_check`."""


class OutdatedWorkspaceError(RuntimeError):
    """The workspace database was made from an older template and lacks the `calibration_matches` table."""

    def __init__(self):
        super().__init__(
            "This workspace was created by an older version of soxspipe. "
            "Run `soxspipe prep --refresh` to rebuild its database; your QC history and reduction statuses are kept."
        )


# LABEL IN THE NAME OF A RAW, BYTE-FOR-BYTE BACKUP OF A DATABASE THAT FAILED TO OPEN
_RAW_BACKUP_LABEL = "corrupt"
# SQLITE PRIMARY RESULT CODES THAT MEAN THE FILE ITSELF IS DAMAGED (NOT LOCKED OR BUSY)
_UNREADABLE_DATABASE_CODES = {sqlite3.SQLITE_NOTADB, sqlite3.SQLITE_CORRUPT}
# SQLITE PRIMARY RESULT CODES THAT MEAN ANOTHER CONNECTION HOLDS THE DATABASE
_LOCKED_DATABASE_CODES = {sqlite3.SQLITE_BUSY, sqlite3.SQLITE_LOCKED}
_SQLITE_PRIMARY_CODE_MASK = 0xFF


def _is_unreadable_database_error(error):
    """Return True when a SQLite error says the file is not a database or is malformed."""
    if isinstance(error, _UnreadableDatabaseError):
        return True
    errorCode = getattr(error, "sqlite_errorcode", None)
    return errorCode is not None and (errorCode & _SQLITE_PRIMARY_CODE_MASK) in _UNREADABLE_DATABASE_CODES


def _is_locked_database_error(error):
    """Return True when a SQLite error says the database is locked or busy."""
    errorCode = getattr(error, "sqlite_errorcode", None)
    return errorCode is not None and (errorCode & _SQLITE_PRIMARY_CODE_MASK) in _LOCKED_DATABASE_CODES


def _fsync_path(path):
    """Flush a file or directory to disk."""
    descriptor = os.open(path, os.O_RDONLY)
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


def _read_text_or_none(path):
    """Return the text of a file, or None when it is missing or is not valid text. Other read errors are raised."""
    try:
        with open(path) as handle:
            return handle.read()
    except (FileNotFoundError, UnicodeDecodeError):
        return None


def _open_checked_directory(path, label):
    """Open a directory that has passed its owned-path check, refusing it if it has since become a symlink."""
    try:
        return os.open(path, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
    except OSError as error:
        raise _UnsafePathError(f"Unsafe {label}: `{path}` is not a plain directory: {error}") from error


def _write_text_atomically(dirFd, name, content):
    """Write text to a temporary file in the open directory `dirFd`, then move it onto `name`, so `name` is never
    half written. Every step is relative to `dirFd`, so a path component swapped for a symlink cannot redirect it."""
    import secrets

    temporaryName = f".{name}.{secrets.token_hex(8)}.tmp"
    # O_EXCL NEVER REUSES A FILE THAT EXISTS; 0o644 UNDER THE UMASK GIVES THE PERMISSIONS OF A PLAIN WRITE
    descriptor = os.open(temporaryName, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o644, dir_fd=dirFd)
    try:
        with open(descriptor, "w", closefd=True) as handle:
            handle.write(content)
        os.replace(temporaryName, name, src_dir_fd=dirFd, dst_dir_fd=dirFd)
    except BaseException:
        with suppress(FileNotFoundError):
            os.unlink(temporaryName, dir_fd=dirFd)
        raise


def _validate_owned_path(path, owner, label):
    """Return a path only when its resolved target remains below its owner."""
    candidatePath = Path(path)
    ownerPath = Path(owner)
    try:
        resolvedOwnerPath = ownerPath.resolve()
        resolvedCandidatePath = candidatePath.resolve()
        resolvedCandidatePath.relative_to(resolvedOwnerPath)
    except (OSError, RuntimeError, ValueError) as error:
        raise _UnsafePathError(
            f"Unsafe {label}: `{os.path.abspath(candidatePath)}` resolves outside `{os.path.abspath(ownerPath)}`"
        ) from error
    return resolvedCandidatePath


def _vlt_data_folders():
    """Return the `vlt-data-raw` and `vlt-data-reduced` folders from the packaged advanced settings."""
    from soxspipe.commonutils.yaml_loader import load_packaged_yaml

    settingsPath = Path(__file__).resolve().parent.parent / "advanced_settings.yaml"
    advancedSettings = load_packaged_yaml(settingsPath)
    return advancedSettings["vlt-data-raw"], advancedSettings["vlt-data-reduced"]


def _validate_raw_directory(rootDir):
    """Return the resolved raw directory of a workspace, inside it or at the configured VLT raw folder.

    A `--vlt` workspace links `raw` to the `vlt-data-raw` folder. Only that exact folder is allowed: a link to any
    other location outside the workspace, including a folder below `vlt-data-raw`, is refused.
    """
    rawPath = Path(rootDir) / "raw"
    try:
        return _validate_owned_path(rawPath, rootDir, "raw directory")
    except _UnsafePathError:
        vltRaw = _vlt_data_folders()[0]
        try:
            isVltRaw = rawPath.resolve() == Path(vltRaw).resolve()
        except (OSError, RuntimeError):
            isVltRaw = False
        if not isVltRaw:
            raise
    return rawPath.resolve()


def _validate_session_id(sessionId):
    """Enforce the documented grammar for workspace session identifiers."""
    import re

    if not isinstance(sessionId, str) or re.fullmatch(r"[0-9A-Za-z_]{1,16}", sessionId) is None:
        raise _UnsafePathError("Session ID must be 16 characters long or shorter, consisting of A-Z, a-z, 0-9 and/or _")
    return sessionId


# A SOF'S SUB-SOF QC ROWS DECIDE THE STATUS OF THE SOF THAT PRODUCED THEM. TWO NAMES COUNT, AND THIS SELECTS THE PARENT
# `<sof>.sof` OF EACH QC ROW THAT HAS ONE:
# - `<sof>_F<N>.sof`, THE QCS OF FRAME N OF A STARE SOF EXTRACTED FRAME BY FRAME (DY-1611). THE NAME, LESS `.sof`,
#   MUST END IN `_F` FOLLOWED BY ONE OR MORE DIGITS
# - `<sof>_CYCLES.sof`, THE QCS OF THE PER-CYCLE INSPECTION PASS OF A NOD OR OFFSET STANDARD STAR REDUCED WITH
#   `--no-stack` (DY-1723). THE NAME, LESS `.sof`, MUST END IN EXACTLY `_CYCLES`. THE SUFFIX IS REPEATED HERE AS A
#   LITERAL (IT IS `CYCLE_INSPECTION_SUFFIX` IN `soxspipe/recipes/soxs_nod.py`) BECAUSE THIS SQL IS BUILT FROM FIXED
#   TEXT WHEN THE MODULE LOADS AND THE COMMON UTILITIES DO NOT IMPORT THE RECIPES. A TEST KEEPS THE TWO EQUAL
# EVERY PART IS A FIXED LITERAL; NO VALUE FROM A FILE OR SETTING ENTERS THE SQL TEXT
_FRAME_QC_STEM = "substr(sof_name, 1, length(sof_name) - 4)"
_FRAME_QC_TRIMMED = f"rtrim({_FRAME_QC_STEM}, '0123456789')"
_FRAME_QC_PARENT_SOFS = (
    f"select substr({_FRAME_QC_TRIMMED}, 1, length({_FRAME_QC_TRIMMED}) - 2) || '.sof' from quality_control "  # noqa: S608
    f"where sof_name like '%.sof' and {_FRAME_QC_TRIMMED} != {_FRAME_QC_STEM} "
    f"and substr({_FRAME_QC_TRIMMED}, -2) = '_F'"
)
_CYCLES_QC_PARENT_SOFS = (
    f"select substr({_FRAME_QC_STEM}, 1, length({_FRAME_QC_STEM}) - 7) || '.sof' from quality_control "  # noqa: S608
    f"where sof_name like '%.sof' and substr({_FRAME_QC_STEM}, -7) = '_CYCLES'"
)
# THE CALLER FORMATS `{extra}` WITH A FIXED LITERAL CONDITION (OR NOTHING) THAT IS APPENDED TO BOTH SELECTS. IT MUST
# NEVER BE A VALUE FROM DATA, A FILE OR A SETTING
_SUB_QC_PARENT_SOFS = f"{_FRAME_QC_PARENT_SOFS}{{extra}} union {_CYCLES_QC_PARENT_SOFS}{{extra}}"

# THE SOFS WHOSE STORED QC ROWS CARRY A FAILING FLAG, FROZEN WHILE A REBUILD RESTORES STATUSES: EACH QC-RANGE PASS
# RECOMPUTES THE FLAGS, SO A `fail` RESTORED IN A LATER PASS WOULD OTHERWISE MEET FLAGS ALREADY RESET (DY-1698)
_QC_FAILED_SNAPSHOT_NAME = "qc_failed_snapshot"
_QC_FAILED_SNAPSHOT = f"temp.{_QC_FAILED_SNAPSHOT_NAME}"
_FAILING_QC_FLAG = ' and qc_flag = "fail"'


class data_organiser:
    """
    *The `soxspipe` Data Organiser*

    **Key Arguments:**

    - ``log`` -- logger
    - ``rootDir`` -- the root directory of the data to process
    - ``vlt`` -- prepare the workspace using the standard vlt /data directory

    **Usage:**

    To setup your logger, settings and database connections, please use the ``fundamentals`` package (see tutorial here https://fundamentals.readthedocs.io/en/main/initialisation.html).

    To initiate a data_organiser object, use the following:

    ```python
    from soxspipe.commonutils import data_organiser
    do = data_organiser(
        log=log,
        rootDir="/path/to/workspace/root/"
    )
    do.prepare()
    ```
    """

    # ATTEMPTS TO OPEN AND CHECK THE DATABASE BEFORE IT IS REBUILT, AND SECONDS EACH ATTEMPT WAITS ON A LOCK
    _DB_OPEN_ATTEMPTS = 50
    _DB_BUSY_TIMEOUT_SECONDS = 300
    # MOST RESTORE-AND-REBUILD PASSES TO RUN WHILE RESTORED FAILURES KEEP RE-MATCHING DOWNSTREAM CALIBRATIONS
    _STATUS_RESTORE_MAX_PASSES = 10

    def __init__(self, log, rootDir, vlt=False, dbConnect=True):
        import codecs
        from os.path import expanduser

        self.vlt = vlt
        self.PAE = False
        log.debug("instantiating a new 'data_organiser' object")
        self.log = log
        # NAMES PINNED FOR REJOINED SETS LIVE ONLY ON THIS INSTANCE; THEY ARE LOST WHEN THE PROCESS EXITS
        self.pinnedSofNames = {}
        # THE SAME FOR THE SETS BUILT FROM A REJOINED SET: THEY KEEP THEIR NAMES, BUT THEIR FRAMES DO NOT CHANGE
        self.pinnedConsumerNames = {}
        # THE (SOF NAME, COUNT) OF EVERY X-SHOOTER GROUP ALREADY WARNED ABOUT, SO A SESSION WARNS ONCE (DY-2671)
        self.loggedSkippedGroups = set()
        # THE WARNINGS ABOUT NODDING TEMPLATES SPLIT BY EXPOSURE TIME ALREADY LOGGED, FOR THE SAME REASON (DY-2702)
        self.loggedNodSplits = set()
        # THE TEMP TABLE THE QC-RANGE QUERIES READ FAILING-QC SOFS FROM WHILE A REBUILD RESTORES STATUSES, ELSE None
        self.failedQcSnapshot = None
        self._reset_held_root_frames()

        # EXPAND HOME PATHS BEFORE DERIVING ANY WORKSPACE LOCATIONS
        rootDir = expanduser(rootDir)

        self.rootDir = rootDir
        self.rawDir = str(_validate_raw_directory(rootDir))
        self.miscDir = str(_validate_owned_path(Path(rootDir) / "misc", rootDir, "misc directory"))
        self.sessionsDir = str(_validate_owned_path(Path(rootDir) / "sessions", rootDir, "sessions directory"))

        if self.vlt:
            self.vltReduced = self.use_vlt_environment_folders()

        # SESSION ID PLACEHOLDER FILE
        self.sessionIdFile = str(
            _validate_owned_path(
                Path(self.sessionsDir) / ".sessionid",
                self.sessionsDir,
                "session ID path",
            )
        )
        exists = os.path.exists(self.sessionIdFile)
        if exists:
            with codecs.open(self.sessionIdFile, encoding="utf-8", mode="r") as readFile:
                sessionId = _validate_session_id(readFile.read())
                self.sessionPath = str(
                    _validate_owned_path(
                        Path(self.sessionsDir) / sessionId,
                        self.sessionsDir,
                        "session path",
                    )
                )
                self.sessionId = sessionId

        # DATABASE FILE
        self.rootDbPath = str(_validate_owned_path(Path(rootDir) / "soxspipe.db", rootDir, "database path"))
        # COPIES OF THE DATABASE KEPT WHENEVER IT IS REBUILT (NEVER PRUNED)
        self.dbBackupsDir = str(_validate_owned_path(Path(rootDir) / "backups", rootDir, "database backups directory"))
        # PATH OF THE BACKUP MADE BY THE MOST RECENT DATABASE REBUILD, IF ANY
        self.databaseBackupPath = None

        # RETURN HERE: add these to yaml file
        # A LIST OF FITS HEADER KEYWORDS LOOKUP KEYS. THESE KEYWORDS WILL BE LIFTED FROM ALL FITS FILES
        self.keyword_lookups = [
            "MJDOBS",
            "DATE_OBS",
            "SEQ_ARM",
            "DPR_CATG",
            "DPR_TECH",
            "DPR_TYPE",
            "PRO_CATG",
            "PRO_TECH",
            "PRO_TYPE",
            "EXPTIME",
            "WIN_BINX",
            "WIN_BINY",
            "DET_READ_SPEED",
            "SLIT_UVB",
            "SLIT_VIS",
            "SLIT_NIR",
            "LAMP1",
            "LAMP2",
            "LAMP3",
            "LAMP4",
            "LAMP5",
            "LAMP6",
            "LAMP7",
            "DET_READ_TYPE",
            "CONAD",
            "GAIN",
            "RON",
            "OBS_ID",
            "OBS_NAME",
            "NAXIS",
            "OBJECT",
            "TPL_ID",
            "INSTRUME",
            "ABSROT",
            "EXPTIME2",
            "TPL_NAME",
            "TPL_NEXP",
            "TPL_EXPNO",
            "ACFW_ID",
            "RA",
            "DEC",
            "DET",
            "SWSIM_NIR",
            "SWSIM_VIS",
            "SWSIM_UVB",
            "DET_SOFW_MODE",
            "PAR_ANG_END",
            "PAR_ANG_START",
            "AZ_ANG",
            "ALT_ANG",
            "SEEING_END",
            "SEEING_START",
            "AIRMASS_END",
            "AIRMASS_START",
            "TARG_NAME",
            "OB_TPL_NO",
            "OB_NTPL",
            "OB_START",
            "TPL_START",
            "NIR_TEMP_K",
            "VIS_TEMP_C",
            "CP_TEMP_C",
            "AFC1_POS1",
            "AFC1_POS2",
            "AFC2_POS1",
            "AFC2_POS2",
        ]

        # THE MINIMUM SET OF KEYWORD WE EVER WANT RETURNED
        # USED IN GROUPING RAW FRAMES
        # RETURN HERE: add these to yaml file
        self.rawFrameGroupKeywords = [
            "file",
            "eso seq arm",
            "eso dpr catg",
            "eso dpr type",
            "eso dpr tech",
            "eso pro catg",
            "eso pro tech",
            "eso pro type",
            "eso obs id",
            "eso obs name",
            "exptime",
            "binning",
            "rospeed",
            "slit",
            "slitmask",
            "lamp",
            "gain",
            "night start date",
            "night start mjd",
            "mjd-date",
            "mjd-obs",
            "date-obs",
            "object",
            "template",
            "instrume",
            "absrot",
            "eso tpl name",
            "eso tpl nexp",
            "eso tpl expno",
            "filter",
            "ra",
            "dec",
            "simulation",
            "filepath",
            "eso tel parang end",
            "eso tel parang start",
            "eso tel az",
            "eso tel alt",
            "eso tel ambi fwhm end",
            "eso tel ambi fwhm start",
            "eso tel airm end",
            "eso tel airm start",
            "eso obs targ name",
            "eso obs tplno",
            "eso obs ntpl",
            "eso tpl start",
            "eso obs start",
            "nir temp k",
            "vis temp c",
            "cp temp c",
            "afc1 pos1",
            "afc1 pos2",
            "afc2 pos1",
            "afc2 pos2",
        ]

        self.proKeywords = ["eso pro type", "eso pro tech", "eso pro catg"]

        # THESE ARE KEYS WE NEED TO FILTER ON, AND SO NEED TO CREATE ASTROPY TABLE INDEXES
        self.filterKeywords = [
            "eso seq arm",
            "eso dpr catg",
            "eso dpr tech",
            "eso dpr type",
            "eso pro catg",
            "eso pro tech",
            "eso pro type",
            "exptime",
            "rospeed",
            "slit",
            "slitmask",
            "gain",
            "binning",
            "night start mjd",
            "night start date",
            "instrume",
            "lamp",
            "template",
            "eso obs name",
            "eso obs id",
            "eso tpl name",
            "eso tpl nexp",
            "filter",
            "object",
        ]

        self.filterKeywordsExtras = [
            "mjd-obs",
            "nir temp k",
            "vis temp c",
            "cp temp c",
            "afc1 pos1",
            "afc1 pos2",
            "afc2 pos1",
            "afc2 pos2",
        ]

        self.productFilterKeywords = [
            "eso seq arm",
            "eso pro catg",
            "eso pro tech",
            "eso pro type",
        ]

        # THIS IS THE ORDER TO PROCESS THE FRAME TYPES
        self.reductionOrder = [
            "BIAS",
            "DARK",
            "LAMP,FMTCHK",
            "LAMP,ORDERDEF",
            "LAMP,DORDERDEF",
            "LAMP,QORDERDEF",
            "LAMP,FLAT",
            "FLAT,LAMP",
            "DOME,FLAT",
            "LAMP,DFLAT",
            "LAMP,QFLAT",
            "WAVE,LAMP",
            "LAMP,WAVE",
            "STD,FLUX",
            "STD",
            "STD,TELLURIC",
            "OBJECT",
            "OBJECT,ASYNC",
        ]

        # THIS IS THE ORDER THE RECIPES NEED TO BE RUN IN (MAKE SURE THE REDUCTION SCRIPT HAS RECIPES IN THE CORRECT ORDER)
        self.recipeOrder = [
            "mbias",
            "mdark",
            "disp_sol",
            "order_centres",
            "mflat",
            "spat_sol",
            "stare",
            "nod",
            "offset",
        ]

        exists = os.path.exists(self.rootDbPath)
        if exists and dbConnect:
            self.conn, reset = self._get_or_create_db_connection()
        else:
            self.conn = None

        return

    def prepare(self, refresh=False, report=True, *, _failedToOpen=False):
        """*Prepare the workspace for data reduction by generating all SOF files and reduction scripts.*

        **Key Arguments:**
        - ``refresh`` -- trigger a complete refresh the workspace during preparation (rebuild the database and do a
          complete prepare). The old database is first copied into `backups/` in the workspace root, its
          `quality_control` rows are restored into the rebuilt database, and so are the pass/fail statuses of every
          SOF that still holds the same frames (see `_restore_session_statuses`).
        - ``_failedToOpen`` -- private, set only by `_rebuild_database_that_failed_to_open`: keep a raw copy of the
          database instead of a SQLite snapshot.

        **Raises:**

        - `DatabasePreservationError` when ``refresh`` is set and the database cannot be copied into `backups/`.
          The database is then left in place and nothing is rebuilt.
        """
        self.log.debug("starting the ``prepare`` method")

        self._reset_held_root_frames()
        self._refuse_loose_frames_in_external_raw_folder()

        backupPath = None
        if refresh:
            # PRESERVE THE DATABASE BEFORE REMOVING IT; RAISES, LEAVING IT IN PLACE, IF IT CANNOT BE PRESERVED
            backupPath = self._preserve_database(failedToOpen=_failedToOpen)
            # THE AUTOMATIC-REBUILD ROUTE HAS ALREADY DELETED `self.conn`
            if getattr(self, "conn", None):
                self.conn.close()
            self.conn = None
            self._remove_database_files()
            # DELETE ALL ERROR LOG AND SOF FILES
            if False:
                for root, dirs, files in os.walk(os.path.abspath(self.rootDir)):
                    for file in files:
                        if file.endswith("ERROR.log") or file.endswith(".sof"):
                            os.remove(os.path.join(root, file))

        self._select_instrument()

        # TEST FITS FILES OR raw_frames DIRECT EXISTS
        fitsExist = self._fits_files_exist()
        # EXIST IF NO FITS FILES EXIST - SOME PROTECTION AGAINST MOVING USER FILES IF THEY MAKE A MISTAKE PREPARE A WORKSPACE IN THE WRONG LOCATION
        if fitsExist == False:
            print("There are no FITS files in this directory. Please add your data before running `soxspipe prep`")
            sys.exit()
            return

        # MK RAW FRAME DIRECTORY
        if not os.path.exists(self.rawDir):
            os.makedirs(self.rawDir)

        # TEST FOR SQLITE DATABASE - ADD IF MISSING
        self.conn, reset = self._get_or_create_db_connection()
        self._require_calibration_matches_table()
        # THE TEMPLATE HAS NO `interrupted_runs` TABLE, AND A WORKSPACE MADE BEFORE DY-2512 HAS NONE EITHER. A WORKSPACE
        # MADE BEFORE DY-2669 HAS NO UVB VIEWS, ONE MADE BEFORE DY-2684 HAS ARM VIEWS THAT DO NOT SORT BY `mjd-obs`, AND
        # ONE MADE BEFORE DY-2671 ASKS A COMPLETE TEMPLATE OF X-SHOOTER FRAMES
        with closing(self.conn.cursor()) as c:
            ensure_interrupted_runs_table(c)
            ensure_arm_views(c)
            ensure_raw_frames_valid_view(c)

        # MK SESSION DIRECTORY
        if not os.path.exists(self.sessionsDir):
            os.makedirs(self.sessionsDir)

        # A newly copied database contains only the template's base-session
        # objects.  Restore the empty schema objects for every session before
        # synchronising frames, since that synchronisation can consult the
        # current session's SOF map.
        if self.freshRun:
            self._restore_session_database_objects()

        # QUALITY-CONTROL ROWS EXIST ONLY IN THE DATABASE, SO BRING THEM BACK FROM THE BACKUP
        # BEFORE THE QC GUARDRAIL QUERIES BELOW RECOMPUTE PRODUCT STATUS FROM THEM
        if backupPath:
            self._restore_quality_control_history(backupPath)
            # BEFORE THE SOF BUILDS BELOW, WHOSE FIRST STEP DELETES THE STALE FILES THESE ROWS NAME (DY-2624)
            self._restore_stale_files_pending(backupPath)
            # THE PER-SESSION STATUSES ARE RESTORED AFTER THE SOF BUILDS BELOW (SEE `_restore_session_statuses`)

        self._print_prepare_header()

        self._sync_raw_frames()
        self._move_misc_files()

        # IF SESSION ID FILE DOES NOT EXIST, CREATE A NEW SESSION
        # OTHERWISE USE CURRENT SESSION
        self._select_session()

        self._write_reduced_readme(Path(self.rootDir) / "reduced")

        # BRING THE SESSION YAML UP TO DATE WITH THE CURRENT DEFAULTS BEFORE ANYTHING READS IT
        self._migrate_session_settings()

        # GET SETTINGS
        self._load_session_settings()

        # A REBUILD DEFERS THE RANGES UNTIL THE STATUSES ARE RESTORED (SEE `_restore_session_statuses`). THE QC ROWS ARE
        # RESTORED BY NOW BUT THE STATUSES ARE NOT, AND `product_frames` IS STILL EMPTY, SO THIS CALL COULD ONLY
        # RECOMPUTE THE FLAGS THAT A RESTORED `fail` NEEDS TO SEE UNCHANGED (DY-1698)
        if not backupPath:
            self._apply_qc_acceptable_ranges()

        self._flag_files_to_ignore()
        self._group_every_raw_frame()

        if backupPath:
            self._restore_session_statuses(backupPath)

        # AFTER THE RESTORE, SO A RESTORED ROW IS KEPT AND ONLY THE ROW OF A SOF THAT NO LONGER EXISTS GOES
        with closing(self.conn.cursor()) as c:
            prune_interrupted_runs(c)
            prune_recovered_pending(c)

        if report:
            self._print_prepare_report()

        self.log.debug("completed the ``prepare`` method")
        return

    def _write_reduced_readme(self, reducedDir: Path) -> None:
        """*write the README of a reduced-products folder when it is missing or differs from the packaged text*

        The text is a package resource that links to the product pages of the documentation. A README that matches it
        is not rewritten, so a new release's text reaches an old workspace, and an edit is replaced. A README that is
        a symbolic link, or anything else that is not a regular file, is left alone. A folder that cannot be written
        (a read-only VLT folder, say) logs a warning, and the caller carries on. A `reduced` link to an external VLT
        folder is written through on purpose.

        **Key Arguments:**

        - ``reducedDir`` -- the `reduced` folder to write the README into, which is skipped when it does not exist
        """
        readmePath = reducedDir / "README.md"
        if not reducedDir.is_dir():
            return
        if os.path.lexists(readmePath) and (readmePath.is_symlink() or not readmePath.is_file()):
            return

        resourcePath = Path(os.path.dirname(os.path.dirname(__file__))) / "resources" / REDUCED_README_RESOURCE
        try:
            if readmePath.is_file() and readmePath.read_bytes() == resourcePath.read_bytes():
                return
            shutil.copyfile(resourcePath, readmePath)
        except OSError as e:
            self.log.warning(f"could not write the README of the reduced folder `{readmePath}`: {e}")

    def _migrate_session_settings(self) -> None:
        """*bring the `soxspipe.yaml` of the active session up to date with the current default settings*

        Rewrites the values that equal a superseded default, deletes the settings that no release reads any more, and
        adds the keys that the instrument's default settings file has and the yaml lacks (see
        `settings_migration.migrate_session_settings`). A session without a yaml is
        left as it is, and so is one whose instrument is not known yet (a warning says so). A session that `prepare` has
        just created is already current, so nothing changes in it. A migration that fails logs a warning, and `prepare`
        carries on with the yaml as it is.
        """
        import yaml

        from .settings_migration import migrate_session_settings

        self.log.debug("starting the ``_migrate_session_settings`` method")

        yamlPath = Path(self.sessionPath) / "soxspipe.yaml"
        instrument = getattr(self, "instrument", None)
        if yamlPath.is_file() and instrument:
            try:
                migrate_session_settings(yamlPath, instrument, self.log)
            except (OSError, yaml.YAMLError, ValueError, TypeError) as error:
                self.log.warning(f"settings migration failed for `{yamlPath}`, the file is used as it is: {error}")
        elif yamlPath.is_file():
            self.log.warning(
                f"settings migration skipped for `{yamlPath}`: the instrument is not known, as no raw frame is indexed"
            )

        self.log.debug("completed the ``_migrate_session_settings`` method")
        return

    def _load_session_settings(self):
        """*load the settings file of the active session into `self.settings`*

        The settings decide how the SOF builds name some products (a nodding SOF that `reduce-as-stare` reduces as
        stare), so `prepare` and the session regroup load them before they group the frames.

        **Return:**

        - None

        **Usage:**

        ```python
        self._load_session_settings()
        ```
        """
        self.log.debug("starting the ``_load_session_settings`` method")

        su = tools(
            arguments={
                "<workspaceDirectory>": self.sessionPath,
                "settingsFile": self.sessionPath + "/soxspipe.yaml",
            },
            docString=False,
            logLevel="WARNING",
            options_first=False,
            projectName="soxspipe",
            createLogger=False,
            quitIfRunning=False,
        )
        arguments, self.settings, replacedLog, dbConn = su.setup()
        self.settings = settings_with_identifier(self.settings)

        self.log.debug("completed the ``_load_session_settings`` method")
        return

    def _select_session(self):
        import codecs

        if not os.path.exists(self.sessionIdFile):
            # `prepare` GROUPS THE FRAMES ITSELF, ONCE THE IGNORE FLAGS ARE SET
            self.sessionId = self.session_create(sessionId="base", regroup=False)
        else:
            with codecs.open(self.sessionIdFile, encoding="utf-8", mode="r") as readFile:
                sessionId = _validate_session_id(readFile.read())
            # SET THE ID AND PATH TOGETHER SO STATUS COLUMNS FOLLOW THE SESSION IN THE FILE
            self.sessionPath = str(
                _validate_owned_path(
                    Path(self.sessionsDir) / sessionId,
                    self.sessionsDir,
                    "session path",
                )
            )
            self.sessionId = sessionId
        return

    def _workspace_name(self):
        """*return the name of the workspace folder, resolved so that `prep .` names the folder and not the dot*"""
        resolvedRoot = Path(self.rootDir).resolve()
        return resolvedRoot.name or str(resolvedRoot)

    def _print_prepare_header(self):
        """*print the header that opens a `prep` run, followed by a blank line*"""
        header = f"PREPARING THE `{self._workspace_name()}` WORKSPACE FOR DATA-REDUCTION"
        print(f"{paint(header, HEADER_STYLE)}\n")

    def _print_prepare_report(self):
        """*print the report of a prepared workspace: what it holds, and the sets that cannot be reduced*"""
        header = f"THE `{self._workspace_name()}` WORKSPACE HAS BEEN PREPARED FOR DATA-REDUCTION"
        print(f"\n{paint(header, HEADER_STYLE)}\n")
        print("In this workspace you will find:\n")
        for entry in self._prepare_report_entries():
            print(f"   - {paint(f'`{entry.name}`', NAME_STYLE)}{entry.note}: {entry.description}")
        print()

        incompleteSets, blockingSets = self.get_incomplete_sets_report()
        print_incomplete_sets_report(incompleteSets, blockingSets)

        self.conn.close()
        return

    def _raw_link_note(self) -> str:
        """*return " (links to <absolute target>)" when the workspace `raw` entry is a symlink, else an empty string*"""
        rawPath = Path(self.rootDir) / "raw"
        if not rawPath.is_symlink():
            return ""
        return f" (links to {rawPath.resolve()})"

    def _prepare_report_entries(self) -> list[_ReportEntry]:
        """*return the lines of the workspace contents that the `prep` report lists*"""
        return [
            _ReportEntry("backups/", "copies of `soxspipe.db` kept each time the database is rebuilt"),
            _ReportEntry("misc/", "a lost-and-found archive of non-fits files"),
            _ReportEntry("qc/", "nested folders, ordered by date, containing quality-control plots and tables."),
            _ReportEntry("raw/", "nested folders, ordered by date, containing raw-frames.", self._raw_link_note()),
            _ReportEntry("sessions/", "directory of data-reduction sessions"),
            _ReportEntry("sof/", "the set-of-files (sof) files required for each reduction step"),
            _ReportEntry("soxspipe.db", "a sqlite database needed by the data-organiser, please do not delete"),
            _ReportEntry("reduced/", "nested folders, ordered by date, containing reduced data."),
        ]

    def _apply_qc_acceptable_ranges(self):
        """*apply this session's QC-acceptable-range settings to the QC rows and product statuses*"""
        with closing(self.conn.cursor()) as c:
            for sqlQuery, sqlParams in self._qc_acceptable_range_queries(failedSofsSource=self.failedQcSnapshot):
                c.execute(sqlQuery, sqlParams)
            self.conn.commit()

    def _qc_acceptable_range_queries(self, failedSofsSource=None):
        """*build the `(sql, params)` pairs that apply this session's QC-acceptable-range settings*

        Recipe names and QC-range keys come from the workspace YAML settings,
        so they are bound as `?` parameters rather than interpolated into the
        SQL text.

        **Key Arguments:**

        - ``failedSofsSource`` -- name of a table whose `sof` column lists the SOFs a failing QC row accounts for
          (see `_freeze_failed_qc_sofs`), or None to read the live `qc_flag` values

        **Return:**

        - a list of `(sqlQuery, sqlParams)` tuples, ready for `cursor.execute(sqlQuery, sqlParams)`
        """
        statusColumn = validate_sql_identifier(f"status_{self.sessionId}", "status column")
        if failedSofsSource:
            failedQcSofs = f"select sof from {failedSofsSource}"  # noqa: S608
        else:
            failedQcSofs = (
                'select sof_name from quality_control where qc_flag = "fail" '  # noqa: S608
                f"union {_SUB_QC_PARENT_SOFS.format(extra=_FAILING_QC_FLAG)}"
            )
        queries = [
            # ONLY A `fail` THAT A FAILING QC ROW ACCOUNTS FOR CAN BE A QC-RANGE FAILURE. THE RECIPE CONSTRUCTOR ALSO
            # WRITES `fail` WHEN A RECIPE STARTS, SO A RECIPE KILLED BEFORE `clean_up` (OR AN EXCEPTION AFTER
            # `report_output`) HOLDS `fail` WITH PASSING QC ROWS, AND MUST STAY `fail` (DY-1698)
            (
                f'update product_frames set {statusColumn} = "pass" '  # noqa: S608
                f'where {statusColumn} = "fail" and sof in ({failedQcSofs});',
                (),
            ),
            (
                "update quality_control set qc_value_min = null, qc_value_max = null, qc_flag = 'pass';",
                (),
            ),
        ]

        for k, v in self.settings.items():
            if k[:5] != "soxs-":
                continue
            recipe = k
            # EVERY ARM BLOCK OF THE RECIPE THAT HOLDS RANGES (`acq`, `uvb`, `vis`, `nir`), IN SETTINGS ORDER (DY-2698)
            armBlocks = [
                (armKey, block)
                for armKey, block in v.items()
                if isinstance(block, dict) and "qc-acceptable-ranges" in block
            ]
            for armKey, block in armBlocks:
                arm = armKey.upper()
                for qcKey, qcRange in block["qc-acceptable-ranges"].items():
                    qcName = qcKey.upper().replace("-", " ")
                    queries.append(
                        (
                            "update quality_control set qc_value_min = ?, qc_value_max = ? "
                            'where soxspipe_recipe = ? and sof_name like ? and qc_name = ?  and qc_order = "-1";',
                            (qcRange[0], qcRange[1], recipe, f"%{arm}%", qcName),
                        )
                    )
            if "qc-acceptable-ranges" in v:
                for kk, vv in v["qc-acceptable-ranges"].items():
                    qc_name = kk.upper().replace("-", " ")
                    qc_min = vv[0]
                    qc_max = vv[1]
                    queries.append(
                        (
                            "update quality_control set qc_value_min = ?, qc_value_max = ? "
                            'where soxspipe_recipe = ? and qc_name = ?  and qc_order = "-1";',
                            (qc_min, qc_max, recipe, qc_name),
                        )
                    )

        queries += [
            (
                'update quality_control set qc_flag = "pass" '
                "where CAST(qc_value as float) < qc_value_max and CAST(qc_value as float) > qc_value_min "
                'and qc_flag != "pass" and qc_order = "-1";',
                (),
            ),
            (
                'update quality_control set qc_flag = "fail" '
                "where (CAST(qc_value as float) > qc_value_max or CAST(qc_value as float) < qc_value_min) "
                'and qc_flag != "fail" and qc_order = "-1";',
                (),
            ),
            # A QC FAILURE MARKS ONLY THE CURRENT SESSION'S STATUS COLUMN (DY-272)
            (
                f'update product_frames set {statusColumn} = "fail" '  # noqa: S608
                'where sof in (select sof_name from quality_control where qc_flag = "fail") '
                f"""or sof in ({_SUB_QC_PARENT_SOFS.format(extra=_FAILING_QC_FLAG)});""",
                (),
            ),
        ]
        return queries

    def list_obs(self):
        """*list all observation names and IDs in the current workspace*"""
        import pandas as pd

        self.log.debug("starting the ``list_obs`` method")

        import pandas as pd

        query = 'select distinct "eso seq arm", "night start date", "night start mjd", "eso obs name","eso obs id" from raw_frame_sets where complete = 1 and recipe in ("nod_obj","stare_obj","offset_obj") and `eso dpr type` like "%OBJECT%" order by "mjd-obs" asc'
        obsDf = pd.read_sql(query, con=self.conn)

        if len(obsDf.index):
            from tabulate import tabulate

            print(f"THE CURRENT WORKSPACE CONTAINS {len(obsDf.index)} SCIENCE OBSERVATION BLOCKS:")
            print(tabulate(obsDf, headers="keys", tablefmt="pretty", showindex=False))

        self.log.debug("completed the ``list_obs`` method")
        return obsDf

    def list_sofs(self):
        """*list all science object SOF files in the current workspace*"""
        import pandas as pd

        self.log.debug("starting the ``list_sofs`` method")

        query = 'select distinct "eso seq arm", upper(replace("recipe", "_obj", "")) as "recipe", "night start date", round("mjd-obs",1) as "mjd-obs", "eso obs name","eso obs id", "slit", "sof" from raw_frame_sets where complete = 1 and recipe in ("nod_obj","stare_obj","offset_obj") and `eso dpr type` like "%OBJECT%" order by "mjd-obs" asc'
        sofDf = pd.read_sql(query, con=self.conn)

        if len(sofDf.index):
            from tabulate import tabulate

            print(f"# THE CURRENT WORKSPACE CONTAINS {len(sofDf.index)} SCIENCE SOF FILES:\n")
            print(tabulate(sofDf, headers="keys", tablefmt="pretty", showindex=False))
            print()

        self.log.debug("completed the ``list_sofs`` method")
        return sofDf

    def list_raw(self, sofFile):
        """*list the all the raw frames associated with a given science object SOF file*"""
        import pandas as pd

        self.log.debug("starting the ``list_raw`` method")

        sqlQuery = "select sof from product_frames where sof = :sofFile and complete = 1"

        # `sofFile` IS ALREADY BOUND ABOVE AS A NAMED PARAMETER. THE LOOP AND
        # THE LINE BELOW ONLY RE-WRAP THE `sqlQuery` TEXT AROUND ITSELF --
        # NO NEW EXTERNAL VALUE EVER RE-ENTERS THE STRING -- SO NEITHER LINE
        # IS AN INJECTION VECTOR, DESPITE THE F-STRING/SQL-KEYWORD SHAPE.
        for _ in range(4):  # Recursively query up to 5 times
            sqlQuery = f"SELECT distinct sof FROM product_frames WHERE file IN (SELECT file FROM sof_map_base WHERE sof in ({sqlQuery})) or sof in ({sqlQuery})"  # noqa: S608

        sqlQuery = (
            f"SELECT * from sof_map WHERE sof in ({sqlQuery}) and filepath "  # noqa: S608
            "like '%./raw/%' order by sof"
        )

        table = pd.read_sql(sqlQuery, con=self.conn, params={"sofFile": sofFile})

        filepaths = table["filepath"].tolist()

        self.log.debug("completed the ``list_raw`` method")
        return list(set(filepaths)), table

    def _sync_raw_frames(self, skipSqlSync=False):
        """*sync the raw frames between the project folder and the database*

        **Key Arguments:**

        - ``skipSqlSync`` -- skip the SQL db sync (used only in secondary clean-up scan)

        **Return:**

        - None

        **Usage:**

        ```python
        from soxspipe.commonutils import data_organiser
        do = data_organiser(
            log=log,
            rootDir="/path/to/root/folder/"
        )
        do._sync_raw_frames()
        ```
        """
        self.log.debug("starting the ``_sync_raw_frames`` method")

        self._delete_superseded_frames()

        # A FRAME THAT A PASS CANNOT FILE STAYS IN THE ROOT, SO EACH LATER WINDOW LEAVES OUT THE ENTRIES ALREADY
        # EXAMINED; OTHERWISE MORE STUCK FRAMES THAN ONE WINDOW WOULD FILL EVERY WINDOW FOR EVER (DY-2270)
        # THE WINDOW IS READ AT RUN TIME, SO A TEST CAN PATCH IT
        limit = ROOT_SCAN_WINDOW
        examinedNames = frozenset()
        passCount = 0
        while True:
            # THIS LISTING AND THE ONE IN `_create_directory_table` SHARE `_fits_entries`, THE SKIP SET AND THE LIMIT,
            # SO THEY NAME THE SAME WINDOW; ONE PROCESS RUNS PER WORKSPACE, SO THE ROOT DOES NOT CHANGE BETWEEN THEM
            windowNames = [entry.name for entry in _fits_entries(self.rootDir, examinedNames)][:limit]
            if not windowNames:
                break
            # GENERATE AN ASTROPY TABLE OF FITS FRAMES WITH ALL INDEXES NEEDED
            rawFrames, fitsPaths, remainingFiles = self._create_directory_table(
                pathToDirectory=self.rootDir,
                filterKeys=self.filterKeywords,
                limit=limit,
                skipNames=examinedNames,
            )
            if not fitsPaths:
                break
            examinedNames = examinedNames | frozenset(windowNames)
            passCount += 1

            if remainingFiles:
                if passCount > 1:
                    erase_previous_line()
                print(remainingFiles, "FITS files remaining to be indexed")

            self._file_root_window(rawFrames)
            if not remainingFiles:
                break

        if passCount > 1:
            self._warn_of_frames_left_in_root()

        if not skipSqlSync:
            self._sync_sql_table_to_directory(self.rawDir, "raw_frames", recursive=False)

        self.log.debug("completed the ``_sync_raw_frames`` method")
        return

    def _file_root_window(self, rawFrames: "pd.DataFrame") -> None:
        """*index the new frames of one window of the workspace root and file them into their dated folders*

        **Key Arguments:**

        - ``rawFrames`` -- the table `_create_directory_table` built for the window
        """
        # SPLIT INTO RAW, REDUCED PIXELS, REDUCED TABLES
        rawFrames = self._populate_raw_frames_extra_columns(rawFrames)

        if len(rawFrames.index):
            mask = rawFrames["filepath"].isnull()
            rawFrames.loc[mask, "filepath"] = (
                "./raw/" + rawFrames.loc[mask, "mjd-date"] + "/" + rawFrames.loc[mask, "file"]
            )
            rawFrames = self._without_known_frames(rawFrames)

        # ADD THE NEWLY FOUND FRAMES TO THE DATABASE
        rawFrames = self._without_overwriting_frames(self._without_unsafe_frames(rawFrames))
        if len(rawFrames.index):
            self._index_and_move_frames(rawFrames)

    def _without_known_frames(self, rawFrames: "pd.DataFrame") -> "pd.DataFrame":
        """*delete the root entries of frames ``raw_frames`` already holds, and drop them from the table*

        **Key Arguments:**

        - ``rawFrames`` -- the new frames of one window, with ``file`` and ``eso dpr tech`` columns

        **Return:**

        - ``rawFrames`` -- the frames not yet in ``raw_frames``
        """
        import pandas as pd

        knownRawFrames = pd.read_sql("SELECT * FROM raw_frames", con=self.conn)
        # FIND AND REMOVE DUPLICATE FILES
        matchedFiles = pd.merge(
            rawFrames,
            knownRawFrames,
            on=["file", "eso dpr tech"],
            how="inner",
        )
        if not len(matchedFiles.index):
            return rawFrames
        for file in matchedFiles["file"]:
            self._remove_workspace_entry(file)
        # FIND RECORDS IN THE FILE SYSTEM NOT YET IN THE DATABASE
        return rawFrames[
            ~rawFrames.set_index(["file", "eso dpr tech"]).index.isin(
                knownRawFrames.set_index(["file", "eso dpr tech"]).index
            )
        ]

    def _index_and_move_frames(self, rawFrames: "pd.DataFrame") -> None:
        """*add the frames to ``raw_frames`` and move each root frame into its dated folder*

        A root link to a dated raw-archive frame that is not where its ``filepath`` files it has its new row deleted,
        and every root link is unlinked.

        **Key Arguments:**

        - ``rawFrames`` -- the frames that passed the safety and overwrite filters
        """
        # NOW MAKE FILEPATHS RELATIVE TO THE rawDir
        rawFrames.replace(["--", -99.99], None).to_sql("raw_frames", con=self.conn, index=False, if_exists="append")

        # MOVE THE FILES TO THE CORRECT LOCATION
        databaseDeletes = []
        filepaths = rawFrames["filepath"]
        filenames = rawFrames["file"]
        dprTechs = rawFrames["eso dpr tech"]
        for filepath, filename, dprTech in zip(filepaths, filenames, dprTechs, strict=True):
            # `filepath` IS STORED RELATIVE TO THE WORKSPACE, SO FILE-SYSTEM CALLS BUILD IT FROM rootDir
            destination = path_under_root(filepath, self.rootDir)
            source = path_under_root(filename, self.rootDir)
            if not os.path.exists(source):
                continue
            realSource = os.path.realpath(source)
            realDest = os.path.realpath(destination)
            if self._is_dated_raw_frame(realSource) and realSource != realDest:
                # FILE NOT WHERE THEY SHOULD BE - DELETE FROM DATABASE
                databaseDeletes.append((filepath, filename, dprTech))
            elif self._would_move(source, destination):
                self._move_root_frame_unless_taken(destination, realSource, realDest, filename, filepath)
            if os.path.islink(source):
                self._remove_workspace_entry(filename)

        if len(databaseDeletes):
            # THE STORED FILEPATH, WITH THE KEY OF THE ROW JUST INSERTED, SO NO OTHER FRAME'S ROW IS DELETED
            # `IS ?` ALSO MATCHES A NULL TECH, WHICH `= ?` NEVER DOES
            c = self.conn.cursor()
            c.executemany(
                'delete from raw_frames where filepath = ? and file = ? and "eso dpr tech" is ?;',
                databaseDeletes,
            )
            c.close()

    def _warn_of_frames_left_in_root(self) -> None:
        """*warn once, after a sync of more than one window, about the FITS frames it left in the workspace root*"""
        leftCount = len(_fits_entries(self.rootDir))
        if leftCount:
            self.log.warning(
                f"{leftCount} FITS frames could not be filed and are left in the workspace root `{self.rootDir}`"
            )

    def _without_unsafe_frames(self, rawFrames):
        """*drop the frames that filing would move or write outside the workspace*

        A frame is skipped, with a warning, when its destination folder resolves outside the workspace and outside
        the validated raw directory (a dated folder that is a link to another place), or when the root entry
        resolves outside the workspace and is not a dated frame under the validated raw directory. A link to such
        a dated frame, as in an external raw archive, is left in place and handled by the caller.

        **Key Arguments:**

        - ``rawFrames`` -- the newly found frames, with ``file`` and ``filepath`` columns

        **Return:**

        - ``rawFrames`` -- the frames that are safe to file
        """
        keep = []
        for p, n in zip(rawFrames["filepath"], rawFrames["file"], strict=True):
            source = path_under_root(n, self.rootDir)
            realSource = os.path.realpath(source)
            destinationFolder = os.path.dirname(path_under_root(p, self.rootDir))
            reason = None
            if not (self._is_inside_workspace(destinationFolder) or self._is_inside_raw_directory(destinationFolder)):
                reason = f"its destination folder `{destinationFolder}` is outside the workspace"
            elif (
                os.path.exists(source)
                and not self._is_inside_workspace(realSource)
                and not self._is_dated_raw_frame(realSource)
            ):
                reason = f"it resolves to `{realSource}`, outside the workspace"
            if reason:
                self.log.warning(f"not filing `{n}`: {reason}")
            keep.append(reason is None)
        return rawFrames.loc[keep]

    def _would_move(self, source: str, destination: str) -> bool:
        """*return True when filing a root entry means moving a file onto a different path*

        **Key Arguments:**

        - ``source`` -- the entry in the workspace root
        - ``destination`` -- where the frame belongs in ``raw/<date>/``

        **Return:**

        - ``isMove`` -- True when the source exists, is not already a frame in a dated raw folder, and does not
          resolve to the destination
        """
        if not os.path.exists(source):
            return False
        realSource = os.path.realpath(source)
        return not self._is_dated_raw_frame(realSource) and realSource != os.path.realpath(destination)

    def _reset_held_root_frames(self) -> None:
        """*forget the root frames held back by an earlier `prepare`*

        ``heldRootFrames`` holds the file names of the root frames that `prepare` left in the workspace root because
        their ``raw/<date>/`` destination is taken. The sweep of unfiled root files skips them (DY-2262).
        """
        self.heldRootFrames = set()

    def _move_root_frame_unless_taken(
        self, destination: str, realSource: str, realDest: str, name: str, filepath: str
    ) -> None:
        """*move a root frame to its dated folder, unless a file or link has taken the place since the filter ran*

        The destination is checked again here, as a link and as its resolved target, so a dangling link that appeared
        after `_without_overwriting_frames` is not written through. A taken destination holds the frame and removes
        the ``raw_frames`` row that was just added for it.

        **Key Arguments:**

        - ``destination`` -- where the frame belongs, as a path under the workspace
        - ``realSource`` -- the resolved path of the root frame
        - ``realDest`` -- the resolved destination
        - ``name`` -- the frame's path relative to the workspace root
        - ``filepath`` -- the ``filepath`` stored for the frame in ``raw_frames``
        """
        if os.path.lexists(destination) or os.path.lexists(realDest):
            self._hold_root_frame(name, realDest)
            self.conn.execute(
                "DELETE FROM raw_frames WHERE rowid = "
                "(SELECT max(rowid) FROM raw_frames WHERE filepath = ? AND file = ?)",
                (filepath, name),
            )
            return
        # A FILE CAN STILL APPEAR BETWEEN THE CHECK ABOVE AND THE MOVE, AND THE MOVE THEN REPLACES IT. THIS WINDOW IS
        # ACCEPTED: THE ARCHIVE IS OFTEN ON ANOTHER VOLUME, SO `os.link` IS NOT AN OPTION, AND SOXSPIPE SUPPORTS ONE
        # PROCESS PER WORKSPACE (DY-1129)
        # THE DATED FOLDER IS MADE ONLY NOW, SO A FRAME THAT IS NOT MOVED LEAVES NO EMPTY FOLDER BEHIND (DY-2278)
        os.makedirs(os.path.dirname(destination), exist_ok=True)
        shutil.move(realSource, realDest)

    def _hold_root_frame(self, name: str, takenPath: str) -> None:
        """*leave a root frame where it is, because its destination is taken, and say so*

        The file name goes in ``heldRootFrames``, so the sweep of unfiled root files leaves the frame in the workspace
        root. The warning comes once per `prepare`, and every later `prep` finds the frame, and warns, again.

        **Key Arguments:**

        - ``name`` -- the frame's path relative to the workspace root
        - ``takenPath`` -- the resolved destination that already exists
        """
        source = path_under_root(name, self.rootDir)
        # A SECOND SCAN OF THE SAME `prepare` FINDS THE FRAME AGAIN; WARN ONCE PER `prepare`
        if os.path.basename(source) in self.heldRootFrames:
            return
        self.heldRootFrames.add(os.path.basename(source))
        self.log.warning(f"not filing `{source}`: `{takenPath}` already exists and a move would replace it")

    def _without_overwriting_frames(self, rawFrames: "pd.DataFrame") -> "pd.DataFrame":
        """*drop the frames whose filing would replace a file that already sits at the destination*

        A root frame is filed into ``raw/<date>/`` with a move, and a move replaces an existing file without a
        word. In a VLT workspace ``raw/`` is the external archive, so the replaced file could be an archive frame.
        A frame whose destination is taken is held (see `_hold_root_frame`): it is skipped with a warning that names
        both paths, and neither file is touched. Dropping it here also keeps it out of ``raw_frames``, so no row
        points at the file that holds the place of the frame.

        **Key Arguments:**

        - ``rawFrames`` -- the newly found frames, with ``file`` and ``filepath`` columns

        **Return:**

        - ``rawFrames`` -- the frames whose destination is free, or that are already in place
        """
        keep = []
        for p, n in zip(rawFrames["filepath"], rawFrames["file"], strict=True):
            destination = path_under_root(p, self.rootDir)
            isTaken = self._would_move(path_under_root(n, self.rootDir), destination) and os.path.lexists(destination)
            if isTaken:
                self._hold_root_frame(n, os.path.realpath(destination))
            keep.append(not isTaken)
        return rawFrames.loc[keep]

    def _is_inside_raw_directory(self, path):
        """*return True when the path resolves to a place inside the validated raw directory*

        **Key Arguments:**

        - ``path`` -- the path to check. It need not exist yet

        **Return:**

        - ``isInside`` -- True when the resolved path lies at or below ``rawDir``
        """
        try:
            _validate_owned_path(path, self.rawDir, "raw path")
        except _UnsafePathError:
            return False
        return True

    def _is_dated_raw_frame(self, realPath):
        """*return True when a resolved path is a frame in a dated folder of the validated raw directory*

        **Key Arguments:**

        - ``realPath`` -- the resolved path of a frame

        **Return:**

        - ``isDated`` -- True for ``<rawDir>/<YYYY-MM-DD>/...``
        """
        import re

        try:
            relativePath = Path(realPath).relative_to(Path(self.rawDir))
        except ValueError:
            return False
        return len(relativePath.parts) > 1 and re.fullmatch(r"\d{4}-\d{2}-\d{2}", relativePath.parts[0]) is not None

    def _is_inside_workspace(self, path):
        """*return True when the path resolves to a place inside the workspace*

        **Key Arguments:**

        - ``path`` -- the path to check. It need not exist yet

        **Return:**

        - ``isInside`` -- True when the resolved path lies at or below ``rootDir``
        """
        try:
            _validate_owned_path(path, self.rootDir, "workspace path")
        except _UnsafePathError:
            return False
        return True

    def _remove_workspace_entry(self, name):
        """*delete one file, or one link, that sits in the workspace*

        A link is unlinked and its target is never touched. A file is deleted only when its folder lies inside the
        workspace, so a ``..`` name from a link into an external folder cannot reach beyond it.

        **Key Arguments:**

        - ``name`` -- the path of the entry, relative to the workspace

        **Return:**

        - None
        """
        entry = path_under_root(name, self.rootDir)
        if not self._is_inside_workspace(os.path.dirname(entry)):
            self.log.warning(f"not deleting `{entry}`: it is outside the workspace")
            return
        try:
            os.remove(entry)
        except OSError as error:
            self.log.debug(f"_remove_workspace_entry: could not delete `{entry}`, continuing: {error}")
        return

    def _delete_superseded_frames(self):
        """*delete each uncompressed frame whose compressed `.fits.Z` twin is in the workspace*

        When ``X.fits`` and ``X.fits.Z`` hold the same frame, the compressed file is kept. Twins pair within one
        directory, and a frame at the workspace root also pairs with an ``X.fits.Z`` anywhere in the ``raw/``
        tree, where `prep` has already moved it. Frames in different ``raw/`` night folders never pair. Only
        regular files on disk count as twins, so a database row or a dangling link never condemns a frame. An
        uncompressed frame that is itself indexed in ``raw_frames`` is never deleted, and nothing outside the
        workspace is touched: a symlink is unlinked, never followed.

        **Return:**

        - None
        """
        self.log.debug("starting the ``_delete_superseded_frames`` method")

        indexedNames = set()
        if self.conn is not None:
            indexedNames = {row[0] for row in self.conn.execute("SELECT file FROM raw_frames")}

        framesByDirectory = {self.rootDir: [entry.name for entry in os.scandir(self.rootDir) if entry.is_file()]}
        if os.path.isdir(self.rawDir):
            # os.walk FOLLOWS A SYMLINKED raw/ ITSELF (VLT MODE) BUT NO LINK BELOW IT; THE OWNERSHIP CHECK
            # BELOW KEEPS DELETES INSIDE THE WORKSPACE, SO THE VLT RAW FOLDER KEEPS ITS FRAMES
            for directory, _, files in os.walk(self.rawDir):
                framesByDirectory[directory] = [f for f in files if os.path.isfile(os.path.join(directory, f))]
        compressedInRaw = {
            name for directory, names in framesByDirectory.items() if directory != self.rootDir for name in names
        }

        for directory in sorted(framesByDirectory):
            names = sorted(n for n in framesByDirectory[directory] if is_fits_frame(n))
            present = compressedInRaw if directory == self.rootDir else ()
            for name in sorted(superseded_frame_names(names, present=present) - indexedNames):
                self._delete_superseded_frame(os.path.join(directory, name))

        self.log.debug("completed the ``_delete_superseded_frames`` method")
        return

    def _delete_superseded_frame(self, filepath):
        """*delete one superseded uncompressed frame, if its directory lies inside the workspace*

        **Key Arguments:**

        - ``filepath`` -- the uncompressed frame to delete

        **Return:**

        - None
        """
        try:
            _validate_owned_path(os.path.dirname(filepath), self.rootDir, "superseded frame")
        except _UnsafePathError as error:
            self.log.warning(f"not deleting `{filepath}`: {error}")
            return
        self.log.info(f"deleting `{filepath}`: its compressed twin is kept")
        try:
            os.remove(filepath)
        except OSError as error:
            self.log.warning(f"could not delete `{filepath}`, its twin may also be indexed: {error}")
        return

    def _create_directory_table(
        self, pathToDirectory, filterKeys, limit=ROOT_SCAN_WINDOW, skipNames: frozenset[str] = frozenset()
    ):
        """*create an astropy table based on the contents of a directory*

        **Key Arguments:**

        - `log` -- logger
        - `pathToDirectory` -- path to the directory containing the FITS frames
        - `filterKeys` -- these are the keywords we want to filter on later
        - `limit` -- maximum number of files to process in one go (to avoid memory issues)
        - `skipNames` -- names of directory entries to leave out, such as those an earlier window already examined

        **Return**

        - `rawFrames` -- the primary dataframe table listing all FITS files in the directory (including indexes on `filterKeys` columns)
        - `fitsPaths` -- a simple list of all FITS file paths
        - `remainingFiles` -- number of files outside `skipNames` that the limit left out of the table

        **Usage:**

        ```python
        # GENERATE AN ASTROPY TABLES OF FITS FRAMES WITH ALL INDEXES NEEDED
        rawFrames, fitsPaths, remainingFiles = _create_directory_table(
            log=log,
            pathToDirectory="/my/directory/path",
            keys=["file","mjd-obs", "exptime","cdelt1", "cdelt2"],
            filterKeys=["mjd-obs","exptime"]
        )
        ```
        """
        self.log.debug("starting the ``_create_directory_table`` function")

        import pandas as pd

        from soxspipe.commonutils import keyword_lookup
        from soxspipe.commonutils.fits_headers import HeaderImageFileCollection as ImageFileCollection

        # GENERATE A LIST OF FITS FILE PATHS
        entries = _fits_entries(pathToDirectory, skipNames)
        remainingFiles = max(0, len(entries) - limit)
        fitsPaths = [_fits_entry_path(entry, pathToDirectory) for entry in entries[:limit]]
        fitsNames = [entry.name for entry in entries[:limit]]

        recursive = False

        if len(fitsPaths) == 0:
            return None, None, None

        # INSTRUMENT CHECK
        if recursive:
            allFrames = ImageFileCollection(filenames=fitsPaths[:3], keywords=["instrume"])
        else:
            allFrames = ImageFileCollection(location=pathToDirectory, filenames=fitsNames[:3], keywords=["instrume"])

        tmpTable = allFrames.summary
        tmpTable["instrume"].fill_value = "--"
        instrument = tmpTable["instrume"].filled()
        instrument = list(set(instrument))
        if "--" in instrument:
            instrument.remove("--")

        # SHOOT AND XSHOOTER ARE ONE INSTRUMENT, SO ONLY A MIX OF SOXS AND X-SHOOTER FRAMES IS REFUSED
        instrument = list({instrument_identifier(rawValue) for rawValue in instrument})

        if len(instrument) > 1:
            self.log.error(
                "The directory contains data from a mix of instruments. Please only provide data from either SOXS or XSH"
            )
            raise AssertionError
        self.instrument = instrument[0]

        self._select_instrument(inst=self.instrument)

        if remainingFiles < 1:
            print(f"The instrument has been set to '{self.instrument.upper()}'")

        # KEYWORD LOOKUP OBJECT - LOOKUP KEYWORD FROM DICTIONARY IN RESOURCES
        # FOLDER
        self.kw = keyword_lookup(log=self.log, instrument=self.instrument).get
        self.keywords = ["file", *_harvest_keyword_columns(self.kw, self.keyword_lookups, self.log)]

        # TOP-LEVEL COLLECTION
        if recursive:
            allFrames = ImageFileCollection(filenames=fitsPaths, keywords=self.keywords)
            rawFrames = allFrames.summary
        else:
            # Split fitsNames into batches of 100
            batch_size = 1000
            batches = [fitsPaths[i : i + batch_size] for i in range(0, len(fitsPaths), batch_size)]

            from fundamentals import fmultiprocess

            results = fmultiprocess(
                log=self.log,
                function=_harvest_fits_headers,
                inputArray=batches,
                poolSize=False,
                timeout=300,
                pathToDirectory=pathToDirectory,
                keywords=self.keywords,
                filterKeys=filterKeys,
                instrument=self.instrument,
                kw=self.kw,
                turnOffMP=False,
                progressBar=True,
            )
            rawFrames = pd.concat(results)

        # # FIX BOUNDARY GROUP FILES -- MOVE TO NEXT DAY SO THEY GET COMBINED WITH THE REST OF THEIR GROUP
        # # E.G. UVB BIASES TAKEN ACROSS THE BOUNDARY BETWEEN 2 NIGHTS
        # # FIRST FIND END OF NIGHT DATA - AND PUSH TO THE NEXT DAY
        # mask = rawFrames["boundary"] > 0.96
        # filteredDf = rawFrames.loc[mask].copy()
        # filteredDf["night start mjd"] = filteredDf["night start mjd"] + 1
        # mask = filteredDf["eso dpr type"].isin(["LAMP,DFLAT", "LAMP,QFLAT"])
        # filteredDf.loc[mask, "eso dpr type"] = "LAMP,FLAT"
        # # NOW FIND START OF NIGHT DATA
        # mask = rawFrames["boundary"] < 0.04
        # filteredDf2 = rawFrames.loc[mask].copy()
        # mask = filteredDf2["eso dpr type"].isin(["LAMP,DFLAT", "LAMP,QFLAT"])
        # filteredDf2.loc[mask, "eso dpr type"] = "LAMP,FLAT"

        # # NOW FIND MATCHES BETWEEN 2 DATASETS
        # theseKeys = [
        #     "eso seq arm",
        #     "eso dpr catg",
        #     "eso dpr tech",
        #     "eso dpr type",
        #     "eso pro catg",
        #     "eso pro tech",
        #     "eso pro type",
        #     "night start mjd",
        # ]
        # matched = pd.merge(filteredDf, filteredDf2, on=theseKeys)
        # boundaryFiles = np.unique(matched["file_x"].values)
        # mask = rawFrames["file"].isin(boundaryFiles)
        # rawFrames.loc[mask, "night start mjd"] += 1

        # rawFrames["night start date"] = Time(rawFrames["night start mjd"], format="mjd").to_value("iso", subfmt="date")

        self.log.debug("completed the ``_create_directory_table`` function")
        return rawFrames, fitsPaths, remainingFiles

    def _sync_sql_table_to_directory(self, directory, tableName, recursive=False):
        """*sync sql table content to files in a directory (add and delete from table as appropriate)*

        **Key Arguments:**

        - ``directory`` -- the directory of fits file to inspect.
        - ``tableName`` -- the sqlite table to sync.
        - ``recursive`` -- recursively dig into the directory to find FITS files? Default *False*.

        **Return:**

        - None

        **Usage:**

        ```python
        do._sync_sql_table_to_directory('/raw/directory/', 'raw_frames', recursive=False)
        ```
        """
        self.log.debug("starting the ``_sync_sql_table_to_directory`` method")

        import shutil

        if tableName != "raw_frames":
            raise ValueError("Only the raw_frames table can be synchronized")
        # THE EQUALITY CHECK ABOVE ALREADY RESTRICTS `tableName` TO THE SINGLE
        # LITERAL "raw_frames"; THIS ADDS THE SAME GRAMMAR CHECK USED FOR EVERY
        # OTHER INTERPOLATED IDENTIFIER IN THIS FILE, FOR CONSISTENCY.
        tableName = validate_sql_identifier(tableName, "table name")

        # GENERATE A LIST OF FITS FILE PATHS IN RAW DIR
        from fundamentals.files import recursive_directory_listing

        fitsPaths = recursive_directory_listing(
            log=self.log,
            baseFolderPath=directory,
            whatToList="files",  # all | files | dirs
        )

        c = self.conn.cursor()

        sqlQuery = f"select filepath from {tableName};"  # noqa: S608
        c.execute(sqlQuery)

        # NORMALIZE DATABASE PATHS BEFORE COMPARING THEM WITH THE ABSOLUTE LISTING.
        dbFiles = [r[0].replace("//", "/") for r in c.fetchall()]
        normalizedDbFiles = {
            filePath: str(
                self._validate_database_filepath(
                    Path(filePath) if os.path.isabs(filePath) else Path(self.rootDir) / filePath
                )
            )
            for filePath in dbFiles
        }
        absoluteDbFiles = set(normalizedDbFiles.values())

        # DELETED FILES
        filesNotInDB = list(set(fitsPaths) - absoluteDbFiles)
        filesNotInFS = [
            filePath for filePath, normalizedPath in normalizedDbFiles.items() if normalizedPath not in fitsPaths
        ]
        if len(filesNotInFS):
            placeholders = ", ".join("?" for _ in filesNotInFS)
            sqlQuery = f"delete from {tableName} where filepath in ({placeholders});"  # noqa: S608
            c.execute(sqlQuery, filesNotInFS)
            self._delete_sof_map_rows_of_frames(c, filesNotInFS, placeholders)

        if len(filesNotInDB):
            for f in filesNotInDB:
                # GET THE EXTENSION (WITH DOT PREFIX)
                basename = os.path.basename(f)
                if not is_fits_frame(basename):
                    pass
                elif self.rootDir in f or directory in f:
                    exists = os.path.exists(os.path.abspath(self.rootDir) + "/" + basename)
                    if not exists:
                        os.symlink(
                            os.path.realpath(f),
                            os.path.abspath(self.rootDir) + "/" + basename,
                        )
                else:
                    shutil.move(self.rootDir + "/" + f, self.rootDir)
            self._sync_raw_frames(skipSqlSync=True)

        c.close()

        self.log.debug("completed the ``_sync_sql_table_to_directory`` method")
        return

    def _delete_sof_map_rows_of_frames(self, cursor, filepaths, placeholders):
        """*delete from the current session's SOF map every set that uses one of the frames*

        Nothing is deleted when no session exists yet (a first `prepare`) or the session has no SOF map table (a
        stale `.sessionid` that names a session directory that is gone).

        **Key Arguments:**

        - ``cursor`` -- cursor of the workspace database
        - ``filepaths`` -- the ``filepath`` values of the frames that are gone
        - ``placeholders`` -- the ``?`` list that matches ``filepaths``
        """
        if not hasattr(self, "sessionId"):
            return
        sessionId = _validate_session_id(self.sessionId)
        sofTableName = validate_sql_identifier(f"sof_map_{sessionId}", "sof map table name")
        hasTable = cursor.execute(
            "select 1 from sqlite_master where type = 'table' and name = ?", (sofTableName,)
        ).fetchone()
        if not hasTable:
            self.log.debug(f"_delete_sof_map_rows_of_frames: no `{sofTableName}` table, so no SOF map to clean")
            return
        sqlQuery = (
            f"delete from {sofTableName} "  # noqa: S608
            f"where sof in (select sof from {sofTableName} where filepath in ({placeholders}));"
        )
        cursor.execute(sqlQuery, filepaths)

    def _validate_database_filepath(self, path):
        """*return a resolved `raw_frames` path, which must sit in the workspace or in its validated raw directory*"""
        try:
            return _validate_owned_path(path, self.rootDir, "database filepath")
        except _UnsafePathError:
            return _validate_owned_path(path, self.rawDir, "database filepath")

    def _add_simulation_flag(self, filteredFrames: "pd.DataFrame") -> "pd.DataFrame":
        """*return the frames with their `simulation` flag set (SOXS)*

        VIS and UVB frames are simulated when the slit-wheel software simulation keyword of their arm reads `T`. A NIR
        frame is simulated when the detector software mode (`ESO DET SOFW MODE`) is not `NORMAL`, or when the NIR
        slit-wheel software simulation (`ESO INS NISE SWSIM`) reads `T` and the frame needs the slit. A bias or dark
        never needs the slit, so the slit wheel cannot make one simulated (DY-2394). The exception is a NIR dark with a
        DIT of `NIR_LIGHT_BAND_MIN_DIT_SECONDS` or longer: it is flagged and named in a warning (DY-2714).

        **Key Arguments:**

        - ``filteredFrames`` -- the frames, with the SWSIM and software-mode columns as the header harvest fills them

        **Return:**

        - ``frames`` -- a copy of the frames with the `simulation` column set to 0 or 1
        """
        frames = filteredFrames.copy()
        for arm in ("NIR", "VIS", "UVB"):
            isArm = frames["eso seq arm"] == arm
            frames.loc[isArm, "simulation"] = frames.loc[isArm, self.kw(f"SWSIM_{arm}").lower()]
        frames.loc[(frames["simulation"] == HARVEST_FILL_TEXT), "simulation"] = 0
        frames.loc[(frames["simulation"] == HARVEST_FILL_NUMBER), "simulation"] = 0
        frames.loc[(frames["simulation"] == "T"), "simulation"] = 1

        isNir = frames["eso seq arm"] == "NIR"
        isSlitWheelSimulated = frames["simulation"] == 1
        needsSlit = ~frames["eso dpr type"].isin(SLIT_FREE_DPR_TYPES)
        detectorMode = frames[self.kw("DET_SOFW_MODE").lower()].astype(str).str.strip().str.upper()
        isDetectorSimulated = ~detectorMode.isin(NORMAL_DETECTOR_MODES)
        hasLightBand = self._has_light_band(frames, isNir & isSlitWheelSimulated)
        isSimulated = (isSlitWheelSimulated & needsSlit) | isDetectorSimulated | hasLightBand
        frames.loc[isNir, "simulation"] = isSimulated[isNir].astype(int)
        return frames

    def _has_light_band(self, frames: "pd.DataFrame", isSlitWheelSimulated: "pd.Series") -> "pd.Series":
        """*find the long NIR darks that carry a band of light along order 10, and name them in a warning*

        Every SOXS NIR dark taken with `ESO INS NISE SWSIM = T` and a DIT of 60 s or longer has the band, and a master
        dark made from them subtracts it from the science frames. The source of the light is not known (DY-2714).

        **Key Arguments:**

        - ``frames`` -- the frames, with the `file`, `eso dpr type` and `exptime` columns
        - ``isSlitWheelSimulated`` -- true for each NIR frame whose slit wheel is software-simulated

        **Return:**

        - ``hasLightBand`` -- true for each dark to keep out of the master darks
        """
        import pandas as pd

        isLong = pd.to_numeric(frames["exptime"], errors="coerce") >= NIR_LIGHT_BAND_MIN_DIT_SECONDS
        hasLightBand = isSlitWheelSimulated & (frames["eso dpr type"] == "DARK") & isLong
        if hasLightBand.any():
            names = ", ".join(sorted(frames.loc[hasLightBand, "file"].astype(str)))
            self.log.warning(
                f"NIR dark frames kept out of the master darks: {int(hasLightBand.sum())}. They have "
                f"`{self.kw('SWSIM_NIR')} = T` and a DIT of {NIR_LIGHT_BAND_MIN_DIT_SECONDS:g} s or longer, and such "
                f"darks carry a band of light along order 10: {names}"
            )
        return hasLightBand

    def _populate_raw_frames_extra_columns(self, filteredFrames, verbose=False):
        """*populate extra columns for raw frames to later filter on*

        **Key Arguments:**

        - ``filteredFrames`` -- the dataframe from which to split frames into categorise.
        - ``verbose`` -- print results to stdout.

        **Return:**

        - ``rawFrames`` -- dataframe of raw frames only

        **Usage:**

        ```python
        rawFrames = self._populate_raw_frames_extra_columns(filteredFrames)
        ```
        """
        self.log.debug("starting the ``catagorise_frames`` method")

        import numpy as np
        from tabulate import tabulate

        # SPLIT INTO RAW, REDUCED PIXELS, REDUCED TABLES
        rawFrameGroupKeywords = self.rawFrameGroupKeywords[:]
        filterKeywordsRaw = self.filterKeywords[:]

        filteredFrames["slit"] = "--"
        filteredFrames["slitmask"] = "--"
        filteredFrames["lamp"] = "--"
        filteredFrames["simulation"] = "--"
        filteredFrames["gain"] = -99.99

        # ADD SLIT FOR SPECTROSCOPIC DATA
        filteredFrames.loc[(filteredFrames["eso seq arm"] == "NIR"), "slit"] = filteredFrames.loc[
            (filteredFrames["eso seq arm"] == "NIR"), self.kw("SLIT_NIR").lower()
        ]
        filteredFrames.loc[(filteredFrames["eso seq arm"] == "VIS"), "slit"] = filteredFrames.loc[
            (filteredFrames["eso seq arm"] == "VIS"), self.kw("SLIT_VIS").lower()
        ]
        filteredFrames.loc[(filteredFrames["eso seq arm"] == "UVB"), "slit"] = filteredFrames.loc[
            (filteredFrames["eso seq arm"] == "UVB"), self.kw("SLIT_UVB").lower()
        ]

        # CHECK GAIN AND CONAD ARE CORRECTLY POPULATED
        filteredFrames["gain"] = filteredFrames[self.kw("CONAD").lower()]
        mask = filteredFrames[self.kw("GAIN").lower()] > filteredFrames[self.kw("CONAD").lower()]
        filteredFrames.loc[mask, "gain"] = filteredFrames.loc[mask, self.kw("GAIN").lower()]

        # ADD SIMULATION FLAG FOR SPECTROSCOPIC DATA (AND MORE)
        if self.instrument == SOXS_INSTRUMENT:
            filteredFrames = self._add_simulation_flag(filteredFrames)
            filteredFrames = filteredFrames.rename(
                columns={
                    "eso ins temp217 val": "nir temp k",
                    "eso ins temp104 val": "vis temp c",
                    "eso ins temp301 val": "cp temp c",
                    "eso ins afc1 pos1": "afc1 pos1",
                    "eso ins afc1 pos2": "afc1 pos2",
                    "eso ins afc2 pos1": "afc2 pos1",
                    "eso ins afc2 pos2": "afc2 pos2",
                }
            )
        else:
            filteredFrames["simulation"] = 0
            filteredFrames["nir temp k"] = 0
            filteredFrames["vis temp c"] = 0
            filteredFrames["cp temp c"] = 0
            filteredFrames["afc1 pos1"] = 0
            filteredFrames["afc1 pos2"] = 0
            filteredFrames["afc2 pos1"] = 0
            filteredFrames["afc2 pos2"] = 0

        filteredFrames.loc[
            ((filteredFrames["slit"].str.contains("MULT")) & (filteredFrames["slitmask"] == "--")),
            "slitmask",
        ] = "MPH"
        filteredFrames.loc[
            ((filteredFrames["slit"].str.contains("PINHOLE")) & (filteredFrames["slitmask"] == "--")),
            "slitmask",
        ] = "PH"
        filteredFrames.loc[
            ((filteredFrames["slit"].str.contains("SLIT")) & (filteredFrames["slitmask"] == "--")),
            "slitmask",
        ] = "SLIT"

        lampLong = ["argo", "merc", "neon", "xeno", "qth", "deut", "thar"]
        lampEle = ["Ar", "Hg", "Ne", "Xe", "QTH", "D", "ThAr"]

        for i in [1, 2, 3, 4, 5, 6, 7]:
            lamp = self.kw(f"LAMP{i}").lower()

            if self.instrument == SOXS_INSTRUMENT:
                for l, e in zip(lampLong, lampEle):
                    if l in lamp:
                        lamp = e
                filteredFrames.loc[
                    ((filteredFrames[self.kw(f"LAMP{i}").lower()] != -99.99) & (filteredFrames["lamp"] != "--")),
                    "lamp",
                ] += lamp
                filteredFrames.loc[
                    ((filteredFrames[self.kw(f"LAMP{i}").lower()] != -99.99) & (filteredFrames["lamp"] == "--")),
                    "lamp",
                ] = lamp
                filteredFrames.loc[
                    ((filteredFrames[self.kw("DPR_TYPE").lower()] == "DOME,FLAT") & (filteredFrames["lamp"] == "--")),
                    "lamp",
                ] = "DOME"

            else:
                filteredFrames.loc[(filteredFrames[self.kw(f"LAMP{i}").lower()] != -99.99), "lamp"] = (
                    filteredFrames.loc[
                        (filteredFrames[self.kw(f"LAMP{i}").lower()] != -99.99),
                        self.kw(f"LAMP{i}").lower(),
                    ]
                )
        mask = []
        for i in self.proKeywords:
            rawFrameGroupKeywords.remove(i)
            filterKeywordsRaw.remove(i)
            if not len(mask):
                mask = filteredFrames[i] == "--"
            else:
                mask = np.logical_and(mask, (filteredFrames[i] == "--"))

        filteredFrames["lamp"] = filteredFrames["lamp"].str.replace("_lamp", "")
        filteredFrames["lamp"] = filteredFrames["lamp"].str.replace("_Lamp", "")

        rawFrames = filteredFrames.loc[mask]

        # MATCH OFF FRAMES TO ADD THE MISSING LAMPS
        mask = rawFrames["eso obs name"] == "Maintenance"
        rawFrames.loc[mask, "eso obs name"] = rawFrames.loc[mask, "eso obs name"] + rawFrames.loc[mask, "eso dpr type"]
        groupBy = "eso obs name" if self.instrument == SOXS_INSTRUMENT else "template"
        rawFrames.loc[(rawFrames["lamp"] == "--"), "lamp"] = np.nan
        rawFrames.loc[(rawFrames["eso seq arm"].str.lower() == "nir"), "lamp"] = rawFrames.loc[
            (rawFrames["eso seq arm"].str.lower() == "nir"), "lamp"
        ].fillna(
            rawFrames.loc[(rawFrames["eso seq arm"].str.lower() == "nir")].groupby(groupBy)["lamp"].transform("first")
        )
        rawFrames.loc[(rawFrames["lamp"].isnull()), "lamp"] = "--"

        rawFrames["exptime"] = rawFrames["exptime"].apply(lambda x: round(x, 2))

        rawGroups = self._group_raw_frames(rawFrames, filterKeywordsRaw, addFilepaths=False, addStartDate=False)

        if verbose:
            print("\n# CONTENT FILE INDEX\n")
        if verbose and len(rawGroups.index):
            print("\n## ALL RAW FRAMES\n")
            print(
                tabulate(
                    rawFrames[rawFrameGroupKeywords],
                    headers="keys",
                    tablefmt="pretty",
                    showindex=False,
                    stralign="right",
                    floatfmt=".3f",
                )
            )

        self.log.debug("completed the ``catagorise_frames`` method")
        return rawFrames[rawFrameGroupKeywords].replace(["--"], None)

    def _move_misc_files(self):
        """*move extra/miscellaneous files to a misc directory*"""
        self.log.debug("starting the ``_move_misc_files`` method")

        import shutil

        if not os.path.exists(self.miscDir):
            os.makedirs(self.miscDir)

        # GENERATE A LIST OF FILE PATHS
        pathToDirectory = self.rootDir
        allowlistExtensions = [".db", ".yaml", ".log", ".sh", ".py"]
        for d in os.listdir(pathToDirectory):
            filepath = os.path.join(pathToDirectory, d)
            if os.path.splitext(filepath)[1] in allowlistExtensions:
                continue
            if (
                os.path.isfile(filepath)
                and os.path.splitext(filepath)[1] != ".db"
                and "readme." not in d.lower()
                and "soxspipe" not in d.lower()
                and d not in self.heldRootFrames
            ):
                shutil.move(filepath, self.miscDir + "/" + d)

        self.log.debug("completed the ``_move_misc_files`` method")
        return

    def _write_sof_files(self):
        """*Write out all possible SOF files from the sof_map database table*

        **Key Arguments:**
            # -

        **Return:**

        - None

        """
        self.log.debug("starting the ``_write_sof_files`` method")

        import pandas as pd

        conn, reset = self._get_or_create_db_connection()

        # RECURSIVELY CREATE MISSING DIRECTORIES
        self.sofDir = self.sessionPath + "/sof"
        self.sessionPath = str(_validate_owned_path(self.sessionPath, self.sessionsDir, "session path"))
        self.sofDir = str(_validate_owned_path(self.sofDir, self.sessionPath, "SOF directory"))
        if not os.path.exists(self.sofDir):
            os.makedirs(self.sofDir)

        sofMapTableName = validate_sql_identifier(f"sof_map_{self.sessionId}", "sof map table name")
        df = pd.read_sql_query(f"select * from {sofMapTableName} where complete = 1;", conn)  # noqa: S608

        # EVERY WRITE GOES THROUGH ONE HANDLE ON THE CHECKED FOLDER, SO SWAPPING IT FOR A SYMLINK CANNOT REDIRECT IT
        sofDirFd = _open_checked_directory(self.sofDir, "SOF directory")
        try:
            self._write_sof_groups(df, sofDirFd)
        finally:
            os.close(sofDirFd)

        self.log.debug("completed the ``_write_sof_files`` method")
        return

    def _write_sof_groups(self, df, sofDirFd):
        """*write one SOF file for each `sof` group of the SOF map rows ``df`` into the open `sof` folder*

        **Key Arguments:**

        - ``df`` -- the complete rows of the session's SOF map
        - ``sofDirFd`` -- an open handle on the checked `sof` folder; every write is made relative to it
        """
        from tabulate import tabulate

        for name, group in df.groupby("sof"):
            if not isinstance(name, str) or Path(name).name != name:
                raise _UnsafePathError("SOF filename must be a filename without directory components")
            # A LINK THAT LEAVES THE SOF DIRECTORY IS REFUSED HERE
            sofPath = str(
                _validate_owned_path(
                    Path(self.sofDir) / name,
                    self.sofDir,
                    "SOF path",
                )
            )
            # A SYMLINK IS NEVER WRITTEN THROUGH, WHETHER OR NOT ITS TARGET EXISTS
            if (Path(self.sofDir) / name).is_symlink():
                self.log.warning(f"_write_sof_files: the SOF file `{name}` is a symlink, not written")
                continue
            content = tabulate(group[["filepath", "tag"]], tablefmt="plain", showindex=False)
            # A COMPLETE, CURRENT SOF IS LEFT UNTOUCHED; A TRUNCATED OR STALE ONE IS REPLACED
            try:
                current = _read_text_or_none(sofPath)
            except OSError as e:
                self.log.warning(f"_write_sof_files: the SOF file `{name}` could not be read, so it is kept: {e}")
                continue
            if current == content:
                continue
            _write_text_atomically(sofDirFd, name, content)

    def session_create(self, sessionId=False, regroup=True):
        """*create a data-reduction session with accompanying settings file and required directories*

        The new session groups every raw frame in the workspace, so its SOF map and `sof/` directory are filled when
        this method returns.

        **Key Arguments:**

        - ``sessionId`` -- optionally provide a sessionId (A-Z, a-z, 0-9 and/or _ allowed, 16 character limit)
        - ``regroup`` -- group the raw frames into SOFs for the new session. `prepare` sets this to False because it
          groups them itself, after it has flagged the frames to ignore. Default *True*

        **Return:**

        - ``sessionId`` -- the unique ID of the data-reduction session

        **Usage:**

        ```python
        do = data_organiser(
            log=log,
            rootDir="/path/to/workspace/root/"
        )
        sessionId = do.session_create(sessionId="my_supernova")
        ```
        """
        self.log.debug("starting the ``session_create`` method")

        if sessionId:
            sessionId = _validate_session_id(sessionId)

        # A WORKSPACE WITH NO RAW FRAME YET HAS NO INSTRUMENT, SO IT GETS THE DEFAULT ONE
        inst = SOXS_INSTRUMENT
        rootDbExists = os.path.exists(self.rootDbPath)
        if rootDbExists:
            # CREATE THE DATABASE CONNECTION
            self.conn, reset = self._get_or_create_db_connection()
            if regroup:
                # REFUSE AN OUTDATED DATABASE BEFORE ANYTHING IS CREATED
                self._require_calibration_matches_table()
            instruments = self.conn.execute(
                "select instrume from raw_frames where instrume is not null order by rowid limit 1"
            ).fetchall()
            if instruments and instruments[0][0]:
                inst = instrument_identifier(instruments[0][0])

        # TEST SESSION DIRECTORY EXISTS
        exists = os.path.exists(self.sessionsDir)
        if not exists:
            print("Please prepare your workspace using the `soxspipe prep` command before creating a new session.")
            sys.exit(0)

        if not sessionId:
            # CREATE SESSION ID FROM TIME STAMP
            from datetime import datetime

            now = datetime.now()
            sessionId = now.strftime("%Y%m%dt%H%M%S")
            sessionId = _validate_session_id(sessionId)

        self.sessionId = sessionId

        # MAKE THE SESSION DIRECTORY
        self.sessionPath = str(
            _validate_owned_path(
                Path(self.sessionsDir) / sessionId,
                self.sessionsDir,
                "session path",
            )
        )
        if not os.path.exists(self.sessionPath):
            os.makedirs(self.sessionPath)

        # SETUP SESSION SETTINGS AND LOGGING
        testPath = self.sessionPath + "/soxspipe.yaml"
        exists = os.path.exists(testPath)

        if not exists:
            su = tools(
                arguments={
                    "<workspaceDirectory>": self.sessionPath,
                    "init": True,
                    "settingsFile": None,
                },
                docString=False,
                logLevel="WARNING",
                options_first=False,
                projectName="soxspipe",
                defaultSettingsFile=f"{inst}_default_settings.yaml",
                createLogger=False,
                quitIfRunning=False,
            )
            arguments, settings, replacedLog, dbConn = su.setup()

        self._make_session_directories()

        self._ensure_session_database_objects(sessionId)

        if regroup:
            self._regroup_active_session()
        else:
            self._write_sof_files()

        # _reduce_all.sh HAS BEEN REPLACED WITH THE `SOXSPIPE REDUCE` COMMAND
        # self._write_reduction_shell_scripts()

        self._symlink_session_assets_to_workspace_root()

        # WRITE THE SESSION ID FILE
        import codecs

        sessionIdFile = _validate_owned_path(self.sessionIdFile, self.sessionsDir, "session ID path")
        with codecs.open(sessionIdFile, encoding="utf-8", mode="w") as writeFile:
            writeFile.write(sessionId)

        message = f"A new data-reduction session has been created with sessionId '{sessionId}'"
        try:
            self.log.print(message)
        except (AttributeError, OSError, ValueError):
            print(message)
        self.log.debug("completed the ``session_create`` method")

        return sessionId

    def _make_session_directories(self):
        """*make the `sof`, `qc` and `reduced` directories of the session at `self.sessionPath`, with the README*"""
        if self.vlt:
            dest = self.sessionPath + "/reduced"
            try:
                os.symlink(self.vltReduced, dest)
            except OSError as e:
                self.log.debug(f"session_create: `os.symlink(self.vltReduced, dest)` failed, continuing: {e}")

        folders = ["sof", "qc", "reduced"]
        for f in folders:
            if not os.path.exists(self.sessionPath + f"/{f}"):
                os.makedirs(self.sessionPath + f"/{f}")

        self._write_reduced_readme(Path(self.sessionPath) / "reduced")

    def _group_every_raw_frame(self):
        """*group every raw frame in the workspace into SOFs for the active session*

        The second pass completes the sets that depend on products the first pass completed, and keeps the SOF names
        of sets that gained a late frame in the first.
        """
        self.build_sof_files(rejoinLateFrames=True)
        self.build_sof_files(rejoinLateFrames=True)

    def _regroup_active_session(self):
        """*group every raw frame for the session that was just created or switched to*

        A workspace with no raw frame has no instrument and nothing to group, so it is left as it is.
        """
        self.conn, reset = self._get_or_create_db_connection()
        self._select_instrument()
        if not hasattr(self, "sofMapLookup"):
            return
        # THE SESSION SETTINGS DECIDE HOW SOME PRODUCTS ARE NAMED (`reduce-as-stare`), AND A SESSION COMMAND RUNS ON A
        # NEW INSTANCE THAT HAS NOT READ THEM
        self._load_session_settings()
        self._group_every_raw_frame()

    def _ensure_session_database_objects(self, sessionId):
        """Create the empty database objects required by one session."""
        sessionId = _validate_session_id(sessionId)
        statusColumn = validate_sql_identifier(f"status_{sessionId}", "status column")
        sofMapTableName = validate_sql_identifier(f"sof_map_{sessionId}", "sof map table name")

        conn, reset = self._get_or_create_db_connection()
        c = conn.cursor()
        sqlQuery = f"ALTER TABLE product_frames ADD {statusColumn} TEXT;"  # noqa: S608
        try:
            c.execute(sqlQuery)
        except sqlite3.OperationalError as e:
            self.log.debug(f"_ensure_session_database_objects: status column already exists: {e}")

        # DUPLICATE TEH SOF_MAP TABLE
        sqlQuery = "SELECT sql FROM sqlite_master WHERE type='table' AND name='z_sof_map'"
        c.execute(sqlQuery)
        sqlQuery = c.fetchall()[0][0]
        sqlQuery = sqlQuery.replace("z_sof_map", sofMapTableName)
        try:
            c.execute(sqlQuery)
        except sqlite3.OperationalError as e:
            self.log.debug(f"_ensure_session_database_objects: SOF map table already exists: {e}")

        # THE TABLE IS CLONED FROM THE `z_sof_map` SQL TEXT, WHICH CARRIES NO INDEXES
        sqlQueries = [
            f"CREATE INDEX IF NOT EXISTS idx_{sofMapTableName}_sof ON {sofMapTableName} (sof);",
            f"CREATE INDEX IF NOT EXISTS idx_{sofMapTableName}_filepath ON {sofMapTableName} (filepath);",
            "DROP VIEW IF EXISTS sof_map;",
            f"CREATE VIEW sof_map as select * from {sofMapTableName};",  # noqa: S608
        ]
        for sqlQuery in sqlQueries:
            c.execute(sqlQuery)

        c.close()

    def _session_ids_on_disk(self):
        """*list the valid session directories in the sessions directory*

        **Return:**

        - ``sessionIds`` -- the session IDs, in directory order; entries that are not valid sessions are skipped
        """
        sessionIds = []
        for entry in Path(self.sessionsDir).iterdir():
            if not entry.is_dir():
                self.log.debug(f"Skipping non-session entry while rebuilding database: {entry.name}")
                continue
            try:
                sessionIds.append(_validate_session_id(entry.name))
            except _UnsafePathError:
                self.log.debug(f"Skipping invalid session directory while rebuilding database: {entry.name}")
        return sessionIds

    def _restore_session_database_objects(self):
        """Restore schema objects for session directories after a database rebuild."""
        sessionIds = self._session_ids_on_disk()

        currentSession = None
        if Path(self.sessionIdFile).is_file():
            currentSession = _validate_session_id(Path(self.sessionIdFile).read_text(encoding="utf-8"))

        # The helper updates the shared view, so process the current session
        # last to leave the view pointing at the correct table.
        for sessionId in sorted(sessionIds, key=lambda value: value == currentSession):
            self._ensure_session_database_objects(sessionId)

    def session_list(self, silent=False):
        """*list the sessions available to the user*

        **Key Arguments:**

        - ``silent`` -- don't print listings if True

        **Return:**

        - ``currentSession`` -- the single ID of the currently used session
        - ``allSessions`` -- the IDs of the other sessions

        **Usage:**

        ```python
        from soxspipe.commonutils import data_organiser
        do = data_organiser(
            log=log,
            rootDir="."
        )
        currentSession, allSessions = do.session_list()
        ```
        """
        self.log.debug("starting the ``session_list`` method")

        import codecs

        # IF SESSION ID FILE DOES NOT EXIST, REPORT
        self.sessionIdFile = str(
            _validate_owned_path(
                Path(self.sessionsDir) / ".sessionid",
                self.sessionsDir,
                "session ID path",
            )
        )
        exists = os.path.exists(self.sessionIdFile)
        if not exists:
            if not silent:
                print("No reduction sessions exist in this workspace yet.")
            return None, None
        with codecs.open(self.sessionIdFile, encoding="utf-8", mode="r") as readFile:
            currentSession = _validate_session_id(readFile.read())

        # LIST ALL SESSIONS
        allSessions = [d for d in os.listdir(self.sessionsDir) if os.path.isdir(os.path.join(self.sessionsDir, d))]
        allSessions.sort()

        if not silent:
            for s in allSessions:
                if s == currentSession.strip():
                    print(f"\033[0;32m*{s}*\u001b[38;5;15m")
                else:
                    print(s)

        self.log.debug("completed the ``session_list`` method")
        return currentSession, allSessions

    def session_switch(self, sessionId):
        """*switch to an existing workspace data-reduction session*

        **Key Arguments:**

        - ``sessionId`` -- the sessionId to switch to

        **Usage:**

        ```python
        from soxspipe.commonutils import data_organiser
        do = data_organiser(
            log=log,
            rootDir="."
        )
        do.session_switch(mySessionId)
        ```
        """
        self.log.debug("starting the ``session_switch`` method")
        import codecs

        sessionId = _validate_session_id(sessionId)

        currentSession, allSessions = self.session_list(silent=True)

        if sessionId == currentSession:
            print(f"Session '{sessionId}' is already in use.")
            return
        if sessionId in allSessions:
            sessionPath = _validate_owned_path(
                Path(self.sessionsDir) / sessionId,
                self.sessionsDir,
                "session path",
            )
            # REFUSE AN OUTDATED DATABASE BEFORE ANYTHING IS CHANGED
            self.conn, reset = self._get_or_create_db_connection()
            self._require_calibration_matches_table()
            # POINT THE SHARED SOF_MAP VIEW AT THIS SESSION BEFORE MAKING IT ACTIVE
            self._ensure_session_database_objects(sessionId)
            # WRITE THE SESSION ID FILE
            sessionIdFile = _validate_owned_path(self.sessionIdFile, self.sessionsDir, "session ID path")
            with codecs.open(sessionIdFile, encoding="utf-8", mode="w") as writeFile:
                writeFile.write(sessionId)
        else:
            print(f"There is no session with the ID '{sessionId}'. List existing sessions with `soxspipe session ls`.")
            return

        # THE SESSION ID FILE NOW NAMES THE NEW SESSION, SO THE INSTANCE MUST AGREE WITH IT
        self.sessionId = sessionId
        self.sessionPath = str(sessionPath)
        self._symlink_session_assets_to_workspace_root()
        # FRAMES ADDED OR GROUPED WHILE ANOTHER SESSION WAS ACTIVE ARE GROUPED FOR THIS ONE NOW
        self._regroup_active_session()
        print(f"Session successfully switched to '{sessionId}'.")

        self.log.debug("completed the ``session_switch`` method")
        return

    def _symlink_session_assets_to_workspace_root(self):
        """*symlink session QC, product, SOF directories, database and scripts to workspace root*

        **Key Arguments:**
            # -

        **Return:**

        - None

        """
        self.log.debug("starting the ``_symlink_session_assets_to_workspace_root`` method")

        import os

        # SYMLINK FILES AND FOLDERS
        toLink = ["reduced", "qc", "soxspipe.yaml", "sof", "soxspipe.log"]
        for l in toLink:
            dest = self.rootDir + f"/{l}"
            src = self.sessionPath + f"/{l}"
            try:
                os.symlink(src, dest)
            except OSError as e:
                self.log.debug(f"_symlink_session_assets_to_workspace_root: `os.symlink(sr...` failed, continuing: {e}")
                os.unlink(dest)
                os.symlink(src, dest)

        # REDUCTION SCRIPTS
        for d in os.listdir(self.sessionPath):
            filepath = os.path.join(self.sessionPath, d)
            if os.path.isfile(filepath) and os.path.splitext(filepath)[1] == ".sh":
                dest = self.rootDir + f"/{d}"
                src = filepath
                try:
                    os.symlink(src, dest)
                except OSError as e:
                    self.log.debug(
                        f"_symlink_session_assets_to_workspace_root: `os.symlink(src, dest)` failed, continuing: {e}"
                    )
                    os.unlink(dest)
                    os.symlink(src, dest)

        self.log.debug("completed the ``_symlink_session_assets_to_workspace_root`` method")
        return

    def session_refresh(self, silent=False, failure=True, recoveredSofs: Iterable[str] = ()):
        """*refresh a session's SOF files (needed if a recipe fails)*

        **Key Arguments:**

        - ``silent`` -- do not report that the workspace has no session
        - ``failure`` -- *True* after a recipe failed, *False* after a failed recipe passed, *None* for a plain refresh
        - ``recoveredSofs`` -- the SOF names that went from a failed run to a pass. A SOF built without one of their
          products, because it failed when the SOF was built, is built again from it (see `calibration_recovery`)

        **Usage:**

        ```python
        from soxspipe.commonutils import data_organiser
        do = data_organiser(
            log=log,
            rootDir="."
        )
        do.session_refresh()
        ```
        """
        self.log.debug("starting the ``session_refresh`` method")

        import os

        if failure is True:
            self.log.print("\nRefeshing SOF files due to recipe failure\n")
        elif failure is False:
            self.log.print("\nRefreshing SOF files, as a previously failed recipe is now passing.\n")
        import codecs

        # IF SESSION ID FILE DOES NOT EXIST, REPORT
        self.sessionIdFile = str(_validate_owned_path(self.sessionIdFile, self.sessionsDir, "session ID path"))
        exists = os.path.exists(self.sessionIdFile)
        if not exists:
            if not silent:
                print("No reduction sessions exist in this workspace yet.")
            return None, None
        with codecs.open(self.sessionIdFile, encoding="utf-8", mode="r") as readFile:
            sessionId = _validate_session_id(readFile.read())
        self.sessionPath = str(
            _validate_owned_path(
                Path(self.sessionsDir) / sessionId,
                self.sessionsDir,
                "session path",
            )
        )
        self.sessionId = sessionId
        # THE SETTINGS DECIDE THE PRODUCT NAMES OF A NODDING SOF THAT `reduce-as-stare` REDUCES AS STARE
        self._load_session_settings()

        self.conn, reset = self._get_or_create_db_connection()

        # SELECT INSTR
        self._select_instrument()
        self.build_sof_files(recoveredSofs=recoveredSofs)

        if failure in [True, False]:
            erase_previous_line()
            self.log.print("SOF file refresh complete")

        self.log.debug("completed the ``session_refresh`` method")
        return reset

    def close(self):
        """*close the database connection*

        **Usage:**

        ```python
        do.close()
        ```
        """
        self.log.debug("starting the ``session_refresh`` method")

        try:
            self.conn.close()
        except (AttributeError, sqlite3.ProgrammingError) as e:
            self.log.debug(f"close: `self.conn.close()` failed, continuing: {e}")

        self.log.debug("completed the ``session_refresh`` method")
        return

    def use_vlt_environment_folders(self):
        """*use vlt environment folders*

        **Key Arguments:**
            # -

        **Return:**
            - None

        **Usage:**

        ```python
        usage code
        ```

        ---

        ```eval_rst
        .. todo::

            - add usage info
            - create a sublime snippet for usage
            - write a command-line tool for this method
            - update package tutorial with command-line tool info if needed
        ```
        """
        self.log.debug("starting the ``use_vlt_environment_folders`` method")

        vltRaw, vltReduced = _vlt_data_folders()

        # TEST THE VLT FOLDERS EXIST
        if not os.path.exists(vltRaw) or not os.path.exists(vltReduced):
            print(
                "The VLT data structure does not seem to exist on this machine. Are you sure you need to use the --vlt flag?"
            )
            sys.exit(0)

        # `self.rawDir` IS RESOLVED, SO ONCE THE LINK EXISTS IT NAMES THE VLT FOLDER, NOT THE LINK
        rawLink = Path(self.rootDir) / "raw"
        if rawLink.is_symlink():
            rawLink.unlink()
        elif rawLink.exists():
            raise _UnsafePathError(
                f"Cannot use --vlt: `{os.path.abspath(rawLink)}` exists and is not a symbolic link. "
                "Move it out of the workspace, then run the command again."
            )
        os.symlink(vltRaw, rawLink)
        self.rawDir = str(rawLink.resolve())

        self.log.debug("completed the ``use_vlt_environment_folders`` method")
        return vltReduced

    def _refuse_loose_frames_in_external_raw_folder(self) -> None:
        """*stop `prep` if a FITS frame sits directly in a raw folder that lies outside the workspace*

        Only a `--vlt` workspace has such a folder: its `raw` link leads to the VLT raw folder. A frame there is
        filed by the `raw/<date>/` part of its real path. A frame directly in that folder has no such part, so the
        sync builds a wrong path for it. Nothing is changed before this check runs.

        **Raises:**

        - `LooseRawFrameError` naming each loose frame, when one is found.
        """
        if Path(self.rawDir).is_relative_to(Path(self.rootDir).resolve()) or not os.path.isdir(self.rawDir):
            return
        looseFrames = sorted(
            entry.name
            for entry in os.scandir(self.rawDir)
            if not entry.name.startswith(".") and entry.is_file() and is_fits_frame(entry.name)
        )
        if looseFrames:
            raise LooseRawFrameError(
                f"The raw folder `{self.rawDir}` holds FITS frames outside a dated subfolder: "
                f"{', '.join(looseFrames)}. Frames must be in dated subfolders (`raw/YYYY-MM-DD/`). "
                "Move them into one and run `soxspipe prep` again. Nothing has been changed."
            )

    def _fits_files_exist(self):
        """Check if any FITS files exist in rawDir or rootDir."""
        fitsExist = False
        exists = os.path.exists(self.rawDir)
        if exists:
            from fundamentals.files import recursive_directory_listing

            theseFiles = recursive_directory_listing(
                log=self.log,
                baseFolderPath=self.rawDir,
                whatToList="files",  # all | files | dirs
            )
            for f in theseFiles:
                if is_fits_frame(f):
                    fitsExist = True
                    break
        if not fitsExist:
            for d in os.listdir(self.rootDir):
                filepath = os.path.join(self.rootDir, d)
                if os.path.isfile(filepath) and is_fits_frame(filepath):
                    fitsExist = True
                    break
        return fitsExist

    def _preserve_database(self, failedToOpen=False):
        """*keep a complete, durable copy of the workspace database in the backups directory before it is rebuilt*

        The `quality_control` table exists nowhere but the database, so the database is never deleted until a
        verified copy of it is safe on disk in `backups/` inside the workspace root. Backups are never pruned. The
        caller deletes the original (see `_remove_database_files`) only after this method returns.

        A readable database is copied as a single-file SQLite snapshot named `<stem>_refresh_<UTC stamp>.db`. A
        database that failed to open, or that SQLite reports is not a database or is malformed, is copied byte
        for byte (with any `-wal`/`-shm` sidecar files) as `<stem>_corrupt_<UTC stamp>.db`. Any other failure,
        such as a locked or busy database, refuses the rebuild.

        **Key Arguments:**

        - ``failedToOpen`` -- the database failed to open, so skip the snapshot and keep a raw copy.

        **Return:**

        - ``backupPath`` -- path of the preserved database file, or None when there is no database to preserve.

        **Raises:**

        - `DatabasePreservationError` when the database cannot be preserved. Nothing in the workspace is changed.
        """
        from datetime import UTC, datetime

        if not os.path.exists(self.rootDbPath):
            return None

        dbPath = Path(self.rootDbPath)
        stamp = datetime.now(UTC).strftime("%Y%m%dT%H%M%S%fZ")
        backupPath = None
        try:
            os.makedirs(self.dbBackupsDir, exist_ok=True)
            if not failedToOpen:
                backupPath = self._backup_path(dbPath, "refresh", stamp)
                try:
                    self._snapshot_database(backupPath)
                except sqlite3.DatabaseError as error:
                    if not _is_unreadable_database_error(error):
                        raise
                    self.log.warning(f"cannot snapshot `{self.rootDbPath}` ({error}); keeping a raw copy instead")
                    failedToOpen = True
            if failedToOpen:
                backupPath = self._backup_path(dbPath, _RAW_BACKUP_LABEL, stamp)
                self._copy_database_files(backupPath)
            _fsync_path(self.dbBackupsDir)
        except (OSError, sqlite3.Error, _UnsafePathError) as error:
            message = (
                f"Could not preserve the database `{self.rootDbPath}` in `{self.dbBackupsDir}` ({error}). "
                "It has been left in place and the workspace has not been rebuilt. Fix the cause (for example "
                "free disk space, or stop any other soxspipe process using the workspace), then run "
                "`soxspipe prep --refresh` again."
            )
            self.log.error(message)
            raise DatabasePreservationError(message) from error

        self.databaseBackupPath = str(backupPath)
        return self.databaseBackupPath

    def _backup_path(self, dbPath, label, stamp):
        """*return the validated path of a new database backup file inside the backups directory*"""
        return _validate_owned_path(
            Path(self.dbBackupsDir) / f"{dbPath.stem}_{label}_{stamp}{dbPath.suffix}",
            self.dbBackupsDir,
            "database backup path",
        )

    def _snapshot_database(self, backupPath):
        """*write a consistent, single-file SQLite snapshot of the workspace database to `backupPath`*

        Uses the SQLite online-backup API from a read-only source, so the copy is transactionally consistent
        even while other connections hold the database open, and includes any content still in the `-wal` file.
        The snapshot is switched to `DELETE` journal mode so it is one self-contained file, checked with
        `quick_check`, and flushed to disk. A partial or unverifiable snapshot is removed and the error re-raised.
        """
        if os.path.exists(backupPath):
            raise FileExistsError(f"database backup `{backupPath}` already exists")
        try:
            # READ-ONLY, SO A FAILED SNAPSHOT CANNOT ALTER THE DATABASE OR ITS SIDECARS BEFORE THE RAW COPY
            source = sqlite3.connect(Path(self.rootDbPath).resolve().as_uri() + "?mode=ro", uri=True)
            try:
                target = sqlite3.connect(backupPath)
                try:
                    source.backup(target)
                    target.execute("PRAGMA journal_mode=DELETE;")
                    check = target.execute("PRAGMA quick_check;").fetchall()
                finally:
                    target.close()
            finally:
                source.close()
            if check != [("ok",)]:
                raise _UnreadableDatabaseError(f"database snapshot `{backupPath}` failed its quick check: {check}")
            _fsync_path(backupPath)
        except (OSError, sqlite3.Error):
            self._remove_partial_backup(backupPath)
            raise

    def _copy_database_files(self, backupPath):
        """*copy the raw database file and any `-wal`/`-shm` sidecar files to `backupPath`, byte for byte*

        Used for a database that will not open, so no SQLite call is made on it. Each copy must match its
        source's size and is flushed to disk. Nothing is removed from the workspace here; on a partial failure
        the copies already made are removed and the error re-raised.
        """
        if os.path.exists(backupPath):
            raise FileExistsError(f"database backup `{backupPath}` already exists")
        try:
            for suffix in ("", "-wal", "-shm"):
                source = self.rootDbPath + suffix
                if not os.path.exists(source):
                    continue
                target = f"{backupPath}{suffix}"
                shutil.copy2(source, target)
                sourceSize = os.path.getsize(source)
                targetSize = os.path.getsize(target)
                if sourceSize != targetSize:
                    raise OSError(f"copy of `{source}` has size {targetSize}, expected {sourceSize}")
                _fsync_path(target)
        except OSError:
            self._remove_partial_backup(backupPath)
            raise

    def _remove_partial_backup(self, backupPath):
        """*remove what a failed backup attempt left behind in the backups directory*"""
        for suffix in ("", "-wal", "-shm", "-journal"):
            try:
                os.remove(f"{backupPath}{suffix}")
            except FileNotFoundError:
                continue
            except OSError as e:
                self.log.debug(f"_remove_partial_backup: removing `{backupPath}{suffix}` failed, continuing: {e}")

    def _remove_database_files(self):
        """*delete the workspace database and any `-shm`/`-wal` sidecar files*

        Sidecar files are removed even when the main file is missing, so a stale `-wal` can never attach itself
        to the fresh database copied from the template.
        """
        if os.path.exists(self.rootDbPath):
            os.remove(self.rootDbPath)
            print("The existing database has been removed to allow a complete refresh of the workspace.")
        for suffix in ("-shm", "-wal"):
            try:
                os.remove(self.rootDbPath + suffix)
            except FileNotFoundError:
                continue
            except OSError as e:
                self.log.debug(f"_remove_database_files: removing `{self.rootDbPath + suffix}` failed, continuing: {e}")

    def _read_preserved_quality_control(self, backupPath):
        """*read the `quality_control` rows from a preserved copy of the database*

        The file is read through a scratch copy (see `open_backup_read_only`), so reading never changes anything in
        the backups directory, and it must pass `PRAGMA quick_check` before any row is read.

        **Key Arguments:**

        - ``backupPath`` -- path of the preserved database file

        **Return:**

        - ``qcRows`` -- pandas DataFrame of every `quality_control` row in the preserved database

        **Raises:**

        - `sqlite3.DatabaseError` when the preserved file fails its `quick_check`
        """
        import pandas as pd

        with open_backup_read_only(backupPath) as source:
            return pd.read_sql_query("select * from quality_control;", source)

    def _write_quality_control_rows(self, qcRows):
        """*append preserved `quality_control` rows to the current database, skipping rows already present*

        A row is skipped when a row with the same `(qc_name, sof_name, qc_order)` key already exists, with
        NULL matching NULL (the table's `UNIQUE ... ON CONFLICT IGNORE` constraint treats NULLs as distinct,
        so it alone would duplicate rows whose `qc_order` is NULL). Only the columns the current schema knows
        are written, so a backup made by an older schema still restores; any column dropped this way is named
        in a log warning.

        The values pass unchanged through `_dataframe_to_sqlite`: its `"--"`/`-99.99` to NULL substitution
        cannot match, because every QC writer already applied it before the rows were stored, and the text
        columns read back as strings.

        **Key Arguments:**

        - ``qcRows`` -- pandas DataFrame from `_read_preserved_quality_control`

        **Return:**

        - ``insertedCount`` -- the number of rows actually added to the table
        """
        if qcRows.empty:
            return 0
        currentColumns = {row[1] for row in self.conn.execute("PRAGMA table_info(quality_control);")}
        keptColumns = [column for column in qcRows.columns if column in currentColumns]
        droppedColumns = sorted(set(qcRows.columns) - currentColumns)
        if droppedColumns:
            self.log.warning(f"quality-control columns not in the current schema were not restored: {droppedColumns}")

        keyColumns = ["qc_name", "sof_name", "qc_order"]
        existingKeys = set(self.conn.execute("select qc_name, sof_name, qc_order from quality_control;"))
        rowKeys = qcRows.reindex(columns=keyColumns).astype(object)
        rowKeys = rowKeys.where(rowKeys.notna(), None)
        isNew = [key not in existingKeys for key in rowKeys.itertuples(index=False, name=None)]
        newRows = qcRows.loc[isNew, keptColumns]
        if newRows.empty:
            return 0

        countQuery = "select count(*) from quality_control;"
        before = self.conn.execute(countQuery).fetchone()[0]
        self._dataframe_to_sqlite(newRows, "quality_control", replace=False)
        return self.conn.execute(countQuery).fetchone()[0] - before

    @staticmethod
    def _describe_preserved_database(backupPath):
        """*return the phrase that names a preserved database in messages to the user*

        **Key Arguments:**

        - ``backupPath`` -- path of the preserved database file

        **Return:**

        - ``source`` -- the phrase, marking a raw copy of a database that failed to open
        """
        source = f"the preserved database `{backupPath}`"
        if f"_{_RAW_BACKUP_LABEL}_" in Path(backupPath).name:
            source += " (a raw copy of a database that failed to open)"
        return source

    def _restore_quality_control_history(self, backupPath):
        """*restore `quality_control` rows from a preserved database into the rebuilt one, best effort*

        Never raises for a source it cannot read. When the preserved file cannot be read or fails its
        `quick_check` (for example, a raw copy of a database that failed to open), a warning naming the
        preserved path is printed and the rebuild continues without QC history.

        **Key Arguments:**

        - ``backupPath`` -- path of the preserved database file

        **Return:**

        - ``restoredCount`` -- the number of rows added to the rebuilt database (0 on failure)
        """
        import pandas as pd

        source = self._describe_preserved_database(backupPath)
        try:
            qcRows = self._read_preserved_quality_control(backupPath)
            restoredCount = self._write_quality_control_rows(qcRows)
        except (sqlite3.Error, pd.errors.DatabaseError, OSError, ValueError, TypeError, KeyError) as error:
            self.log.warning(f"could not restore quality-control history from `{backupPath}`: {error}")
            self.log.debug(traceback.format_exc())
            print(
                f"WARNING: could not restore quality-control history from {source} ({error}). "
                "The preserved file has been kept."
            )
            return 0

        print(f"Restored {restoredCount} of {len(qcRows)} quality-control rows from {source}.")
        return restoredCount

    def _restore_stale_files_pending(self, backupPath: str | os.PathLike) -> int:
        """*copy the `stale_files_pending` rows of every session from a preserved database into the rebuilt one*

        A requeue records the stale products it must still delete there (see `stale_files_pending`). The template
        database has no such rows, so without them a product left by a killed delete would stay on disk and its
        rebuild would refuse to run over it. Never raises: a backup that cannot be read, or that has no table, is
        warned about and the refresh carries on.

        **Key Arguments:**

        - ``backupPath`` -- path of the preserved database file

        **Return:**

        - ``restoredCount`` -- the number of rows copied (0 when none could be)
        """
        source = self._describe_preserved_database(backupPath)
        try:
            with open_backup_read_only(backupPath) as preserved:
                rows = read_every_stale_file_row(preserved)
            if rows is not None:
                with closing(self.conn.cursor()) as c:
                    insert_stale_file_rows(c, rows)
        except (sqlite3.Error, OSError, ValueError, TypeError, KeyError) as error:
            self.log.warning(f"could not restore the pending stale-file rows from `{backupPath}`: {error}")
            self.log.debug(traceback.format_exc())
            print(
                f"WARNING: could not restore the pending stale-file rows from {source} ({error}). A stale product "
                "left by an interrupted run may need deleting by hand."
            )
            return 0
        if rows is None:
            self.log.warning(f"No pending stale-file deletes were recorded in {source}.")
            return 0
        if rows:
            print(f"Restored {len(rows)} pending stale-file rows from {source}.")
        return len(rows)

    def _restore_session_statuses(self, backupPath):
        """*restore the per-session `status_<id>` columns from a preserved database and print a summary per session*

        **Key Arguments:**

        - ``backupPath`` -- path of the preserved database file

        **Return:**

        - ``counts`` -- session ID to the `(restored, changed, dropped)` counts, or an empty dict when the preserved
          file cannot be read. Never raises for the preserved file: a warning naming it is printed and the rebuild
          continues with empty statuses.
        """
        sessionIds = self._session_ids_on_disk()
        # THE RESTORED QC ROWS STILL CARRY THE FLAGS THEIR RECIPES WROTE, AND NO QC-RANGE PASS HAS RUN YET
        self._freeze_failed_qc_sofs()
        try:
            try:
                snapshots = read_session_snapshots(backupPath, sessionIds, self.log)
            except (sqlite3.Error, OSError, ValueError) as error:
                self.log.warning(f"could not restore session statuses from `{backupPath}`: {error}")
                self.log.debug(traceback.format_exc())
                print(
                    "WARNING: could not restore session statuses from "
                    f"{self._describe_preserved_database(backupPath)} ({error}). "
                    "Status columns are left empty; the preserved file has been kept."
                )
                self._apply_ranges_and_rebuild_sof_maps()
                return {}
            counts = self._converge_session_statuses(snapshots)
        finally:
            self._release_failed_qc_sofs()
        for sessionId in sorted(counts):
            print(format_session_summary(sessionId, *counts[sessionId], backupPath))
        return counts

    def _freeze_failed_qc_sofs(self):
        """*record the SOFs whose stored QC rows carry a failing flag, for the QC-range queries to read*

        Each QC-range pass recomputes every QC flag from the current ranges. A rebuild runs several passes, so a
        `fail` restored in a later one would meet flags already reset and could no longer be overturned when the
        ranges widened. The record is a temporary table on this connection, filled once from fixed SQL.
        """
        sqlQueries = [
            f"create temp table if not exists {_QC_FAILED_SNAPSHOT_NAME} (sof text primary key);",
            f"delete from {_QC_FAILED_SNAPSHOT};",  # noqa: S608
            f"insert or ignore into {_QC_FAILED_SNAPSHOT} "  # noqa: S608
            'select sof_name from quality_control where qc_flag = "fail" '
            f"union {_SUB_QC_PARENT_SOFS.format(extra=_FAILING_QC_FLAG)};",
        ]
        with closing(self.conn.cursor()) as c:
            for sqlQuery in sqlQueries:
                c.execute(sqlQuery)
            self.conn.commit()
        self.failedQcSnapshot = _QC_FAILED_SNAPSHOT

    def _release_failed_qc_sofs(self):
        """*stop the QC-range queries reading the record made by `_freeze_failed_qc_sofs`, and drop it*"""
        self.failedQcSnapshot = None
        with closing(self.conn.cursor()) as c:
            c.execute(f"drop table if exists {_QC_FAILED_SNAPSHOT};")
            self.conn.commit()

    def _apply_ranges_and_rebuild_sof_maps(self):
        """*apply the QC ranges and, when that adds a failure, rebuild the SOF maps*

        A new failure can change which product a downstream SOF should hold, so the maps are rebuilt to re-match it.
        """
        failuresBefore = self._current_session_failures()
        self._apply_qc_acceptable_ranges()
        if not self._current_session_failures() <= failuresBefore:
            self.build_sof_files()

    def _converge_session_statuses(self, snapshots):
        """*restore statuses until no restored failure changes what the remaining SOFs are built from*

        The SOF maps are built with every status empty, so a SOF downstream of a failed calibration may hold a
        different calibration than it did before the rebuild. Each pass writes the statuses of the SOFs that now
        hold the frames they held before, re-applies the QC ranges, and, when that adds a failure, rebuilds the SOF
        maps so downstream SOFs are re-matched away from the failed product. SOFs still differing afterwards are
        counted as changed.

        **Key Arguments:**

        - ``snapshots`` -- session ID to `session_status_snapshot`

        **Return:**

        - ``counts`` -- session ID to the `(restored, changed, dropped)` counts
        """
        candidates = {sessionId: frozenset(snapshot.statuses) for sessionId, snapshot in snapshots.items()}
        counts = dict.fromkeys(snapshots, (0, 0, 0))
        for _ in range(self._STATUS_RESTORE_MAX_PASSES):
            failuresBefore = self._current_session_failures()
            try:
                results = self._restore_status_pass(snapshots, candidates)
                for sessionId, result in results.items():
                    self._write_session_statuses(sessionId, result.toRestore)
                    self._restore_interrupted_markers(snapshots[sessionId], result.toRestore)
            finally:
                # A RESTORED FAIL CAN BE OVERTURNED BY QC ROWS THAT NOW PASS, AND QC FAILURES MARK THEIR PRODUCTS AGAIN.
                # THIS RUNS EVEN WHEN A RESTORE STEP RAISES, SO NO RAISED ERROR LEAVES THE QC FLAGS UN-RECOMPUTED. THE
                # ERROR ITSELF STILL PROPAGATES
                self._apply_qc_acceptable_ranges()
            counts = self._add_pass_counts(counts, results)
            candidates = {sessionId: result.pending for sessionId, result in results.items()}
            hasNewFailures = not self._current_session_failures() <= failuresBefore
            if hasNewFailures:
                self.build_sof_files()
            if not hasNewFailures or not any(candidates.values()):
                break
        else:
            self.log.debug("_converge_session_statuses: stopped at the pass limit with SOFs still differing")
        self._requeue_changed_sofs(candidates.get(self.sessionId, frozenset()))
        return {
            sessionId: (restored, changed + len(candidates[sessionId]), dropped)
            for sessionId, (restored, changed, dropped) in counts.items()
        }

    def _requeue_changed_sofs(self, changedSofs: frozenset[str]) -> None:
        """*record the products of the current session's SOFs whose calibration match changed as stale, and delete them*

        A SOF that was reduced before the refresh and now holds other frames is queued to be built again, and so are
        the SOFs built from it. Their old products stay on disk, so the recipe would refuse to run over them. They
        are written into `stale_files_pending`, with the status of the dependents cleared, in one transaction. They
        are deleted after the commit, and a kill before the delete leaves them recorded for the next SOF build. The
        SOF files of the changed SOFs and the dependents are recorded and deleted with them, and written again from
        the SOF map, so they name the calibrations the SOFs match now (DY-2644).

        **Key Arguments:**

        - ``changedSofs`` -- the current session's SOF names that still differ from the backup after the last pass
        """
        if not changedSofs:
            return
        # THE OLD SOF FILES ARE RECORDED WITH THE PRODUCTS, BECAUSE A SOF FILE THAT EXISTS IS KEPT AND WOULD STILL NAME
        # THE CALIBRATION THE SOF WAS BUILT ON. A KILL AFTER THE COMMIT LEAVES THEM RECORDED FOR THE NEXT SOF BUILD
        consumers = record_stale_products_of_changed_sofs(
            self.conn,
            self.sessionId,
            changedSofs,
            self.rootDir,
            _validate_owned_path,
            self.log,
            sofDirectory=Path(self.sessionPath) / "sof",
        )
        delete_pending_stale_files(self.conn, self.sessionId, self.rootDir, _validate_owned_path, self.log)
        self._write_sof_files()
        print(
            f"{len(changedSofs)} SOF(S) USE OTHER CALIBRATIONS THAN BEFORE THE REFRESH AND WILL BE REDUCED AGAIN: "
            f"{', '.join(sorted(changedSofs))}"
        )
        if consumers:
            print(format_requeue_summary(consumers))

    @staticmethod
    def _add_pass_counts(counts, results):
        """*add one pass's results to the running `(restored, changed, dropped)` counts*

        **Key Arguments:**

        - ``counts`` -- session ID to the counts so far
        - ``results`` -- session ID to the `status_pass_result` of the latest pass

        **Return:**

        - ``counts`` -- new session ID to counts mapping; the inputs are not changed
        """
        return {
            sessionId: (
                counts[sessionId][0] + len(result.toRestore),
                counts[sessionId][1] + len(result.changed),
                counts[sessionId][2] + len(result.dropped),
            )
            for sessionId, result in results.items()
        }

    def _current_session_failures(self):
        """*list the SOFs the current session has marked `fail`*

        **Return:**

        - ``failures`` -- frozenset of SOF names
        """
        statusColumn = validate_sql_identifier(f"status_{self.sessionId}", "status column")
        # COLUMN NAME CANNOT BE BOUND; COMPOSED FROM A VALIDATED SESSION ID AND CHECKED BY validate_sql_identifier
        sqlQuery = f"SELECT DISTINCT sof FROM product_frames WHERE {statusColumn} = 'fail';"  # noqa: S608
        return frozenset(row[0] for row in self.conn.execute(sqlQuery))

    def _restore_status_pass(self, snapshots, candidates):
        """*classify each session's candidate SOFs against the rebuilt database*

        The frames are compared with the current session's `sof_map_<id>` table, not the shared `sof_map` view.

        **Key Arguments:**

        - ``snapshots`` -- session ID to `session_status_snapshot`
        - ``candidates`` -- session ID to the SOF names still to classify

        **Return:**

        - ``results`` -- session ID to `status_pass_result`
        """
        rebuiltSofs = frozenset(row[0] for row in self.conn.execute("SELECT DISTINCT sof FROM product_frames;"))
        sofMapTable = validate_sql_identifier(f"sof_map_{self.sessionId}", "sof map table name")
        rebuiltFrameSets = read_frame_sets(self.conn, sofMapTable)
        return {
            sessionId: classify_session_sofs(snapshot, candidates[sessionId], rebuiltSofs, rebuiltFrameSets)
            for sessionId, snapshot in snapshots.items()
        }

    def _write_session_statuses(self, sessionId, sofStatuses):
        """*write SOF statuses into one session's `status_<id>` column*

        **Key Arguments:**

        - ``sessionId`` -- the session whose column is written
        - ``sofStatuses`` -- SOF name to ``pass`` or ``fail``
        """
        statusColumn = validate_sql_identifier(f"status_{_validate_session_id(sessionId)}", "status column")
        # COLUMN NAME CANNOT BE BOUND; COMPOSED FROM A VALIDATED SESSION ID AND CHECKED BY validate_sql_identifier;
        # SOF VALUES ARE BOUND
        sqlQuery = f"UPDATE product_frames SET {statusColumn} = ? WHERE sof = ?;"  # noqa: S608
        self.conn.executemany(sqlQuery, [(status, sof) for sof, status in sofStatuses.items()])
        self.conn.commit()

    def _restore_interrupted_markers(self, snapshot, restoredStatuses):
        """*write the interrupted-run marker back to the restored* ``fail`` *SOFs that held it in the backup*

        A rebuild starts from the template database, which has no `interrupted_runs` rows, so a run cut off before
        its verdict would otherwise look like one that failed its QC, and `reduce` would skip it for good (DY-2512).

        **Key Arguments:**

        - ``snapshot`` -- the `session_status_snapshot` the statuses came from
        - ``restoredStatuses`` -- SOF name to the status just restored
        """
        sessionId = _validate_session_id(snapshot.sessionId)
        sofs = sorted(sof for sof in snapshot.interrupted if restoredStatuses.get(sof) == "fail")
        with closing(self.conn.cursor()) as c:
            for sof in sofs:
                write_interrupted_marker(c, sessionId, sof)

    def _rebuild_database_that_failed_to_open(self, error):
        """*rebuild the workspace database after it repeatedly failed to open or pass its integrity check*

        A database that SQLite reports is not a database or is malformed is kept as a raw copy in `backups/`.
        Any other failure goes through the normal snapshot-first preservation. A locked or busy database is
        never rebuilt, because another process may still be writing to it.

        **Key Arguments:**

        - ``error`` -- the exception from the last failed attempt to open and check the database

        **Raises:**

        - `DatabasePreservationError` when the database is locked or busy, or could not be copied into
          `backups/`. It is then left in place, never deleted, and there is no usable database to continue with.
        """
        if _is_locked_database_error(error):
            message = (
                f"The database `{self.rootDbPath}` is locked or busy ({error}), so it has not been rebuilt. "
                "Stop any other soxspipe process using this workspace, then try again."
            )
            self.log.error(message)
            raise DatabasePreservationError(message) from error
        self.prepare(refresh=True, _failedToOpen=_is_unreadable_database_error(error))

    def _get_or_create_db_connection(self):
        """Private method to get or create the SQLite database connection, copying the template if missing."""
        import shutil
        import sqlite3 as sql
        import time

        from soxspipe.commonutils.workspace_database import connect_workspace_database

        reset = False

        self.rootDbPath = str(_validate_owned_path(self.rootDbPath, self.rootDir, "database path"))

        conn = None
        i = 0

        tries = self._DB_OPEN_ATTEMPTS

        while i < tries:
            if not conn:
                try:
                    if self.conn:
                        conn = self.conn
                except AttributeError as e:
                    self.log.debug(f"_get_or_create_db_connection: `if self.conn: conn = s...` failed, continuing: {e}")

            if not conn:
                try:
                    with open(self.rootDbPath):
                        pass
                    self.freshRun = False
                except OSError:
                    self.freshRun = True
                    emptyDb = os.path.dirname(os.path.dirname(__file__)) + "/resources/soxspipe.db"
                    shutil.copyfile(emptyDb, self.rootDbPath)
                conn = connect_workspace_database(
                    self.rootDbPath, timeout=self._DB_BUSY_TIMEOUT_SECONDS, applyBusyTimeout=False
                )
            c = conn.cursor()

            try:
                c.execute("PRAGMA integrity_check;")
                integrityCheckRows = c.fetchall()
                if integrityCheckRows != [("ok",)]:
                    raise sql.DatabaseError(f"database integrity check failed: {integrityCheckRows}")
                c.execute("PRAGMA busy_timeout = 100000")

                i = tries + 1
            except Exception as error:
                # DATABASE IS BROKEN, REPLACE WITH EMPTY ONE
                lastError = error
                i += 1
                c.close()
                conn.close()
                try:
                    del conn
                    del self.conn
                except (AttributeError, NameError, UnboundLocalError) as e:
                    self.log.debug(f"_get_or_create_db_connection: `del conn` failed, continuing: {e}")

                # ANOTHER CONNECTION HOLDS THE DATABASE, SO REFUSE AT ONCE INSTEAD OF RETRYING
                if _is_locked_database_error(lastError):
                    self._rebuild_database_that_failed_to_open(lastError)

                time.sleep(1)

                if i > tries - 1:
                    self._rebuild_database_that_failed_to_open(lastError)
                    if not reset:
                        reset = True
                conn = connect_workspace_database(
                    self.rootDbPath, timeout=self._DB_BUSY_TIMEOUT_SECONDS, applyBusyTimeout=False
                )
                c = conn.cursor()
        c.execute("PRAGMA busy_timeout = 100000")

        c.close()

        return conn, reset

    # DISPLAY COLUMNS SHARED BY get_incomplete_raw_frames_set AND get_blocking_calibration_sets
    _INCOMPLETE_SET_DISPLAY_COLUMNS = [
        "eso seq arm",
        "mjd-obs",
        "eso dpr tech",
        "eso dpr type",
        "slit",
        "eso obs name",
        "eso obs id",
    ]

    # METHOD TO GROUP INCOMPLETE RAW-FRAME SETS AND WORK OUT WHICH CALIBRATIONS EACH GROUP LACKS, AND WHY
    def _missing_calibrations_by_group(self):
        """*group incomplete science and flux-standard sets and find which calibrations each group lacks, and why*

        Called once per report by `get_incomplete_sets_report`, which both `get_incomplete_raw_frames_set`
        and `get_blocking_calibration_sets` build on, so a report never re-runs this grouping-plus-reason
        pass twice.

        **Return:**

        - ``groups`` -- list of `(displayValues, mergedPositions, reasons, matchContext)` tuples, one per
          distinct combination of `_INCOMPLETE_SET_DISPLAY_COLUMNS`. `mergedPositions` is `{calibration
          type: position in the sof map}`, unioned across every sof sharing that display row. `reasons` is
          `{calibration type: reason string}` from `missing_reasons`, empty when nothing is missing.
          `matchContext` is the group's own `(binning, rospeed, gain)`, taken from its first sof, passed
          to `missing_reasons` so the gated types (`mbias`, `mdark`, `mflat`) are classified against the same
          mode the group is in.
        """
        import pandas as pd

        # FLUX-STANDARD SETS ARE LISTED TOO, SO A RUN THAT CANNOT MAKE A RESPONSE CURVE SAYS SO (DY-2517)
        recipeMarks = ", ".join("?" for _ in FLUX_STANDARD_RECIPES)
        typeMarks = ", ".join("?" for _ in FLUX_STANDARD_DPR_TYPES)
        query = (
            'select "eso seq arm", round("mjd-obs",1) as "mjd-obs", "eso dpr tech","eso dpr type","slit",'  # noqa: S608
            '"eso obs name","eso obs id", sof, recipe, binning, rospeed, gain from raw_frame_sets '
            'where complete = 0 and (recipe in ("nod_obj","stare_obj","offset_obj") '
            f'or (recipe in ({recipeMarks}) and "eso dpr type" in ({typeMarks})))'
        )
        # ONLY PLACEHOLDERS ARE INTERPOLATED; THE RECIPES AND DPR TYPES ARE BOUND
        rawSets = pd.read_sql(query, con=self.conn, params=(*FLUX_STANDARD_RECIPES, *FLUX_STANDARD_DPR_TYPES))
        isFluxStandard = rawSets["recipe"].isin(FLUX_STANDARD_RECIPES)
        rawSets = rawSets.assign(
            **{
                "eso dpr type": rawSets["eso dpr type"].where(
                    ~isFluxStandard, rawSets["eso dpr type"] + FLUX_STANDARD_MARK
                )
            }
        )

        # SOF MAP MAY NOT BE LOADED YET IF THIS data_organiser WAS BUILT WITHOUT CALLING prepare() FIRST
        if not hasattr(self, "sofMapLookup"):
            self._select_instrument()

        # SOF MAP IS STILL ABSENT IF _select_instrument RETURNED EARLY (NO raw_frames TABLE, NO INSTRUMENT YET)
        missingBySof = find_missing_calibrations(self.conn, rawSets, getattr(self, "sofMapLookup", None))

        armIndex = self._INCOMPLETE_SET_DISPLAY_COLUMNS.index("eso seq arm")
        missingTypes = {calibrationType for positions in missingBySof.values() for calibrationType in positions}
        waits = interrupted_waits(self.conn, missingTypes, interrupted_sofs(self.conn, self.sessionId))
        groups = []
        for displayValues, group in rawSets.groupby(self._INCOMPLETE_SET_DISPLAY_COLUMNS, sort=False, dropna=False):
            mergedPositions = {}
            for sof in group["sof"]:
                for calibrationType, position in missingBySof.get(sof, {}).items():
                    mergedPositions[calibrationType] = min(position, mergedPositions.get(calibrationType, position))
            # A DISPLAY GROUP IS ONE OBSERVATION, SO EVERY SOF IN IT SHARES ONE MODE -- THE FIRST ROW STANDS FOR ALL
            matchContext = tuple(
                None if pd.isna(value) else value for value in group[["binning", "rospeed", "gain"]].iloc[0]
            )
            reasons = (
                missing_reasons(
                    self.conn, mergedPositions, displayValues[armIndex], *matchContext, instrument=self.instrument
                )
                if mergedPositions
                else {}
            )
            # A SET THAT WAITS FOR AN INTERRUPTED CALIBRATION IS NOT MISSING IT: SAY WHICH SOF IT WAITS FOR
            reasons = {
                **reasons,
                **interrupted_reasons(waits, mergedPositions, group["sof"]),
            }
            groups.append((displayValues, mergedPositions, reasons, matchContext))

        return groups

    # METHOD TO BUILD THE INCOMPLETE-SETS AND BLOCKING-SETS TABLES FROM ONE SHARED GROUPING PASS
    def get_incomplete_sets_report(self):
        """*return the incomplete-sets and blocking-sets tables together, from one grouping pass*

        `get_incomplete_raw_frames_set` and `get_blocking_calibration_sets` each call
        `_missing_calibrations_by_group` on their own for standalone use; this method computes it once
        and builds both tables from that one result, which is what `prepare` and `reducer.reduce` use so
        printing the report never re-runs the grouping-plus-reason SQL pass twice.

        **Return:**

        - ``(incompleteSets, blockingSets)`` -- the same two dataframes `get_incomplete_raw_frames_set`
          and `get_blocking_calibration_sets` return
        """
        groups = self._missing_calibrations_by_group()
        return self._incomplete_sets_frame(groups), self._blocking_sets_frame(groups)

    # METHOD TO RETURN ALL THE RAW FRAME SETS THAT ARE NOT COMPLETE FROM THE DATABASE AS A PANDAS TABLE
    def get_incomplete_raw_frames_set(self):
        """*return the science and flux-standard raw-frame sets that cannot be reduced yet, and the calibrations each
        one lacks*

        Object sets (`nod_obj`, `stare_obj`, `offset_obj`) and flux-standard sets (`nod_std`, `stare_std` with an
        `eso dpr type` of `STD,FLUX` or `STD`) are listed. A flux-standard row has `FLUX_STANDARD_MARK` after its
        `eso dpr type`.

        **Return:**

        - ``incompleteSets`` -- dataframe with one row per distinct combination of the display columns
          (`eso seq arm`, `mjd-obs`, `eso dpr tech`, `eso dpr type`, `slit`, `eso obs name`, `eso obs id`)
          plus a `missing calibrations` column. That column lists, in sof-map order, the calibrations with no
          passing row in their `cal_<type>` view, each with why it is missing (`failed QC`, `failed run`,
          `not yet reduced`, `not observed` or `no match`), or `unknown` if none can be found. When several
          sofs share one display row, the column lists every calibration that any one of them lacks. The
          frame is empty when every science set is complete.
        """
        return self._incomplete_sets_frame(self._missing_calibrations_by_group())

    def _incomplete_sets_frame(self, groups):
        """*build the `get_incomplete_raw_frames_set` dataframe from an already-computed `groups` list*"""
        import pandas as pd

        rows = [
            [*displayValues, describe_missing(mergedPositions, reasons)]
            for displayValues, mergedPositions, reasons, _ in groups
        ]
        return pd.DataFrame(rows, columns=[*self._INCOMPLETE_SET_DISPLAY_COLUMNS, "missing calibrations"])

    # METHOD TO NAME THE RAW SOFS RESPONSIBLE FOR EACH MISSING CALIBRATION, WHERE THAT IS KNOWN
    def get_blocking_calibration_sets(self):
        """*name the raw sofs blocking each missing calibration currently reported as failed QC, a failed
        run, or not yet reduced*

        For `mbias`, `mdark` and `mflat` this is scoped to the group's own binning/readout speed/gain (see
        `missing_calibrations.calibration_match_clause`); every other type is arm-only, since its
        `cal_<type>` view does not hard-gate on mode either.

        **Return:**

        - ``blockingSets`` -- dataframe with columns `eso seq arm`, `calibration`, `sof`, `recipe`, `reason`,
          `detail` (the first line of the failure message, or `None` when the reason is `not yet reduced`).
          Empty when nothing is currently missing for any of these three reasons.
        """
        return self._blocking_sets_frame(self._missing_calibrations_by_group())

    def _blocking_sets_frame(self, groups):
        """*build the `get_blocking_calibration_sets` dataframe from an already-computed `groups` list*"""
        import pandas as pd

        columns = ["eso seq arm", "calibration", "sof", "recipe", "reason", "detail"]

        pairs = set()
        for displayValues, _, reasons, matchContext in groups:
            arm = displayValues[self._INCOMPLETE_SET_DISPLAY_COLUMNS.index("eso seq arm")]
            for calibrationType, reason in reasons.items():
                if reason in (FAILED_QC, FAILED_RUN, NOT_YET_REDUCED):
                    pairs.add((arm, calibrationType, reason, matchContext))

        rows = []
        interrupted = interrupted_sofs(self.conn, self.sessionId)
        for arm, calibrationType, reason, matchContext in sorted(pairs, key=lambda pair: pair[:3]):
            recipes = CALIBRATION_RECIPES.get(calibrationType, (calibrationType,))
            placeholders = ", ".join("?" for _ in recipes)
            matchClause, matchParams = calibration_match_clause(
                calibrationType, arm, *matchContext, instrument=self.instrument
            )
            if reason in (FAILED_QC, FAILED_RUN):
                # GROUPED: A FAILED RECIPE RUN CAN LEAVE SEVERAL PRODUCT FILES (E.G. A TABLE AND A RESPONSE
                # CURVE) UNDER ONE sof, EACH CARRYING THE SAME error_message -- ONE ROW PER sof, NOT PER FILE
                sqlQuery = (
                    f"SELECT sof, recipe, MIN(error_message) FROM failed_products "  # noqa: S608
                    f'WHERE recipe IN ({placeholders}) AND "eso seq arm" = ?{matchClause} GROUP BY sof, recipe'
                )
                # RECIPE NAMES COME FROM CALIBRATION_RECIPES (A MODULE CONSTANT), NOT USER INPUT; ALL VALUES ARE BOUND
                wantQc = reason == FAILED_QC
                candidates = self.conn.execute(sqlQuery, (*recipes, arm, *matchParams))
                matches = [
                    (sof, recipe, errorMessage)
                    for sof, recipe, errorMessage in candidates
                    if bool((errorMessage or "").startswith(QC_FAILURE_MESSAGE_PREFIX)) == wantQc
                ]
            else:
                sqlQuery = (
                    f"SELECT sof, recipe, NULL FROM raw_frame_sets "  # noqa: S608
                    f'WHERE recipe IN ({placeholders}) AND "eso seq arm" = ? '
                    f"AND complete = 0{matchClause} GROUP BY sof, recipe"
                )
                matches = list(self.conn.execute(sqlQuery, (*recipes, arm, *matchParams)))
            for sof, recipe, errorMessage in matches:
                detail = errorMessage.splitlines()[0] if errorMessage else None
                if sof in interrupted:
                    # THE STORED TEXT (E.G. THE CRASH MESSAGE) STAYS VISIBLE BESIDE THE INTERRUPTED TEXT
                    detail = f"{detail} | {INTERRUPTED_MESSAGE}" if detail else INTERRUPTED_MESSAGE
                rows.append([arm, calibrationType, sof, recipe, reason, detail])

        return pd.DataFrame(rows, columns=columns)

    def _select_instrument(self, inst=False):
        """Select the instrument and set related attributes."""
        from soxspipe.commonutils import keyword_lookup
        from soxspipe.commonutils.yaml_loader import load_packaged_yaml

        if inst:
            rawInstrument = inst
        else:
            try:
                c = self.conn.cursor()
                sqlQuery = "select instrume from raw_frames where instrume is not null limit 1"
                c.execute(sqlQuery)
                rawInstrument = c.fetchall()[0][0]
                c.close()
            except (AttributeError, IndexError, sqlite3.OperationalError) as e:
                self.log.debug(f"_select_instrument: `c = self.conn.cursor()` failed, continuing: {e}")
                return

        # THE DATABASE KEEPS THE RAW INSTRUME VALUE; EVERYTHING AFTER THIS READS THE IDENTIFIER
        self.instrument = instrument_identifier(rawInstrument)

        # SETUP THE KEYWORD LOOKUP FUNCTION
        self.kw = keyword_lookup(log=self.log, instrument=self.instrument).get

        # SETUP SOF MAP
        yamlFilePath = os.path.dirname(os.path.dirname(__file__)) + "/resources/" + self.instrument + "_sof_map.yaml"

        # YAML CONTENT TO DICTIONARY
        self.sofMapLookup = load_packaged_yaml(yamlFilePath)

    def _flag_files_to_ignore(self):
        """*Flag files to ignore based on settings and reduction order*"""

        # RUNS FIRST, SO ITS LOG LINE COUNTS EVERY NEW OFFSET-MODE STANDARD FRAME, EVEN ONE A LATER RULE ALSO FLAGS
        reject_offset_standard_frames(self.conn, self.log)

        # FLAG FILES TO IGNORE BASED ON REDUCTION ORDER
        c = self.conn.cursor()
        placeholders = ", ".join("?" for _ in self.reductionOrder)
        sqlQuery = f"update raw_frames set ignore = 1 WHERE `eso dpr type` not in ({placeholders})"  # noqa: S608
        sqlParams = list(self.reductionOrder)

        # THE SKY FRAMES OF THE SOXS OFFSET TEMPLATES ARE THE OFF FRAMES OF THE OFFSET SOFS, SO THEY ARE KEPT (DY-2355).
        # A WORKSPACE PREPARED BEFORE THAT FLAGGED THEM, SO THEIR FLAG IS CLEARED FIRST AND THE RULES BELOW FLAG THEM
        # AGAIN WHEN ANOTHER RULE APPLIES. NOTHING ELSE SETS `ignore`: EVERY RULE USES ONLY THE ROW AND THE SETTINGS
        if self.instrument == SOXS_INSTRUMENT:
            techPlaceholders = ", ".join("?" for _ in OFFSET_TECHNIQUES)
            offsetSky = f"`eso dpr type` = ? AND IFNULL(`eso dpr tech`, '') IN ({techPlaceholders})"
            offsetSkyParams = [SKY_TYPE, *OFFSET_TECHNIQUES]
            # ONLY LITERAL ? PLACEHOLDERS ARE INTERPOLATED; ALL VALUES ARE BOUND
            c.execute(f"update raw_frames set ignore = 0 WHERE ignore = 1 AND {offsetSky}", offsetSkyParams)  # noqa: S608
            sqlQuery += f" AND NOT ({offsetSky})"
            sqlParams += offsetSkyParams
        c.execute(sqlQuery, sqlParams)
        self.conn.commit()

        self._reject_warm_nir_frames()

        # FLAG STANDARDS NOT IN STATIC LIBRARY TO IGNORE
        sqlQuery = """UPDATE raw_frames
        SET IGNORE = 1
        WHERE rowid IN (
            SELECT rowid
            FROM (
                SELECT
                    rowid,
                    replace(replace(replace(IFNULL("eso obs name","") || IFNULL("eso obs targ name",""), "_", ""), " ", ""), "-", "") AS matchStr,
                    "eso dpr type" AS dprType
                FROM raw_frames
            )
            WHERE
                dprType LIKE "%STD,FLUX%"
                AND NOT (
                    matchStr LIKE "%GD71%" OR
                    matchStr LIKE "%LTT3218%" OR
                    matchStr LIKE "%GD153%" OR
                    matchStr LIKE "%EG274%" OR
                    matchStr LIKE "%LTT7987%" OR
                    matchStr LIKE "%FEIGE110%" OR
                    matchStr LIKE "%EG21%" OR
                    matchStr LIKE "%CD3017706%" OR
                    matchStr LIKE "%CD3810980%" OR
                    matchStr LIKE "%CD325613%" OR
                    matchStr LIKE "%CPD69177%"
            )
        );"""
        c.execute(sqlQuery)
        self.conn.commit()

        # FLAG SIMULATION FILES TO IGNORE
        sqlQuery = "update raw_frames set ignore = 1 WHERE `eso dpr type` not like '%OBJECT%' and `eso dpr type` not like '%STD%' and simulation = 1"
        c.execute(sqlQuery)
        self.conn.commit()

        # FLAG DFLATS TO IGNORE IF SPECIFIED IN SETTINGS
        if "ignore-dflats" in self.settings and self.settings["ignore-dflats"]:
            sqlQuery = "update raw_frames set ignore = 1 WHERE `eso dpr type` like '%DFLAT%'"
            c.execute(sqlQuery)
            self.conn.commit()

        # FLAG DOME FLATS TO IGNORE IF SPECIFIED IN SETTINGS
        if "ignore-dome-flats" in self.settings and self.settings["ignore-dome-flats"]:
            sqlQuery = "update raw_frames set ignore = 1 WHERE `eso dpr type` like '%DOME,FLAT%'"
            c.execute(sqlQuery)
            self.conn.commit()

        # A SOXS BIAS OR DARK NEVER USES THE SLIT, SO AN UNDEFINED SLIT WHEEL DOES NOT SPOIL IT, IN ANY ARM (DY-2394).
        # X-SHOOTER KEEPS THE OLD RULE: EVERY FRAME WITH AN UNDEFINED SLIT IS IGNORED
        slitFreeTypes = SLIT_FREE_DPR_TYPES if self.instrument == SOXS_INSTRUMENT else ()
        sqlQueries = [
            (
                "update raw_frames set ignore = 1 WHERE `slit` = 'UNDEFINED' "
                "AND IFNULL(`eso dpr type`, '') NOT IN (SELECT value FROM json_each(?))",
                (json.dumps(slitFreeTypes),),
            ),
            ("update raw_frames set ignore = 1 WHERE `eso dpr type` like '%FLAT%' and `slit` = 'BLANK'", ()),
            ("update raw_frames set ignore = 1 WHERE `eso seq arm` = 'ACQ'", ()),
        ]
        for sqlQuery, sqlParams in sqlQueries:
            c.execute(sqlQuery, sqlParams)
            self.conn.commit()
        c.close()

        self._reject_blank_slit_pinhole_arcs()

    def _reject_warm_nir_frames(self) -> None:
        """*flag SOXS NIR frames taken with a warm detector to ignore, and log each night's rejection*

        A NIR frame whose detector temperature (`ESO INS TEMP217 VAL`, the `nir temp k` column) is above the
        `nir-max-detector-temp-k` setting (80 K by default) was taken while the detector was warming, and its read
        noise and dark level are wrong. The good frames read 48 K or less. A frame with no temperature, or with a
        temperature that is not a number, is kept. The flag lives in the `raw_frames` table. X-Shooter frames are not
        touched.

        **Raises:**

        - ``ValueError`` -- when the `nir-max-detector-temp-k` setting is not a finite, non-negative number
        """
        self.log.debug("starting the ``_reject_warm_nir_frames`` method")

        if self.instrument != SOXS_INSTRUMENT:
            return

        rawLimit = self.settings.get(NIR_MAX_DETECTOR_TEMP_SETTING, NIR_MAX_DETECTOR_TEMP_DEFAULT_K)
        try:
            limitK = math.nan if isinstance(rawLimit, bool) else float(rawLimit)
        except (TypeError, ValueError):
            limitK = math.nan
        if not math.isfinite(limitK) or limitK < 0:
            raise ValueError(
                f"the `{NIR_MAX_DETECTOR_TEMP_SETTING}` setting must be a finite, non-negative number of kelvin, "
                f"not `{rawLimit}`"
            )

        c = self.conn.cursor()
        c.execute(
            "SELECT uuid, `night start date`, `nir temp k` FROM raw_frames "
            "WHERE `eso seq arm` = 'NIR' AND typeof(`nir temp k`) IN ('integer', 'real') AND `nir temp k` > ? "
            "AND ignore = 0 ORDER BY file",
            (limitK,),
        )
        rejected = c.fetchall()
        c.executemany("UPDATE raw_frames SET ignore = 1 WHERE uuid = ?", [(row[0],) for row in rejected])
        self.conn.commit()
        c.close()

        temperaturesByNight = {}
        for _, night, temperature in rejected:
            temperaturesByNight.setdefault(night, []).append(temperature)
        for night, temperatures in sorted(temperaturesByNight.items()):
            self.log.info(
                f"ignored {len(temperatures)} NIR frames of the night starting {night}: the detector temperature "
                f"(`ESO INS TEMP217 VAL`) reads {min(temperatures):.1f} to {max(temperatures):.1f} K, above the "
                f"limit of {limitK:g} K (`{NIR_MAX_DETECTOR_TEMP_SETTING}` setting)"
            )

        self.log.debug("completed the ``_reject_warm_nir_frames`` method")

    def _reject_blank_slit_pinhole_arcs(self) -> None:
        """*flag SOXS pinhole and multi-pinhole arcs taken with a blank slit to ignore, and log each one*

        The slit-wheel keyword of the frame's arm (`ESO INS NISE NAME` on the NIR, `ESO INS VISE NAME` on the VIS) is
        held in the `slit` column. A pinhole (`ECHELLE,PINHOLE`) or multi-pinhole (`ECHELLE,MULTI-PINHOLE`) arc whose
        slit wheel reads `BLANK` carries no pinhole spots, so no dispersion-solution or spatial-solution SOF may be
        built from it. The flag lives in the `raw_frames` table, which `raw_frames_valid`
        filters on, so a later `prepare` does not group the frame again. X-Shooter frames are not touched.
        """
        self.log.debug("starting the ``_reject_blank_slit_pinhole_arcs`` method")

        if self.instrument != SOXS_INSTRUMENT:
            return

        c = self.conn.cursor()
        c.execute(
            "SELECT uuid, file, `eso seq arm`, `eso dpr tech` FROM raw_frames "
            "WHERE `eso dpr tech` IN ('ECHELLE,PINHOLE', 'ECHELLE,MULTI-PINHOLE') AND `slit` = 'BLANK' AND ignore = 0 "
            "ORDER BY file"
        )
        rejected = c.fetchall()
        c.executemany("UPDATE raw_frames SET ignore = 1 WHERE uuid = ?", [(row[0],) for row in rejected])
        self.conn.commit()
        c.close()

        for _, fileName, arm, tech in rejected:
            self.log.info(
                f"rejected the {tech} frame `{fileName}` ({arm} arm): its slit wheel reads BLANK, "
                "so it has no pinhole spots and is not used to build a dispersion-solution or spatial-solution SOF"
            )

        self.log.debug("completed the ``_reject_blank_slit_pinhole_arcs`` method")

    def _require_calibration_matches_table(self):
        """*stop with a clear message when the workspace database predates the `calibration_matches` table*

        **Raises:**

        - ``OutdatedWorkspaceError`` -- when the table is missing; `soxspipe prep --refresh` rebuilds the database
        """
        if not has_calibration_matches_table(self.conn):
            raise OutdatedWorkspaceError()

    def _calibration_completeness_select_query(self, recipe, arm, ttype, calType, optionalCalTypes=()):
        """*build the `(sql, params)` pair that finds product SOFs whose calibration prerequisites are satisfied*

        `recipe`, `arm` and `ttype` come from the instrument's `sof_map.yaml`
        resource, so they are bound as `?` parameters rather than
        interpolated into the SQL text. `calType` entries are calibration
        type names used as *table-name* identifiers (`cal_<type>`), which
        SQLite cannot bind, so each is checked against the safe-identifier
        grammar instead.

        **Key Arguments:**

        - ``recipe`` -- the recipe name to filter product SOFs by
        - ``arm`` -- the instrument arm to filter product SOFs by
        - ``ttype`` -- the raw `eso dpr type` this group was built from (adds an extra filter for `STD` types)
        - ``calType`` -- the list of calibration type names this recipe depends on. This is only ever called for a recipe that has at least one, so an empty list is not a supported input and produces invalid SQL (`AND ;`), matching the pre-refactor behaviour it replaces.
        - ``optionalCalTypes`` -- the optional calibration type names of this recipe. A SOF does not need one, but it
          waits when its match is an interrupted product (see `calibration_matching`)

        **Return:**

        - ``sqlQuery`` -- the parameterized select
        - ``sqlParams`` -- the parameters to bind against ``sqlQuery``

        **Raises:**

        - ``UnsafeSqlIdentifierError`` -- if any entry in ``calType`` or ``optionalCalTypes`` fails the safe-identifier
          grammar
        """
        params = [recipe, arm]

        extraType = ""
        if "STD" in ttype:
            extraType = 'AND "eso dpr type" = ?'
            params.append(ttype)

        calTables = [validate_sql_identifier(f"cal_{ct}", "calibration table name") for ct in calType]
        exists = " AND ".join(
            f"EXISTS (SELECT 1 FROM {calTable} WHERE {calTable}.sof = p.sof "  # noqa: S608
            f"AND ({calTable}.upstream_status = 'pass' OR {calTable}.upstream_status IS NULL))"
            for calTable in calTables
        )

        # THE MATCHER GIVES A SOF A `fail` ROW WHEN ITS NEAREST CALIBRATION IS INTERRUPTED, AND THE SOF WAITS FOR IT
        optionalTables = [validate_sql_identifier(f"cal_{ct}", "calibration table name") for ct in optionalCalTypes]
        notWaiting = "".join(
            f" AND NOT EXISTS (SELECT 1 FROM {calTable} WHERE {calTable}.sof = p.sof "  # noqa: S608
            f"AND {calTable}.upstream_status = 'fail')"
            for calTable in [*calTables, *optionalTables]
        )

        sqlQuery = f"""select sof from product_frames_plus as p
            WHERE complete < 1
            AND recipe = ?
            AND "eso seq arm" = ?
            {extraType}
            AND {exists}{notWaiting};"""  # noqa: S608

        return sqlQuery, tuple(params)

    def _calibration_completeness_update_query(self, containerSofs):
        """*build the `(sql, params)` pair that marks product SOFs calibration-complete*

        `containerSofs` are sof filenames read back from a prior query, so
        they are bound as `?` parameters rather than joined into the SQL
        text. An empty list matches no row, since `sof in ()` is invalid
        SQLite syntax.

        **Key Arguments:**

        - ``containerSofs`` -- the list of sof filenames to mark complete

        **Return:**

        - ``sqlQuery`` -- the parameterized update
        - ``sqlParams`` -- the parameters to bind against ``sqlQuery``
        """
        if not containerSofs:
            return (
                "UPDATE product_frames as p SET complete = -1 WHERE complete < 1 And sof in (NULL)",
                (),
            )

        placeholders = ", ".join("?" for _ in containerSofs)
        sqlQuery = (
            f"UPDATE product_frames as p SET complete = -1 WHERE complete < 1 "  # noqa: S608
            f"And sof in ({placeholders})"
        )
        return sqlQuery, tuple(containerSofs)

    def _calibration_raw_frames_query(self, calibrationType):
        """*build the select that pulls raw calibration frames newly marked complete for one calibration type*

        `calibrationType` is used as a *table-name* identifier (`cal_<type>`),
        which SQLite cannot bind, so it is checked against the safe-identifier
        grammar instead.

        **Key Arguments:**

        - ``calibrationType`` -- the calibration type name (e.g. `bias`, `dark`)

        **Return:**

        - ``sqlQuery`` -- the select, safe to run with no bound parameters

        **Raises:**

        - ``UnsafeSqlIdentifierError`` -- if ``calibrationType`` fails the safe-identifier grammar
        """
        calTable = validate_sql_identifier(f"cal_{calibrationType}", "calibration table name")
        return (
            f"select {calTable}.file, {calTable}.upstream_tag as tag, product_frames.sof, "  # noqa: S608
            f"{calTable}.filepath, product_frames.complete from product_frames, {calTable} "
            f"where product_frames.complete = -1 and product_frames.sof={calTable}.sof;"
        )

    def _requeue_recovered_dependents(self, recoveredSofs):
        """*queue the SOFs built on a fallback for a calibration that has recovered, and pin their names*

        A calibration that failed its QC made its dependents fall back to the next nearest one. Now that it passes,
        they are built again from it. The recovered SOFs are ``recoveredSofs`` and the session's pending recoveries
        (see `recovered_pending`).

        **Key Arguments:**

        - ``recoveredSofs`` -- the SOF names that went from a failed run to a pass

        **Return:**

        - ``(fallbackSofs, fallbackConsumers)`` -- the queued SOFs, and the SOFs built from them, each as SOF name to
          (recipe, raw frame filepaths)
        """
        fallbackSofs, fallbackConsumers = requeue_fallback_dependents(
            self.conn,
            self.sessionId,
            recoveredSofs,
            self.rootDir,
            _validate_owned_path,
            self.log,
            supersededFilepaths=self._superseded_nod_product_filepaths(),
            instrument=self.instrument,
        )
        self.pinnedSofNames = {**self.pinnedSofNames, **fallbackSofs}
        self.pinnedConsumerNames = {**self.pinnedConsumerNames, **fallbackConsumers}
        return fallbackSofs, fallbackConsumers

    def build_sof_files(self, rejoinLateFrames=False, recoveredSofs: Iterable[str] = ()):  # noqa: PLR0915
        """*scan the raw frame table to generate the listing of products that are expected to be created and then write out all of the needed SOF files*

        **Key Arguments:**

        - ``rejoinLateFrames`` -- when True, the session regroups every raw frame in the workspace, whatever
          `raw_frames.processed` says. A set keeps its SOF name and status when its frames are unchanged. A raw frame
          added after its set was grouped rejoins that set, which is reset in this session to be reduced again.
          `prepare`, `session_create` and `session_switch` ask for this; `session_refresh` does not and groups only
          the frames that are in none of this session's sets
        - ``recoveredSofs`` -- the SOF names that went from a failed run to a pass. The SOFs built on a fallback for
          their products, and the SOFs built from those, are queued to be built again (DY-2513)

        **Usage:**

        ```python
        self.build_sof_files()
        ```
        """
        self.log.debug("starting the ``_populate_product_frames_db_table`` method")

        import pandas as pd

        self._require_calibration_matches_table()
        statusColumn = validate_sql_identifier(f"status_{self.sessionId}", "status column")

        # THE LOOP BELOW DROPS FROM THE SOF MAP EVERY SET THAT USES A FAILED OR INCOMPLETE PRODUCT, SO THE SETS
        # BUILT FROM A REJOINED SET ARE FOUND IN THIS COPY OF THE MAP INSTEAD
        mapSnapshot = self._snapshot_session_map(self.sessionId) if rejoinLateFrames else None

        c = self.conn.cursor()
        sqlQuery = f"update product_frames set status = {statusColumn};"  # noqa: S608
        c.execute(sqlQuery)
        # THE CALIBRATIONS WHOSE LAST RUN WAS CUT OFF: THEIR DEPENDENTS WAIT FOR THEM INSTEAD OF FALLING BACK (DY-2513)
        interruptedSofs = interrupted_sofs(self.conn, self.sessionId)
        sqlQuery = "update raw_frames set processed = 0 where processed < 0;"
        c.execute(sqlQuery)
        # A SOF IS MARKED -1 ONLY WITHIN ONE BUILD; A -1 LEFT BY AN INTERRUPTED BUILD WOULD OTHERWISE BE PROMOTED TO
        # COMPLETE WITHOUT ITS CALIBRATIONS BEING CHECKED
        sqlQuery = "update product_frames set complete = 0 where complete = -1;"
        c.execute(sqlQuery)

        # THE MAP IS READ BEFORE THE LOOP BELOW DROPS THE SETS THAT USE A FAILED PRODUCT
        sofMapTableName = validate_sql_identifier(f"sof_map_{self.sessionId}", "sof map table name")
        fallbackSofs, fallbackConsumers = self._requeue_recovered_dependents(recoveredSofs)

        # CLEAN UP FAILED FILES
        # DELETE FROM
        count = 0
        oldCount = -1
        while count != oldCount:
            oldCount = count
            c = self.conn.cursor()
            sqlQuery = "select distinct sof from sof_map where filepath in (  select p.filepath from sof_map s, product_frames p where p.filepath=s.filepath and (p.status = 'fail' or p.complete < 1));"
            compromisedSofs = pd.read_sql(sqlQuery, con=self.conn)["sof"].tolist()
            count = len(compromisedSofs)

            sqlQuery = "update product_frames set complete = 0 where (status != 'fail' or status is null) and sof in (select distinct sof from  sof_map where filepath in (  select p.filepath from sof_map s, product_frames p where p.filepath=s.filepath and (p.status = 'fail' or p.complete < 1)));"
            c.execute(sqlQuery)

        sqlQueries = [
            "update raw_frames set processed = 0 where file in (select file from sof_map where sof in (select distinct sof from  sof_map where filepath in (  select p.filepath from sof_map s, product_frames p where p.filepath=s.filepath and (p.status = 'fail' or p.complete < 1))));",
            "update raw_frame_sets set complete = 0 where sof in (select distinct sof from  sof_map where filepath in (  select p.filepath from sof_map s, product_frames p where p.filepath=s.filepath and (p.status = 'fail' or p.complete < 1)));",
            f"delete from {sofMapTableName} where sof in (  select s.sof from sof_map s, product_frames p where p.filepath=s.filepath and (p.status = 'fail' or p.complete < 1));",  # noqa: S608
            "update raw_frames set processed = -1 where file in (select distinct s.file from sof_map s, product_frames p where p.sof=s.sof and p.status = 'fail');",
            "update raw_frames set lamp = null, slit = null, slitmask = null where `eso dpr type` in ('BIAS','DARK');",
            "update raw_frames set rospeed = null where rospeed = -1;",
            """WITH s AS (
                    SELECT
                        uuid,
                        "file",
                        "eso tpl start",
                        "eso tpl expno" AS expno,
                        CASE
                            WHEN LAG("eso tpl expno") OVER (ORDER BY "eso tpl start", "eso tpl expno") IS NULL THEN 1
                            WHEN "eso tpl expno" <= LAG("eso tpl expno") OVER (ORDER BY "eso tpl start", "eso tpl expno") THEN 1
                            WHEN "eso tpl name" != LAG("eso tpl name") OVER (ORDER BY "eso tpl start", "eso tpl expno") THEN 1
                            ELSE 0
                        END AS new_set
                    FROM raw_frames
                ),
                g AS (
                    SELECT
                        uuid,
                        "file",
                        "eso tpl start", 
                        expno,
                        SUM(new_set) OVER (ORDER BY "eso tpl start", expno ROWS UNBOUNDED PRECEDING) AS grp
                    FROM s
                ),
                -- Combine labeling and sizing in one pass
                set_info AS (
                    SELECT
                        grp,
                        FIRST_VALUE("file") OVER (PARTITION BY grp ORDER BY "eso tpl start", expno) AS set_file,
                        COUNT(*) OVER (PARTITION BY grp) AS set_size
                    FROM g
                ),
                -- Create final mapping
                final_mapping AS (
                    SELECT DISTINCT
                        g.uuid,
                        si.set_file,
                        si.set_size
                    FROM g
                    JOIN set_info si ON g.grp = si.grp
                )
                UPDATE raw_frames
                SET
                    set_first_file = fm.set_file,
                    set_size = fm.set_size
                FROM final_mapping fm
                WHERE raw_frames.uuid = fm.uuid;
         """,
        ]
        for sqlQuery in sqlQueries:
            c = self.conn.cursor()
            c.execute(sqlQuery)
            c.close()

        # EVERY SESSION GROUPS EVERY RAW FRAME (DY-274), SO `processed` IS RE-DERIVED FROM THIS SESSION'S OWN MAP, AND A
        # SET THAT IS IN NO MAP OF THIS SESSION IS COMPLETED AGAIN BELOW, WHOEVER BUILT IT FIRST
        if rejoinLateFrames:
            self._start_session_regroup(sofMapTableName)

        # A FRAME ADDED AFTER ITS SET WAS GROUPED REJOINS THAT SET, WHICH IS THEN GROUPED AND REDUCED AGAIN
        rejoined, consumers = self._rejoin_late_frames(sofMapTableName, mapSnapshot) if rejoinLateFrames else ({}, {})
        compromisedSofs = (
            compromisedSofs + sorted(rejoined) + sorted(consumers) + sorted(fallbackSofs) + sorted(fallbackConsumers)
        )

        sofNamePins = {**self.pinnedSofNames, **self.pinnedConsumerNames}
        regroupedSofs = set()
        knownSetsByRecipe = {}
        if rejoinLateFrames:
            # SETS KEEP THE NAMES AND THE FRAMES THEY HAVE IN THIS SESSION AND IN THE OTHERS; A SET THAT GAINED A
            # LATE FRAME IS LEFT OUT OF THE FRAME LABELS SO ITS OLD FRAMES GROUP WITH THE NEW ONE
            sofNamePins = collect_sof_name_pins(self.conn, sofMapTableName, sofNamePins)
            regroupedSofs = set(rejoined) | set(self.pinnedSofNames)
            knownSetsByRecipe = {
                recipe: partition_labels(sofNamePins, recipe, regroupedSofs)
                for recipe in {filters["recipe"] for filters in self.sofMapLookup.values()}
            }

        # DELETE COMPROMISED SOF FILES
        self._delete_sof_files(Path(self.sessionPath) / "sof", compromisedSofs)

        # RESET ALL PRODUCTS TO INCOMPLETE
        c = self.conn.cursor()

        allRawGroups = []
        for recipeOrder, (name, filters) in enumerate(self.sofMapLookup.items()):
            # READ FILTER VARIABLES
            ttypes = filters["eso dpr type"]
            tech = filters["eso dpr tech"]
            productTypes = filters["products"] or []
            recipe = filters["recipe"]
            if "calibrations" in filters:
                calibrationTypes = filters["calibrations"]
            else:
                calibrationTypes = []
            # CALIBRATIONS A SOF GETS WHEN A MATCH EXISTS, BUT NEVER NEEDS TO BE COMPLETE (DY-2194)
            optionalCalibrationTypes = filters.get("optional calibrations") or {}

            # THE X-SHOOTER UVB D2 AND QTH LAMP FLATS ARE QUERIED TOGETHER, SO ONE SET HOLDS BOTH LAMPS (DY-2704)
            for ttype, *mergedTypes in type_query_sets(self.instrument, ttypes):
                rawFrames, rawGroups = self.get_raw_frames_and_groups(
                    ttype=ttype,
                    mergedTypes=mergedTypes,
                    tech=tech,
                    recipe=recipe,
                    recipeOrder=recipeOrder,
                    filterName=name,
                    unprocessedOnly=not rejoinLateFrames,
                    knownSets=knownSetsByRecipe.get(recipe) if rejoinLateFrames else None,
                    minFrames=entry_minimum_frames(name, filters),
                )
                rawGroups = pin_rejoined_sof_names(rawGroups, sofNamePins)
                groupingKeys = [key for key in self.filterKeywords if key not in self.proKeywords]
                warn_of_split_nod_templates(rawFrames, groupingKeys, self.log, self.loggedNodSplits)

                # ADD PREDICTED PRODUCT TO PRODUCT TABLE - DETERMINE IF COMPLETE LATER
                incompleteProducts = self.predict_product_frames(productTypes, rawGroups, recipe)

                if not incompleteProducts:
                    continue

                allRawGroups.append(rawGroups)

                if not len(calibrationTypes):
                    # MBIAS AND MDARK -- ALWAYS COMPLETE (NO PRIOR CALIBRATION REQUIRED)
                    sqlQuery = "select sof from product_frames where recipe = ? and complete = 0;"
                    containerSofs = pd.read_sql(sqlQuery, con=self.conn, params=(recipe,))["sof"].tolist()
                    self.raw_frames_to_sof_map(rawGroups=rawGroups, containerSofs=containerSofs)
                    sqlQuery = "update product_frames set complete = 1 where recipe = ? and complete = 0;"
                    c.execute(sqlQuery, (recipe,))

                else:
                    if isinstance(calibrationTypes, dict):
                        for arm, calType in calibrationTypes.items():
                            optionalTypes = list(optionalCalibrationTypes.get(arm, []))
                            # MATCH THIS RECIPE'S INCOMPLETE SOFS ON THIS ARM AGAINST THE CURRENT UPSTREAM PRODUCTS
                            refresh_calibration_matches(
                                self.conn,
                                [*calType, *optionalTypes],
                                recipe=recipe,
                                arm=arm,
                                interruptedSofs=interruptedSofs,
                                supersededFilepaths=self._superseded_nod_product_filepaths(),
                                instrument=self.instrument,
                            )
                            sqlQuery, sqlParams = self._calibration_completeness_select_query(
                                recipe, arm, ttype, calType, optionalTypes
                            )

                            containerSofs = pd.read_sql(sqlQuery, con=self.conn, params=sqlParams)["sof"].tolist()

                            self.raw_frames_to_sof_map(rawGroups=rawGroups, containerSofs=containerSofs)

                            sqlQuery, sqlParams = self._calibration_completeness_update_query(containerSofs)
                            c.execute(sqlQuery, sqlParams)

                            # FOR COMPLETE PRODUCTS, ADD CALIBRATION FILES TO SOF MAP
                            # NEED TO ALSO ADD THE RAW FILES TOO ... ADD RAW FRAMES, SET COMPLETE = 1 WHERE PRODUCT FRAMES COMPLETE = 1
                            for ct in [*calType, *optionalTypes]:
                                sqlQuery = self._calibration_raw_frames_query(ct)
                                newSof = pd.read_sql(sqlQuery, con=self.conn)

                                if len(newSof):
                                    self._dataframe_to_sqlite(
                                        newSof,
                                        sofMapTableName,
                                        replace=False,
                                    )

            sqlQuery = """update product_frames set complete = 1 where complete = -1;"""
            c.execute(sqlQuery)

        # THE LOOP REFRESHED ONLY THE SOFS IT CHECKED; LEAVE THE `cal_<type>` VIEWS MATCHING THE FINAL STATE
        refresh_calibration_matches(
            self.conn,
            interruptedSofs=interruptedSofs,
            supersededFilepaths=self._superseded_nod_product_filepaths(),
            instrument=self.instrument,
        )

        self.conn.commit()
        c.close()

        # CONCAT ALL RAW GROUPS
        if len(allRawGroups):
            rawGroups = pd.concat(allRawGroups, ignore_index=True)
            if len(rawGroups.index):
                rawGroups = rawGroups.drop(columns=["filepaths", FRAME_TYPES_COLUMN], errors="ignore")
                self._dataframe_to_sqlite(rawGroups, "raw_frame_sets", replace=False)

        c = self.conn.cursor()
        sqlQueries = [
            f"UPDATE {sofMapTableName} SET complete = 1 WHERE complete = -1;",  # noqa: S608
            "UPDATE raw_frame_sets SET complete = 1 WHERE sof IN (SELECT r.sof FROM raw_frame_sets r JOIN product_frames p ON p.sof = r.sof WHERE p.complete = 1);",
            "UPDATE raw_frame_sets SET complete = 0 WHERE sof IN (SELECT r.sof FROM raw_frame_sets r JOIN product_frames p ON p.sof = r.sof WHERE p.complete = 0);",
            "UPDATE raw_frames SET processed = 1 WHERE processed = 0 AND filepath IN (SELECT filepath FROM sof_map);",
            "UPDATE product_frames SET set_first_file = (SELECT s.file FROM sof_map s WHERE s.sof = product_frames.sof AND s.file LIKE 'SOXS%' LIMIT 1) WHERE set_first_file IS NULL;",
            "UPDATE raw_frame_sets SET set_first_file = (SELECT s.file FROM sof_map s WHERE s.sof = raw_frame_sets.sof AND s.file LIKE 'SOXS%' LIMIT 1) WHERE set_first_file IS NULL;",
            "UPDATE product_frames SET absrot=(SELECT r.absrot FROM raw_frames r WHERE r.file=product_frames.set_first_file);",
            "UPDATE raw_frame_sets SET absrot=(SELECT r.absrot FROM raw_frames r WHERE r.file=raw_frame_sets.set_first_file);",
        ]

        for sqlQuery in sqlQueries:
            c.execute(sqlQuery)
        self.conn.commit()
        c.close()

        # THE JOIN SOFS LIST THE SCIENCE PRODUCTS, SO THEY ARE PLANNED ONCE EVERY SCIENCE SOF IS IN THE MAP
        self._build_join_sofs(sofMapTableName)
        self._write_sof_files()

        return

    def _build_join_sofs(self, sofMapTableName: str) -> None:
        """*write the ``soxs-join`` SOFs of this session from the science products in ``product_frames``*

        A UV-VIS and a NIR merged spectrum with the same observing mode and the same set of ``(OBS ID, TPL START)``
        pairs share one join SOF. Every other science spectrum gets a SOF of its own, so each arm reaches the archive
        as a single-arm product. The join runs after every other recipe, so its ``recipe_order`` follows the last
        recipe of the SOF map and every set already written (see ``join_recipe_order``). A spectrum of the mode a
        regroup turned off is never written, so no join SOF lists it (DY-2709). X-Shooter has no join. The SOF files
        are written by ``_write_sof_files``.

        **Key Arguments:**

        - ``sofMapTableName`` -- the current session's validated ``sof_map_<id>`` table name
        """
        from soxspipe.commonutils import join_sofs

        if self.instrument != SOXS_INSTRUMENT:
            return
        recipeOrder = join_sofs.join_recipe_order(self.conn, len(self.sofMapLookup))
        rewritten = join_sofs.build_join_sofs(
            self.conn,
            self.log,
            sofMapTableName,
            recipeOrder=recipeOrder,
            supersededFilepaths=self._superseded_nod_product_filepaths(),
        )
        self._delete_sof_files(Path(self.sessionPath) / "sof", rewritten)

    def _delete_sof_files(self, sofDir, sofs):
        """*delete the named `.sof` files from a session's `sof` directory, and nothing outside it*

        A name must be a plain filename. A symlink is skipped, so its target survives. Each file is removed
        relative to the open directory, so swapping a path component for a symlink while this runs cannot send the
        delete elsewhere.

        **Key Arguments:**

        - ``sofDir`` -- the session's `sof` directory
        - ``sofs`` -- the SOF filenames to delete; a name that is missing is skipped
        """
        try:
            dirFd = os.open(sofDir, os.O_RDONLY | os.O_DIRECTORY)
        except OSError as e:
            self.log.debug(f"_delete_sof_files: the SOF directory could not be opened, continuing: {e}")
            return
        try:
            for sof in sofs:
                isPlainName = (
                    isinstance(sof, str)
                    and sof not in ("", ".", "..")
                    and not os.path.isabs(sof)
                    and os.sep not in sof
                    and (os.altsep is None or os.altsep not in sof)
                )
                if not isPlainName:
                    self.log.warning(f"build_sof_files: the SOF name `{sof}` is not a plain filename, not deleted")
                    continue
                try:
                    if stat.S_ISLNK(os.stat(sof, dir_fd=dirFd, follow_symlinks=False).st_mode):
                        self.log.warning(f"build_sof_files: the SOF file `{sof}` is a symlink, not deleted")
                        continue
                    os.unlink(sof, dir_fd=dirFd)
                except FileNotFoundError:
                    continue
                except OSError as e:
                    # A STALE SOF THAT SURVIVES IS NEVER REWRITTEN, SO THE FAILURE MUST BE VISIBLE
                    self.log.warning(f"build_sof_files: the stale SOF file `{sof}` could not be deleted: {e}")
        finally:
            os.close(dirFd)

    def _start_session_regroup(self, sofMapTableName):
        """*prepare the shared tables for a regroup of the active session, in one transaction*

        1. Set `raw_frames.processed` to 1 for the frames in this session's SOF map and to 0 for every other frame.
           `processed` is one column shared by every session, so after another session's build it says nothing about
           this session. It is only a cache of "this frame is in the active session's map", which the late-frame
           check and `session_refresh` read.
        2. Mark incomplete every product SOF that is in none of this session's SOF map rows. `product_frames` is
           shared by every session, so a set another session built is already complete there and would never be
           mapped into this session. Marking it incomplete sends it through the same completeness check as a new
           set. Its product row, status and SOF name are kept.

        Either both changes are made or neither is. The rest of `build_sof_files` cannot join this transaction,
        because `_dataframe_to_sqlite` refuses a connection that is inside one.

        **Key Arguments:**

        - ``sofMapTableName`` -- the current session's validated `sof_map_<id>` table name
        """
        # TABLE NAME CANNOT BE BOUND; CHECKED BY validate_sql_identifier BY THE CALLER
        rebaseQuery = (
            "UPDATE raw_frames SET processed = CASE "  # noqa: S608
            f"WHEN filepath IN (SELECT filepath FROM {sofMapTableName}) THEN 1 ELSE 0 END;"
        )
        requeueQuery = (
            "UPDATE product_frames SET complete = 0 WHERE complete != 0 "  # noqa: S608
            f"AND sof NOT IN (SELECT DISTINCT sof FROM {sofMapTableName} WHERE sof IS NOT NULL);"
        )
        self.conn.execute("BEGIN IMMEDIATE")
        try:
            self.conn.execute(rebaseQuery)
            self.conn.execute(requeueQuery)
            self.conn.execute("COMMIT")
        except BaseException:
            if self.conn.in_transaction:
                self.conn.execute("ROLLBACK")
            raise

    def _snapshot_session_map(self, sessionId):
        """*copy the session's SOF map into a temporary table and return the table's name*

        The copy lives only on this connection. `_rejoin_late_frames` drops it.

        **Key Arguments:**

        - ``sessionId`` -- the current session's ID

        **Return:**

        - ``snapshotTable`` -- the name of the temporary table
        """
        sofMapTableName = validate_sql_identifier(f"sof_map_{sessionId}", "sof map table name")
        # TABLE NAMES CANNOT BE BOUND; THE SESSION TABLE IS CHECKED BY validate_sql_identifier ABOVE
        self.conn.execute(f"DROP TABLE IF EXISTS temp.{MAP_SNAPSHOT_TABLE};")
        self.conn.execute(f"CREATE TEMP TABLE {MAP_SNAPSHOT_TABLE} AS SELECT * FROM {sofMapTableName};")  # noqa: S608
        return MAP_SNAPSHOT_TABLE

    def _rejoin_late_frames(self, sofMapTableName, mapSnapshot=None):
        """*reset the sets a late-arriving raw frame belongs to, and the sets built from them, to be reduced again*

        The sets that use a product of a rejoined set are reset the same way, at every level, whatever their status
        (a failed set may have failed on the old product). Only the current session's SOF map is searched for them.

        **Key Arguments:**

        - ``sofMapTableName`` -- the current session's validated `sof_map_<id>` table name
        - ``mapSnapshot`` -- the table `_snapshot_session_map` made before the build dropped the sets that use a
          failed product. The sets built from a rejoined set are searched for there. It is dropped before this
          method returns. Defaults to the session's own table

        **Return:**

        - ``rejoined`` -- SOF name to (recipe, frozenset of raw frame filepaths) for the sets that gained a frame in
          this call, empty when none did. Their names stay pinned in `self.pinnedSofNames` for the rest of this
          instance's life
        - ``consumers`` -- the same for the sets that use their products, directly or through other products. Their
          names stay pinned in `self.pinnedConsumerNames`

        The pin lives only on this instance. A rejoined set that is still unprocessed after both `prepare()` passes
        (for example, while a calibration is missing) loses its pin when the process exits, and a later `prepare()`
        then names the set after its earliest frame.
        """
        groupingKeys = [key for key in self.filterKeywords if key not in self.proKeywords]
        setupAndNight = setup_and_night_frames(self.sofMapLookup, self.instrument)
        # A SOF THAT HOLDS ONE UVB LAMP OF A SET OF BOTH (FROM A PREP BEFORE DY-2704) IS RESET LIKE A REJOINED SET, BUT
        # ITS NAME IS NOT KEPT AND ITS PRODUCT ROWS ARE DELETED, SO THE LAMPS REGROUP AS ONE SET NAMED AFTER BOTH
        splitSofs = find_split_merged_sofs(self.conn, sofMapTableName, self.instrument)
        rejoined = {
            sof: claim
            for sof, claim in find_rejoined_sofs(self.conn, sofMapTableName, groupingKeys, setupAndNight).items()
            if sof not in splitSofs
        }
        resetSofs = {**rejoined, **splitSofs}
        try:
            consumers = (
                find_consumer_sofs(self.conn, mapSnapshot or sofMapTableName, resetSofs, self.log) if resetSofs else {}
            )
        finally:
            if mapSnapshot:
                self.conn.execute(f"DROP TABLE IF EXISTS temp.{mapSnapshot};")
        if not resetSofs:
            return resetSofs, {}
        self.pinnedSofNames = {**self.pinnedSofNames, **rejoined}
        self.pinnedConsumerNames = {**self.pinnedConsumerNames, **consumers}

        stalePaths = reset_rejoined_sofs(
            self.conn, sofMapTableName, {**resetSofs, **consumers}, self.rootDir, _validate_owned_path, self.log
        )
        delete_product_rows(self.conn, splitSofs)
        # THE STALE FILES ARE RECORDED IN THE SAME TRANSACTION AS THE RESET (DY-2615)
        with closing(self.conn.cursor()) as cursor:
            write_stale_files_pending(cursor, self.sessionId, stalePaths)
        self.conn.commit()
        # DELETE ONLY AFTER THE COMMIT, SO A FAILED COMMIT NEVER LEAVES A PRODUCT THE DATABASE STILL EXPECTS DELETED;
        # THE RECORDED ROWS LET THE NEXT SOF BUILD FINISH THE DELETE IF THIS PROCESS DIES OR A FILE CANNOT BE DELETED
        delete_pending_stale_files(self.conn, self.sessionId, self.rootDir, _validate_owned_path, self.log)
        self.log.debug(
            f"_rejoin_late_frames: reset {len(rejoined)} SOF(s) that gained late frames, {len(splitSofs)} that held "
            f"one lamp of a set of both, {len(consumers)} that use them"
        )
        print(format_rejoin_summary(resetSofs))
        if consumers:
            print(format_requeue_summary(consumers))
        return resetSofs, consumers

    @staticmethod
    def _offset_type_clause(ttype: str, offsetTechs: "Sequence[str]") -> tuple[str, list[str]]:
        """*build the `(sql, params)` pair that selects one `eso dpr type` and the SKY frames of its offset runs*

        A SKY frame is selected when a frame of `ttype` shares its arm, offset technique and template start
        (`eso tpl start`), so a SKY frame joins the SOF of the frames it was taken with, and a SKY frame with no such
        frame joins none. `offset_run_match_sql` holds the matching rule.

        **Key Arguments:**

        - ``ttype`` -- the `eso dpr type` of the SOF map entry
        - ``offsetTechs`` -- the offset techniques of the SOF map entry

        **Return:**

        - ``sqlClause`` -- the parenthesised `where` condition, to be applied to `raw_frames_valid`
        - ``sqlParams`` -- the parameters to bind against ``sqlClause``
        """
        techPlaceholders = ", ".join("?" for _ in offsetTechs)
        runMatch = offset_run_match_sql("raw_frames_valid", "run")
        sqlClause = (
            # ONLY LITERAL ? PLACEHOLDERS ARE INTERPOLATED; ALL VALUES ARE BOUND
            "(`eso dpr type` = ? OR (`eso dpr type` = ? "  # noqa: S608
            f"AND IFNULL(`eso dpr tech`, '') IN ({techPlaceholders}) "
            "AND EXISTS (SELECT 1 FROM raw_frames_valid AS run WHERE run.`eso dpr type` = ? "
            f"AND {runMatch})))"
        )
        return sqlClause, [ttype, SKY_TYPE, *offsetTechs, ttype]

    def get_raw_frames_and_groups(
        self,
        ttype=None,
        arm=None,
        tech=None,
        recipe=None,
        recipeOrder=None,
        filterName=None,
        unprocessedOnly=False,
        knownSets=None,
        minFrames: int | None = None,
        mergedTypes: "Sequence[str]" = (),
    ):
        """*Process raw frames to group and calculate mean MJD values.*

        **Key Arguments:**
            - ``ttype`` -- optional data product `eso dpr type` to filter by
            - ``arm`` -- optional instrument `eso seq arm` to filter by
            - ``tech`` -- optional list of `eso dpr tech` to filter by
            - ``recipe`` -- recipe name to assign to groups
            - ``recipeOrder`` -- recipe reduction order
            - ``filterName`` -- optional name to filter the groups
            - ``unprocessedOnly`` -- if True, only return unprocessed raw frames
            - ``knownSets`` -- optional raw frame filepath to the SOF name of the set it is already in. Frames of
              different known sets are not grouped together, even when every grouping key is the same
            - ``minFrames`` -- the `minimum frames` of the SOF map entry. X-Shooter groups with fewer frames are
              skipped and warned about. An entry with a minimum also groups by setup and night, not by observation
              block and template size. SOXS ignores it and drops the groups of incomplete templates (see
              `drop_small_groups`)
            - ``mergedTypes`` -- more `eso dpr type` values whose frames group with the frames of ``ttype`` into one
              set on the arms of the merge (see `merged_frame_types`). There the frame type, lamp, exposure time,
              object, template and known set do not split a set, its `lamp` joins the lamps of its frames, and a set
              that lacks a type or the minimum frames of one is dropped. Frames of other arms group one type at a
              time. Every set then has the `frame types` column, the type of each file. Not used with an offset
              technique

        **Return:**
            - `rawFrames` -- processed raw frames dataframe. For SOXS, when `tech` lists an offset technique and
              `ttype` is set, it also holds the `SKY` frames of the runs that have a frame of `ttype`, with
              `eso dpr type` set to `ttype`
            - `rawGroups` -- grouped raw frames with calculated MJD values

        **Usage:**

        ```python
        rawFrames, rawGroups = self.get_raw_frames_and_groups()
        ```
        """
        import pandas as pd

        # IF NONE, SET TO EMPTY STRING
        ttype, arm, tech = ttype or "", arm or "", tech or ""

        whereClauses = []
        params: list = []
        offsetTechs = [t for t in tech if t in OFFSET_TECHNIQUES] if ttype and tech else []
        takesOffsetSky = bool(offsetTechs) and self.instrument == SOXS_INSTRUMENT
        if takesOffsetSky:
            typeClause, typeParams = self._offset_type_clause(ttype, offsetTechs)
            whereClauses.append(typeClause)
            params.extend(typeParams)
        elif ttype and mergedTypes:
            typePlaceholders = ", ".join("?" for _ in (ttype, *mergedTypes))
            whereClauses.append(f"`eso dpr type` in ({typePlaceholders})")
            params.extend((ttype, *mergedTypes))
        elif ttype:
            whereClauses.append("`eso dpr type` = ?")
            params.append(ttype)
        if arm:
            whereClauses.append("`eso seq arm` = ?")
            params.append(arm)
        if tech:
            placeholders = ", ".join("?" for _ in tech)
            whereClauses.append(f"`eso dpr tech` in ({placeholders})")
            params.extend(tech)
        if unprocessedOnly:
            whereClauses.append("processed = 0")

        where = ""
        if whereClauses:
            where = "where " + " and ".join(whereClauses)

        # READ IN RAW FRAMES TABLE
        conn = self.conn
        rawFrames = pd.read_sql(
            f"SELECT * FROM raw_frames_valid {where} order by `mjd-obs` asc",  # noqa: S608
            con=conn,
            params=params,
        )

        # THE SKY FRAMES OF AN OFFSET RUN GROUP WITH THE FRAMES OF THE RUN, SO THEY TAKE THE RUN'S FRAME TYPE (DY-2355)
        if takesOffsetSky:
            relabelled = rawFrames["eso dpr type"].mask(rawFrames["eso dpr type"] == SKY_TYPE, ttype)
            rawFrames = rawFrames.assign(**{"eso dpr type": relabelled})

        rawFrames = rawFrames.astype(
            {
                "exptime": float,
                "gain": float,
                "ra": float,
                "dec": float,
                "eso tel parang end": float,
                "eso tel parang start": float,
                "eso tel az": float,
                "eso tel alt": float,
                "eso tel ambi fwhm end": float,
                "eso tel ambi fwhm start": float,
                "eso tel airm end": float,
                "eso tel airm start": float,
                "absrot": float,
                "nir temp k": float,
                "vis temp c": float,
                "cp temp c": float,
                "afc1 pos1": float,
                "afc1 pos2": float,
                "afc2 pos1": float,
                "afc2 pos2": float,
            }
        )
        rawFrames.fillna(
            {
                "exptime": -99.99,
                "gain": -99.99,
                "ra": -99.99,
                "dec": -99.99,
                "eso tel parang end": -99.99,
                "eso tel parang start": -99.99,
                "eso tel az": -99.99,
                "eso tel alt": -99.99,
                "eso tel ambi fwhm end": -99.99,
                "eso tel ambi fwhm start": -99.99,
                "eso tel airm end": -99.99,
                "eso tel airm start": -99.99,
                "absrot": -99.99,
                "nir temp k": -99.99,
                "vis temp c": -99.99,
                "cp temp c": -99.99,
                "afc1 pos1": -99.99,
                "afc1 pos2": -99.99,
                "afc2 pos1": -99.99,
                "afc2 pos2": -99.99,
            },
            inplace=True,
        )
        rawFrames.fillna("--", inplace=True)
        filterKeywordsRaw = self.filterKeywords[:]
        for i in self.proKeywords:
            filterKeywordsRaw.remove(i)
        # X-SHOOTER STACKED CALIBRATIONS GROUP BY SETUP AND NIGHT: PARTIAL TEMPLATES OF OTHER OBSERVATION BLOCKS AND
        # TEMPLATE SIZES JOIN ONE GROUP (DY-2671)
        looseKeywords = loose_keys(self.instrument, minFrames)
        mergedLooseKeywords = (*looseKeywords, *MERGED_TYPE_LOOSE_KEYS)
        mergedKeywordsRaw = [key for key in filterKeywordsRaw if key not in mergedLooseKeywords]
        filterKeywordsRaw = [key for key in filterKeywordsRaw if key not in looseKeywords]

        # HIDE OFF FRAMES FROM GROUPS
        mask = (
            (rawFrames["eso dpr tech"] == "IMAGE")
            & (rawFrames["eso seq arm"] == "NIR")
            & (rawFrames["eso dpr type"] != "DARK")
        )
        rawFramesNoOffFrames = rawFrames.loc[~mask]

        if not len(rawFramesNoOffFrames.index):
            return pd.DataFrame(), pd.DataFrame()

        # STARE FRAMES ARE GROUPED BY THESE KEYS TOO, SO ALL FRAMES OF ONE OB AND ARM THAT SHARE SLIT, BINNING,
        # READOUT AND EXPOSURE TIME LAND IN ONE SOF. THE STARE RECIPE STACKS THEM OR EXTRACTS EACH ONE (DY-1611)
        # THE X-SHOOTER UVB D2 AND QTH LAMP FLATS OF ONE SETUP AND NIGHT GROUP AS ONE SET, WHATEVER SETS THEY WERE IN
        # BEFORE, SO A WORKSPACE THAT HELD ONE SET FOR EACH LAMP REGROUPS THEM AS ONE (DY-2704)
        mergeArms = merged_arms(self.instrument, (ttype, *mergedTypes)) if mergedTypes else ()
        isMergedArm = rawFramesNoOffFrames["eso seq arm"].isin(mergeArms)
        groupSets = [
            (rawFramesNoOffFrames.loc[~isMergedArm], filterKeywordsRaw, knownSets, looseKeywords),
            (rawFramesNoOffFrames.loc[isMergedArm], mergedKeywordsRaw, None, mergedLooseKeywords),
        ]
        rawGroups = pd.concat(
            [
                self._group_raw_frames(frames, keys + ["set_first_file"], knownSets=known, looseKeywords=loose)
                for frames, keys, known, loose in groupSets
                if len(frames.index)
            ],
            ignore_index=True,
        )
        if mergedTypes:
            rawGroups = rawGroups.assign(
                **{
                    FRAME_TYPES_COLUMN: [
                        types if isinstance(types, list) else [dprType] * len(paths)
                        for types, dprType, paths in zip(
                            rawGroups.get(FRAME_TYPES_COLUMN, pd.Series([None] * len(rawGroups.index))),
                            rawGroups["eso dpr type"],
                            rawGroups["filepaths"],
                            strict=True,
                        )
                    ]
                }
            )

        # REMOVE GROUPED SINGLE PINHOLE ARCS - NEED TO ADD INDIVIDUAL FRAMES TO GROUP
        mask = rawGroups["eso dpr tech"].isin(["ECHELLE,PINHOLE", "ECHELLE,MULTI-PINHOLE"])
        rawGroups = rawGroups.loc[~mask]
        # NOW ADD PINHOLE FRAMES AS ONE ENTRY PER EXPOSURE
        if self.instrument == SOXS_INSTRUMENT:
            rawPinholeFrames = rawFrames.loc[
                (rawFrames["eso dpr tech"].isin(["ECHELLE,PINHOLE", "ECHELLE,MULTI-PINHOLE"]))
                & (
                    (rawFrames["eso seq arm"] == "NIR")
                    | (~rawFrames["lamp"].isin(["Xe", "Ar", "Hg", "Ne", "ArNeHgXe"]))
                )
            ]
        else:
            rawPinholeFrames = rawFrames.loc[
                rawFrames["eso dpr tech"].isin(["ECHELLE,PINHOLE", "ECHELLE,MULTI-PINHOLE"])
            ]
        if len(rawPinholeFrames.index):
            rawPinholeFrames = self._group_raw_frames(
                rawPinholeFrames, filterKeywordsRaw + ["mjd-obs"], knownSets=knownSets, looseKeywords=looseKeywords
            )
            # MERGE DATAFRAMES
            rawGroups = pd.concat([rawGroups, rawPinholeFrames], ignore_index=True)

        rawGroups["recipe"] = recipe

        if "STD,FLUX" in ttype:
            recipe = recipe.replace("_std", "") + "_std_flux"

        if "STD,TELLURIC" in ttype:
            recipe = recipe.replace("_std", "") + "_std_tell"

        rawGroups["sof"] = (
            rawGroups["date-obs"].astype(str)
            + "_"
            + rawGroups["eso seq arm"].astype(str)
            + "_"
            + rawGroups["binning"].astype(str)
            + "_"
            + rawGroups["rospeed"].astype(str)
            + "_"
            + recipe
            + "_"
            + rawGroups["lamp"].astype(str)
            + "_"
            + rawGroups["slit"].astype(str)
            + "_"
            + rawGroups["exptime"].astype(str)
            + "s"
            + "_"
            + rawGroups["instrume"].astype(str)
        )
        rawGroups["sof"] = rawGroups["sof"].str.upper()
        if "science" in filterName.lower():
            rawGroups["sof"] += "_" + rawGroups["object"].astype(str).replace("-", "_")
        for _ in range(5):
            rawGroups["sof"] = rawGroups["sof"].str.replace("_--_", "_", regex=False)
            rawGroups["sof"] = rawGroups["sof"].str.replace(" ", "", regex=False)
            rawGroups["sof"] = rawGroups["sof"].str.replace(".", "_", regex=False)
            rawGroups["sof"] = rawGroups["sof"].str.replace("__", "_", regex=False)
        rawGroups["sof"] += ".sof"

        rawGroups["sof"] = rawGroups["sof"].str.replace("MBIAS_0_0S_", "MBIAS_")
        rawGroups["sof"] = rawGroups["sof"].str.replace("DISP_SOLUTION.*?_PINHOLE", "DSOL_PINHOLE", regex=True)
        rawGroups["sof"] = rawGroups["sof"].str.replace("SPAT_SOLUTION.*?_MULTPIN", "SSOL_MULTPIN", regex=True)
        if self.instrument == XSH_INSTRUMENT:
            # THE PATTERNS ABOVE NEED THE SOXS MASK NAMES, WHICH X-SHOOTER LACKS (`PIN_0_5`, `PIN_ROW`), SO ITS ARC
            # NAMES TAKE THE SAME SHORT FORMS THROUGH THE RECIPE NAME ALONE AND KEEP THEIR LAMP AND MASK. A SCIENCE
            # NAME IS NEVER TOUCHED, WHATEVER THE OBJECT IS CALLED (DY-2700)
            for arcRecipe, longName, shortName in (
                ("disp_solution", "DISP_SOLUTION", "DSOL"),
                ("spat_solution", "SPAT_SOLUTION", "SSOL"),
            ):
                isArcRecipe = rawGroups["recipe"] == arcRecipe
                rawGroups.loc[isArcRecipe, "sof"] = rawGroups.loc[isArcRecipe, "sof"].str.replace(
                    longName, shortName, regex=False
                )
        rawGroups["sof"] = rawGroups["sof"].str.replace("ORDER_CENTRES", "OLOC", regex=True)
        if recipe in ["mbias", "mdark"]:
            rawGroups["complete"] = 1
        else:
            rawGroups["complete"] = 0
        rawGroups["recipe_order"] = recipeOrder

        if mergeArms:
            rawGroups = drop_incomplete_merged_sets(
                rawGroups, (ttype, *mergedTypes), mergeArms, minFrames, self.log, self.loggedSkippedGroups
            )
        rawGroups = drop_small_groups(rawGroups, self.instrument, self.log, minFrames, self.loggedSkippedGroups)

        return rawFrames, rawGroups

    def _group_raw_frames(
        self, rawFrames, filterKeywordsRaw, addFilepaths=True, addStartDate=True, knownSets=None, looseKeywords=()
    ):
        """Group raw frames and return grouped rows with aggregation metadata.

        With ``knownSets`` (raw frame filepath to SOF name), frames of different known sets are never grouped together.
        A column in ``looseKeywords`` is not a grouping key, and a group keeps its first value. A loose `lamp` joins the
        distinct lamps of the group instead, and a loose `eso dpr type` adds the `frame types` column, the frame type of
        each file of `filepaths` (see `merged_frame_types`).
        """
        if knownSets:
            rawFrames = rawFrames.assign(**{KNOWN_SET_COLUMN: rawFrames["filepath"].map(knownSets).fillna("")})
            filterKeywordsRaw = [*filterKeywordsRaw, KNOWN_SET_COLUMN]
        # A GROUP KEEPS THE FIRST VALUE OF A LOOSE KEY, SO PUT ITS EARLIEST FRAME FIRST, AND BREAK A TIE BY FILEPATH
        if looseKeywords:
            rawFrames = rawFrames.sort_values(["mjd-obs", "filepath"], kind="stable")
        # Create aggregation dictionary
        agg_dict = {col: "mean" for col in self.filterKeywordsExtras if col not in filterKeywordsRaw}
        agg_dict.update(dict.fromkeys(looseKeywords, "first"))
        if "lamp" in looseKeywords:
            agg_dict["lamp"] = joined_lamps
        agg_dict["file"] = "size"  # for counting rows

        if "set_first_file" in filterKeywordsRaw:
            filterKeywordsRaw.remove("set_first_file")

        rawGroups = rawFrames.groupby(filterKeywordsRaw)

        if addFilepaths:
            filepaths = [list(group["filepath"].values) for name, group in rawGroups]
            if "eso dpr type" in looseKeywords:
                frameTypes = [list(group["eso dpr type"].values) for name, group in rawGroups]
        if addStartDate:
            startTime = rawGroups.min()["date-obs"].values

        # Group and aggregate
        rawGroups = rawFrames.groupby(filterKeywordsRaw).agg(agg_dict).rename(columns={"file": "counts"}).reset_index()

        # Normalise timestamps to compact YYYYMMDDTHHMMSS format for SOF naming.
        if addFilepaths:
            rawGroups["filepaths"] = filepaths
            if "eso dpr type" in looseKeywords:
                rawGroups[FRAME_TYPES_COLUMN] = frameTypes
        if addStartDate:
            startTime = [str(s).split(".")[0].replace("-", "").replace(":", "") for s in startTime]
            rawGroups["date-obs"] = startTime

        if knownSets:
            rawGroups = rawGroups.drop(columns=[KNOWN_SET_COLUMN])
        return rawGroups

    def _product_folder_and_marker(self, recipe: str) -> tuple[str, str]:
        """*name the folder a recipe writes its products to, and the marker it adds to their file names*

        The folder name comes from the same function as the recipe's own output folder. A nodding SOF that the
        settings reduce as stare is written by the stare recipe, to the stare folder, with the stare-mode marker. The
        ``reduce-as-stare`` key of the ``soxs-nod`` block decides for a science SOF (``nod_obj``) and the key of the
        ``soxs-nod-std`` block for a standard-star SOF (``nod_std``).

        **Key Arguments:**

        - ``recipe`` -- the recipe name, as in the SOF map

        **Return:**

        - ``recipeDirectory`` -- the name of the folder under ``reduced/<night>/``
        - ``productMarker`` -- the marker between the SOF name and the product suffix (an empty string for none)

        **Usage:**

        ```python
        recipeDirectory, productMarker = self._product_folder_and_marker("nod_obj")
        ```
        """
        from soxspipe.commonutils.stare_mode import nod_recipe_name_and_marker
        from soxspipe.commonutils.toolkit import recipe_directory_name

        recipeName, productMarker = "soxs-" + recipe.replace("_", "-"), ""
        if recipe in ("nod_obj", "nod_std"):
            settings = getattr(self, "settings", None)
            if settings is None:
                # `prepare` AND THE SESSION REGROUP LOAD THE SETTINGS BEFORE THEY GROUP THE FRAMES
                self.log.warning(
                    "the session settings are not loaded, so the nod SOF products are named for nod mode "
                    "whatever `reduce-as-stare` says"
                )
                settings = {}
            recipeName, productMarker = nod_recipe_name_and_marker(settings, isStandard=recipe == "nod_std")
        return recipe_directory_name(recipeName), productMarker

    def _superseded_nod_product_filepaths(self) -> frozenset[str]:
        """*list the nod product rows that the active session never writes, so no SOF names one*

        A regroup that turns ``reduce-as-stare`` on or off keeps the rows predicted for the other mode, at the same
        ``mjd-obs`` as the rows of the mode in use (DY-2629). A row is superseded when it sits in the folder of the
        recipe that the session's settings do not use for the SOF (see `stare_mode.unused_nod_recipe_name`). The
        ``reduce-as-stare`` key of the ``soxs-nod`` block decides for the ``nod_obj`` rows, which the join SOFs read
        (DY-2709), and the key of the ``soxs-nod-std`` block for the ``nod_std`` rows, which the calibration rules read.

        **Return:**

        - ``supersededFilepaths`` -- the ``filepath`` of every superseded ``product_frames`` row
        """
        from soxspipe.commonutils.stare_mode import unused_nod_recipe_name
        from soxspipe.commonutils.toolkit import recipe_directory_name

        # WITHOUT SETTINGS THE ROWS ARE NAMED FOR NOD MODE, AND `_product_folder_and_marker` HAS ALREADY WARNED
        settings = getattr(self, "settings", None) or {}
        superseded = set()
        for recipe, isStandard in (("nod_obj", False), ("nod_std", True)):
            unusedFolder = recipe_directory_name(unused_nod_recipe_name(settings, isStandard=isStandard))
            rows = self.conn.execute(
                "SELECT filepath FROM product_frames WHERE recipe = ? AND filepath IS NOT NULL", (recipe,)
            )
            superseded.update(filepath for (filepath,) in rows if Path(filepath).parent.name == unusedFolder)
        return frozenset(superseded)

    def predict_product_frames(self, productTypes, rawGroups, recipe):
        """
        Process product frames for a given set of product types and raw groups.

        **Key Arguments:**
        - `productTypes` -- List of product types to process.
        - `rawGroups` -- DataFrame containing raw groups.
        - `recipe` -- Recipe name.

        **Return:**
        - `incompleteProducts` -- Number of incomplete products.
        """

        if not len(rawGroups.index):
            sqlQuery = "select count(*) from product_frames where recipe = ? and complete< 1;"
            c = self.conn.cursor()
            c.execute(sqlQuery, (recipe,))
            incompleteProducts = c.fetchall()[0][0]
            c.close()
            return incompleteProducts

        recipeDirectory, productMarker = self._product_folder_and_marker(recipe)

        for product in productTypes:
            proKeys = list(product.values())[0]
            product = list(product.keys())[0]
            productFrames = rawGroups.copy()

            productFrames.drop(
                columns=[
                    "eso dpr catg",
                    "eso dpr tech",
                    "eso dpr type",
                    "counts",
                    "complete",
                    "date-obs",
                    "filepaths",
                ],
                inplace=True,
            )
            productFrames.drop(columns=[FRAME_TYPES_COLUMN], inplace=True, errors="ignore")

            productFrames["eso pro type"] = proKeys["eso pro type"]
            productFrames["eso pro tech"] = proKeys["eso pro tech"]
            productFrames["eso pro catg"] = proKeys["eso pro catg"]
            productFrames["eso pro catg"] = (
                productFrames["eso pro catg"].astype(str) + "_" + productFrames["eso seq arm"].astype(str).str.upper()
            )
            if product in ["fits image", "fits table"]:
                productFrames["file"] = productFrames["sof"].str.replace(".sof", productMarker + ".fits")
                if "replace" in proKeys:
                    for item in proKeys["replace"]:
                        productFrames["file"] = productFrames["file"].str.replace(item["from"], item["to"])
            else:
                productFrames["file"] = "XXXX"

            productFrames["filepath"] = (
                "./reduced/"
                + productFrames["night start date"].astype(str)
                + "/"
                + recipeDirectory
                + "/"
                + productFrames["file"].astype(str)
            )

            self._dataframe_to_sqlite(productFrames, "product_frames")

        return 1

    def raw_frames_to_sof_map(self, rawGroups, containerSofs):
        """
        Generate the SOF map from raw groups and complete product SOFs.

        **Key Arguments:**
        - `rawGroups` -- DataFrame containing raw frame groups.
        - `containerSofs` -- array of complete product SOFs.

        **Return:**
        - `sofMapDF` -- DataFrame containing the generated SOF map.
        """
        import pandas as pd

        if not len(rawGroups.index):
            return

        # BUILD SOF MAP TABLE
        mask = rawGroups["sof"].isin(containerSofs)
        sofMapDF = rawGroups.loc[mask]

        # A MERGED SET TAGS EACH FILE WITH ITS OWN FRAME TYPE (DY-2704)
        hasFrameTypes = FRAME_TYPES_COLUMN in sofMapDF.columns
        sofMapDF = sofMapDF.explode(["filepaths", FRAME_TYPES_COLUMN] if hasFrameTypes else "filepaths")
        sofMapDF["file"] = sofMapDF["filepaths"].apply(lambda x: os.path.basename(x) if pd.notnull(x) else x)
        sofMapDF = sofMapDF.rename(columns={"filepaths": "filepath"})
        frameTypes = sofMapDF[FRAME_TYPES_COLUMN] if hasFrameTypes else sofMapDF["eso dpr type"]
        sofMapDF["tag"] = frameTypes.replace(",", "_") + "_" + sofMapDF["eso seq arm"]
        sofMapDF = sofMapDF[["file", "tag", "sof", "filepath", "complete"]]
        sofMapDF["complete"] = 1

        self._dataframe_to_sqlite(sofMapDF, f"sof_map_{self.sessionId}", replace=False)

        # UPDATE RAW FRAMES AS PROCESSED
        processedRawFiles = sofMapDF["file"].unique().tolist()
        if len(processedRawFiles):
            c = self.conn.cursor()
            placeholders = ",".join(["?"] * len(processedRawFiles))
            # `placeholders` IS ALWAYS LITERAL `?` MARKS -- THE ACTUAL VALUES
            # ARE BOUND BELOW VIA `processedRawFiles`, NEVER INTERPOLATED.
            sqlQuery = f"update raw_frames set processed=1 where file in ({placeholders});"  # noqa: S608
            c.execute(sqlQuery, processedRawFiles)
            self.conn.commit()
            c.close()

        return

    def _dataframe_to_sqlite(self, dataframe, table_name, replace=False):
        """
        Write a DataFrame to a database table in one transaction, retrying a failed write.

        The number of attempts is `sqlite_dataframe_writer.MAX_ATTEMPTS`.

        **Key Arguments:**
        - `dataframe` -- DataFrame containing rows to insert.
        - `table_name` -- Name of the database table to insert into.
        - `replace` -- If True, replace existing entries in the same transaction; otherwise, append.

        **Raises:**
        - Exception if every attempt fails.
        - `SqliteTransactionOpenError` if the connection is already inside a transaction.
        - `UnsafeSqlIdentifierError` if `table_name` fails the safe-identifier grammar.
        """
        write_dataframe_to_sqlite(self.conn, self.log, dataframe, table_name, replace=replace, sentinels=("--", -99.99))


def _drop_prepared_frames(summary: "Table", log: "logging.Logger") -> "Table":
    """*remove the prepared frames from a header summary, and the marker column with them*

    A prepared frame (saved with `save-intermediate-products`) keeps its raw header, so left in the table it
    would be indexed as a second raw frame.

    **Key Arguments:**

    - ``summary`` -- the header summary table, with a column for the `SXSPRE` marker
    - ``log`` -- logger

    **Return:**

    - ``summary`` -- the summary without the prepared frames and without the marker column
    """
    import numpy as np

    from soxspipe.commonutils.toolkit import PREPARED_FRAME_KEYWORD

    markerColumn = PREPARED_FRAME_KEYWORD.lower()
    isPrepared = ~np.ma.getmaskarray(summary[markerColumn])
    if isPrepared.any():
        log.info(f"skipping {int(isPrepared.sum())} prepared frame(s) carrying `{PREPARED_FRAME_KEYWORD}`")
    summary = summary[~isPrepared]
    summary.remove_column(markerColumn)
    return summary


def _harvest_keyword_columns(kw: Callable[[str], str], aliases: Iterable[str], log: "logging.Logger") -> list[str]:
    """*the lower-case header keywords to harvest for a list of keyword aliases*

    **Key Arguments:**

    - ``kw`` -- the keyword lookup of the instrument
    - ``aliases`` -- the keyword aliases to harvest
    - ``log`` -- logger

    **Return:**

    - ``columns`` -- the lower-case FITS Header keywords, in the order of the aliases

    An alias that the instrument has no card for is left out. An alias that no instrument declares is left out with a
    warning.
    """
    columns = []
    for alias in aliases:
        try:
            columns.append(kw(alias).lower())
        except AbsentKeywordError:
            log.debug(f"Keyword '{alias}' is not a card of this instrument.")
        except Exception:
            log.warning(f"Keyword '{alias}' not found in lookup table.")
    return columns


def _harvest_fits_headers(batch, log, pathToDirectory, keywords, filterKeys, instrument, kw):
    import numpy as np
    from astropy.time import Time, TimeDelta

    from soxspipe.commonutils.fits_headers import HeaderImageFileCollection as ImageFileCollection
    from soxspipe.commonutils.toolkit import NIGHT_START_OFFSET_SECONDS, PREPARED_FRAME_KEYWORD

    # READ EACH HEADER FROM THE WORKSPACE, NOT THE PROCESS CWD. THE COLLECTION IS GIVEN FULL PATHS AND SKIPS A FILE IT
    # CANNOT READ, SO THE SUMMARY NAMES ARE MAPPED BACK TO THE WORKSPACE-RELATIVE ENTRIES OF THE BATCH (A LINKED FRAME
    # KEEPS ITS `raw/` PATH, AND TWO ENTRIES SHARING A BASENAME KEEP THEIR OWN NAMES)
    namesByFullPath = {path_under_root(name, pathToDirectory): name for name in batch}
    # THE PREPARED-FRAME MARKER RIDES ALONG WITH THE KEYWORDS, SO IT COSTS NO EXTRA HEADER READ
    masterTable = ImageFileCollection(
        filenames=list(namesByFullPath), keywords=[*keywords, PREPARED_FRAME_KEYWORD.lower()]
    )
    summary = masterTable.summary
    summary["file"] = [namesByFullPath[fullPath] for fullPath in summary["file"]]
    masterTable = _drop_prepared_frames(summary, log)
    # ADD FILLED VALUES FOR MISSING CELLS
    for fil in keywords:
        if fil in filterKeys and fil not in ["exptime"]:
            try:
                masterTable[fil].fill_value = "--"
            except (TypeError, ValueError) as e:
                log.debug(f"_harvest_fits_headers: `masterTable[fil].fill_value = '--'` failed, continuing: {e}")
                masterTable.replace_column(fil, masterTable[fil].astype(str))
                masterTable[fil].fill_value = "--"
        # elif fil in ["exptime"]:
        #     masterTable[fil].fill_value = "--"
        else:
            try:
                masterTable[fil].fill_value = -99.99
            except (TypeError, ValueError) as e:
                log.debug(f"_harvest_fits_headers: `masterTable[fil].fill_value = -99.99` failed, continuing: {e}")
                masterTable[fil].fill_value = "--"
    masterTable = masterTable.filled()

    # FIX ACQ CAM EXPTIME & ARM & FILTER
    if instrument == SOXS_INSTRUMENT:
        matches = (masterTable["exptime"] == -99.99) & (masterTable[kw("EXPTIME2").lower()] != -99.99)
        masterTable["exptime"][matches] = masterTable[kw("EXPTIME2").lower()][matches]
        matches = (masterTable["eso seq arm"] == "--") & (masterTable[kw("DET").lower()] == "ACQ")
        masterTable["eso seq arm"][matches] = "ACQ"
        matches = (masterTable["eso seq arm"] != "ACQ") & (masterTable[kw("ACFW_ID").lower()] != "--")
        masterTable[kw("ACFW_ID").lower()][matches] = "--"
        matches = (masterTable["eso seq arm"] == "ACQ") & (
            (masterTable["eso dpr type"] == "BIAS") | (masterTable["eso dpr type"] == "DARK")
        )
        masterTable[kw("ACFW_ID").lower()][matches] = "--"

    # FILTER OUT FRAMES WITH NO MJD
    matches = (
        (masterTable["mjd-obs"] == -99.99)
        | (masterTable["eso dpr catg"] == "--")
        | (masterTable["eso dpr tech"] == "--")
        | (masterTable["eso dpr type"] == "--")
        | (masterTable["exptime"] == -99.99)
    )
    missingMJDFiles = masterTable["file"][matches]
    if len(missingMJDFiles):
        print("\nThe following FITS files are missing DPR keywords and will be ignored:\n\n")
        print(missingMJDFiles)
        masterTable = masterTable[~matches]

    # SETUP A NEW COLUMN GIVING THE INT MJD THE CHILEAN NIGHT BEGAN ON
    # 12:00 NOON IN CHILE IS TYPICALLY AT 16:00 UTC (CHILE = UTC - 4)
    # SO COUNT CHILEAN OBSERVING NIGHTS AS 15:00 UTC-15:00 UTC (11am-11am)
    if "mjd-obs" in masterTable.colnames:
        chile_offset = TimeDelta(4.0 * 60 * 60, format="sec")
        night_start_offset = TimeDelta(NIGHT_START_OFFSET_SECONDS, format="sec")
        mjd_ofset = TimeDelta(12.0 * 60 * 60, format="sec")
        masterTable["mjd-obs"] = masterTable["mjd-obs"].astype(float)
        chileTimes = Time(masterTable["mjd-obs"], format="mjd", scale="utc") - chile_offset
        startNightDate = Time(masterTable["mjd-obs"], format="mjd", scale="utc") - night_start_offset
        # masterTable["utc-4hrs"] = (masterTable["mjd-obs"] - 2 / 3).astype(int)
        mjdDate = Time(masterTable["mjd-obs"], format="mjd", scale="utc") - mjd_ofset
        masterTable["mjd-date"] = mjdDate.strftime("%Y-%m-%d")
        masterTable["utc-4hrs"] = chileTimes.strftime("%Y-%m-%dt%H:%M:%S")
        masterTable["night start date"] = startNightDate.strftime("%Y-%m-%d")
        masterTable["night start mjd"] = startNightDate.mjd.astype(int)
        masterTable.add_index("night start date")
        masterTable.add_index("night start mjd")
        masterTable.add_index("mjd-date")

    if instrument != SOXS_INSTRUMENT:
        if kw("DET_READ_SPEED").lower() in masterTable.colnames:
            masterTable["rospeed"] = np.copy(masterTable[kw("DET_READ_SPEED").lower()])
            try:
                masterTable["rospeed"][masterTable["rospeed"] == -99.99] = "--"
            except (TypeError, ValueError) as e:
                log.debug(f"_harvest_fits_headers: `masterTable['rospeed'][masterTable['ro...` failed, continuing: {e}")
                masterTable["rospeed"] = masterTable["rospeed"].astype(str)
                masterTable["rospeed"][masterTable["rospeed"] == -99.99] = "--"
            masterTable["rospeed"][masterTable["rospeed"] == "1pt/400k/lg"] = "fast"
            masterTable["rospeed"][masterTable["rospeed"] == "1pt/400k/lg/AFC"] = "fast"
            masterTable["rospeed"][masterTable["rospeed"] == "1pt/100k/hg"] = "slow"
            masterTable["rospeed"][masterTable["rospeed"] == "1pt/100k/hg/AFC"] = "slow"
            masterTable.add_index("rospeed")
    else:
        if kw("DET_READ_SPEED").lower() in masterTable.colnames:
            masterTable["rospeed"] = np.copy(masterTable[kw("DET_READ_SPEED").lower()])

            try:
                masterTable["rospeed"][masterTable["rospeed"] == -99.99] = -1
            except (TypeError, ValueError) as e:
                log.debug(f"_harvest_fits_headers: `masterTable['rospeed'][masterTable['ro...` failed, continuing: {e}")
                masterTable["rospeed"] = masterTable["rospeed"].astype(str)
                masterTable["rospeed"][masterTable["rospeed"] == -99.99] = -1

            masterTable.add_index("rospeed")

    if kw("TPL_ID").lower() in masterTable.colnames:
        masterTable["template"] = np.copy(masterTable[kw("TPL_ID").lower()])

    if kw("ACFW_ID").lower() in masterTable.colnames:
        masterTable["filter"] = np.copy(masterTable[kw("ACFW_ID").lower()])

    if "naxis" in masterTable.colnames:
        masterTable["table"] = np.copy(masterTable["naxis"]).astype(str)
        masterTable["table"][masterTable["table"] == "0"] = "T"
        masterTable["table"][masterTable["table"] != "T"] = "F"

    if kw("WIN_BINX").lower() in masterTable.colnames:
        masterTable["binning"] = np.core.defchararray.add(
            masterTable[kw("WIN_BINX").lower()].astype("int").astype("str"), "x"
        )
        masterTable["binning"] = np.core.defchararray.add(
            masterTable["binning"],
            masterTable[kw("WIN_BINY").lower()].astype("int").astype("str"),
        )
        masterTable["binning"][masterTable["binning"] == "-99x-99"] = "--"
        masterTable["binning"][masterTable["binning"] == "1x-99"] = "--"
        masterTable.add_index("binning")

    if kw("ABSROT").lower() in masterTable.colnames:
        masterTable["absrot"] = masterTable[kw("ABSROT").lower()].astype(float)
        masterTable.add_index("absrot")

    # ADD INDEXES ON ALL KEYS
    for k in keywords:
        try:
            masterTable.add_index(k)
        except (TypeError, ValueError, KeyError) as e:
            log.debug(f"_harvest_fits_headers: `masterTable.add_index(k)` failed, continuing: {e}")

    # SORT IMAGE COLLECTION
    masterTable.sort(
        [
            "eso pro type",
            "eso seq arm",
            "eso dpr catg",
            "eso dpr tech",
            "eso dpr type",
            "eso pro catg",
            "eso pro tech",
            "mjd-obs",
        ]
    )

    rawFrames = masterTable.to_pandas(index=False)

    # ADD FILEPATHS IF IN ./raw/ FOLDER
    rawFrames["filepath"] = "--"
    rawFrames["file"] = (
        rawFrames["file"].astype(str).str.replace(r"^.*?(raw/\d{4}-\d{2}-\d{2}.*)$", r"./\1", regex=True)
    )
    mask = rawFrames["file"].str.contains(r"\.\/raw\/\d{4}\-\d{2}\-\d{2}.*$", regex=True, na=False)
    rawFrames.loc[mask, "filepath"] = rawFrames.loc[mask, "file"]

    # MAKE FILE NAME ONLY THE BASENAME IF IN ./raw/ FOLDER
    rawFrames.loc[mask, "file"] = rawFrames.loc[mask, "file"].apply(lambda x: os.path.basename(x))

    return rawFrames
