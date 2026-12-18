#!/usr/bin/env python
"""
*reduce all the data in a workspace, or target specific obs and files for reduction*

Author
: David Young

Date Created
: January 17, 2024
"""

# from memory_profiler import profile
import contextlib
import functools
import gc
import logging
import multiprocessing
import os
import sqlite3
import sys
import time
from collections.abc import Callable
from dataclasses import dataclass, replace
from typing import TYPE_CHECKING

from soxspipe.commonutils.cli_colour import NAME_STYLE, log_print_styled, log_recipe_command, progress_bar_colour
from soxspipe.commonutils.instrument_identifier import settings_with_identifier
from soxspipe.commonutils.interrupted_run import (
    clear_interrupted_marker,
    interrupted_sofs,
    passed_sofs,
    write_interrupted_marker,
)
from soxspipe.commonutils.recovered_pending import write_recovered_pending
from soxspipe.commonutils.scratch import clear_workspace_scratch, removing_new_scratch
from soxspipe.commonutils.skipped_sofs import is_refused, report_skipped_sofs, skip_message, skipped_sof
from soxspipe.commonutils.unwritten_products import UNWRITTEN_STATUS, has_passed, record_unwritten_products

if TYPE_CHECKING:
    import pandas as pd

os.environ["TERM"] = "vt100"


# THE NUMBER OF TIMES `reduce sof` WIDENS ITS SELECTION BY THE SOFS THAT MAKE THE PRODUCTS OF THE SOFS FOUND SO FAR
DEPENDENCY_DEPTH = 4


def _sql_in_placeholders(values):
    """*build a bound `?` placeholder clause and its parameter list for a SQL `in (...)` test*

    An empty `values` produces a clause that matches no row, since `sof in
    ()` is invalid SQLite syntax.

    **Key Arguments:**

    - ``values`` -- the list of values the `in (...)` clause should match

    **Return:**

    - ``clause`` -- the `in (...)` clause body, either `?, ?, ...` or `NULL`
    - ``params`` -- the parameters to bind against `clause`, in order
    """
    if not values:
        return "NULL", []
    return ", ".join("?" for _ in values), list(values)


class reducer:
    """
        *reduce all the data in a workspace, or target specific obs and files for reduction*

        **Key Arguments:**

        - ``log`` -- logger
        - ``workspaceDirectory`` -- path to the root of the workspace
        - ``reductionTarget`` -- target for reduction: "all", "sof", "ob" (default: "all")
        - ``settings`` -- the settings dictionary
        - ``pathToSettings`` -- path to the settings file.
        - ``quitOnFail`` -- quit the pipeline on any recipe failure
        - ``overwrite`` -- overwrite existing reductions. Default *False*.
        - ``daemon`` -- run in daemon mode (no terminal output). Default *False*.
        - ``verbose`` -- print verbose output to terminal. Default *False*.
        - ``refreshWorkspace`` -- refresh the workspace before reducing to collect new files. Default *False*.
    `

        **Usage:**

        ```python
        from soxspipe.commonutils import reducer
        collection = reducer(
            log=log,
            workspaceDirectory="/path/to/workspace/root/",
            reductionTarget="all",
            settings=settings,
            pathToSettings="/path/to/settings.yaml"
        )
        collection.reduce()
        ```

    """

    def __init__(
        self,
        log,
        workspaceDirectory,
        reductionTarget="all",
        settings=False,
        pathToSettings=False,
        quitOnFail=False,
        overwrite=False,
        daemon=False,
        verbose=False,
        refreshWorkspace=False,
    ):
        self.log = log
        log.debug("instantiating a new 'reducer' object")
        self.settings = settings_with_identifier(settings)
        self.workspaceDirectory = workspaceDirectory
        self.reductionTarget = reductionTarget
        self.overwrite = overwrite
        self.pathToSettings = pathToSettings
        self.quitOnFail = quitOnFail
        self.daemon = daemon
        self.verbose = verbose

        # REQUEST THE WORKSPACE PARAMETERS FROM THE DATA-ORGANISER
        from soxspipe.commonutils import data_organiser

        do = data_organiser(
            log=log,
            rootDir=workspaceDirectory,
            dbConnect=False,
        )
        self.sessionId, allSessions = do.session_list(silent=True)
        do.close()

        if self.sessionId is None:
            return

        self.recipeList = [
            "mbias",
            "mdark",
            "disp_solution",
            "order_centres",
            "mflat",
            "spat_solution",
            "nod_std",
            "stare_std",
            "nod_obj",
            "stare_obj",
            "offset_obj",
            "join",
        ]

        self.sessionPath = workspaceDirectory + "/sessions/" + self.sessionId
        self.sessionDB = workspaceDirectory + "/soxspipe.db"

        if refreshWorkspace:
            self.log.print("Refreshing the workspace before reduction...")
            do = data_organiser(log=self.log, rootDir=self.workspaceDirectory)
            do.prepare(refresh=False, report=False)
            do.close()

        return

    def reduce(self, batch=False, multiprocess=False, poolSize=None):  # noqa: PLR0915
        """
        *reduce the selected data*

        **Key Arguments:**

        - ``batch`` -- the maximum number of recipes to run, over all recipe types. A skipped SOF does not count,
          and in a serial run a recipe that raises does not count either. Default *False* (no limit).
        - ``multiprocess`` -- run each recipe's reductions in a worker pool. Default *False*.
        - ``poolSize`` -- the number of worker processes in multiprocessing mode. Default *None*, which keeps
          the built-in choice of ``run_recipe_bulk``.
        """
        self.log.debug("starting the ``reduce`` method")

        if self.sessionId is None:
            print("Please prepare this workspace using `soxspipe prep` before attempting to reduce the data.")
            return

        import traceback

        from fundamentals import times

        from soxspipe.commonutils import data_organiser, toolkit
        from soxspipe.commonutils.terminal_lines import print_rule

        # A RECIPE KILLED DURING AN EARLIER RUN LEAVES ITS SCRATCH FRAMES BEHIND
        clear_workspace_scratch(self.log, self.workspaceDirectory)

        # THE SOF BUILD OF THIS REFRESH DELETES THE PENDING STALE FILES FIRST, SO NO SOF IS SKIPPED OVER ONE (DY-2643)
        do = data_organiser(log=self.log, rootDir=self.workspaceDirectory)
        do.session_refresh(failure=None)
        do.close()

        if self.reductionTarget != "all":
            self.recipeList = [False]

        hasLimit = bool(batch)
        if not hasLimit:
            batch = 100000000

        batchCount = 0
        for rootRecipe in self.recipeList:
            while True and batchCount < batch:
                # rawGroups WILL CONTAIN ONE RECIPE COMMAND PER ENTRY
                rawGroups = self.select_sof_files_to_process(
                    recipe=rootRecipe, reductionTarget=self.reductionTarget, arm=False
                )

                if rawGroups.empty:
                    break

                if multiprocess:
                    from soxspipe.commonutils.data_organiser import (
                        _validate_owned_path,
                    )
                    from soxspipe.commonutils.workspace_database import connect_workspace_database

                    databasePath = _validate_owned_path(
                        self.sessionDB,
                        self.workspaceDirectory,
                        "database path",
                    )
                    conn = connect_workspace_database(databasePath)

                    interrupted = frozenset() if self.overwrite else self._stored_run_state()[0]
                    groupSize = len(rawGroups.index)
                    if hasLimit:
                        rawGroups = self._within_batch_limit(rootRecipe, rawGroups, batch - batchCount, interrupted)
                    sofList = rawGroups["sof"].tolist()
                    for sofName in sorted(interrupted.intersection(sofList)):
                        self.log.print(_rebuild_message(rootRecipe, sofName))
                    sofList = [self.sessionPath + "/sof/" + sof for sof in sofList]
                    # time the bulk run and report when finished
                    startTime = times.get_now_sql_datetime()
                    batchCount += run_recipe_bulk(
                        log=self.log,
                        recipe=rootRecipe,
                        sofList=sofList,
                        commandList=rawGroups["command"].tolist(),
                        settings=self.settings,
                        overwrite=self.overwrite,
                        workspaceDirectory=self.workspaceDirectory,
                        conn=conn,
                        sessionId=self.sessionId,
                        poolSize=poolSize,
                        interruptedSofs=interrupted,
                    )
                    endTime = times.get_now_sql_datetime()
                    runningTime = times.calculate_time_difference(startTime, endTime)
                    self.log.print(f"Multiprocess for {rootRecipe} recipe completed for {len(sofList)} files.")
                    self.log.print(f"Multiprocess Recipe Run Time: {runningTime}\n\n")
                    if len(sofList) < groupSize:
                        self.log.print(_batch_limit_message(batch))
                    if not self.daemon:
                        print_rule()
                    break

                needsRefresh = False
                # READ ONCE FOR THE GROUP, AND ONLY WHEN A RECIPE REFUSES TO RUN OVER ITS PRODUCT. THIS ASSUMES THE
                # REFUSED PRODUCTS EXIST BEFORE THE GROUP STARTS: A RECIPE OF THE GROUP DOES NOT MAKE ANOTHER'S
                runState = functools.cache(self._stored_run_state)
                skippedSofs = []
                for index, row in rawGroups.iterrows():
                    if batchCount >= batch:
                        self.log.print(_batch_limit_message(batch))
                        break

                    recipe = row["recipe"].replace("_obj", "")
                    sof = row["sof"]
                    startTime = times.get_now_sql_datetime()
                    sof = self.sessionPath + "/sof/" + sof
                    priorRows = self._stored_verdicts(row["sof"])
                    hasReturned = False

                    try:
                        try:
                            hasRun, skipped = self._run_serial_recipe(recipe, sof, row, runState)
                            if not hasRun:
                                skippedSofs = [*skippedSofs, skipped] if skipped else skippedSofs
                                continue
                            batchCount += 1
                            hasReturned = True
                        except Exception as error:
                            # ONE FAILURE RESET THE SOF FILES SO FUTURE RECIPES DON'T RELY ON FAILED PRODUCTS
                            self.log.error(f"\n\nRecipe failed with the following error:\n\n{traceback.format_exc()}")
                            self.log.error(
                                f"\nRecipe Command: {row['command'].replace('-obj ', ' ').replace('-std ', ' ')}\n\n"
                            )
                            needsRefresh = True
                            self._record_failed_sof(sof, str(error))

                            if self.quitOnFail:
                                report_skipped_sofs(self.log, skippedSofs)
                                sys.exit(1)

                            if self.reductionTarget != "all":
                                self.overwrite = False

                        ## FINISH LOGGING ##
                        endTime = times.get_now_sql_datetime()
                        runningTime = times.calculate_time_difference(startTime, endTime)
                        sys.argv[0] = os.path.basename(sys.argv[0])

                        log_recipe_command(self.log, f"{row['command'].replace('_obj ', ' ')} ")
                        self.log.print(f"Recipe Run Time: {runningTime}\n\n")
                    finally:
                        # THE TRAILER IS THE RECIPE'S LAST MESSAGE, SO A LATER ERROR MUST NOT REACH ITS LOG FILES
                        toolkit.remove_recipe_logger(self.log)
                    # A QC FAILURE RETURNS THROUGH `clean_up(forceFail=True)` WITHOUT RAISING. AS IN THE `-m` PATH, A
                    # NEWLY RECORDED `fail` REFRESHES THE SOFS BEFORE THE DEPENDENTS RUN (DY-2600). THE CHECK COMES
                    # AFTER THE RECIPE LOGGER IS DETACHED, SO A FAILED READ IS NOT LOGGED AS THE RECIPE'S ERROR
                    if hasReturned and self._recorded_new_failure(row["sof"], priorRows):
                        needsRefresh = True
                    if not self.daemon:
                        print_rule()

                report_skipped_sofs(self.log, skippedSofs)

                if needsRefresh:
                    do = data_organiser(log=self.log, rootDir=self.workspaceDirectory)
                    reset = do.session_refresh()
                    do.close()
                    if reset:
                        print(f"BACK TO THE START! {rootRecipe}\n\n")
                        break
                break

        # REFRESH FIRST, SO THE REPORT READS THE FLAGS OF RECIPES THAT RECOVERED DURING THIS RUN
        do = data_organiser(log=self.log, rootDir=self.workspaceDirectory)
        do.session_refresh(failure=None)
        do.close()

        if self.reductionTarget == "all":
            from soxspipe.commonutils.data_organiser import print_incomplete_sets_report

            do = data_organiser(log=self.log, rootDir=self.workspaceDirectory)
            incompleteSets, blockingSets = do.get_incomplete_sets_report()
            do.close()
            print_incomplete_sets_report(incompleteSets, blockingSets)

        self.log.debug("completed the ``reduce`` method")
        return

    def _within_batch_limit(
        self, recipe: str, rawGroups: "pd.DataFrame", limit: int, interrupted: frozenset[str] | set[str]
    ) -> "pd.DataFrame":
        """*cut a group of SOFs after the last one that a* ``-m`` *batch may run*

        The SOFs stay in order, as in the serial loop. A SOF whose recipe will refuse to run does not use up the
        limit, so it is kept in the group and the batch reports it as skipped.

        **Key Arguments:**

        - ``recipe`` -- the recipe name of the group
        - ``rawGroups`` -- the ``select_sof_files_to_process`` rows of the group
        - ``limit`` -- the number of recipes the batch may run, at least 1
        - ``interrupted`` -- the names of the SOFs whose last run was cut off. They run over their existing product

        **Return:**

        - ``rawGroups`` -- the first rows of the group, up to the limit
        """
        runCount = 0
        for position, sofName in enumerate(rawGroups["sof"]):
            if runCount >= limit:
                return rawGroups.iloc[:position]
            canRefuse = not self.overwrite and sofName not in interrupted
            if not (canRefuse and is_refused(recipe, f"{self.sessionPath}/sof/{sofName}", self.settings)):
                runCount += 1
        return rawGroups

    def _stored_run_state(self):
        """*read which SOFs of this session were cut off before a verdict, and which have passed*

        **Return:**

        - ``interrupted`` -- the SOF file names whose last run was cut off (see ``interrupted_run``). They are rerun
          over their existing product
        - ``passed`` -- the SOF file names that have passed in this session (see ``passed_sofs``)
        """
        from soxspipe.commonutils.data_organiser import _validate_owned_path
        from soxspipe.commonutils.workspace_database import connect_workspace_database

        databasePath = _validate_owned_path(self.sessionDB, self.workspaceDirectory, "database path")
        conn = connect_workspace_database(databasePath)
        try:
            return interrupted_sofs(conn, self.sessionId), passed_sofs(conn, self.sessionId)
        finally:
            conn.close()

    def _stored_verdicts(self, sofName):
        """*read the verdicts stored for the product rows of one SOF in this session*

        A ``fail`` left by a run that was cut off before it recorded a verdict (see ``interrupted_run``) reads as no
        verdict, so the rebuild of an interrupted calibration that then fails its QC counts as a new failure (DY-2513).

        **Key Arguments:**

        - ``sofName`` -- the SOF file name

        **Return:**

        - ``storedRows`` -- a dictionary of the SOF file name to a list of ``(rowid, status)`` tuples, in the shape
          ``_mark_batch_dispatched`` returns. Empty when the SOF has no product row. *None* when the database cannot
          be read: the error is logged and not raised, as for ``_record_failed_sof``, so the loop goes on
        """
        from soxspipe.commonutils.data_organiser import _UnsafePathError, _validate_owned_path
        from soxspipe.commonutils.sql_identifiers import UnsafeSqlIdentifierError, validate_sql_identifier
        from soxspipe.commonutils.workspace_database import connect_workspace_database

        try:
            databasePath = _validate_owned_path(self.sessionDB, self.workspaceDirectory, "database path")
            statusColumn = validate_sql_identifier(f"status_{self.sessionId}", "status column")
            conn = connect_workspace_database(databasePath)
            try:
                storedRows = _stored_statuses(conn, statusColumn, [sofName])
                if sofName in interrupted_sofs(conn, self.sessionId):
                    storedRows = {sofName: [(rowId, None) for rowId, _ in storedRows.get(sofName, [])]}
                return storedRows
            finally:
                conn.close()
        except (sqlite3.Error, OSError, _UnsafePathError, UnsafeSqlIdentifierError) as error:
            self.log.error(f"Could not read the stored status of `{sofName}` from the workspace database: {error}")
            return None

    def _recorded_new_failure(self, sofName, priorRows):
        """*say whether the run of a SOF has just recorded* ``fail`` *over a verdict that was not* ``fail``

        **Key Arguments:**

        - ``sofName`` -- the SOF file name
        - ``priorRows`` -- the ``_stored_verdicts`` of the SOF, read before its recipe ran

        **Return:**

        - ``hasRegressed`` -- *True* when the SOFs must be refreshed, so the dependents move to a fallback. *False*
          when either read failed, as nothing then says the verdict changed
        """
        storedRows = self._stored_verdicts(sofName)
        if priorRows is None or storedRows is None:
            return False
        hasFailed = any(status == "fail" for _, status in storedRows.get(sofName, []))
        return _batch_regressed(priorRows, [sofName] if hasFailed else [])

    def _run_serial_recipe(self, recipe, sof, row, runState):
        """*run one recipe in this process, rebuilding it over its product when its last run was cut off*

        A recipe whose product is already in place refuses to run. When the refusal is for a recipe that was
        interrupted before it recorded a verdict (see ``interrupted_run``), it runs again with ``overwrite``. A
        product that has not passed (it failed its QC, or has no stored status) is skipped and returned, so the caller
        can count it. When it is the SOF the user named, its full message is printed here in place of that. A product
        that passed is skipped without a message.

        **Key Arguments:**

        - ``recipe`` -- the recipe name
        - ``sof`` -- the path to the SOF file
        - ``row`` -- the ``select_sof_files_to_process`` row of the SOF
        - ``runState`` -- a callable that returns the ``(interrupted, passed)`` SOF names of ``_stored_run_state``

        **Return:**

        - ``hasRun`` -- *True* when the recipe ran, *False* when it was skipped
        - ``skipped`` -- the ``skipped_sof`` to count, or *None*
        """
        from soxspipe.recipes.base_recipe import RecipePreviouslyFailedError, RecipeProductExistsError

        runArguments = {"settings": self.settings, "command": row["command"], "verbose": self.verbose}
        try:
            run_recipe(self.log, recipe, sof, overwrite=self.overwrite, **runArguments)
        except RecipeProductExistsError as error:
            interrupted, passed = runState()
            if row["sof"] in interrupted:
                self.log.print(_rebuild_message(recipe, row["sof"]))
                run_recipe(self.log, recipe, sof, overwrite=True, **runArguments)
                return True, None
            if row["sof"] in passed:
                return False, None
            skipped = skipped_sof(recipe, row["sof"], str(error), isinstance(error, RecipePreviouslyFailedError))
            if row["sof"] == self.reductionTarget:
                self.log.print(skip_message(skipped))
                return False, None
            return False, skipped
        return True, None

    def _record_failed_sof(self, sof, errorMessage):
        """*write* ``fail`` *to the session status of a SOF whose recipe raised in the serial loop*

        A recipe that fails before it writes its own status leaves the ``pass`` of an earlier run. The write uses a
        fresh connection, as the multiprocessing path does. An error in the write is logged and not raised, so the
        failure handling of the caller goes on. Only the errors the write can raise are caught.

        **Key Arguments:**

        - ``sof`` -- the path to the SOF file of the failed recipe
        - ``errorMessage`` -- the message of the recipe's exception, stored in ``error_message`` as the
          multiprocessing path does
        """
        import sqlite3

        from soxspipe.commonutils.data_organiser import _UnsafePathError, _validate_owned_path
        from soxspipe.commonutils.sql_identifiers import UnsafeSqlIdentifierError, validate_sql_identifier
        from soxspipe.commonutils.workspace_database import connect_workspace_database

        sofName = os.path.basename(sof)
        try:
            databasePath = _validate_owned_path(self.sessionDB, self.workspaceDirectory, "database path")
            statusColumn = validate_sql_identifier(f"status_{self.sessionId}", "status column")
            conn = connect_workspace_database(databasePath)
            try:
                cursor = conn.cursor()
                _write_sof_statuses(cursor, statusColumn, [], [sofName], {sofName: errorMessage})
                # THE RAISED ERROR IS THE VERDICT, SO THE RUN IS NO LONGER INTERRUPTED
                clear_interrupted_marker(cursor, self.sessionId, [sofName])
                cursor.close()
            finally:
                conn.close()
        except (sqlite3.Error, OSError, _UnsafePathError, UnsafeSqlIdentifierError) as error:
            self.log.error(f"Could not write the `fail` status of `{sofName}` to the workspace database: {error}")

    def _passed_this_session_clause(self):
        """*return the SQL condition that leaves out the SOFs that already passed this session*

        The product file cannot mark a SOF as done, as a stare SOF reduced frame by frame never writes the predicted
        product. The session status can. ``product_frames`` holds one row per product file, so a SOF is left out only
        when it has a passing row and every other row is passing or names a file its passing run did not write (see
        ``unwritten_products``). The match is on ``sof`` with ``=``, so a row with no ``sof`` matches nothing.

        **Return:**

        - ``clause`` -- text starting with ``and``, to append to a query on ``raw_frame_sets``
        """
        from soxspipe.commonutils.sql_identifiers import validate_sql_identifier

        statusColumn = validate_sql_identifier(f"status_{self.sessionId}", "status column")
        rowsOfThisSof = "select 1 from product_frames p where p.sof = raw_frame_sets.sof"
        return (
            f" and not (exists ({rowsOfThisSof} and p.{statusColumn} = 'pass') "  # noqa: S608
            f"and not exists ({rowsOfThisSof} and p.{statusColumn} is not 'pass' "  # noqa: S608
            f"and p.{statusColumn} is not '{UNWRITTEN_STATUS}')) "
        )

    @staticmethod
    def _is_join_sof(conn: sqlite3.Connection, sofName: str) -> bool:
        """*return whether the named SOF is a ``join`` SOF*

        **Key Arguments:**

        - ``conn`` -- the open connection to the workspace database
        - ``sofName`` -- the SOF file name

        **Return:**

        - ``isJoin`` -- *True* when ``raw_frame_sets`` holds the SOF with the ``join`` recipe
        """
        return (
            conn.execute(
                "select 1 from raw_frame_sets where sof = :sofName and recipe = 'join'", {"sofName": sofName}
            ).fetchone()
            is not None
        )

    def select_sof_files_to_process(self, recipe=False, reductionTarget=False, batch=False, arm=False):
        """*select all of the SOF files still requiring processing*

        A target that is a ``join`` SOF selects only that SOF, never the arm SOFs it lists. Any other target SOF also
        selects every SOF it depends on, up to ``DEPENDENCY_DEPTH`` (4) levels up.

        With the target ``all``, a SOF whose ``status_<session>`` is ``pass`` is left out unless the reducer was
        given ``overwrite``. A SOF that failed or has not run is selected again. A named SOF is always selected.

        **Key Arguments:**
            - ``recipe`` -- the name of the recipe to filter by (optional)
            - ``reductionTarget`` -- target for reduction: "all", "sof", "ob" (default: False)
            - ``batch`` -- number of SOF files to return (default: False, all)
            - ``arm`` -- filter by arm (default: False, all). The filter matches ``eso seq arm`` exactly, so it leaves
              out the ``VISNIR`` join SOFs, which list both arms; it keeps the single-arm join SOFs of that arm

        **Return:**

        - `rawGroups` -- a dataframe of the containing a list of recipes and sof file paths

        **Usage:**

        ```python
        rawGroups = reducer.select_sof_files_to_process()
        ```
        """
        self.log.debug("starting the ``select_sof_files_to_process`` method")

        import pandas as pd

        from soxspipe.commonutils.data_organiser import _validate_owned_path
        from soxspipe.commonutils.workspace_database import connect_workspace_database

        databasePath = _validate_owned_path(self.sessionDB, self.workspaceDirectory, "database path")
        conn = connect_workspace_database(databasePath)

        allBranchParams = {}

        if batch:
            limitText = " LIMIT :batch "
            allBranchParams["batch"] = batch
        else:
            limitText = ""

        if arm:
            armText = " and `eso seq arm` = :arm "
            allBranchParams["arm"] = arm
            if recipe in (False, "join"):
                self.log.info(
                    f"The arm filter `{arm}` leaves out the VISNIR join SOFs, which list both arms; "
                    "the single-arm join SOFs of that arm are still selected"
                )
        else:
            armText = ""

        if reductionTarget == "all":
            # GET THE GROUPS OF FILES NEEDING REDUCED, ASSIGN THE CORRECT COMMAND TO EXECUTE THE RECIPE
            if not recipe:
                recipeText = "is not null"
            else:
                recipeText = "= :recipe"
                allBranchParams["recipe"] = recipe

            # `recipeText`, `armText` AND `limitText` ARE ALWAYS EITHER STATIC
            # TEXT OR A `:name` PLACEHOLDER -- NEVER A RAW VALUE -- SO THE
            # ACTUAL `recipe`/`arm`/`batch` VALUES REACH SQLITE ONLY THROUGH
            # `allBranchParams` BELOW.
            passedText = "" if self.overwrite else self._passed_this_session_clause()

            rawGroups = pd.read_sql(
                f"SELECT * FROM raw_frame_sets where recipe_order is not null "  # noqa: S608
                f"and complete = 1 and recipe {recipeText} {armText} {passedText} "  # noqa: S608
                f"order by recipe_order, sof {limitText}",
                con=conn,
                params=allBranchParams,
            )

        elif reductionTarget.split(".")[-1].lower() == "sof":
            # `reductionTarget` IS THE ONLY EXTERNAL VALUE HERE. IT IS BOUND
            # ONCE, AS A NAMED PARAMETER, AND REUSED ACROSS EVERY NESTED
            # SUBQUERY BELOW -- SQLITE ALLOWS THE SAME NAMED PLACEHOLDER TO
            # REPEAT WITHIN ONE STATEMENT.
            sqlQuery = "select sof from product_frames where sof = :reductionTarget and complete = 1"

            # A JOIN SOF RUNS THE JOIN ONLY. THE JOIN READS THE MERGED SPECTRA THAT EXIST AND COUNTS A MISSING ONE AS
            # A FAILED ARM, SO NO ARM SOF IS REDUCED FIRST (DY-2592)
            dependencyDepth = 0 if self._is_join_sof(conn, reductionTarget) else DEPENDENCY_DEPTH

            # EACH PASS ADDS THE SOFS THAT MAKE THE PRODUCTS OF THE SOFS FOUND SO FAR
            for _ in range(dependencyDepth):
                sqlQuery = f"SELECT distinct sof FROM product_frames WHERE file IN (SELECT file FROM sof_map_base WHERE sof in ({sqlQuery})) or sof in ({sqlQuery})"  # noqa: S608

            sqlQuery = (
                f"SELECT distinct sof, recipe from raw_frame_sets WHERE sof in ({sqlQuery}) "  # noqa: S608
                "order by recipe_order, sof"
            )

            rawGroups = pd.read_sql(sqlQuery, con=conn, params={"reductionTarget": reductionTarget})

        if not len(rawGroups.index):
            if reductionTarget != "all":
                self.log.warning("The SOF file selected for processing is either missing or incomplete.")
            else:
                self.log.info("No SOF files require processing.")
            conn.close()
            return pd.DataFrame(columns=["recipe", "sof", "command"])

        # FILTER DATA FRAME
        # FIRST CREATE THE MASK
        if recipe:
            mask = rawGroups["recipe"] == recipe
            rawGroups = rawGroups.loc[mask]

        rawGroups["command"] = (
            "soxspipe "
            + rawGroups["recipe"].str.replace("-obj", "").str.replace("_obj", "")
            + " sof/"
            + rawGroups["sof"]
        )
        if self.pathToSettings:
            rawGroups["command"] += f" -s {self.pathToSettings}"
        conn.close()

        self.log.debug("completed the ``select_sof_files_to_process`` method")
        return rawGroups[["recipe", "sof", "command"]].drop_duplicates()


def _batch_limit_message(batch: int) -> str:
    """*the message that says the run stops at the batch limit*"""
    return f"Batch limit of {batch} reached, pausing reductions."


def _rebuild_message(recipe, sofName):
    """*the message that says an interrupted recipe is being rebuilt*

    **Key Arguments:**

    - ``recipe`` -- the recipe name
    - ``sofName`` -- the SOF file name

    **Return:**

    - ``message`` -- the text to print
    """
    return f"The {recipe} recipe for `{sofName}` was interrupted before it recorded a result, so it is being rebuilt."


def _write_sof_statuses(cursor, statusColumn, passing, failing, errorMessages=None):
    """*set the session status of the SOFs that passed and of the SOFs that failed, and store the failure messages*

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    - ``statusColumn`` -- the validated ``status_<session>`` column of ``product_frames``
    - ``passing`` -- the SOF file names to set to ``pass``. A row stored as ``unwritten`` stays: only a SOF that
      refused to run still has one, as the dispatch of a batch replaces it
    - ``failing`` -- the SOF file names to set to ``fail``
    - ``errorMessages`` -- a dictionary of SOF file name to the failure message to store in ``error_message``.
      Default *None*
    """
    sqlQueries = []
    if passing:
        passingClause, passingParams = _sql_in_placeholders(passing)
        sqlQueries.append(
            (
                f"update product_frames set {statusColumn} = 'pass' where sof in ({passingClause}) "  # noqa: S608
                f"and ({statusColumn} not in ('pass', '{UNWRITTEN_STATUS}') or {statusColumn} is null)",
                passingParams,
            )
        )
    if failing:
        failingClause, failingParams = _sql_in_placeholders(failing)
        sqlQueries.append(
            (
                f"update product_frames set {statusColumn} = 'fail' where sof in ({failingClause}) "  # noqa: S608
                f"and ({statusColumn} != 'fail' or {statusColumn} is null)",
                failingParams,
            )
        )
    for sqlQuery, sqlParams in sqlQueries:
        cursor.execute(sqlQuery, sqlParams)
    if errorMessages:
        cursor.executemany(
            "update product_frames set error_message = ? where sof = ?",
            [(str(message), sof) for sof, message in errorMessages.items()],
        )


def _with_forced_failure(qcTable: "pd.DataFrame | None", forcedFailure: bool | str) -> "pd.DataFrame | None":
    """*give the QC table a recipe returns the failure the recipe gave* ``clean_up``

    A recipe can fail through ``clean_up(forceFail=...)`` with no QC row flagged. A ``-m`` worker has no database row
    to read, so the failure travels back on the QC table (DY-2642).

    **Key Arguments:**

    - ``qcTable`` -- the QC table the recipe returned
    - ``forcedFailure`` -- the ``forcedFailure`` of the recipe: *False*, *True* or a failure message

    **Return:**

    - ``qcTable`` -- the same table when the recipe did not fail, or when there is no table. Otherwise a copy with the
      failure in its ``attrs``

    **Usage:**

    ```python
    qcTable = _with_forced_failure(qcTable, soxs_recipe.forcedFailure)
    ```
    """
    if not forcedFailure or qcTable is None:
        return qcTable
    qcTable = qcTable.copy()
    qcTable.attrs[FORCED_FAILURE_ATTR] = forcedFailure
    return qcTable


def _with_unwritten_products(qcTable: "pd.DataFrame | None", fileNames: tuple[str, ...]) -> "pd.DataFrame | None":
    """*give the QC table a recipe returns the names of the product files the recipe did not write*

    A ``-m`` worker has no database connection, so the names travel back on the QC table, as a forced failure does
    (see ``_with_forced_failure``).

    **Key Arguments:**

    - ``qcTable`` -- the QC table the recipe returned
    - ``fileNames`` -- the ``unwrittenProducts`` of the recipe

    **Return:**

    - ``qcTable`` -- the same table when every file was written, or when there is no table. Otherwise a copy with the
      names in its ``attrs``

    **Usage:**

    ```python
    qcTable = _with_unwritten_products(qcTable, soxs_recipe.unwrittenProducts)
    ```
    """
    if not fileNames or qcTable is None:
        return qcTable
    qcTable = qcTable.copy()
    qcTable.attrs[UNWRITTEN_PRODUCTS_ATTR] = fileNames
    return qcTable


def run_recipe(log, recipe, sof, settings, overwrite, command=False, verbose=False, turnOffMP=False):
    """*execute a pipeline recipe*

    **Key Arguments:**

    - ``recipe`` -- the name of the recipe tp execute
    - ``sof`` -- path to the sof file containing the files the recipe requires
    - ``command`` -- the command used to run the recipe
    - ``settings`` -- the settings dictionary
    - ``overwrite`` -- overwrite existing reductions. Default *False*.
    - ``verbose`` -- print verbose output to terminal. Default *False*.
    - ``turnOffMP`` -- turn off multiprocessing mode. Default *False*.

    **Usage:**

    ```python
    reducer.run_recipe("mbias", "/path/to/sofs/my_bias_files.sof")
    ```
    """
    with removing_new_scratch(log, settings):
        try:
            return _run_recipe(log, recipe, sof, settings, overwrite, command, verbose, turnOffMP)
        finally:
            # THE RECIPE IS REACHABLE FROM THIRD-PARTY EXCEPTION CYCLES (MATPLOTLIB MATHTEXT), SO `del` ALONE LEAVES
            # IT AND ITS ARRAYS ALIVE UNTIL THE NEXT GENERATION-2 PASS (DY-1707)
            gc.collect()


def _run_recipe(log, recipe, sof, settings, overwrite, command, verbose, turnOffMP):
    """*build the named recipe and produce its product; the scratch clean-up is the caller's*"""
    log.debug("starting the ``run_recipe`` method")

    if recipe == "mbias":
        from soxspipe.recipes import soxs_mbias

        soxs_recipe = soxs_mbias(
            log=log,
            settings=settings,
            inputFrames=sof,
            overwrite=overwrite,
            command=command,
            verbose=verbose,
            turnOffMP=turnOffMP,
        )

    if recipe == "mdark":
        from soxspipe.recipes import soxs_mdark

        soxs_recipe = soxs_mdark(
            log=log,
            settings=settings,
            inputFrames=sof,
            overwrite=overwrite,
            command=command,
            verbose=verbose,
            turnOffMP=turnOffMP,
        )

    if recipe == "disp_solution":
        from soxspipe.recipes import soxs_disp_solution

        soxs_recipe = soxs_disp_solution(
            log=log,
            settings=settings,
            inputFrames=sof,
            overwrite=overwrite,
            command=command,
            verbose=verbose,
            turnOffMP=turnOffMP,
        )

    if recipe == "order_centres":
        from soxspipe.recipes import soxs_order_centres

        soxs_recipe = soxs_order_centres(
            log=log,
            settings=settings,
            inputFrames=sof,
            overwrite=overwrite,
            command=command,
            verbose=verbose,
            turnOffMP=turnOffMP,
        )

    if recipe == "mflat":
        from soxspipe.recipes import soxs_mflat

        soxs_recipe = soxs_mflat(
            log=log,
            settings=settings,
            inputFrames=sof,
            overwrite=overwrite,
            command=command,
            verbose=verbose,
            turnOffMP=turnOffMP,
        )

    if recipe == "spat_solution":
        from soxspipe.recipes import soxs_spatial_solution

        soxs_recipe = soxs_spatial_solution(
            log=log,
            settings=settings,
            inputFrames=sof,
            overwrite=overwrite,
            command=command,
            verbose=verbose,
            turnOffMP=turnOffMP,
        )

    if "stare" in recipe:
        from soxspipe.recipes import soxs_stare

        soxs_recipe = soxs_stare(
            log=log,
            settings=settings,
            inputFrames=sof,
            overwrite=overwrite,
            command=command,
            verbose=verbose,
            turnOffMP=turnOffMP,
        )

    if "nod" in recipe:
        from soxspipe.commonutils.stare_mode import nod_recipe

        # NO FLAG HERE: THE `reduce-as-stare` SETTINGS KEY DECIDES BETWEEN THE NOD AND THE STARE ALGORITHM
        soxs_recipe = nod_recipe(
            log=log,
            settings=settings,
            inputFrames=sof,
            overwrite=overwrite,
            command=command,
            verbose=verbose,
            turnOffMP=turnOffMP,
        )

    if "offset" in recipe:
        from soxspipe.recipes import soxs_offset

        soxs_recipe = soxs_offset(
            log=log,
            settings=settings,
            inputFrames=sof,
            overwrite=overwrite,
            command=command,
            verbose=verbose,
            turnOffMP=turnOffMP,
        )

    if recipe == "join":
        from soxspipe.recipes import soxs_join

        soxs_recipe = soxs_join(
            log=log,
            settings=settings,
            inputFrames=sof,
            overwrite=overwrite,
            command=command,
            verbose=verbose,
            turnOffMP=turnOffMP,
        )

    productPath, qcTable = soxs_recipe.produce_product()
    qcTable = _with_forced_failure(qcTable, getattr(soxs_recipe, "forcedFailure", False))
    qcTable = _with_unwritten_products(qcTable, getattr(soxs_recipe, "unwrittenProducts", ()))
    del soxs_recipe

    log.debug("completed the ``run_recipe`` method")
    return productPath, qcTable


def _worker_log(log, settings, logQueue):
    """*return a logger that can write from inside a spawned worker process*

    A `logging.Logger` pickles by name, so a spawned worker receives a bare logger with no
    handlers and no ``print`` level. This adds the ``print`` level, sets the root level from the
    ``logging settings`` block and sends every record to the parent process through ``logQueue``,
    where `_worker_log_queue` writes it. A worker owns no file handler, so only the parent writes
    and rotates the shared log. A logger that already works (it has handlers and a ``print``
    method, as in a forked worker, a reused spawned worker, or a test double) is returned
    unchanged.

    The changes are process-wide: the ``print`` level, the root logger's level and queue handler, and
    ``logging.captureWarnings(True)``. They are safe in a spawned worker, which exists only to run reductions,
    but do not call this in a process that has logging of its own.

    **Key Arguments:**

    - ``log`` -- the logger the worker was given
    - ``settings`` -- the settings dictionary, holding the ``logging settings`` block
    - ``logQueue`` -- the queue that carries the worker's log records to the parent process
    """
    from logging.handlers import QueueHandler

    from fundamentals import logs

    isWorkingLogger = not isinstance(log, logging.Logger) or (hasattr(log, "print") and log.hasHandlers())
    if isWorkingLogger or "logging settings" not in settings:
        return log

    logs.addLoggingLevel("PRINT", logging.INFO + 5)
    rootLog = logging.getLogger()
    rootLog.setLevel(settings["logging settings"].get("root", {}).get("level", logging.INFO))
    # NO LEVEL IS SET ON THE QUEUE HANDLER: THE PARENT'S FILE HANDLERS NEED THE INFO AND PRINT RECORDS
    rootLog.addHandler(QueueHandler(logQueue))
    logging.captureWarnings(True)
    return logging.getLogger(logs.__name__)


class _parent_log_forwarder(logging.Handler):
    """*write the records that workers queued to the handlers the parent process already has*

    Each record goes to the handlers of the logger it was logged on and of that logger's parents, as the parent's
    own logging would send it. The walk is needed because the shipped setup puts the file handler on the root
    logger and the terminal handler on the ``fundamentals.logs`` logger, so neither logger alone reaches both.
    Each handler keeps its own level.

    Bulk workers are muted: a handler that is not a ``logging.FileHandler`` is treated as a terminal handler,
    and gets only errors and above. Warnings repeat once per worker and would flood the terminal, so they go to the
    log files only (DY-2728); ``warningCount`` counts them, for the line `_print_worker_warning_count` prints.

    A `QueueHandler` formats a record before it queues it, so the traceback of an ``exc_info`` is folded into the
    message text and ``exc_info`` and ``stack_info`` are dropped. The line the parent's file handler writes is
    the same as before.
    """

    def __init__(self):
        super().__init__()
        self.warningCount = 0

    def emit(self, record):
        if logging.WARNING <= record.levelno < logging.ERROR:
            self.warningCount += 1
        logger = logging.getLogger(record.name)
        while logger is not None:
            for handler in logger.handlers:
                isShown = isinstance(handler, logging.FileHandler) or record.levelno >= logging.ERROR
                if isShown and record.levelno >= handler.level:
                    handler.handle(record)
            logger = logger.parent if logger.propagate else None


def _print_worker_warning_count(log, warningCount, reductionCount):
    """*print how many warnings the workers of a bulk batch logged, which the terminal did not show; nothing if none*

    **Key Arguments:**

    - ``log`` -- the parent logger
    - ``warningCount`` -- the number of warning records the workers logged
    - ``reductionCount`` -- the number of reductions the batch ran (passed or failed), not those skipped over an
      earlier product
    """
    if not warningCount:
        return
    warningWord = "warning" if warningCount == 1 else "warnings"
    reductionWord = "reduction" if reductionCount == 1 else "reductions"
    log.print(f"{warningCount} {warningWord} from {reductionCount} {reductionWord}; see the per-recipe .log files")


def _report_log_failure(log, action, function):
    """*run ``function``, and log an error on ``log`` instead of raising if it fails*

    The log plumbing runs after the reductions finish, and a failure in it must not hide the results or
    replace an exception that is already propagating.
    """
    try:
        function()
    except Exception as error:
        log.error(f"Could not {action}, so some worker log records may be missing: {error}")


# THE EXIT CODE OF A WORKER OR MANAGER PROCESS WHOSE PARENT HAS DIED
PARENT_GONE_EXIT_CODE = 1

# THE WHOLE OF THE EXIT-WITH-PARENT LOGIC, AS SOURCE TEXT. THE LOG-QUEUE MANAGER RUNS IT THROUGH THE BUILT-IN `exec`
# BECAUSE A SPAWNED PROCESS THAT UNPICKLES A FUNCTION OF THIS MODULE FIRST IMPORTS THE `soxspipe` PACKAGE, WHICH COSTS
# ABOUT 200 MB OF MEMORY AND TWO SECONDS FOR A PROCESS THAT ONLY SERVES A QUEUE. `exec` UNPICKLES WITHOUT AN IMPORT.
# THE TEXT IS A CONSTANT, NEVER BUILT FROM INPUT. `os._exit` SKIPS EVERY CLEAN-UP HANDLER: A PROCESS WHOSE PARENT IS
# GONE HAS NOBODY TO REPORT TO AND MUST NOT WRITE A PRODUCT
_EXIT_WITH_PARENT_SOURCE = f"""
import multiprocessing
import os
import threading

parent = multiprocessing.parent_process()
if parent is not None:
    threading.Thread(target=lambda: (parent.join(), os._exit({PARENT_GONE_EXIT_CODE})), daemon=True).start()
"""


def _exit_with_parent():
    """*end this process soon after its parent process dies, however the parent died (DY-2515)*

    A spawned child holds the read end of a pipe whose write end only the parent holds, so the operating system
    closes it when the parent dies, even for SIGKILL. A daemon thread waits on it. Nothing happens in a process that
    has no parent process object, such as the main process.
    """
    exec(_EXIT_WITH_PARENT_SOURCE, {})  # noqa: S102


def _start_log_manager():
    """*start the spawned manager process that owns the worker log queue, and return it*

    The manager ends with this process, even if this process is killed (see ``_EXIT_WITH_PARENT_SOURCE``). Its
    initializer is the built-in ``exec``, so the manager does not import the ``soxspipe`` package.
    """
    from multiprocessing.managers import SyncManager

    manager = SyncManager(ctx=multiprocessing.get_context("spawn"))
    manager.start(initializer=exec, initargs=(_EXIT_WITH_PARENT_SOURCE, {}))
    return manager


@contextlib.contextmanager
def _worker_log_queue(log, forwarder=None):
    """*run a listener in this process that writes the log records spawned workers queue, and yield the queue*

    The queue comes from a manager process, so it pickles into any spawned worker and a worker killed
    mid-record cannot leave a lock held that blocks the others. The listener stops, after it has written
    every queued record, however the block ends. If the listener or the manager fails to stop (for example
    because the manager process was killed), the failure is logged on ``log`` and not raised, so it can never
    replace an exception from the block.

    Records cross the queue as formatted text: see `_parent_log_forwarder`.

    **Key Arguments:**

    - ``log`` -- the parent logger, used to report a failure to stop the listener or the manager
    - ``forwarder`` -- the `_parent_log_forwarder` that writes the records, so the caller can read its
      ``warningCount`` once the block ends. Default *None*, which makes a new one
    """
    from logging.handlers import QueueListener

    if forwarder is None:
        forwarder = _parent_log_forwarder()
    manager = _start_log_manager()
    try:
        logQueue = manager.Queue()
        listener = QueueListener(logQueue, forwarder)
        listener.start()
        try:
            yield logQueue
        finally:
            _report_log_failure(log, "stop the worker log listener", listener.stop)
    finally:
        _report_log_failure(log, "shut down the worker log manager", manager.shutdown)


POOL_TIMEOUT_SECONDS = 36000
WORKER_CRASH_MESSAGE = (
    "The reduction worker process crashed (killed by a signal) while this SOF was in progress. "
    "Check the system crash reports, then run this SOF again on its own."
)
WORKER_START_MESSAGE = "The reduction worker processes could not start, so this SOF was not run."
WORKER_TIMEOUT_MESSAGE = (
    "The batch deadline passed before this reduction finished. Its worker process was stopped, or it never started."
)
# THE KEY OF THE FAILURE A RECIPE GAVE `clean_up`, IN THE `attrs` OF THE QC TABLE `run_recipe` RETURNS (DY-2642)
FORCED_FAILURE_ATTR = "forced_failure"
UNWRITTEN_PRODUCTS_ATTR = "unwritten_products"
# THE ERROR MESSAGE OF A RECIPE THAT FAILED THROUGH `clean_up(forceFail=True)`, WHICH GAVE NO MESSAGE OF ITS OWN
FORCED_FAILURE_MESSAGE = "The recipe marked itself as failed."

# THE TIME A WORKER GETS TO EXIT AFTER SIGTERM BEFORE IT IS KILLED
WORKER_STOP_SECONDS = 10


def _bulk_worker(
    inputDict,
    log,
    recipe,
    settings,
    overwrite,
    workspaceDirectory,
    logQueue,
    wrapperTurnOffMP=True,
):
    """*run one recipe for one SOF inside a bulk worker process and describe the outcome*

    **Key Arguments:**

    - ``inputDict`` -- a dictionary holding the ``sof`` path and the ``command`` that runs it
    - ``log`` -- logger
    - ``recipe`` -- the name of the recipe to execute
    - ``settings`` -- the settings dictionary
    - ``overwrite`` -- overwrite existing reductions
    - ``workspaceDirectory`` -- path to the root of the workspace
    - ``logQueue`` -- the queue that carries this worker's log records to the parent process
    - ``wrapperTurnOffMP`` -- turn off the multiprocessing inside the recipe. Default *True*.

    A recipe can fail without a flagged QC row, through ``clean_up(forceFail=...)``. ``run_recipe`` then returns its
    failure in the ``attrs`` of the QC table, and the worker reports ``fail`` (DY-2642).

    **Return:**

    - ``returnDict`` -- the ``status``, ``sof``, ``productPath``, ``qcTable``, ``error_message`` and
      ``unwrittenProducts`` (the product files a passing recipe did not write) of the run.
      The ``error_message`` is a string, so the result always pickles back to the parent process
    """
    import traceback

    from soxspipe.commonutils import toolkit
    from soxspipe.recipes.base_recipe import RecipePreviouslyFailedError, RecipeProductExistsError

    log = _worker_log(log, settings, logQueue)

    returnDict = {
        "status": None,
        "sof": inputDict["sof"],
        "productPath": None,
        "qcTable": None,
        "error_message": None,
        "unwrittenProducts": (),
    }

    try:
        productPath, qcTable = run_recipe(
            log=log,
            recipe=recipe,
            sof=inputDict["sof"],
            settings=settings,
            overwrite=inputDict.get("overwrite", overwrite),
            command=inputDict["command"],
            turnOffMP=wrapperTurnOffMP,
        )
        returnDict["status"] = "pass"
        returnDict["productPath"] = productPath
        returnDict["qcTable"] = qcTable
        returnDict["unwrittenProducts"] = qcTable.attrs.get(UNWRITTEN_PRODUCTS_ATTR, ())
        mask = qcTable["qc_flag"] == "fail"
        failedQcs = qcTable[mask]
        if len(failedQcs):
            returnDict["status"] = "fail"
            failedQcs = failedQcs["qc_name"].tolist()
            returnDict["error_message"] = (
                f"The following QC values are outside of acceptable limits: {', '.join(failedQcs)}."
            )
        elif qcTable.attrs.get(FORCED_FAILURE_ATTR):
            forcedFailure = qcTable.attrs[FORCED_FAILURE_ATTR]
            returnDict["status"] = "fail"
            returnDict["error_message"] = forcedFailure if isinstance(forcedFailure, str) else FORCED_FAILURE_MESSAGE
    except RecipePreviouslyFailedError as e:
        returnDict["status"] = "previous-fail"
        returnDict["error_message"] = str(e)
    except RecipeProductExistsError as e:
        returnDict["status"] = "previous-pass"
        returnDict["error_message"] = str(e)
    except Exception as e:
        # ONE FAILURE RESET THE SOF FILES SO FUTURE RECIPES DON'T RELY ON FAILED PRODUCTS
        log.error(f"\n\nRecipe failed with the following error:\n\n{traceback.format_exc()}")
        log.error(f"\nRecipe Command: {inputDict['command'].replace('-obj ', ' ').replace('_obj ', ' ')}\n\n")
        returnDict["status"] = "fail"
        returnDict["error_message"] = str(e)
    finally:
        # THE RECIPE'S LAST MESSAGE IS LOGGED, SO A LATER ERROR IN THIS WORKER MUST NOT REACH ITS LOG FILES
        toolkit.remove_recipe_logger(log)

    return returnDict


def _failed_result(inputDict, message, crashed=True):
    """*the result of a SOF that failed outside the recipe, in the shape ``_bulk_worker`` returns*

    **Key Arguments:**

    - ``inputDict`` -- the input of the SOF
    - ``message`` -- the failure message
    - ``crashed`` -- *True* when the SOF got no verdict: its worker died, never started, or returned no result.
      Its interrupted marker stays. *False* only for an input that started and was stopped by the batch deadline,
      which a rerun would repeat: that is a verdict, and the marker is deleted. Default *True*

    **Return:**

    - ``result`` -- the result dictionary, with the ``crashed`` key
    """
    return {
        "status": "fail",
        "sof": inputDict["sof"],
        "productPath": None,
        "qcTable": None,
        "error_message": message,
        "crashed": crashed,
    }


def _start_worker():
    """*set up a bulk worker process: silence its printed output, and make it end with its parent (DY-2515)*

    The silence is what ``fmultiprocess(mute=True)`` gave the workers. The process is also marked as a bulk worker,
    so it never rewrites a line of the terminal it shares with the parent (DY-2724).
    """
    from soxspipe.commonutils.terminal_lines import mark_bulk_worker

    sys.stdout = open(os.devnull, "w")  # noqa: SIM115
    mark_bulk_worker()
    _exit_with_parent()


def _run_marked(markerPath, function, inputDict, log, kwargs):
    """*touch a marker file to show the task started, then run it*

    A pool that breaks cannot say which tasks were running, because every unfinished future fails the same way.
    The marker file tells the parent which SOFs had started.
    """
    open(markerPath, "w").close()
    return function(inputDict, log=log, **kwargs)


class _pool_progress:
    """Move a progress bar by one as each input of a pool run resolves, and show the running failure count (DY-2734).

    An input is counted once, however many times it is reported, so a retry round or an isolated rerun can report a
    result that an earlier step already counted and the bar still never passes its total.
    """

    def __init__(self, bar):
        self.bar = bar
        self.counted = set()
        self.failedCount = 0

    def report(self, index, result):
        """Count the input at ``index`` as resolved with ``result``, unless it was counted before."""
        if index in self.counted:
            return
        self.counted.add(index)
        if result.get("status") == "fail":
            self.failedCount += 1
            self.bar.set_postfix_str(f"{self.failedCount} failed", refresh=False)
        self.bar.update(1)


@dataclass(frozen=True)
class _pool_task:
    """The fixed parts of a pool run: what to call, on what, where the start markers go, and the progress to report."""

    function: Callable[..., dict]
    inputDicts: list[dict]
    log: logging.Logger
    kwargs: dict
    markerDirectory: str
    progress: _pool_progress | None = None

    def marker_path(self, index):
        """Return the path of the file that shows the task for ``inputDicts[index]`` has started."""
        return os.path.join(self.markerDirectory, f"{index}.started")

    def report(self, index, result):
        """Report the final result of the input at ``index`` to the progress bar, if there is one."""
        if self.progress is not None:
            self.progress.report(index, result)


@dataclass(frozen=True)
class _round_outcome:
    """What one pool round settled.

    ``resolved`` maps an input index to its result. ``unstarted`` lists the inputs whose function body was never
    entered, so they are safe to run again. ``inFlight`` lists the inputs that had started when the pool broke.
    """

    resolved: dict[int, dict]
    unstarted: list[int]
    inFlight: list[int]


def _run_in_spawn_pool(function, inputDicts, poolSize, log, **kwargs):
    """*run ``function`` for each input in a pool of spawned worker processes, one task per input*

    Each task is its own future, so a worker killed by a signal (a segfault, an out-of-memory kill) does not lose the
    whole batch. Workers are spawned, not forked, because forked workers crash in Apple Accelerate (GCD is not
    fork-safe).

    A pool that breaks fails every unfinished future the same way, so each task first touches a marker file. A
    marker means the function body was entered. No marker means the function never ran, so the input is safe to run
    again. After a break:

    - inputs with no marker are run again in a fresh pool
    - a single started input is the one that crashed, and fails with ``WORKER_CRASH_MESSAGE``
    - several started inputs are each run once more, alone, in a pool of one worker. The input that kills its
      worker there fails with ``WORKER_CRASH_MESSAGE``, and the others keep their results

    Every round settles at least one input or ends the batch, and an input is run in isolation at most once, so the
    loop ends. When no input can start (for example a worker cannot unpickle ``function``), the remaining inputs fail
    with ``WORKER_START_MESSAGE``. When ``POOL_TIMEOUT_SECONDS`` passes, the workers are stopped and the unfinished
    inputs fail with ``WORKER_TIMEOUT_MESSAGE``. Only an input that had started gets a timeout verdict. The others
    are ``crashed`` and keep their interrupted marker. An interrupt stops the workers and is raised again.

    A SOF that is run again after a crash may meet partial products written by its first, killed run. The
    function must classify those itself, as ``_bulk_worker`` does with its ``FileExistsError`` handling.

    **Key Arguments:**

    - ``function`` -- a module-level function, called as ``function(inputDict, log=log, **kwargs)``. It must return
      a dictionary and may not raise. The function, ``log``, ``kwargs`` and the inputs are sent to the spawned
      workers, so all of them must be picklable
    - ``inputDicts`` -- the list of input dictionaries, each with a ``sof`` key
    - ``poolSize`` -- the number of worker processes
    - ``log`` -- logger
    - ``kwargs`` -- further keyword arguments for ``function``

    **Return:**

    - ``results`` -- one result per input, in the order of ``inputDicts``
    """
    import tempfile

    from tqdm import tqdm

    from soxspipe.commonutils.terminal_lines import log_lines_beside_progress_bars

    results = [None] * len(inputDicts)
    pending = list(range(len(inputDicts)))
    deadline = time.monotonic() + POOL_TIMEOUT_SECONDS
    with (
        tempfile.TemporaryDirectory() as markerDirectory,
        tqdm(total=len(inputDicts), colour=progress_bar_colour()) as progressBar,
        # THE BAR NOW REDRAWS PER SOF, SO A LINE THE PARENT OR A FORWARDED WORKER ERROR LOGS MUST NOT LAND ON IT
        log_lines_beside_progress_bars(),
    ):
        task = _pool_task(function, inputDicts, log, kwargs, markerDirectory, _pool_progress(progressBar))
        while pending:
            if deadline - time.monotonic() <= 0:
                resolved = {
                    index: _timed_out_result(task, index, os.path.exists(task.marker_path(index))) for index in pending
                }
                unstarted = []
            else:
                outcome = _run_pool_round(task, pending, poolSize, deadline - time.monotonic())
                resolved = {**outcome.resolved, **_settle_in_flight(task, outcome.inFlight, deadline)}
                unstarted = outcome.unstarted
                if not resolved and len(unstarted) == len(pending):
                    # NO TASK STARTED, SO A NEW POOL WOULD BREAK THE SAME WAY
                    log.error(WORKER_START_MESSAGE)
                    resolved = {index: _failed_result(inputDicts[index], WORKER_START_MESSAGE) for index in pending}
                    unstarted = []
            for index, result in resolved.items():
                results[index] = result
                # MOST RESULTS WERE REPORTED AS THEY CAME IN; THIS CATCHES THE ONES SETTLED HERE, AND COUNTS NONE TWICE
                task.report(index, result)
            pending = unstarted
    return results


def _crashed_result(task, index):
    """*log and return the failure of an input whose worker process was killed*"""
    sof = task.inputDicts[index]["sof"]
    task.log.error(f"{WORKER_CRASH_MESSAGE} SOF: {sof}")
    return _failed_result(task.inputDicts[index], WORKER_CRASH_MESSAGE)


def _timed_out_result(task, index, hasStarted):
    """*log and return the failure of an input that the batch deadline caught*

    The timeout is a verdict only for an input that ``hasStarted`` and ran until the deadline stopped it. Any other
    input has no verdict, so its interrupted marker stays and the next run builds it.
    """
    task.log.error(f"{WORKER_TIMEOUT_MESSAGE} SOF: {task.inputDicts[index]['sof']}")
    return _failed_result(task.inputDicts[index], WORKER_TIMEOUT_MESSAGE, crashed=not hasStarted)


def _isolated_input(inputDict):
    """*return the input an isolated rerun uses: it overwrites a product only when the product can be its own*

    The killed first attempt may have written a complete product, which the rerun would refuse and the batch would
    then take for a finished one. So the rerun overwrites, unless the input says ``productExisted``: a product that
    was there before the batch is not the killed attempt's, and its refusal (a finished product, or an earlier failure)
    must stand. An input that already overwrites (an interrupted SOF, or ``-x``) keeps doing so.
    """
    if inputDict.get("productExisted") and not inputDict.get("overwrite"):
        return inputDict
    return {**inputDict, "overwrite": True}


def _settle_in_flight(task, inFlight, deadline):
    """*decide which started inputs crashed the pool, running each of several once more on its own*

    A lone started input is taken to be the one that crashed, and is not run again. That is wrong only if a
    different worker died before it touched its marker. Several started inputs are each run alone in a pool of one,
    with ``overwrite`` set, because the killed first attempt may have left a product.
    Once the deadline has passed, the input and all that follow fail as timed out and no pool is started.
    """
    if len(inFlight) == 1:
        result = _crashed_result(task, inFlight[0])
        task.report(inFlight[0], result)
        return {inFlight[0]: result}
    settled = {}
    for index in inFlight:
        if deadline - time.monotonic() <= 0:
            # THE START MARKER IS FROM THE BROKEN ROUND, WHERE ANOTHER WORKER'S CRASH ENDED THIS INPUT
            settled[index] = _timed_out_result(task, index, hasStarted=False)
            task.report(index, settled[index])
            continue
        isolatedInputs = [
            _isolated_input(inputDict) if i == index else inputDict for i, inputDict in enumerate(task.inputDicts)
        ]
        outcome = _run_pool_round(replace(task, inputDicts=isolatedInputs), [index], 1, deadline - time.monotonic())
        if index in outcome.resolved:
            settled[index] = outcome.resolved[index]
        elif outcome.inFlight:
            settled[index] = _crashed_result(task, index)
        else:
            settled[index] = _failed_result(task.inputDicts[index], WORKER_START_MESSAGE)
        task.report(index, settled[index])
    return settled


def _run_pool_round(task, indexes, poolSize, timeoutSeconds):
    """*run the inputs at ``indexes`` in one fresh pool and return what the round settled*"""
    from concurrent.futures import ProcessPoolExecutor

    for index in indexes:
        # A MARKER LEFT BY AN EARLIER ROUND MUST NOT MAKE A NEW ROUND LOOK STARTED
        if os.path.exists(task.marker_path(index)):
            os.remove(task.marker_path(index))
    # FORKED WORKERS CRASH IN APPLE ACCELERATE (GCD IS NOT FORK-SAFE); SPAWN GIVES EACH WORKER A CLEAN PROCESS
    executor = ProcessPoolExecutor(
        max_workers=max(1, min(poolSize, len(indexes))),
        mp_context=multiprocessing.get_context("spawn"),
        initializer=_start_worker,
    )
    try:
        futures, unsubmitted = _submit_all(executor, task, indexes)
        outcome = _collect_round(executor, task, futures, unsubmitted, timeoutSeconds)
        executor.shutdown()
    except BaseException:
        # AN INTERRUPT, EVEN DURING THE SHUTDOWN, MUST NOT LEAVE WORKERS RUNNING AFTER THE MARKER DIRECTORY IS DELETED
        _stop_workers(executor)
        raise
    return outcome


def _submit_all(executor, task, indexes):
    """*submit one future per input, and return the futures with the indexes the broken pool refused*"""
    from concurrent.futures.process import BrokenProcessPool

    futures = {}
    for index in indexes:
        try:
            future = executor.submit(
                _run_marked, task.marker_path(index), task.function, task.inputDicts[index], task.log, task.kwargs
            )
        except BrokenProcessPool:
            break
        futures[future] = index
    _watch_every_worker(executor)
    submitted = set(futures.values())
    return futures, [index for index in indexes if index not in submitted]


def _watch_every_worker(executor):
    """*make the executor's manager thread watch every worker that the submissions spawned (DY-2515)*

    ``submit`` wakes the manager thread before it spawns a worker. When the manager runs first, it waits on the
    workers that exist then, and a worker spawned after that is not in its current wait. If that worker is killed,
    the pool does not break until another worker returns a result, or the batch deadline passes. A wake-up after the
    last submission makes the manager read the full worker list again.
    """
    # THE EXECUTOR HAS NO PUBLIC WAY TO WAKE ITS MANAGER THREAD, SO THIS USES ITS PRIVATE WAKE-UP OBJECT. IF A PYTHON
    # RELEASE RENAMES IT, THIS DOES NOTHING AND THE LATE-SPAWN CRASH TEST IN THE SPAWN-POOL TESTS GOES RED
    wakeup = getattr(executor, "_executor_manager_thread_wakeup", None)
    if wakeup is not None:
        with contextlib.suppress(OSError, ValueError):
            wakeup.wakeup()


def _collect_round(executor, task, futures, unsubmitted, timeoutSeconds):
    """*gather the futures of one round into a ``_round_outcome``, stopping the workers on a timeout*"""
    from concurrent.futures import as_completed
    from concurrent.futures.process import BrokenProcessPool

    resolved, inFlight, unstarted = {}, [], list(unsubmitted)
    try:
        for future in as_completed(futures, timeout=timeoutSeconds):
            index = futures[future]
            try:
                resolved[index] = future.result()
            except BrokenProcessPool:
                (inFlight if os.path.exists(task.marker_path(index)) else unstarted).append(index)
                continue
            except Exception as error:
                task.log.error(f"The reduction of {task.inputDicts[index]['sof']} returned no result: {error}")
                resolved[index] = _failed_result(task.inputDicts[index], str(error))
            task.report(index, resolved[index])
    except TimeoutError:
        _stop_workers(executor)
        settled = set(resolved) | set(inFlight) | set(unstarted)
        for index in futures.values():
            if index not in settled:
                resolved[index] = _timed_out_result(task, index, os.path.exists(task.marker_path(index)))
                task.report(index, resolved[index])
    return _round_outcome(resolved, sorted(unstarted), sorted(inFlight))


def _stop_workers(executor):
    """*terminate and join every worker process of an executor, then shut the executor down*"""
    # THE EXECUTOR HAS NO PUBLIC WAY TO STOP RUNNING WORKERS, SO THIS READS ITS PRIVATE _processes MAPPING
    processes = list((getattr(executor, "_processes", None) or {}).values())
    for process in processes:
        process.terminate()
    for process in processes:
        process.join(WORKER_STOP_SECONDS)
        if process.is_alive():
            process.kill()
            process.join()
    executor.shutdown(wait=True, cancel_futures=True)


@contextlib.contextmanager
def _immediate_transaction(conn):
    """*run the block in one* ``BEGIN IMMEDIATE`` *transaction on an autocommit connection*

    The block commits if it ends normally. If it raises, the transaction is rolled back only when one is still open,
    so a failed ``BEGIN`` or ``COMMIT`` never hides the error that caused it.

    **Key Arguments:**

    - ``conn`` -- an autocommit connection to the workspace database
    """
    conn.execute("BEGIN IMMEDIATE")
    try:
        yield
        conn.execute("COMMIT")
    except BaseException:
        if conn.in_transaction:
            # A FAILED ROLLBACK MUST NOT REPLACE THE ERROR THAT CALLED FOR IT
            with contextlib.suppress(sqlite3.Error):
                conn.execute("ROLLBACK")
        raise


def _sofs_with_a_product(conn, workspaceDirectory, sofNames):
    """*list the SOFs whose product, or error log of an earlier failure, is already on disk*

    A recipe refuses to run over either, so this is what the isolated rerun of ``_settle_in_flight`` must not
    overwrite. The paths are the ``filepath`` values the data organiser predicted. A database with no ``filepath``
    column gives no path to look at, so every SOF counts as having a product: the safe reading, as no rerun then builds
    over a file that may not be its own. The check is per SOF, so a secondary product row on disk makes the whole SOF
    count as having a product and its rerun then refuses. That is accepted, because it errs towards refusing.

    **Key Arguments:**

    - ``conn`` -- a connection to the workspace database
    - ``workspaceDirectory`` -- path to the root of the workspace, which a relative ``filepath`` starts from
    - ``sofNames`` -- the SOF file names of the batch, with their ``.sof`` suffixes

    **Return:**

    - ``sofsWithProduct`` -- the set of SOF file names
    """
    if not sofNames:
        return set()
    columns = {row[1] for row in conn.execute("PRAGMA table_info(product_frames)")}
    if "filepath" not in columns:
        return set(sofNames)
    clause, params = _sql_in_placeholders(sofNames)
    rows = conn.execute(f"select sof, filepath from product_frames where sof in ({clause})", params)  # noqa: S608
    sofsWithProduct = set()
    for sofName, filePath in rows:
        if not filePath:
            continue
        productPath = os.path.join(workspaceDirectory, filePath)
        errorLog = os.path.splitext(productPath)[0] + "_ERROR.log"
        if os.path.exists(productPath) or os.path.exists(errorLog):
            sofsWithProduct.add(sofName)
    return sofsWithProduct


def _stored_statuses(conn, statusColumn, sofNames):
    """*read the session status of every product row of the named SOFs*

    **Key Arguments:**

    - ``conn`` -- a connection to the workspace database
    - ``statusColumn`` -- the validated ``status_<session>`` column of ``product_frames``
    - ``sofNames`` -- the SOF file names, with their ``.sof`` suffixes

    **Return:**

    - ``storedRows`` -- a dictionary of SOF file name to a list of ``(rowid, status)`` tuples, one per product row. A
      SOF with no product row is left out
    """
    storedRows = {}
    clause, params = _sql_in_placeholders(sofNames)
    sqlQuery = f"select rowid, sof, {statusColumn} from product_frames where sof in ({clause})"  # noqa: S608
    for rowId, sofName, status in conn.execute(sqlQuery, params):
        storedRows.setdefault(sofName, []).append((rowId, status))
    return storedRows


def _mark_batch_dispatched(conn, statusColumn, sessionId, sofNames):
    """*store* ``fail`` *and the interrupted marker for every SOF of a bulk batch, and return the statuses it replaced*

    The ``-m`` workers record no status of their own, and the parent records the results only after the whole pool
    has returned. A parent killed in between would leave each SOF as it was, so a product that a worker had written
    would read as a finished one. The marker (see ``interrupted_run``) makes the next ``reduce`` rebuild the product.
    A verdict clears it. The writes share one transaction, so a failure leaves no SOF marked and raises before any
    worker starts.

    **Key Arguments:**

    - ``conn`` -- a connection to the workspace database
    - ``statusColumn`` -- the validated ``status_<session>`` column of ``product_frames``
    - ``sessionId`` -- the session ID of the workspace
    - ``sofNames`` -- the SOF file names of the batch, with their ``.sof`` suffixes

    **Return:**

    - ``priorRows`` -- a dictionary of SOF file name to a list of ``(rowid, status)`` tuples, one per product row the
      SOF had before the write
    """
    if not sofNames:
        return {}
    with _immediate_transaction(conn):
        priorRows = _stored_statuses(conn, statusColumn, sofNames)
        cursor = conn.cursor()
        try:
            for sofName in sofNames:
                write_interrupted_marker(cursor, sessionId, sofName)
                cursor.execute(f"update product_frames set {statusColumn} = 'fail' where sof = ?", (sofName,))  # noqa: S608
        finally:
            cursor.close()
    return priorRows


def _restore_statuses(cursor, statusColumn, priorRows, sofNames):
    """*give the named SOFs back the status they had before* ``_mark_batch_dispatched``

    This is for the SOFs whose recipe refused to run, so nothing happened to them.

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    - ``statusColumn`` -- the validated ``status_<session>`` column of ``product_frames``
    - ``priorRows`` -- the dictionary ``_mark_batch_dispatched`` returned
    - ``sofNames`` -- the SOF file names to restore
    """
    for sofName in sofNames:
        cursor.executemany(
            f"update product_frames set {statusColumn} = ? where rowid = ?",  # noqa: S608
            [(status, rowId) for rowId, status in priorRows.get(sofName, [])],
        )


def _batch_changed_status(priorRows, passing, failing):
    """*say whether the batch moved a SOF to or from* ``fail``

    A passing SOF stored as anything but ``pass`` has recovered, and a failing SOF stored as anything but ``fail``
    has regressed. A SOF with no product row before the batch changed nothing.

    **Key Arguments:**

    - ``priorRows`` -- the dictionary ``_mark_batch_dispatched`` returned
    - ``passing`` -- the SOF file names that ended as ``pass``
    - ``failing`` -- the SOF file names that ended as ``fail``
    """
    return bool(_recovered_sofs(priorRows, passing)) or _batch_regressed(priorRows, failing)


def _batch_regressed(priorRows, failing):
    """*say whether a failing SOF was stored as anything but* ``fail`` *before it ran*

    A SOF with no product row before the run changed nothing.

    **Key Arguments:**

    - ``priorRows`` -- the dictionary ``_mark_batch_dispatched`` or ``reducer._stored_verdicts`` returned
    - ``failing`` -- the SOF file names that ended as ``fail``
    """
    return any(status != "fail" for sofName in failing for _, status in priorRows.get(sofName, []))


def _recovered_sofs(priorRows, passing):
    """*list the passing SOFs whose stored session status was not null and not a pass*

    A row stored as ``unwritten`` belongs to a SOF that had passed, so it is not a failure to recover from.

    These SOFs failed or were interrupted before this batch and pass now, so the SOFs built without their products
    must be built again (see ``calibration_recovery``).

    **Key Arguments:**

    - ``priorRows`` -- the dictionary ``_mark_batch_dispatched`` returned
    - ``passing`` -- the SOF file names that ended as ``pass``

    **Return:**

    - ``recovered`` -- the SOF file names, sorted
    """
    return sorted(
        sofName
        for sofName in passing
        if any(status not in (None, "pass", UNWRITTEN_STATUS) for _, status in priorRows.get(sofName, []))
    )


@dataclass(frozen=True)
class _batch_outcome:
    """What the results of a bulk batch mean for the database, as lists of SOF file names.

    ``passing`` and ``failing`` are the SOFs to write ``pass`` and ``fail`` for. ``crashed`` SOFs have no verdict
    (their worker crashed, or never started before the batch deadline), so they stay ``fail`` and interrupted.
    ``refused`` SOFs did not run, as their product or error log was already in place, and get their earlier status
    back. ``recorded`` SOFs are the ones whose interrupted marker ends: every SOF that is not ``crashed``.
    ``skipped`` holds the refused SOFs to report, which are those with no stored pass, and ``errorMessages`` holds the
    failure message of a failing SOF. ``unwritten`` maps a passing SOF to the product files it did not write.
    """

    passing: list[str]
    failing: list[str]
    crashed: list[str]
    refused: list[str]
    recorded: list[str]
    errorMessages: dict[str, str]
    skipped: list[skipped_sof]
    qcTables: list
    unwritten: dict[str, tuple[str, ...]]


def _sort_results(results, priorRows, recipe):
    """*sort the worker results of a bulk batch into a* ``_batch_outcome``

    A ``previous-pass`` result is a pass only when the stored rows of the SOF already say so (see ``has_passed``). A
    refused run over a product with any other stored status (failed QC, interrupted, no verdict) says nothing about the
    product, so the SOF keeps its stored state.

    **Key Arguments:**

    - ``results`` -- the result dictionaries of ``_bulk_worker``, or ``_failed_result``
    - ``priorRows`` -- the dictionary ``_mark_batch_dispatched`` returned
    - ``recipe`` -- the name of the recipe of the batch
    """
    passing, failing, crashed, refused, recorded = [], [], [], [], []
    errorMessages, skipped, qcTables, unwritten = {}, [], [], {}
    for result in results:
        sof = os.path.basename(result["sof"])
        status = result["status"]
        if status == "pass":
            passing.append(sof)
            unwritten[sof] = result.get("unwrittenProducts", ())
        elif status in ("previous-pass", "previous-fail"):
            refused.append(sof)
            storedStatuses = [stored for _, stored in priorRows.get(sof, [])]
            isStoredPass = has_passed(storedStatuses)
            if status == "previous-fail":
                failing.append(sof)
            elif isStoredPass:
                passing.append(sof)
            if not isStoredPass:
                skipped.append(skipped_sof(recipe, sof, result["error_message"], status == "previous-fail"))
        elif status == "fail":
            (crashed if result.get("crashed") else failing).append(sof)
            errorMessages[sof] = result["error_message"]
        if status in ("pass", "previous-pass", "previous-fail", "fail") and sof not in crashed:
            recorded.append(sof)
        if result["qcTable"] is not None:
            qcTables.append(result["qcTable"])
    return _batch_outcome(passing, failing, crashed, refused, recorded, errorMessages, skipped, qcTables, unwritten)


def run_recipe_bulk(
    log,
    recipe,
    sofList,
    commandList,
    settings,
    overwrite,
    workspaceDirectory,
    conn,
    sessionId,
    poolSize=None,
    interruptedSofs=frozenset(),
):
    """*execute a pipeline recipe in multiprocessing mode*

    **Key Arguments:**

    - ``log`` -- logger
    - ``recipe`` -- the name of the recipe tp execute
    - ``sofList`` -- a list of paths to the sof files containing the files the recipe requires
    - ``commandList`` -- a list of the commands used to run the recipe for each
    - ``settings`` -- the settings dictionary
    - ``overwrite`` -- overwrite existing reductions. Default *False*.
    - ``workspaceDirectory`` -- path to the root of the workspace
    - ``conn`` -- a connection to the workspace database
    - ``sessionId`` -- the session ID of the workspace
    - ``poolSize`` -- the number of worker processes. Default *None*, which uses 3 for the memory-heavy recipes
      (mflat, stare, nod and offset) and one per CPU for every other recipe.
    - ``interruptedSofs`` -- the file names of the SOFs whose last run was cut off (see ``interrupted_run``). Their
      workers overwrite the existing product. Default an empty set.

    The reductions run in a pool of spawned worker processes, one task per SOF (see ``_run_in_spawn_pool``).
    A SOF whose worker process crashes is recorded as a failure and does not stop the rest of the batch.
    The workers send their log records to this process, which writes them through its own log handlers (see
    ``_worker_log_queue``), so only one process writes and rotates the log file.
    A ``ValueError`` is raised if ``settings`` has no ``logging settings`` block, because spawned workers
    take their log level from it.

    **Return:**

    - ``runCount`` -- the number of SOFs that passed or failed in this batch. A skipped SOF does not count
    """
    try:
        return _run_recipe_bulk(
            log,
            recipe,
            sofList,
            commandList,
            settings,
            overwrite,
            workspaceDirectory,
            conn,
            sessionId,
            poolSize,
            interruptedSofs,
        )
    finally:
        # THE WORKERS HAVE STOPPED, SO WHATEVER IS LEFT IN `tmp/` BELONGS TO A RECIPE THAT FAILED OR WAS KILLED
        clear_workspace_scratch(log, workspaceDirectory)


def _run_recipe_bulk(  # noqa: PLR0915
    log,
    recipe,
    sofList,
    commandList,
    settings,
    overwrite,
    workspaceDirectory,
    conn,
    sessionId,
    poolSize,
    interruptedSofs,
):
    """*run the reductions of* ``run_recipe_bulk``*, record their results and return how many SOFs ran*

    The scratch sweep is the caller's.
    """
    log.debug("starting the ``run_recipe_bulk`` method")

    if "logging settings" not in settings:
        raise ValueError("The settings have no `logging settings` block, which spawned reduction workers need to log.")

    import pandas as pd

    from soxspipe.commonutils import data_organiser
    from soxspipe.commonutils.sql_identifiers import validate_sql_identifier

    inputDicts = [{"sof": sof, "command": command} for sof, command in zip(sofList, commandList)]
    existed = _sofs_with_a_product(conn, workspaceDirectory, [os.path.basename(sof) for sof in sofList])
    for inputDict in inputDicts:
        sofName = os.path.basename(inputDict["sof"])
        inputDict["productExisted"] = sofName in existed
        if sofName in interruptedSofs:
            inputDict["overwrite"] = True

    wrapperTurnOffMP = True

    if poolSize is not None:
        effectivePoolSize = poolSize
        poolNote = ""
    elif "mflat" in recipe or "stare" in recipe or "nod" in recipe or "offset" in recipe:
        effectivePoolSize = 3
        poolNote = " to avoid memory issues"
    else:
        effectivePoolSize = os.cpu_count() or 1
        poolNote = ""
    # ONLY THE CONSOLE GETS THE COLOUR; THE LOG FILES GET THE PLAIN LINE
    log_print_styled(
        log,
        [
            (f"Running {len(inputDicts)} reductions for the ", None),
            (recipe.upper(), NAME_STYLE),
            (f" recipe in multiprocessing mode with a pool size of {effectivePoolSize}{poolNote}...", None),
        ],
    )

    statusColumn = validate_sql_identifier(f"status_{sessionId}", "status column")

    forwarder = _parent_log_forwarder()
    with _worker_log_queue(log, forwarder) as logQueue:
        # THE WORKERS RECORD NO STATUS OF THEIR OWN, SO A PARENT THAT DIES MID-BATCH WOULD LEAVE EVERY SOF AS IT WAS.
        # THE WRITE COMES AFTER THE MANAGER IS UP, SO A BATCH THAT CANNOT START MARKS NOTHING
        priorRows = _mark_batch_dispatched(conn, statusColumn, sessionId, [os.path.basename(sof) for sof in sofList])
        results = _run_in_spawn_pool(
            function=_bulk_worker,
            inputDicts=inputDicts,
            poolSize=effectivePoolSize,
            log=log,
            settings=settings,
            overwrite=overwrite,
            recipe=recipe,
            workspaceDirectory=workspaceDirectory,
            logQueue=logQueue,
            wrapperTurnOffMP=wrapperTurnOffMP,
        )

    outcome = _sort_results(results, priorRows, recipe)
    statusCounts = [sum(result["status"] == status for result in results) for status in ("pass", "fail")]
    skippedCount = len(results) - sum(statusCounts)

    print(
        f"Number of successful {recipe} reductions: {statusCounts[0]}. "
        f"Number of failed {recipe} reductions: {statusCounts[1]}. "
        f"Number of pre-existing {recipe} reductions: {skippedCount}.\n"
    )
    report_skipped_sofs(log, outcome.skipped)
    # ONLY THE PASSED AND FAILED SOFS RAN IN THIS BATCH; A PRE-EXISTING PRODUCT WAS SKIPPED
    _print_worker_warning_count(log, forwarder.warningCount, sum(statusCounts))

    ## COLLECT TOGETHER THE RESULTS AND UPDATE THE DATABASE
    # THE VERDICT WRITES SHARE ONE TRANSACTION: A KILL BETWEEN THE MARKER CLEAR AND THE STATUS WRITE WOULD LEAVE A
    # PASSED SOF STORED AS 'fail' WITH NO MARKER, SO THE NEXT RUN WOULD NEVER REBUILD IT
    recovered = _recovered_sofs(priorRows, outcome.passing)
    try:
        with contextlib.closing(conn.cursor()) as c, _immediate_transaction(conn):
            # A VERDICT (OR A REFUSAL, WHICH LEAVES THE EARLIER STATE STANDING) ENDS THE INTERRUPTED RUN OF THE
            # DISPATCH. A CRASHED WORKER, OR ONE THAT NEVER STARTED BEFORE THE DEADLINE, RECORDED NONE, SO ITS SOF
            # STAYS INTERRUPTED
            clear_interrupted_marker(c, sessionId, outcome.recorded)
            # THE REFUSED SOFS DID NOT RUN, SO THEY GET BACK THE STATUS THE DISPATCH REPLACED
            _restore_statuses(c, statusColumn, priorRows, outcome.refused)
            # THE RECOVERY IS RECORDED WITH THE PASS, SO A KILL BEFORE THE REFRESH LOSES NOTHING (DY-2513)
            if recovered:
                write_recovered_pending(c, sessionId, recovered)
            _write_sof_statuses(c, statusColumn, outcome.passing, outcome.failing, outcome.errorMessages)
            for sofName, fileNames in outcome.unwritten.items():
                record_unwritten_products(c, statusColumn, sofName, fileNames)
    finally:
        conn.close()

    # A PASSING SOF STORED AS ANYTHING BUT 'pass' (FAILED OR INTERRUPTED) HAS RECOVERED, AND A FAILING SOF STORED AS
    # ANYTHING BUT 'fail' HAS REGRESSED. EITHER CHANGES WHAT THE NEXT RECIPE CAN USE, SO THE BATCH REFRESHES THE
    # SESSION ONCE
    count = _batch_changed_status(priorRows, outcome.passing, outcome.failing + outcome.crashed)

    if count:
        do = data_organiser(log=log, rootDir=workspaceDirectory)
        try:
            do.session_refresh(failure=True, recoveredSofs=recovered)
        finally:
            do.close()

    if len(outcome.qcTables):
        qcTables = pd.concat(outcome.qcTables, ignore_index=True)
        do = data_organiser(log=log, rootDir=workspaceDirectory)
        try:
            do._dataframe_to_sqlite(qcTables, "quality_control", replace=False)
        finally:
            do.close()

    log.debug("completed the ``run_recipe_bulk`` method")
    return sum(statusCounts)
