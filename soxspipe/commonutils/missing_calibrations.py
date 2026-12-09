#!/usr/bin/env python
"""
*Name the calibrations that stop a science set from being reduced*

Author
: David Young

Date Created
: September 28, 2026
"""

from soxspipe.commonutils.calibration_matching import CALIBRATION_RULES, instrument_matching
from soxspipe.commonutils.sql_identifiers import validate_sql_identifier

CALIBRATION_DESCRIPTIONS = {
    "mbias": "master bias",
    "mdark": "master dark",
    "disp_solution": "dispersion solution",
    "order_centres": "order centres",
    "mflat": "master flat",
    "spat_solution": "spatial solution",
    "std_flux": "flux standard",
}

UNKNOWN_MISSING = "unknown"

# WHICH RECIPE(S) PRODUCE EACH CALIBRATION TYPE, FOR TRACING WHY ONE IS MISSING
CALIBRATION_RECIPES = {calType: rule.upstreamRecipes for calType, rule in CALIBRATION_RULES.items()}

FAILED_QC = "failed QC"
FAILED_RUN = "failed run"
NOT_YET_REDUCED = "not yet reduced"
NOT_OBSERVED = "not observed"
NO_MATCH = "no match"
INTERRUPTED = "interrupted, waiting for"

# `run_recipe_bulk` (soxspipe/commonutils/reducer.py) WRITES THIS EXACT PREFIX ONLY WHEN A RECIPE COMPLETED
# BUT ONE OF ITS QC VALUES WAS OUT OF RANGE; ANY OTHER `status = 'fail'` ROW (AN EXCEPTION OR CRASH) CARRIES
# THE RAISED EXCEPTION'S OWN TEXT INSTEAD, SO THIS PREFIX IS HOW classify_missing_reason TELLS THE TWO APART
QC_FAILURE_MESSAGE_PREFIX = "QC values outside of acceptable limits:"

# CALIBRATION TYPES WHOSE `cal_<type>` MATCH HARD-GATES A CANDIDATE UPSTREAM PRODUCT ON READOUT SPEED (EXCEPT ON THE
# ARMS THE INSTRUMENT GIVES NO READ SPEED, SEE `InstrumentMatching`) AND, ON VIS ONLY, ON BINNING AND GAIN TOO. TAKEN
# FROM CALIBRATION_RULES SO THE REPORT NEVER DRIFTS FROM THE MATCHER. EVERY OTHER TYPE IS LEFT ARM-ONLY, SINCE ITS
# MATCH DOES NOT REQUIRE THESE TO BE EQUAL
ROSPEED_GATED_TYPES = frozenset(calType for calType, rule in CALIBRATION_RULES.items() if rule.matchRospeed)
VIS_BINNING_GATED_TYPES = frozenset(
    calType for calType, rule in CALIBRATION_RULES.items() if rule.matchBinningGainUnlessNir
)


def required_calibrations(sofMapLookup, recipe, arm):
    """*list the calibration types a recipe needs on one arm, in sof-map order*

    **Key Arguments:**

    - ``sofMapLookup`` -- the parsed `sof_map.yaml`, or `None` if it was never loaded
    - ``recipe`` -- the recipe name to look up
    - ``arm`` -- the instrument arm the calibrations are keyed by

    **Return:**

    - ``calibrationTypes`` -- the type names, or an empty list if the recipe, arm or `calibrations` entry is absent
    """
    for filters in (sofMapLookup or {}).values():
        if filters.get("recipe") != recipe:
            continue
        calibrations = filters.get("calibrations")
        if not isinstance(calibrations, dict):
            return []
        return list(calibrations.get(arm) or [])
    return []


def optional_calibrations(sofMapLookup, recipe, arm):
    """*list the optional calibration types a recipe can use on one arm, in sof-map order*

    **Key Arguments:**

    - ``sofMapLookup`` -- the parsed `sof_map.yaml`, or `None` if it was never loaded
    - ``recipe`` -- the recipe name to look up
    - ``arm`` -- the instrument arm the calibrations are keyed by

    **Return:**

    - ``calibrationTypes`` -- the type names, or an empty list if the recipe, arm or entry is absent
    """
    for filters in (sofMapLookup or {}).values():
        if filters.get("recipe") != recipe:
            continue
        optional = filters.get("optional calibrations")
        if not isinstance(optional, dict):
            return []
        return list(optional.get(arm) or [])
    return []


def find_missing_calibrations(conn, incompleteSets, sofMapLookup):
    """*find which required calibrations each incomplete science set lacks*

    A required calibration is missing when its `cal_<type>` view has no row for the
    set's sof with a passing (or null) upstream status, or has a row with status `fail`, which is an
    interrupted product that the set waits for. An optional calibration is missing only in the second case, and it
    follows the required ones in the position order. This is the same test `build_sof_files` uses to mark a set
    complete.

    **Key Arguments:**

    - ``conn`` -- the open SQLite connection holding the `cal_<type>` views
    - ``incompleteSets`` -- dataframe with `sof`, `recipe` and `eso seq arm` columns (not modified)
    - ``sofMapLookup`` -- the instrument's parsed `sof_map.yaml`, or `None`

    **Return:**

    - ``missingBySof`` -- dict mapping every sof to a dict of `{missing type: position in the sof map}`
    """
    uniqueSets = incompleteSets[["sof", "recipe", "eso seq arm"]].drop_duplicates()
    requiredBySof = {}
    optionalBySof = {}
    for sof, recipe, arm in uniqueSets.itertuples(index=False):
        requiredBySof[sof] = required_calibrations(sofMapLookup, recipe, arm)
        optionalBySof[sof] = optional_calibrations(sofMapLookup, recipe, arm)

    calibrationTypes = {t for types in [*requiredBySof.values(), *optionalBySof.values()] for t in types}
    presentByType = {}
    waitingByType = {}
    for calibrationType in sorted(calibrationTypes):
        calTable = validate_sql_identifier(f"cal_{calibrationType}", "calibration table name")
        # A `fail` ROW IN A `cal_<type>` VIEW IS AN INTERRUPTED PRODUCT (THE MATCHER DROPS THE OTHER FAILURES), AND A
        # SOF WAITS FOR IT EVEN WHEN ANOTHER MATCH PASSES
        # IDENTIFIER VALIDATED ABOVE AND NO VALUES ARE INTERPOLATED
        waitingSql = f"SELECT DISTINCT sof FROM {calTable} WHERE upstream_status = 'fail' AND sof IS NOT NULL"  # noqa: S608
        waitingByType[calibrationType] = {row[0] for row in conn.execute(waitingSql)}
        presentSql = (
            f"SELECT DISTINCT sof FROM {calTable} "  # noqa: S608
            "WHERE upstream_status = 'pass' OR upstream_status IS NULL"
        )
        presentByType[calibrationType] = {row[0] for row in conn.execute(presentSql)} - waitingByType[calibrationType]

    missingBySof = {sof: {} for sof in requiredBySof}
    for sof, required in requiredBySof.items():
        for calibrationType in required:
            if sof not in presentByType[calibrationType]:
                missingBySof[sof][calibrationType] = required.index(calibrationType)
        # AN OPTIONAL TYPE IS NEVER MISSING FOR WANT OF A MATCH, BUT A SET WAITS FOR AN INTERRUPTED ONE
        for position, calibrationType in enumerate(optionalBySof[sof], start=len(required)):
            if sof in waitingByType[calibrationType]:
                missingBySof[sof][calibrationType] = position
    return missingBySof


def interrupted_waits(conn, calibrationTypes, interruptedSofs):
    """*read, once for each type, which interrupted SOFs each SOF waits for*

    A SOF waits for a calibration when its `cal_<type>` match holds a product with status `fail` whose SOF is in
    ``interruptedSofs`` (see `calibration_matching`). A calibration that failed its QC is not waited for, and is left
    to `classify_missing_reason`. Only the `fail` rows are read.

    **Key Arguments:**

    - ``conn`` -- the open SQLite connection holding the `cal_<type>` views and `product_frames`
    - ``calibrationTypes`` -- iterable of calibration types to read
    - ``interruptedSofs`` -- the SOFs of the session whose last run was cut off

    **Return:**

    - ``waits`` -- dict of `{calibration type: {sof: sorted tuple of the interrupted SOFs it waits for}}`. Empty when
      no SOF is interrupted
    """
    if not interruptedSofs:
        return {}
    waits = {}
    for calibrationType in calibrationTypes:
        calTable = validate_sql_identifier(f"cal_{calibrationType}", "calibration table name")
        # IDENTIFIER VALIDATED ABOVE AND NO VALUES ARE INTERPOLATED
        sqlQuery = (
            f"SELECT DISTINCT c.sof, p.sof FROM {calTable} c "  # noqa: S608
            "JOIN product_frames p ON p.filepath = c.filepath WHERE c.upstream_status = 'fail'"
        )
        waitingFor = {}
        for sof, upstream in conn.execute(sqlQuery):
            if upstream in interruptedSofs:
                waitingFor.setdefault(sof, set()).add(upstream)
        waits[calibrationType] = {sof: tuple(sorted(upstreams)) for sof, upstreams in waitingFor.items()}
    return waits


def interrupted_reasons(waits, calibrationTypes, sofs):
    """*name the interrupted calibrations that a group of SOFs waits for, by calibration type*

    **Key Arguments:**

    - ``waits`` -- the result of `interrupted_waits`
    - ``calibrationTypes`` -- iterable of calibration types to check
    - ``sofs`` -- the SOF names of one group of incomplete sets

    **Return:**

    - ``reasonsByType`` -- dict of `{calibration type: "interrupted, waiting for <sof>, ..."}`, with only the types the
      SOFs wait for
    """
    sofs = set(sofs)
    reasonsByType = {}
    for calibrationType in calibrationTypes:
        waitingFor = sorted(
            {
                upstream
                for sof, upstreams in waits.get(calibrationType, {}).items()
                if sof in sofs
                for upstream in upstreams
            }
        )
        if waitingFor:
            reasonsByType[calibrationType] = f"{INTERRUPTED} {', '.join(waitingFor)}"
    return reasonsByType


def describe_missing(positionsByType, reasonsByType=None):
    """*join missing calibration types into one human-readable string*

    **Key Arguments:**

    - ``positionsByType`` -- dict of `{calibration type: position in the sof map}`
    - ``reasonsByType`` -- optional dict of `{calibration type: reason string}`. When a type has a reason,
      it is appended to that type's label in parentheses.

    **Return:**

    - ``description`` -- comma-separated labels in sof-map order, or `unknown` if the dict is empty
    """
    if not positionsByType:
        return UNKNOWN_MISSING
    reasonsByType = reasonsByType or {}
    ordered = sorted(positionsByType, key=lambda calibrationType: (positionsByType[calibrationType], calibrationType))
    labels = []
    for calibrationType in ordered:
        label = CALIBRATION_DESCRIPTIONS.get(calibrationType, calibrationType)
        reason = reasonsByType.get(calibrationType)
        if reason:
            label = f"{label} ({reason})"
        labels.append(label)
    return ", ".join(labels)


def calibration_match_clause(calibrationType, arm, binning, rospeed, gain, *, instrument: str):
    """*build the extra `WHERE` clause and params that mirror one `cal_<type>` view's hard-match rules*

    `mbias`, `mdark` and `mflat` gate on readout speed, except on the arms the instrument gives no read speed
    (``instrument`` says which), and `mbias` and `mflat` on VIS binning and gain too; see
    `ROSPEED_GATED_TYPES`/`VIS_BINNING_GATED_TYPES`. A `None` context value (not known for this group) is never
    gated on, since a false exclusion is worse than the coarser arm-only match it replaces.

    **Return:**

    - ``clause``, ``params`` -- an extra SQL fragment (starting with a leading space, or `""`) and its
      bound parameters, to append after the existing `recipe IN (...) AND "eso seq arm" = ?` clause
    """
    clause = ""
    params = []
    hasReadSpeed = arm not in instrument_matching(instrument).armsWithoutReadSpeed
    if calibrationType in ROSPEED_GATED_TYPES and rospeed is not None and hasReadSpeed:
        clause += " AND rospeed = ?"
        params.append(rospeed)
    if calibrationType in VIS_BINNING_GATED_TYPES and arm == "VIS":
        if binning is not None:
            clause += " AND binning = ?"
            params.append(binning)
        if gain is not None:
            clause += " AND gain = ?"
            params.append(gain)
    return clause, params


def classify_missing_reason(conn, calibrationType, arm, binning=None, rospeed=None, gain=None, *, instrument: str):
    """*work out why one calibration type is missing for one arm*

    Checked in order: a producing recipe's product failed QC; a producing recipe's product failed for
    some other reason (an exception, not a QC threshold); a producing recipe's set has not finished
    reducing yet; no raw frames for a producing recipe exist at all on this arm; otherwise frames exist
    and presumably passed, but no `cal_<type>` row matched (binning, readout speed or slit mismatch).

    For the gated types (`mbias`, `mdark`, `mflat`), ``binning``, ``rospeed`` and ``gain`` narrow every check
    to the same hard-match rules their `cal_<type>` view applies (see `calibration_match_clause`), so an unrelated
    failed or unfinished run in a different binning/readout mode on the same arm is not misattributed to this
    calibration. Every other type's view does not hard-gate on these, so they are ignored for it.

    **Key Arguments:**

    - ``conn`` -- the open SQLite connection holding `failed_products` and `raw_frame_sets`
    - ``calibrationType`` -- the calibration type to classify
    - ``arm`` -- the instrument arm to check
    - ``binning`` -- the science set's binning, or `None` if not known
    - ``rospeed`` -- the science set's readout speed, or `None` if not known
    - ``gain`` -- the science set's gain, or `None` if not known
    - ``instrument`` -- the instrument identifier (`soxs` or `xsh`)

    **Return:**

    - ``reason`` -- one of `FAILED_QC`, `FAILED_RUN`, `NOT_YET_REDUCED`, `NO_MATCH`, `NOT_OBSERVED`
    """
    recipes = CALIBRATION_RECIPES.get(calibrationType, (calibrationType,))
    placeholders = ", ".join("?" for _ in recipes)
    matchClause, matchParams = calibration_match_clause(
        calibrationType, arm, binning, rospeed, gain, instrument=instrument
    )

    sqlQuery = (
        f"SELECT error_message FROM failed_products WHERE recipe IN ({placeholders}) "  # noqa: S608
        f'AND "eso seq arm" = ?{matchClause}'
    )
    # RECIPE NAMES COME FROM CALIBRATION_RECIPES (A MODULE CONSTANT), NOT USER INPUT; ALL VALUES ARE BOUND PARAMETERS
    failures = conn.execute(sqlQuery, (*recipes, arm, *matchParams)).fetchall()
    if failures:
        isQcFailure = any((message or "").startswith(QC_FAILURE_MESSAGE_PREFIX) for (message,) in failures)
        return FAILED_QC if isQcFailure else FAILED_RUN

    sqlQuery = (
        f"SELECT 1 FROM raw_frame_sets WHERE recipe IN ({placeholders}) "  # noqa: S608
        f'AND "eso seq arm" = ? AND complete = 0{matchClause} LIMIT 1'
    )
    if conn.execute(sqlQuery, (*recipes, arm, *matchParams)).fetchone():
        return NOT_YET_REDUCED

    sqlQuery = (
        f"SELECT 1 FROM raw_frame_sets WHERE recipe IN ({placeholders}) "  # noqa: S608
        f'AND "eso seq arm" = ?{matchClause} LIMIT 1'
    )
    if conn.execute(sqlQuery, (*recipes, arm, *matchParams)).fetchone():
        return NO_MATCH

    return NOT_OBSERVED


def missing_reasons(conn, calibrationTypes, arm, binning=None, rospeed=None, gain=None, *, instrument: str):
    """*classify why each of several calibration types is missing, for one arm*

    **Key Arguments:**

    - ``conn`` -- the open SQLite connection holding `failed_products` and `raw_frame_sets`
    - ``calibrationTypes`` -- iterable of calibration types to classify
    - ``arm`` -- the instrument arm to check
    - ``binning`` -- the science set's binning, or `None` if not known
    - ``rospeed`` -- the science set's readout speed, or `None` if not known
    - ``gain`` -- the science set's gain, or `None` if not known
    - ``instrument`` -- the instrument identifier (`soxs` or `xsh`)

    **Return:**

    - ``reasonsByType`` -- dict of `{calibration type: reason string}`
    """
    return {
        calibrationType: classify_missing_reason(
            conn, calibrationType, arm, binning, rospeed, gain, instrument=instrument
        )
        for calibrationType in calibrationTypes
    }
