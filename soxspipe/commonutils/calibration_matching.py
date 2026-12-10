#!/usr/bin/env python
"""
*Match each incomplete product SOF with its nearest upstream calibration products*

The `cal_<type>` views in `soxspipe.db` read the `calibration_matches` table that this module fills. Each
calibration type has one `CalibrationRule`: the hard matches an upstream product must pass, and how many of the
nearest passing products (by `|Δ mjd-obs|`) a downstream SOF keeps.

Author
: David Young

Date Created
: October 12, 2026
"""

from __future__ import annotations

import contextlib
import re
import sqlite3
from dataclasses import dataclass

import numpy as np
import pandas as pd

from soxspipe.commonutils.instrument_identifier import SOXS_INSTRUMENT, XSH_INSTRUMENT
from soxspipe.commonutils.late_frame_rejoin import MAX_BOUND_VALUES
from soxspipe.commonutils.sql_identifiers import validate_sql_identifier

PASSING_STATUS = "pass"
FAILED_STATUS = "fail"
NIR_ARM = "NIR"

# THE `product_frames` COLUMNS THE MATCHER READS, FOR BOTH UPSTREAM PRODUCTS AND DOWNSTREAM SOFS
PRODUCT_COLUMNS = [
    "file",
    "sof",
    "eso pro catg",
    "filepath",
    "recipe",
    "recipe_order",
    "status",
    "complete",
    "eso seq arm",
    "mjd-obs",
    "exptime",
    "binning",
    "gain",
    "rospeed",
    "slit",
]
_SELECT_COLUMNS = ", ".join(f'"{column}"' for column in PRODUCT_COLUMNS)


@dataclass(frozen=True)
class CalibrationRule:
    """*the matching rule for one calibration type*

    Every rule also requires the same arm, an upstream `recipe_order` lower than the downstream one, an upstream
    product with `complete = 1` and status `pass` or NULL, and a downstream SOF with `complete < 1`. As in SQL, a
    NULL value never matches anything.

    An upstream product that is interrupted (status `fail` and its SOF is in the `interruptedSofs` the caller
    gives, see `interrupted_run`) has no verdict yet, so it is never passed over. It takes part in the ranking
    and is matched with its status `fail`. A downstream SOF with a `fail` match waits for it, instead of falling
    back to the next nearest product. A product that failed its QC is left out of the ranking, so its dependents
    fall back as before.

    **Key Arguments:**

    - ``calType`` -- the calibration type name (`cal_<calType>` is its view)
    - ``upstreamRecipes`` -- the recipes whose products can serve as this calibration
    - ``nearestCount`` -- how many of the nearest upstream product rows each downstream SOF keeps
    - ``matchRospeed`` -- upstream readout speed must equal the downstream one, except on the arms the instrument
      gives no read speed (`InstrumentMatching.armsWithoutReadSpeed`)
    - ``matchBinningGainUnlessNir`` -- upstream binning and gain must equal the downstream ones, except on NIR
    - ``matchSlit`` -- upstream slit must equal the downstream one
    - ``waivedForDownstreamRecipes`` -- downstream recipes for which `matchRospeed` and `matchSlit` are waived
    - ``nirSlitFallback`` -- `(upstream slit, downstream slit)`: on NIR this upstream slit also serves this
      downstream slit
    - ``upstreamArms`` -- when set, only upstream products from these arms are used
    - ``upstreamWideSlit`` -- only upstream products taken through one of the instrument's wide slits are used
    - ``upstreamTagLike`` -- when set, only upstream products whose `eso pro catg` is SQL `LIKE` this pattern
    - ``downstreamRecipes`` -- when set, only downstream SOFs of these recipes get a match
    - ``excludedDownstreamRecipes`` -- downstream SOFs of these recipes never get a match
    - ``rankByExptime`` -- rank first by `|Δ exptime|`, then by `|Δ mjd-obs|`
    - ``postFilterRecipes``, ``postFilterTagLike`` -- after ranking, downstream SOFs of these recipes keep only
      the matches whose tag is SQL `LIKE` this pattern
    - ``nearestPerLamp`` -- on the instrument's `perLampArms`, keep the `nearestCount` nearest products of each
      upstream `lamp`, not of all lamps together
    """

    calType: str
    upstreamRecipes: tuple[str, ...]
    nearestCount: int = 1
    matchRospeed: bool = False
    matchBinningGainUnlessNir: bool = False
    matchSlit: bool = False
    waivedForDownstreamRecipes: tuple[str, ...] = ()
    nirSlitFallback: tuple[str, str] | None = None
    upstreamArms: tuple[str, ...] | None = None
    upstreamWideSlit: bool = False
    upstreamTagLike: str | None = None
    downstreamRecipes: tuple[str, ...] | None = None
    excludedDownstreamRecipes: tuple[str, ...] = ()
    rankByExptime: bool = False
    postFilterRecipes: tuple[str, ...] = ()
    postFilterTagLike: str | None = None
    nearestPerLamp: bool = False


# THE `lamp` VALUES THAT NAME NO LAMP: THE ORGANISER FILLS A MISSING VALUE WITH `--`
NO_LAMP_VALUES = ("--", "")

STD_RECIPES = ("stare_std", "nod_std", "offset_std")


@dataclass(frozen=True)
class InstrumentMatching:
    """*the facts of one instrument that the calibration rules depend on*

    **Key Arguments:**

    - ``wideSlits`` -- the names of the wide slits, which the flux standards are observed through, in every arm
    - ``armsWithoutReadSpeed`` -- the arms whose raw frames carry no read-speed keyword, so `matchRospeed` is not
      used on them
    - ``perLampArms`` -- the arms where a rule with `nearestPerLamp` matches the nearest products of each lamp
    """

    wideSlits: tuple[str, ...]
    armsWithoutReadSpeed: tuple[str, ...] = ()
    perLampArms: tuple[str, ...] = ()


# KEYED BY THE INSTRUMENT IDENTIFIER (SEE `instrument_identifier`). X-SHOOTER NIR FRAMES HAVE NO READ-SPEED KEYWORD.
# EVERY X-SHOOTER FLUX STANDARD OF THE UVB, VIS AND NIR ARMS IN THE TEST ARCHIVE (DY-2695) WAS TAKEN THROUGH THE
# `5.0x11` SLIT (`ESO INS OPTI3`, `OPTI4` AND `OPTI5 NAME`). THE X-SHOOTER UVB MASTER FLAT NORMALISES THE FLATS OF
# EACH OF ITS TWO LAMPS AGAINST THE ORDER TABLE OF THAT LAMP (DY-2704)
INSTRUMENT_MATCHING = {
    SOXS_INSTRUMENT: InstrumentMatching(wideSlits=("SLIT5.0",)),
    XSH_INSTRUMENT: InstrumentMatching(wideSlits=("5.0x11",), armsWithoutReadSpeed=(NIR_ARM,), perLampArms=("UVB",)),
}


def instrument_matching(instrument: str) -> InstrumentMatching:
    """*return the `InstrumentMatching` of an instrument identifier*

    **Raises:**

    - ``ValueError`` -- for an identifier that is neither `soxs` nor `xsh`
    """
    try:
        return INSTRUMENT_MATCHING[instrument]
    except KeyError:
        raise ValueError(f"no calibration matching facts for instrument: {instrument!r}") from None


CALIBRATION_RULES = {
    rule.calType: rule
    for rule in (
        CalibrationRule(
            calType="mbias",
            upstreamRecipes=("mbias",),
            matchRospeed=True,
            matchBinningGainUnlessNir=True,
        ),
        CalibrationRule(
            calType="mdark",
            upstreamRecipes=("mdark",),
            matchRospeed=True,
            upstreamArms=("NIR",),
            rankByExptime=True,
        ),
        CalibrationRule(
            calType="disp_solution",
            upstreamRecipes=("disp_solution",),
            downstreamRecipes=("order_centres", "spat_solution"),
        ),
        CalibrationRule(
            calType="order_centres",
            upstreamRecipes=("order_centres",),
            downstreamRecipes=("mflat",),
            nearestPerLamp=True,
        ),
        CalibrationRule(
            calType="mflat",
            upstreamRecipes=("mflat",),
            nearestCount=2,
            matchRospeed=True,
            matchBinningGainUnlessNir=True,
            matchSlit=True,
            waivedForDownstreamRecipes=("spat_solution",),
            nirSlitFallback=("SLIT1.5", "SLIT5.0"),
            postFilterRecipes=("spat_solution",),
            postFilterTagLike="ORDER%",
        ),
        CalibrationRule(
            calType="spat_solution",
            upstreamRecipes=("spat_solution",),
            nearestCount=2,
        ),
        CalibrationRule(
            calType="std_flux",
            upstreamRecipes=STD_RECIPES,
            upstreamWideSlit=True,
            upstreamTagLike="RESP_TAB%",
            excludedDownstreamRecipes=STD_RECIPES,
        ),
    )
}


@dataclass(frozen=True)
class FallbackUse:
    """*a complete SOF that was built without a calibration it now matches*

    **Key Arguments:**

    - ``sof`` -- the SOF name
    - ``calType`` -- the calibration type of the match
    - ``recovered`` -- the file names of the recovered products the SOF did not use
    - ``nowUses`` -- the file names of every product the SOF matches now for this type
    """

    sof: str
    calType: str
    recovered: tuple[str, ...]
    nowUses: tuple[str, ...]


MATCH_COLUMNS = [
    "sof",
    "file",
    "tag",
    "filepath",
    "complete",
    "upstream_status",
    "upstream_recipe",
    "upstream_recipe_order",
    "downstream_recipe",
    "downstream_recipe_order",
    "mjd_diff",
    "rank",
]


def match_calibrations(upstream, downstream, rule, interruptedSofs=frozenset(), *, instrument: str):
    """*pair each incomplete downstream SOF with its nearest upstream products under one rule*

    **Key Arguments:**

    - ``upstream`` -- `product_frames` rows that may serve as the calibration (not modified)
    - ``downstream`` -- one row per SOF, as `z_unique_product_sof_files` gives it (not modified)
    - ``rule`` -- the `CalibrationRule` to apply
    - ``interruptedSofs`` -- the SOF names whose last run was cut off before it recorded a verdict (see
      `interrupted_run.interrupted_sofs`). An upstream product of one of them with status `fail` is matched, not
      passed over
    - ``instrument`` -- the instrument identifier (`soxs` or `xsh`) whose facts the rule uses

    **Return:**

    - ``matches`` -- dataframe with `MATCH_COLUMNS`, one row per matched upstream product. Ties at equal
      distance are broken by upstream `mjd-obs`, then `filepath`
    """
    matching = instrument_matching(instrument)
    upstream = _eligible_upstream(upstream, rule, interruptedSofs, matching)
    downstream = _eligible_downstream(downstream, rule)
    if upstream.empty or downstream.empty:
        return pd.DataFrame(columns=MATCH_COLUMNS)

    # A NULL `filepath` SORTS FIRST, AS IN SQLITE, AND CANNOT BREAK THE STRING COMPARISON
    upstream = upstream.assign(_pathKey=upstream["filepath"].fillna(""))
    upstream = upstream.sort_values(["mjd-obs", "_pathKey"], kind="mergesort").reset_index(drop=True)

    rows = []
    for _, sofs in downstream.groupby(_class_columns(rule), dropna=False, sort=False):
        mask = _hard_match_mask(upstream, sofs.iloc[0], rule, matching)
        candidates = upstream[mask]
        if candidates.empty:
            continue
        isPerLamp = rule.nearestPerLamp and sofs.iloc[0]["eso seq arm"] in matching.perLampArms
        for _, sof in sofs.iterrows():
            rows.extend(
                _nearest_rows_per_lamp(candidates, sof, rule) if isPerLamp else _nearest_rows(candidates, sof, rule)
            )

    matches = pd.DataFrame(rows, columns=MATCH_COLUMNS)
    return _post_filter(matches, rule)


def _eligible_upstream(upstream, rule, interruptedSofs, matching):
    """*keep the upstream products the rule can ever use: the passing and untested ones, and the interrupted ones*"""
    isInterrupted = (upstream["status"] == FAILED_STATUS) & upstream["sof"].isin(interruptedSofs)
    keep = (
        upstream["recipe"].isin(rule.upstreamRecipes)
        & (upstream["complete"] == 1)
        & (upstream["status"].isna() | (upstream["status"] == PASSING_STATUS) | isInterrupted)
        & upstream["mjd-obs"].notna()
    )
    if rule.upstreamArms is not None:
        keep &= upstream["eso seq arm"].isin(rule.upstreamArms)
    if rule.upstreamWideSlit:
        keep &= upstream["slit"].isin(matching.wideSlits)
    if rule.upstreamTagLike is not None:
        keep &= sql_like(upstream["eso pro catg"], rule.upstreamTagLike)
    if rule.rankByExptime:
        keep &= upstream["exptime"].notna()
    return upstream[keep]


def _eligible_downstream(downstream, rule):
    """*keep the incomplete downstream SOFs the rule can match*"""
    keep = (downstream["complete"] < 1) & downstream["mjd-obs"].notna()
    if rule.downstreamRecipes is not None:
        keep &= downstream["recipe"].isin(rule.downstreamRecipes)
    if rule.excludedDownstreamRecipes:
        keep &= downstream["recipe"].notna() & ~downstream["recipe"].isin(rule.excludedDownstreamRecipes)
    return downstream[keep]


def _class_columns(rule):
    """*the downstream columns that decide which upstream products pass the rule's hard matches*"""
    columns = ["eso seq arm", "recipe", "recipe_order"]
    if rule.matchRospeed:
        columns.append("rospeed")
    if rule.matchBinningGainUnlessNir:
        columns += ["binning", "gain"]
    if rule.matchSlit:
        columns.append("slit")
    return columns


def _equals(series, value):
    """*SQL equality against one value: a NULL on either side never matches*"""
    if pd.isna(value):
        return pd.Series(False, index=series.index)
    return series.notna() & (series == value)


def _hard_match_mask(upstream, sof, rule, matching):
    """*the upstream products that pass every hard match for one downstream match class*"""
    arm = sof["eso seq arm"]
    recipe = sof["recipe"]
    mask = _equals(upstream["eso seq arm"], arm)
    if pd.isna(sof["recipe_order"]):
        return mask & False
    mask &= upstream["recipe_order"] < sof["recipe_order"]

    isWaived = recipe in rule.waivedForDownstreamRecipes
    if rule.matchRospeed and not isWaived and arm not in matching.armsWithoutReadSpeed:
        mask &= _equals(upstream["rospeed"], sof["rospeed"])
    if rule.matchBinningGainUnlessNir and arm != NIR_ARM:
        mask &= _equals(upstream["binning"], sof["binning"]) & _equals(upstream["gain"], sof["gain"])
    if rule.matchSlit and not isWaived:
        slitMask = _equals(upstream["slit"], sof["slit"])
        if rule.nirSlitFallback is not None and arm == NIR_ARM and sof["slit"] == rule.nirSlitFallback[1]:
            slitMask |= _equals(upstream["slit"], rule.nirSlitFallback[0])
        mask &= slitMask
    return mask


def _nearest_rows(candidates, sof, rule):
    """*the `nearestCount` nearest candidate rows for one downstream SOF, as dicts keyed by `MATCH_COLUMNS`*"""
    if rule.rankByExptime and pd.notna(sof["exptime"]):
        expDiff = (candidates["exptime"] - sof["exptime"]).abs()
        candidates = candidates[expDiff == expDiff.min()]

    mjds = candidates["mjd-obs"].to_numpy()
    target = sof["mjd-obs"]
    nearest = _nearest_indices(mjds, target, rule.nearestCount)
    chosen = candidates.iloc[nearest]
    distances = np.abs(chosen["mjd-obs"].to_numpy() - target)
    order = np.lexsort((chosen["_pathKey"].to_numpy(), chosen["mjd-obs"].to_numpy(), distances))
    order = order[: rule.nearestCount]

    rows = []
    for rank, position in enumerate(order, start=1):
        match = chosen.iloc[position]
        rows.append(
            {
                "sof": sof["sof"],
                "file": match["file"],
                "tag": match["eso pro catg"],
                "filepath": match["filepath"],
                "complete": sof["complete"],
                "upstream_status": match["status"],
                "upstream_recipe": match["recipe"],
                "upstream_recipe_order": match["recipe_order"],
                "downstream_recipe": sof["recipe"],
                "downstream_recipe_order": sof["recipe_order"],
                "mjd_diff": distances[position],
                "rank": rank,
            }
        )
    return rows


def _nearest_rows_per_lamp(candidates, sof, rule):
    """*the `nearestCount` nearest candidate rows of each lamp for one downstream SOF, ranked together by distance*

    A candidate with no lamp (NULL, or the organiser's `--` or an empty name) is never matched.
    """
    rows = []
    lamps = candidates["lamp"].dropna()
    for lamp in sorted(lamps[~lamps.isin(NO_LAMP_VALUES)].unique()):
        rows.extend(_nearest_rows(candidates[candidates["lamp"] == lamp], sof, rule))
    rows.sort(key=lambda row: (row["mjd_diff"], row["filepath"] or ""))
    return [{**row, "rank": rank} for rank, row in enumerate(rows, start=1)]


def _nearest_indices(mjds, target, count):
    """*indices of every value in sorted `mjds` at most as far from `target` as its `count`-th nearest*

    The window holds the `count` nearest values plus any value tied with the last of them, so the caller's
    tie-break sees every tied candidate.
    """
    size = len(mjds)
    insertAt = int(np.searchsorted(mjds, target))
    low = max(insertAt - count, 0)
    high = min(insertAt + count, size)
    distances = np.abs(mjds[low:high] - target)
    kth = np.sort(distances)[min(count, len(distances)) - 1]
    while low > 0 and abs(mjds[low - 1] - target) <= kth:
        low -= 1
    while high < size and abs(mjds[high] - target) <= kth:
        high += 1
    return np.arange(low, high)


def _post_filter(matches, rule):
    """*drop ranked matches the rule's post-filter rejects*"""
    if not rule.postFilterRecipes or matches.empty:
        return matches
    isFiltered = matches["downstream_recipe"].isin(rule.postFilterRecipes)
    keep = ~isFiltered | sql_like(matches["tag"], rule.postFilterTagLike)
    return matches[keep].reset_index(drop=True)


def sql_like(series, pattern):
    """*SQLite `LIKE` on a string series: `%` and `_` wildcards, ASCII case-insensitive, NULL never matches*"""
    regex = "".join(".*" if char == "%" else "." if char == "_" else re.escape(char) for char in pattern)
    compiled = re.compile(regex, re.ASCII | re.IGNORECASE | re.DOTALL)
    return series.map(lambda value: isinstance(value, str) and compiled.fullmatch(value) is not None).astype(bool)


def refresh_calibration_matches(
    conn,
    calTypes=None,
    *,
    recipe=None,
    arm=None,
    interruptedSofs=frozenset(),
    supersededFilepaths: frozenset[str] = frozenset(),
    instrument: str,
):
    """*recompute the `calibration_matches` rows that the `cal_<type>` views read*

    The rows for each type are replaced in one savepoint, so a reader never sees a half-written type. On a
    connection already inside a transaction, committing stays with the caller.

    **Key Arguments:**

    - ``conn`` -- the open SQLite connection to a workspace `soxspipe.db`
    - ``calTypes`` -- the calibration types to refresh, or one type name; all of `CALIBRATION_RULES` when `None`
    - ``recipe``, ``arm`` -- give both to refresh only the downstream SOFs of this recipe on this arm; rows for
      every other SOF are left as they are
    - ``interruptedSofs`` -- the SOF names whose last run was cut off before it recorded a verdict. Their `fail`
      products are matched, so a SOF that would use one waits for it (see `match_calibrations`)
    - ``supersededFilepaths`` -- the `filepath` of every product row that the active session never writes (the
      nod-mode rows of a nodding SOF that the session reduces as stare, or the reverse). They are never matched
    - ``instrument`` -- the instrument identifier (`soxs` or `xsh`) of the workspace

    **Raises:**

    - ``ValueError`` -- for a calibration type with no rule, or when only one of ``recipe`` and ``arm`` is given
    """
    if calTypes is None:
        calTypes = list(CALIBRATION_RULES)
    elif isinstance(calTypes, str):
        calTypes = [calTypes]
    else:
        calTypes = list(calTypes)
    unknown = [calType for calType in calTypes if calType not in CALIBRATION_RULES]
    if unknown:
        raise ValueError(f"no calibration matching rule for: {', '.join(map(str, unknown))}")
    if (recipe is None) != (arm is None):
        raise ValueError("give both `recipe` and `arm` to scope a calibration-match refresh, or neither")

    downstream = _read_downstream(conn, recipe, arm)
    matchesByType = {
        calType: match_calibrations(
            _read_upstream(conn, rule, supersededFilepaths), downstream, rule, interruptedSofs, instrument=instrument
        )
        for calType, rule in ((calType, CALIBRATION_RULES[calType]) for calType in calTypes)
    }
    _replace_matches(conn, matchesByType, recipe, arm)


def _read_downstream(conn, recipe, arm):
    """*one row per incomplete SOF, optionally only those of one recipe on one arm*"""
    sqlQuery = f"SELECT {_SELECT_COLUMNS} FROM z_unique_product_sof_files WHERE complete < 1"  # noqa: S608
    params = ()
    if recipe is not None:
        sqlQuery += ' AND recipe = ? AND "eso seq arm" = ?'
        params = (recipe, arm)
    return pd.read_sql(sqlQuery, con=conn, params=params)


def _read_upstream(conn, rule, supersededFilepaths: frozenset[str] = frozenset()):
    """*the complete products of the rule's upstream recipes, less the superseded ones*"""
    placeholders = ", ".join("?" for _ in rule.upstreamRecipes)
    columns = f'{_SELECT_COLUMNS}, "lamp"' if rule.nearestPerLamp else _SELECT_COLUMNS
    sqlQuery = (
        f"SELECT {columns} FROM product_frames "  # noqa: S608
        f"WHERE complete = 1 AND recipe IN ({placeholders})"
    )
    upstream = pd.read_sql(sqlQuery, con=conn, params=rule.upstreamRecipes)
    if not supersededFilepaths:
        return upstream
    return upstream[~upstream["filepath"].isin(supersededFilepaths)].reset_index(drop=True)


def _replace_matches(conn, matchesByType, recipe, arm):
    """*swap in the new rows for each type inside one savepoint*"""
    insertQuery = (
        f"INSERT INTO calibration_matches (cal_type, {', '.join(MATCH_COLUMNS)}) "  # noqa: S608
        f"VALUES (?, {', '.join('?' for _ in MATCH_COLUMNS)})"
    )
    conn.execute("SAVEPOINT refresh_calibration_matches")
    try:
        for calType, matches in matchesByType.items():
            if recipe is None:
                conn.execute("DELETE FROM calibration_matches WHERE cal_type = ?", (calType,))
            else:
                conn.execute(
                    "DELETE FROM calibration_matches WHERE cal_type = ? AND sof IN "
                    '(SELECT sof FROM product_frames WHERE recipe = ? AND "eso seq arm" = ?)',
                    (calType, recipe, arm),
                )
            values = matches.astype(object).where(matches.notna(), None)
            conn.executemany(insertQuery, [(calType, *row) for row in values.itertuples(index=False)])
    except BaseException:
        # SQLITE MAY ALREADY HAVE ROLLED THE SAVEPOINT BACK (E.G. DISK FULL); KEEP THE ORIGINAL ERROR EITHER WAY
        with contextlib.suppress(sqlite3.Error):
            conn.execute("ROLLBACK TO refresh_calibration_matches")
            conn.execute("RELEASE refresh_calibration_matches")
        raise
    conn.execute("RELEASE refresh_calibration_matches")


def _read_recovered_recipes(conn, filepaths):
    """*the set of recipes that made the products in ``filepaths``, read in batches the database can bind*"""
    recipes = set()
    for start in range(0, len(filepaths), MAX_BOUND_VALUES):
        chunk = filepaths[start : start + MAX_BOUND_VALUES]
        placeholders = ", ".join("?" for _ in chunk)
        # THE PLACEHOLDERS ARE LITERAL `?` MARKS; THE VALUES ARE BOUND
        sqlQuery = f"SELECT DISTINCT recipe FROM product_frames WHERE filepath IN ({placeholders})"  # noqa: S608
        recipes.update(row[0] for row in conn.execute(sqlQuery, tuple(chunk)))
    return recipes


def _read_listed_filepaths(conn, sofMapTable, sofs):
    """*the filepaths that each of ``sofs`` lists in the SOF map, read in batches the database can bind*"""
    listed = {}
    for start in range(0, len(sofs), MAX_BOUND_VALUES):
        chunk = sofs[start : start + MAX_BOUND_VALUES]
        placeholders = ", ".join("?" for _ in chunk)
        # THE TABLE NAME IS VALIDATED BY THE CALLER AND THE PLACEHOLDERS ARE LITERAL `?` MARKS; THE VALUES ARE BOUND
        sqlQuery = (
            f"SELECT sof, filepath FROM {sofMapTable} "  # noqa: S608
            f"WHERE filepath IS NOT NULL AND sof IN ({placeholders})"
        )
        for sof, filepath in conn.execute(sqlQuery, tuple(chunk)):
            listed.setdefault(sof, set()).add(filepath)
    return listed


def find_fallback_dependents(
    conn,
    sofMapTable,
    recoveredFilepaths,
    interruptedSofs=frozenset(),
    *,
    supersededFilepaths: frozenset[str] = frozenset(),
    instrument: str,
):
    """*find the complete SOFs that were built without a calibration that has now recovered*

    A SOF is built without a calibration when that calibration did not pass at the time (it failed its QC, and the
    matcher fell back to the next nearest one). Once the calibration passes, the nearest-products match of the SOF
    holds it again. A SOF counts when one of the recovered products is in its match now and is not in its SOF map
    rows. The match is run for the complete SOFs of the session as it would be for incomplete ones.

    **Key Arguments:**

    - ``conn`` -- the open SQLite connection to a workspace `soxspipe.db`
    - ``sofMapTable`` -- the current session's validated `sof_map_<id>` table
    - ``recoveredFilepaths`` -- the `filepath` of every product of the SOFs that recovered
    - ``interruptedSofs`` -- the SOFs of the session whose last run was cut off (see `match_calibrations`)
    - ``supersededFilepaths`` -- the product rows the session never writes, which are never matched (see
      `refresh_calibration_matches`)
    - ``instrument`` -- the instrument identifier (`soxs` or `xsh`) of the workspace

    **Return:**

    - ``uses`` -- one `FallbackUse` for each SOF and calibration type, sorted by SOF and type
    """
    sofMapTable = validate_sql_identifier(sofMapTable, "sof map table name")
    recoveredFilepaths = set(recoveredFilepaths)
    if not recoveredFilepaths:
        return []
    recoveredRecipes = _read_recovered_recipes(conn, sorted(recoveredFilepaths))
    sqlQuery = (
        f"SELECT {_SELECT_COLUMNS} FROM z_unique_product_sof_files "  # noqa: S608
        f"WHERE complete = 1 AND sof IN (SELECT DISTINCT sof FROM {sofMapTable} WHERE sof IS NOT NULL)"
    )
    downstream = pd.read_sql(sqlQuery, con=conn).assign(complete=0)

    uses = []
    for calType, rule in CALIBRATION_RULES.items():
        if not set(rule.upstreamRecipes) & recoveredRecipes:
            continue
        matches = match_calibrations(
            _read_upstream(conn, rule, supersededFilepaths), downstream, rule, interruptedSofs, instrument=instrument
        )
        listed = _read_listed_filepaths(conn, sofMapTable, sorted(matches["sof"].unique()))
        for sof, group in matches.groupby("sof"):
            unused = group["filepath"].isin(recoveredFilepaths) & ~group["filepath"].isin(listed.get(sof, set()))
            if unused.any():
                uses.append(FallbackUse(sof, calType, tuple(group.loc[unused, "file"]), tuple(group["file"])))
    return sorted(uses, key=lambda use: (use.sof, use.calType))


def has_calibration_matches_table(conn):
    """*whether the database has the `calibration_matches` table (workspaces made before DY-1513 do not)*"""
    sqlQuery = "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = 'calibration_matches'"
    return conn.execute(sqlQuery).fetchone() is not None
