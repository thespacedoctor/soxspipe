#!/usr/bin/env python
"""
*Plan the ``soxs-join`` SOFs: which science spectra of one observation are joined, from their template runs*

The data organiser writes one ``soxs-join`` SOF per observation from ``product_frames``. A UV-VIS and a NIR merged
spectrum are joined when the raw frames behind them hold the same set of ``(OBS ID, TPL START)`` pairs and the same
observing mode. In every other case each spectrum gets a SOF of its own, so each arm still reaches the archive as a
single-arm product (DY-2328, DY-2393).

This module is a leaf: it imports nothing from the package, so ``data_organiser`` can import it from anywhere. The
planner (``plan_join_sofs``) takes plain values and returns plans and warnings. ``build_join_sofs`` reads the arms
from the workspace database with ``read_science_arms`` and writes the plans back with ``write_join_plans``.

Author
: David Young

Date Created
: December 1, 2026
"""

from __future__ import annotations

import math
import os
import re
from collections import defaultdict
from collections.abc import Callable
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils.sql_identifiers import validate_sql_identifier

if TYPE_CHECKING:
    import logging
    import sqlite3


VIS_ARM = "VIS"
NIR_ARM = "NIR"

# THE RECIPE OF A SCIENCE SOF, AND THE OBSERVING MODE OF ITS SPECTRUM. A NOD SOF REDUCED AS STARE IS STILL NOD
MODE_BY_RECIPE = {"stare_obj": "STARE", "nod_obj": "NOD", "offset_obj": "OFFSET"}
MODE_TECHNIQUES = {"STARE": "ECHELLE,SLIT,STARE", "NOD": "ECHELLE,SLIT,NODDING", "OFFSET": "ECHELLE,SLIT,OFFSET"}

# THE JOIN SOFS' OWN ROWS IN `product_frames` AND `raw_frame_sets`
JOIN_RECIPE = "join"
JOIN_RECIPE_DIRECTORY = "soxs-join"
JOIN_PRODUCT_CATG = "PHASE3_SPECTRUM"

# THE VALUES THE DATA ORGANISER STORES FOR A HEADER CARD THAT THE FRAME LACKS
MISSING_NUMBER = -99.99
MISSING_TEXT = "--"

# THE ARM FIELD OF THE NAME OF A SOF THAT LISTS BOTH ARMS
JOINED_ARM_FIELD = "VISNIR"
UNKNOWN_OBJECT = "UNKNOWN"


@dataclass(frozen=True)
class science_arm:
    """*the merged spectrum of one arm of one science SOF, with what pairing needs to know about it*

    **Key Arguments:**

    - ``sof`` -- the name of the science SOF that made the spectrum
    - ``arm`` -- ``VIS`` or ``NIR``
    - ``mode`` -- ``STARE``, ``NOD`` or ``OFFSET``: the recipe that reduced the SOF, whatever mode wrote the file
    - ``tag`` -- the ``PRO CATG`` of the merged spectrum, which is its tag in the join SOF
    - ``filepath`` -- the ``product_frames`` path of the merged spectrum
    - ``objectName`` -- the ``OBJECT`` of the SOF
    - ``firstFrame`` -- the start of the first raw frame, as ``YYYYMMDDTHHMMSS``
    - ``templateRuns`` -- the ``(OBS ID, TPL START)`` pairs of the raw frames, as text
    - ``unusableFrames`` -- the number of raw frames with no ``OBS ID`` or no ``TPL START``
    """

    sof: str
    arm: str
    mode: str
    tag: str
    filepath: str
    objectName: str
    firstFrame: str
    templateRuns: frozenset[tuple[str, str]]
    unusableFrames: int = 0


@dataclass(frozen=True)
class join_plan:
    """*one ``soxs-join`` SOF: the arms it lists and the mode of the observation*

    **Key Arguments:**

    - ``sof`` -- the name of the join SOF
    - ``mode`` -- ``STARE``, ``NOD`` or ``OFFSET``
    - ``arms`` -- the science spectra the SOF lists, UV-VIS first
    """

    sof: str
    mode: str
    arms: tuple[science_arm, ...]


def _object_token(objectName: str) -> str:
    """*turn an ``OBJECT`` into a token that is safe in a SOF file name*

    **Key Arguments:**

    - ``objectName`` -- the ``OBJECT`` of the SOF

    **Return:**

    - ``token`` -- upper-case letters and digits joined by ``_``, or ``UNKNOWN`` when none are left
    """
    return re.sub(r"[^A-Z0-9]+", "_", objectName.upper()).strip("_") or UNKNOWN_OBJECT


def _sof_stem(arms: tuple[science_arm, ...], mode: str) -> str:
    """*name a join SOF: the earliest first frame, the arm field, the mode and the object, without ``.sof``*

    **Key Arguments:**

    - ``arms`` -- the spectra the SOF lists, UV-VIS first
    - ``mode`` -- ``STARE``, ``NOD`` or ``OFFSET``

    **Return:**

    - ``stem`` -- the SOF name without ``.sof``
    """
    armField = JOINED_ARM_FIELD if len(arms) > 1 else arms[0].arm
    stamp = min(arm.firstFrame for arm in arms)
    return f"{stamp}_{armField}_JOIN_{mode}_{_object_token(arms[0].objectName)}"


def _unique_sof_names(stems: list[str]) -> list[str]:
    """*add ``.sof`` to each stem, and a counter to a stem that an earlier one already took*

    **Key Arguments:**

    - ``stems`` -- the SOF stems, in the order the SOFs are planned

    **Return:**

    - ``names`` -- one unique SOF name per stem
    """
    taken: dict[str, int] = defaultdict(int)
    names = []
    for stem in stems:
        taken[stem] += 1
        names.append(f"{stem}.sof" if taken[stem] == 1 else f"{stem}_{taken[stem]}.sof")
    return names


def _unusable_message(arm: science_arm) -> str:
    """*say why a spectrum cannot be paired: a raw frame of its SOF has no ``eso obs id`` or ``eso tpl start``*

    **Key Arguments:**

    - ``arm`` -- the spectrum that cannot be paired

    **Return:**

    - ``message`` -- the warning to log
    """
    if arm.unusableFrames:
        found = f"{arm.unusableFrames} raw frame(s) with no `eso tpl start` or `eso obs id`"
    else:
        found = "no raw frame with an `eso tpl start` and an `eso obs id`"
    return f"soxs-join: the SOF `{arm.sof}` has {found}, so its spectrum is not paired with the other arm"


def _overlap_message(arm: science_arm, others: list[science_arm]) -> str:
    """*say that a spectrum shares template runs with other-arm spectra but could not be paired with one*

    **Key Arguments:**

    - ``arm`` -- the spectrum that is left single
    - ``others`` -- the spectra of the other arm that share a template run with it

    **Return:**

    - ``message`` -- the warning to log
    """
    names = ", ".join(f"`{other.sof}`" for other in others)
    return (
        f"soxs-join: the SOF `{arm.sof}` ({arm.arm}) shares template runs with {names} but not the whole set "
        "or the one-to-one match, so it is not joined"
    )


def plan_join_sofs(arms: list[science_arm]) -> tuple[list[join_plan], list[str]]:
    """*plan the join SOFs of a set of science spectra*

    A UV-VIS and a NIR spectrum are joined when they are the only two of their arm with the same mode and the same
    set of ``(OBS ID, TPL START)`` pairs. Every other spectrum gets a single-arm plan. A spectrum with a raw frame
    that has no ``OBS ID`` or ``TPL START`` is never paired, and the warning names its SOF. A spectrum that shares
    some template runs with a spectrum of the other arm, and is not joined to it, gets a warning too. A spectrum
    with no counterpart at all (306 of 476 commissioning observations are UV-VIS only) gets none.

    **Key Arguments:**

    - ``arms`` -- the merged spectra of the session's science SOFs

    **Return:**

    - ``plans`` -- one ``join_plan`` per joined pair and one per spectrum left single, in order of SOF name
    - ``warnings`` -- the messages to log

    **Usage:**

    ```python
    plans, warnings = plan_join_sofs(arms)
    ```
    """
    arms = sorted(arms, key=lambda arm: arm.sof)
    unusable = [arm for arm in arms if arm.unusableFrames or not arm.templateRuns]
    usable = [arm for arm in arms if arm not in unusable]
    warnings = [_unusable_message(arm) for arm in unusable]

    byRuns: dict[tuple[str, frozenset], list[science_arm]] = defaultdict(list)
    for arm in usable:
        byRuns[(arm.mode, arm.templateRuns)].append(arm)

    groups: list[tuple[str, tuple[science_arm, ...]]] = []
    joinedSofs: set[str] = set()
    for (mode, _), sharing in byRuns.items():
        vis = [arm for arm in sharing if arm.arm == VIS_ARM]
        nir = [arm for arm in sharing if arm.arm == NIR_ARM]
        if len(vis) == 1 and len(nir) == 1:
            groups.append((mode, (vis[0], nir[0])))
            joinedSofs.update((vis[0].sof, nir[0].sof))
    groups.extend((arm.mode, (arm,)) for arm in [*usable, *unusable] if arm.sof not in joinedSofs)

    for arm in usable:
        if arm.sof in joinedSofs:
            continue
        others = [o for o in usable if o.arm != arm.arm and o.templateRuns & arm.templateRuns]
        if others:
            warnings.append(_overlap_message(arm, others))

    groups.sort(key=lambda group: _sof_stem(group[1], group[0]))
    names = _unique_sof_names([_sof_stem(armsOfGroup, mode) for mode, armsOfGroup in groups])
    plans = [
        join_plan(sof=name, mode=mode, arms=armsOfGroup)
        for name, (mode, armsOfGroup) in zip(names, groups, strict=True)
    ]
    return plans, warnings


def _is_missing(value: Any) -> bool:
    """*say whether a ``raw_frames`` cell holds no value: NULL, blank, or one of the organiser's fill values*

    **Key Arguments:**

    - ``value`` -- the cell value

    **Return:**

    - ``isMissing`` -- *True* when the frame lacks the value
    """
    if value is None:
        return True
    if isinstance(value, float) and (math.isnan(value) or value == MISSING_NUMBER):
        return True
    return str(value).strip() in ("", MISSING_TEXT, str(MISSING_NUMBER))


def _compact_stamp(dateObs: str) -> str:
    """*write a ``date-obs`` as ``YYYYMMDDTHHMMSS``, as the SOF names do*

    **Key Arguments:**

    - ``dateObs`` -- the ``date-obs`` of a raw frame

    **Return:**

    - ``stamp`` -- the compact timestamp
    """
    return str(dateObs).split(".")[0].replace("-", "").replace(":", "").replace(" ", "T")


def _science_products_where(sofMapTable: str) -> str:
    """*return the SQL condition that picks the merged spectra of this session's science SOFs in ``product_frames``*

    **Key Arguments:**

    - ``sofMapTable`` -- the validated name of the session's ``sof_map_<id>`` table

    **Return:**

    - ``where`` -- the condition, on a ``product_frames`` table aliased ``p``
    """
    recipes = ", ".join(f"'{recipe}'" for recipe in MODE_BY_RECIPE)
    return (
        f"p.recipe IN ({recipes}) AND p.\"eso pro catg\" LIKE 'SCI_SLIT_FLUX_%' "  # noqa: S608
        f"AND p.sof IN (SELECT DISTINCT sof FROM {sofMapTable})"
    )


def read_science_arms(conn: sqlite3.Connection, sofMapTable: str) -> list[science_arm]:
    """*read the merged spectra of the session's science SOFs, with the template runs of their raw frames*

    ``product_frames`` holds one row per SOF with no ``eso tpl start`` (a SOF groups the frames of one observation
    block, not of one template run), so the runs come from the raw frames the SOF map lists for the SOF.

    **Key Arguments:**

    - ``conn`` -- the workspace database connection
    - ``sofMapTable`` -- the name of the session's ``sof_map_<id>`` table

    **Return:**

    - ``arms`` -- one ``science_arm`` per science SOF in the session's SOF map

    **Usage:**

    ```python
    arms = read_science_arms(conn, "sof_map_base")
    ```
    """
    sofMapTable = validate_sql_identifier(sofMapTable, "sof map table name")
    where = _science_products_where(sofMapTable)
    products = conn.execute(
        'SELECT p.sof, p.filepath, p."eso seq arm", p."eso pro catg", p.recipe, p.object '  # noqa: S608
        f"FROM product_frames p WHERE {where} ORDER BY p.sof, p.uuid"
    ).fetchall()
    frames = conn.execute(
        'SELECT m.sof, r."eso obs id", r."eso tpl start", r."date-obs" '  # noqa: S608
        f"FROM {sofMapTable} m JOIN raw_frames r ON r.filepath = m.filepath "
        f"WHERE m.sof IN (SELECT p.sof FROM product_frames p WHERE {where})"
    ).fetchall()
    runs: dict[str, set[tuple[str, str]]] = defaultdict(set)
    unusable: dict[str, int] = defaultdict(int)
    firstFrames: dict[str, str] = {}
    for sof, obsId, tplStart, dateObs in frames:
        if _is_missing(obsId) or _is_missing(tplStart):
            unusable[sof] += 1
        else:
            runs[sof].add((str(obsId).strip(), str(tplStart)))
        if not _is_missing(dateObs):
            firstFrames[sof] = min(firstFrames.get(sof, "~"), _compact_stamp(dateObs))

    arms: dict[str, science_arm] = {}
    for sof, filepath, arm, tag, recipe, objectName in products:
        arms.setdefault(
            sof,
            science_arm(
                sof=sof,
                arm=arm,
                mode=MODE_BY_RECIPE[recipe],
                tag=tag,
                filepath=filepath,
                objectName=objectName or "",
                firstFrame=firstFrames.get(sof, sof.split("_")[0]),
                templateRuns=frozenset(runs[sof]),
                unusableFrames=unusable[sof],
            ),
        )
    return list(arms.values())


def _join_product_row(conn: sqlite3.Connection, plan: join_plan, recipeOrder: int) -> dict[str, Any]:
    """*build the ``product_frames`` row of a join SOF from the row of its first arm*

    The row keeps the arm's night, object, observation block and slit. It takes the join recipe and a placeholder
    category and file name, which the ``soxs-join`` recipe replaces with the Phase 3 names (DY-2372). No status is
    copied: a new join SOF has not run.

    **Key Arguments:**

    - ``conn`` -- the workspace database connection
    - ``plan`` -- the join SOF
    - ``recipeOrder`` -- the ``recipe_order`` of the join recipe

    **Return:**

    - ``row`` -- the ``product_frames`` row, without ``uuid``
    """
    template = plan.arms[0]
    cursor = conn.execute(
        "SELECT * FROM product_frames WHERE sof = ? AND filepath = ?", (template.sof, template.filepath)
    )
    columns = [column[0] for column in cursor.description]
    row = dict(zip(columns, cursor.fetchone(), strict=True))
    file = f"{plan.sof.removesuffix('.sof')}.fits"
    row.update(
        {
            "file": file,
            "sof": plan.sof,
            "filepath": f"./reduced/{row['night start date']}/{JOIN_RECIPE_DIRECTORY}/{file}",
            "recipe": JOIN_RECIPE,
            "recipe_order": recipeOrder,
            "eso seq arm": JOINED_ARM_FIELD if len(plan.arms) > 1 else template.arm,
            "eso pro catg": JOIN_PRODUCT_CATG,
            "eso pro tech": MODE_TECHNIQUES[plan.mode],
            "complete": 1,
            "set_first_file": None,
            "absrot": None,
            "error_message": None,
        }
    )
    for column in columns:
        if column == "status" or column.startswith("status_"):
            row[column] = None
    row.pop("uuid", None)
    return row


def _table_columns(conn: sqlite3.Connection, table: str) -> list[str]:
    """*return the column names of a table*

    **Key Arguments:**

    - ``conn`` -- the workspace database connection
    - ``table`` -- the table name

    **Return:**

    - ``columns`` -- the column names
    """
    return [row[1] for row in conn.execute(f"PRAGMA table_info({validate_sql_identifier(table, 'table name')})")]


def _join_set_row(conn: sqlite3.Connection, plan: join_plan, productRow: dict[str, Any]) -> dict[str, Any]:
    """*build the ``raw_frame_sets`` row that makes the reducer pick up a join SOF*

    **Key Arguments:**

    - ``conn`` -- the workspace database connection
    - ``plan`` -- the join SOF
    - ``productRow`` -- the ``product_frames`` row of the join SOF

    **Return:**

    - ``row`` -- the ``raw_frame_sets`` row
    """
    row = {column: productRow[column] for column in _table_columns(conn, "raw_frame_sets") if column in productRow}
    row.update(
        {
            "eso dpr catg": "SCIENCE",
            "eso dpr type": "OBJECT",
            "eso dpr tech": MODE_TECHNIQUES[plan.mode],
            "counts": len(plan.arms),
            "date-obs": plan.arms[0].firstFrame,
        }
    )
    return row


def _insert_rows(
    conn: sqlite3.Connection, table: str, rows: list[dict[str, Any]], writeFrame: Callable[..., None]
) -> None:
    """*append rows to a table through the organiser's own writer, which retries a failed write*

    **Key Arguments:**

    - ``conn`` -- the workspace database connection
    - ``table`` -- the table to append to
    - ``rows`` -- the rows to append. Nothing is written when there are none
    - ``writeFrame`` -- the organiser's ``_dataframe_to_sqlite``
    """
    import pandas as pd

    if rows:
        writeFrame(pd.DataFrame(rows), table)


def write_join_plans(
    conn: sqlite3.Connection,
    plans: list[join_plan],
    sofMapTable: str,
    recipeOrder: int,
    writeFrame: Callable[..., None],
) -> list[str]:
    """*write the join SOFs into the session's SOF map and the shared product and set tables*

    ``product_frames`` and ``raw_frame_sets`` are shared by every session, so a join SOF this session no longer
    wants is set incomplete and kept, with its status. The session's SOF map holds nothing but the lines of the
    SOFs it wants, and they are rewritten at every build, as the merged spectra they list can move.

    **Key Arguments:**

    - ``conn`` -- the workspace database connection
    - ``plans`` -- the join SOFs this session wants
    - ``sofMapTable`` -- the name of the session's ``sof_map_<id>`` table
    - ``recipeOrder`` -- the ``recipe_order`` of the join recipe: after every recipe of the SOF map
    - ``writeFrame`` -- the organiser's ``_dataframe_to_sqlite``

    **Return:**

    - ``rewritten`` -- the names of every join SOF the database knows, whose SOF files are rewritten from the map
    """
    sofMapTable = validate_sql_identifier(sofMapTable, "sof map table name")
    wanted = {plan.sof for plan in plans}
    known = {row[0] for row in conn.execute("SELECT DISTINCT sof FROM product_frames WHERE recipe = ?", (JOIN_RECIPE,))}
    stale = sorted(known - wanted)

    cursor = conn.cursor()
    for table in ("product_frames", "raw_frame_sets"):
        cursor.executemany(
            f"UPDATE {table} SET complete = 0 WHERE recipe = ? AND sof = ?",  # noqa: S608
            [(JOIN_RECIPE, sof) for sof in stale],
        )
        cursor.executemany(
            f"UPDATE {table} SET complete = 1 WHERE recipe = ? AND sof = ?",  # noqa: S608
            [(JOIN_RECIPE, sof) for sof in sorted(wanted & known)],
        )
    cursor.executemany(f"DELETE FROM {sofMapTable} WHERE sof = ?", [(sof,) for sof in sorted(known | wanted)])  # noqa: S608
    cursor.close()
    conn.commit()

    newPlans = [plan for plan in plans if plan.sof not in known]
    productRows = [_join_product_row(conn, plan, recipeOrder) for plan in newPlans]
    _insert_rows(conn, "product_frames", productRows, writeFrame)
    _insert_rows(
        conn,
        "raw_frame_sets",
        [_join_set_row(conn, plan, row) for plan, row in zip(newPlans, productRows, strict=True)],
        writeFrame,
    )
    mapRows = [
        {
            "file": os.path.basename(arm.filepath),
            "tag": arm.tag,
            "sof": plan.sof,
            "filepath": arm.filepath,
            "complete": 1,
        }
        for plan in plans
        for arm in plan.arms
    ]
    _insert_rows(conn, sofMapTable, mapRows, writeFrame)
    return sorted(known | wanted)


def build_join_sofs(
    conn: sqlite3.Connection,
    log: logging.Logger,
    sofMapTable: str,
    recipeOrder: int,
    writeFrame: Callable[..., None],
) -> list[str]:
    """*plan and write the ``soxs-join`` SOFs of the session, and log what the pairing found*

    **Key Arguments:**

    - ``conn`` -- the workspace database connection
    - ``log`` -- logger. A spectrum that cannot be paired is logged as a warning
    - ``sofMapTable`` -- the name of the session's ``sof_map_<id>`` table
    - ``recipeOrder`` -- the ``recipe_order`` of the join recipe
    - ``writeFrame`` -- the organiser's ``_dataframe_to_sqlite``

    **Return:**

    - ``rewritten`` -- the names of the join SOF files the caller deletes before the SOF files are written again

    **Usage:**

    ```python
    stale = build_join_sofs(conn, log, "sof_map_base", 15, self._dataframe_to_sqlite)
    ```
    """
    plans, warnings = plan_join_sofs(read_science_arms(conn, sofMapTable))
    for warning in warnings:
        log.warning(warning)
    return write_join_plans(conn, plans, sofMapTable, recipeOrder, writeFrame)
