#!/usr/bin/env python
"""
*Plan the ``soxs-join`` SOFs: which science spectra of one observation are joined, from their template runs*

The data organiser writes one ``soxs-join`` SOF per observation from ``product_frames``. A UV-VIS and a NIR merged
spectrum are joined when the raw frames behind them hold the same set of ``(OBS ID, TPL START)`` pairs and the same
observing mode. In every other case each spectrum gets a SOF of its own, so each arm still reaches the archive as a
single-arm product (DY-2328, DY-2393).

``product_frames`` has no single ``eso tpl start`` for a SOF (a SOF groups the frames of one observation block, and
can span several template runs), and the column stays unfilled. The pairs are always read from the raw frames behind
each SOF.

The planner (``plan_join_sofs``) takes plain values and returns plans and warnings. ``build_join_sofs`` reads the arms
from the workspace database with ``read_science_arms`` and writes the plans back with ``write_join_plans``, in one
transaction. The module imports only leaf modules, so the package import order is unchanged.

Author
: David Young

Date Created
: December 1, 2026
"""

from __future__ import annotations

import hashlib
import math
import os
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils.harvest_fill_values import HARVEST_FILL_NUMBER, HARVEST_FILL_TEXT
from soxspipe.commonutils.spectrum_names import PRODUCT_CATEGORY
from soxspipe.commonutils.sql_identifiers import validate_sql_identifier
from soxspipe.commonutils.sqlite_dataframe_writer import write_transaction

if TYPE_CHECKING:
    import logging
    import sqlite3

VIS_ARM = "VIS"
NIR_ARM = "NIR"

# THE RECIPE OF A SCIENCE SOF, AND THE OBSERVING MODE OF ITS SPECTRUM. A NOD SOF REDUCED AS STARE IS STILL NOD.
# THESE ARE NOT READ FROM `soxs_sof_map.yaml`: THE YAML GIVES THE RECIPE AND THE TECHNIQUE (`ECHELLE,SLIT,NODDING`),
# NOT THE MODE TOKEN OF THE PHASE 3 FILE NAMES (`NOD`, DY-2298), SO THE TOKEN WOULD NEED A MAP OF ITS OWN ANYWAY
MODE_BY_RECIPE = {"stare_obj": "STARE", "nod_obj": "NOD", "offset_obj": "OFFSET"}
MODE_TECHNIQUES = {"STARE": "ECHELLE,SLIT,STARE", "NOD": "ECHELLE,SLIT,NODDING", "OFFSET": "ECHELLE,SLIT,OFFSET"}

# THE `PRO CATG` OF THE MERGED SPECTRUM OF EACH ARM. THE 2D SPECTRA (`SCI_SLIT_FLUX_2D_<ARM>`) ARE NOT JOINED
MERGED_SPECTRUM_CATGS = (f"SCI_SLIT_FLUX_{VIS_ARM}", f"SCI_SLIT_FLUX_{NIR_ARM}")

# THE JOIN SOFS' OWN ROWS IN `product_frames` AND `raw_frame_sets`
JOIN_RECIPE = "join"
JOIN_RECIPE_DIRECTORY = "soxs-join"

# THE ARM FIELD OF THE NAME OF A SOF THAT LISTS BOTH ARMS
JOINED_ARM_FIELD = "VISNIR"
UNKNOWN_OBJECT = "UNKNOWN"

# THE ONLY FORM OF TIME STAMP THAT GOES INTO A SOF NAME
STAMP_PATTERN = re.compile(r"\d{8}T\d{6}")
# THE LENGTH OF THE DIGEST THAT TELLS APART TWO PLANS WITH ONE STEM
NAME_DIGEST_LENGTH = 8

# THE `product_frames` COLUMNS OF A JOIN SOF THAT A REBUILD NEVER OVERWRITES: ITS KEY AND ITS RUN HISTORY
PRESERVED_PRODUCT_COLUMNS = ("uuid", "error_message")
# THE `product_frames` COLUMNS OF A KEPT JOIN SOF THAT THE `soxs-join` RECIPE SETS TO THE PHASE 3 FILE NAME AND PATH IN
# PLACE OF THE PLACEHOLDER (DY-2372), SO A REBUILD LEAVES THEM. A NEW ROW STILL GETS THE PLACEHOLDER
RECIPE_SET_PRODUCT_COLUMNS = ("file", "filepath")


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

    @property
    def key(self) -> frozenset[str]:
        """*the merged-spectrum paths the SOF lists, which say which observation it is*

        **Return:**

        - ``key`` -- the paths of the arms
        """
        return frozenset(arm.filepath for arm in self.arms)

    @property
    def firstFrame(self) -> str:  # noqa: N802
        """*the earliest first-frame time of the arms, as ``YYYYMMDDTHHMMSS``*

        **Return:**

        - ``firstFrame`` -- the time stamp
        """
        return min(arm.firstFrame for arm in self.arms)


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


def _assign_names(
    stems: dict[frozenset[str], str], existingNames: dict[frozenset[str], str], reservedNames: frozenset[str]
) -> dict[frozenset[str], str]:
    """*give each plan a SOF name that does not depend on the order of the plans or on the other plans present*

    A plan keeps the name its arms already had, in this session or in another. A new plan takes its stem alone when no
    other new plan has the same stem and no earlier name is the same, and otherwise adds a digest of its arms to the
    stem. A rebuild with one more observation therefore renames nothing that exists, and two sessions cannot give one
    name to different arms.

    **Key Arguments:**

    - ``stems`` -- the stem of each plan, by the merged-spectrum paths of its arms
    - ``existingNames`` -- the SOF name each set of merged-spectrum paths had at the last build
    - ``reservedNames`` -- the join SOF names that other sessions list

    **Return:**

    - ``names`` -- the SOF name of each plan, by the merged-spectrum paths of its arms
    """
    takenNames = set(existingNames.values()) | reservedNames
    stemCounts = Counter(stem for key, stem in stems.items() if key not in existingNames)
    names = {}
    for key, stem in stems.items():
        if key in existingNames:
            names[key] = existingNames[key]
        elif stemCounts[stem] == 1 and f"{stem}.sof" not in takenNames:
            names[key] = f"{stem}.sof"
        else:
            digest = hashlib.sha256("|".join(sorted(key)).encode()).hexdigest()[:NAME_DIGEST_LENGTH]
            names[key] = f"{stem}_{digest}.sof"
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


def _pairs(usable: list[science_arm]) -> list[tuple[science_arm, science_arm]]:
    """*find the UV-VIS and NIR spectra that are the only two with one mode and one set of template runs*

    **Key Arguments:**

    - ``usable`` -- the spectra whose raw frames all have an ``OBS ID`` and a ``TPL START``

    **Return:**

    - ``pairs`` -- the (UV-VIS, NIR) pairs
    """
    byRuns: dict[tuple[str, frozenset], list[science_arm]] = defaultdict(list)
    for arm in usable:
        byRuns[(arm.mode, arm.templateRuns)].append(arm)
    pairs = []
    for sameRuns in byRuns.values():
        vis = [arm for arm in sameRuns if arm.arm == VIS_ARM]
        nir = [arm for arm in sameRuns if arm.arm == NIR_ARM]
        if len(vis) == 1 and len(nir) == 1:
            pairs.append((vis[0], nir[0]))
    return pairs


def plan_join_sofs(
    arms: list[science_arm],
    existingNames: dict[frozenset[str], str] | None = None,
    reservedNames: frozenset[str] = frozenset(),
) -> tuple[list[join_plan], list[str]]:
    """*plan the join SOFs of a set of science spectra*

    A UV-VIS and a NIR spectrum are joined when they are the only two of their arm with the same mode and the same
    set of ``(OBS ID, TPL START)`` pairs. Every other spectrum gets a single-arm plan. A spectrum with a raw frame
    that has no ``OBS ID`` or ``TPL START`` is never paired, and the warning names its SOF. A spectrum that shares
    some template runs with a spectrum of the other arm, and is not joined to it, gets a warning too. A spectrum
    with no counterpart at all (306 of 476 commissioning observations are UV-VIS only) gets none.

    **Key Arguments:**

    - ``arms`` -- the merged spectra of the session's science SOFs
    - ``existingNames`` -- the SOF name each set of merged-spectrum paths had at the last build, which a plan with
      the same arms keeps. Default *None*, for a first build
    - ``reservedNames`` -- the join SOF names that other sessions list, which no other plan takes. Default none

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

    groups = [(pair[0].mode, pair) for pair in _pairs(usable)]
    joinedSofs = {arm.sof for _, pair in groups for arm in pair}
    groups.extend((arm.mode, (arm,)) for arm in arms if arm.sof not in joinedSofs)

    for arm in usable:
        if arm.sof in joinedSofs:
            continue
        counterparts = [
            candidate for candidate in usable if candidate.arm != arm.arm and candidate.templateRuns & arm.templateRuns
        ]
        if counterparts:
            warnings.append(_overlap_message(arm, counterparts))

    stems = {frozenset(arm.filepath for arm in group): _sof_stem(group, mode) for mode, group in groups}
    names = _assign_names(stems, existingNames or {}, reservedNames)
    plans = [
        join_plan(sof=names[frozenset(arm.filepath for arm in group)], mode=mode, arms=group) for mode, group in groups
    ]
    return sorted(plans, key=lambda plan: plan.sof), warnings


def _is_missing(value: Any) -> bool:
    """*say whether a ``raw_frames`` cell holds no value: NULL, blank, or one of the organiser's fill values*

    **Key Arguments:**

    - ``value`` -- the cell value

    **Return:**

    - ``isMissing`` -- *True* when the frame lacks the value
    """
    if value is None:
        return True
    if isinstance(value, float) and (math.isnan(value) or value == HARVEST_FILL_NUMBER):
        return True
    return str(value).strip() in ("", HARVEST_FILL_TEXT, str(HARVEST_FILL_NUMBER))


def _compact_stamp(dateObs: Any) -> str | None:
    """*write a ``date-obs`` as ``YYYYMMDDTHHMMSS``, as the SOF names do*

    **Key Arguments:**

    - ``dateObs`` -- the ``date-obs`` of a raw frame

    **Return:**

    - ``stamp`` -- the compact timestamp, or *None* when the value is not a date and time of that form
    """
    stamp = str(dateObs).split(".")[0].replace("-", "").replace(":", "").replace(" ", "T")
    return stamp if STAMP_PATTERN.fullmatch(stamp) else None


def _science_products_where(sofMapTable: str) -> str:
    """*return the SQL condition that picks the merged spectra of this session's science SOFs in ``product_frames``*

    **Key Arguments:**

    - ``sofMapTable`` -- the validated name of the session's ``sof_map_<id>`` table

    **Return:**

    - ``where`` -- the condition, on a ``product_frames`` table aliased ``p``
    """
    recipes = ", ".join(f"'{recipe}'" for recipe in MODE_BY_RECIPE)
    catgs = ", ".join(f"'{catg}'" for catg in MERGED_SPECTRUM_CATGS)
    return (
        f'p.recipe IN ({recipes}) AND p."eso pro catg" IN ({catgs}) '  # noqa: S608
        f"AND p.sof IN (SELECT DISTINCT sof FROM {sofMapTable})"
    )


def _read_frame_facts(
    conn: sqlite3.Connection, sofMapTable: str, where: str
) -> tuple[dict[str, set[tuple[str, str]]], dict[str, int], dict[str, list[str]], dict[str, list[Any]]]:
    """*read the template runs, the frames with no run, the first-frame times and the bad times of each SOF*

    **Key Arguments:**

    - ``conn`` -- the workspace database connection
    - ``sofMapTable`` -- the validated name of the session's ``sof_map_<id>`` table
    - ``where`` -- the condition that picks the science products (see ``_science_products_where``)

    **Return:**

    - ``runs`` -- the ``(OBS ID, TPL START)`` pairs by SOF
    - ``unusable`` -- the number of frames with no ``OBS ID`` or no ``TPL START`` by SOF
    - ``stamps`` -- the ``YYYYMMDDTHHMMSS`` start of every frame by SOF
    - ``badStamps`` -- the ``date-obs`` values that are not a date and time, by SOF
    """
    frames = conn.execute(
        'SELECT m.sof, r."eso obs id", r."eso tpl start", r."date-obs" '  # noqa: S608
        f"FROM {sofMapTable} m JOIN raw_frames r ON r.filepath = m.filepath "
        f"WHERE m.sof IN (SELECT p.sof FROM product_frames p WHERE {where})"
    ).fetchall()
    runs: dict[str, set[tuple[str, str]]] = defaultdict(set)
    unusable: dict[str, int] = defaultdict(int)
    stamps: dict[str, list[str]] = defaultdict(list)
    badStamps: dict[str, list[Any]] = defaultdict(list)
    for sof, obsId, tplStart, dateObs in frames:
        if _is_missing(obsId) or _is_missing(tplStart):
            unusable[sof] += 1
        else:
            runs[sof].add((str(obsId).strip(), str(tplStart)))
        if _is_missing(dateObs):
            continue
        stamp = _compact_stamp(dateObs)
        if stamp is None:
            badStamps[sof].append(dateObs)
        else:
            stamps[sof].append(stamp)
    return runs, unusable, stamps, badStamps


def read_science_arms(
    conn: sqlite3.Connection, sofMapTable: str, supersededFilepaths: frozenset[str] = frozenset()
) -> tuple[list[science_arm], list[str]]:
    """*read the merged spectra of the session's science SOFs, with the template runs of their raw frames*

    ``product_frames`` holds one row per SOF with no ``eso tpl start`` (a SOF groups the frames of one observation
    block, not of one template run), so the runs come from the raw frames the SOF map lists for the SOF. A SOF with a
    raw frame whose ``date-obs`` is not a date and time, or with no first-frame time at all, is left out with a
    warning, because its time goes into a file name. A regroup that turns ``reduce-as-stare`` on or off keeps the rows
    of the other mode beside the rows of the mode in use, so a superseded row is skipped and the SOF is read from the
    spectrum the session writes (DY-2709).

    **Key Arguments:**

    - ``conn`` -- the workspace database connection
    - ``sofMapTable`` -- the name of the session's ``sof_map_<id>`` table
    - ``supersededFilepaths`` -- the ``filepath`` of every product row the session never writes. Default: none

    **Return:**

    - ``arms`` -- one ``science_arm`` per science SOF in the session's SOF map
    - ``warnings`` -- one message for each SOF that was left out

    **Usage:**

    ```python
    arms, warnings = read_science_arms(conn, "sof_map_base")
    ```
    """
    sofMapTable = validate_sql_identifier(sofMapTable, "sof map table name")
    where = _science_products_where(sofMapTable)
    products = conn.execute(
        'SELECT p.sof, p.filepath, p."eso seq arm", p."eso pro catg", p.recipe, p.object '  # noqa: S608
        f"FROM product_frames p WHERE {where} ORDER BY p.sof, p.uuid"
    ).fetchall()
    runs, unusable, stamps, badStamps = _read_frame_facts(conn, sofMapTable, where)

    arms: dict[str, science_arm] = {}
    warnings: list[str] = []
    for sof, filepath, arm, tag, recipe, objectName in products:
        if sof in arms or filepath in supersededFilepaths:
            continue
        nameStamp = sof.split("_")[0] if STAMP_PATTERN.fullmatch(sof.split("_")[0]) else None
        firstFrame = min(stamps[sof]) if stamps[sof] else nameStamp
        if badStamps[sof] or firstFrame is None:
            example = f" (`{str(badStamps[sof][0])[:40]}`)" if badStamps[sof] else ""
            warnings.append(
                f"soxs-join: the SOF `{sof}` has a raw frame whose `date-obs` is not a date and time{example}, "
                "or no `date-obs` at all, so it is left out of the join SOFs"
            )
            continue
        arms[sof] = science_arm(
            sof=sof,
            arm=arm,
            mode=MODE_BY_RECIPE[recipe],
            tag=tag,
            filepath=filepath,
            objectName=objectName or "",
            firstFrame=firstFrame,
            templateRuns=frozenset(runs[sof]),
            unusableFrames=unusable[sof],
        )
    return list(arms.values()), warnings


def _other_session_tables(cursor: sqlite3.Cursor, sofMapTable: str) -> list[str]:
    """*list the SOF map tables of the other sessions*

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    - ``sofMapTable`` -- the table of this session, which is left out

    **Return:**

    - ``tables`` -- the validated table names, in order
    """
    names = cursor.execute(
        "SELECT name FROM sqlite_master WHERE type = 'table' AND name GLOB 'sof_map_*' AND name != ? ORDER BY name",
        (sofMapTable,),
    ).fetchall()
    return [validate_sql_identifier(name[0], "sof map table name") for name in names]


def read_known_names(conn: sqlite3.Connection, sofMapTable: str) -> tuple[dict[frozenset[str], str], frozenset[str]]:
    """*read the names of the join SOFs that exist, by the merged-spectrum paths on their lines*

    The SOF maps of the other sessions are read first and the map of this session last, so when two sessions name
    the same arms differently, this session's name is kept.

    **Key Arguments:**

    - ``conn`` -- the workspace database connection
    - ``sofMapTable`` -- the name of the session's ``sof_map_<id>`` table

    **Return:**

    - ``existingNames`` -- the SOF name of each set of merged-spectrum paths, in any session
    - ``reservedNames`` -- the join SOF names that the SOF maps of the other sessions list. The shared rows are not
      used for this: a build that fails an arm drops this session's own lines, and its own name must stay free
    """
    sofMapTable = validate_sql_identifier(sofMapTable, "sof map table name")
    cursor = conn.cursor()
    existingNames: dict[frozenset[str], str] = {}
    reservedNames: set[str] = set()
    otherTables = _other_session_tables(cursor, sofMapTable)
    for table in [*otherTables, sofMapTable]:
        paths: dict[str, set[str]] = defaultdict(set)
        for sof, filepath in cursor.execute(
            f"SELECT sof, filepath FROM {table} WHERE sof IN "  # noqa: S608
            "(SELECT sof FROM product_frames WHERE recipe = ? UNION SELECT sof FROM raw_frame_sets WHERE recipe = ?)",
            (JOIN_RECIPE, JOIN_RECIPE),
        ):
            paths[sof].add(filepath)
        existingNames.update({frozenset(filepaths): sof for sof, filepaths in paths.items()})
        if table in otherTables:
            reservedNames.update(paths)
    cursor.close()
    return existingNames, frozenset(reservedNames)


def _join_product_row(cursor: sqlite3.Cursor, plan: join_plan, recipeOrder: int) -> dict[str, Any]:
    """*build the ``product_frames`` row of a join SOF from the row of its first arm*

    The row keeps the arm's night, object, observation block and slit. It takes the join recipe and a placeholder
    category and file name, which the ``soxs-join`` recipe replaces with the Phase 3 names (DY-2372). No status is
    copied: a new join SOF has not run.

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    - ``plan`` -- the join SOF
    - ``recipeOrder`` -- the ``recipe_order`` of the join recipe

    **Return:**

    - ``row`` -- the ``product_frames`` row, without ``uuid``
    """
    template = plan.arms[0]
    cursor.execute("SELECT * FROM product_frames WHERE sof = ? AND filepath = ?", (template.sof, template.filepath))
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
            "eso pro catg": PRODUCT_CATEGORY,
            "eso pro tech": MODE_TECHNIQUES[plan.mode],
            "complete": 1,
            "set_first_file": None,
            "absrot": None,
        }
    )
    for column in columns:
        if _is_preserved(column):
            row[column] = None
    row.pop("uuid", None)
    return row


def _table_columns(cursor: sqlite3.Cursor, table: str) -> list[str]:
    """*return the column names of a table*

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    - ``table`` -- the table name

    **Return:**

    - ``columns`` -- the column names
    """
    return [row[1] for row in cursor.execute(f"PRAGMA table_info({validate_sql_identifier(table, 'table name')})")]


def _join_set_row(cursor: sqlite3.Cursor, plan: join_plan, productRow: dict[str, Any]) -> dict[str, Any]:
    """*build the ``raw_frame_sets`` row that makes the reducer pick up a join SOF*

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    - ``plan`` -- the join SOF
    - ``productRow`` -- the ``product_frames`` row of the join SOF

    **Return:**

    - ``row`` -- the ``raw_frame_sets`` row
    """
    row = {column: productRow[column] for column in _table_columns(cursor, "raw_frame_sets") if column in productRow}
    row.update(
        {
            "eso dpr catg": "SCIENCE",
            "eso dpr type": "OBJECT",
            "eso dpr tech": MODE_TECHNIQUES[plan.mode],
            "counts": len(plan.arms),
            "date-obs": plan.firstFrame,
        }
    )
    return row


def _quoted(column: str) -> str:
    """*quote a column name that came from ``PRAGMA table_info`` for use in a statement*

    **Key Arguments:**

    - ``column`` -- the column name

    **Return:**

    - ``quoted`` -- the name in double quotes
    """
    return '"' + column.replace('"', '""') + '"'


def _is_preserved(column: str) -> bool:
    """*say whether a rebuild leaves a ``product_frames`` column of a kept join SOF as it is*

    **Key Arguments:**

    - ``column`` -- the column name

    **Return:**

    - ``isPreserved`` -- *True* for the key, the statuses and the error message
    """
    return column in PRESERVED_PRODUCT_COLUMNS or column == "status" or column.startswith("status_")


def _is_kept_on_refresh(table: str, column: str) -> bool:
    """*say whether the refresh of a kept join SOF leaves a column of its row as it is*

    **Key Arguments:**

    - ``table`` -- ``product_frames`` or ``raw_frame_sets``
    - ``column`` -- the column name

    **Return:**

    - ``isKept`` -- *True* for a ``product_frames`` column that is preserved or that the recipe sets (the file name
      and path)
    """
    return table == "product_frames" and (_is_preserved(column) or column in RECIPE_SET_PRODUCT_COLUMNS)


def _write_row(cursor: sqlite3.Cursor, table: str, row: dict[str, Any], isKept: bool) -> None:
    """*insert the row of a new join SOF, or refresh the derived fields of the row of a kept one*

    A kept ``product_frames`` row keeps its ``uuid``, its statuses, its error message and the file name and path that
    the ``soxs-join`` recipe gave it. Every column the row holds
    is a column of the table.

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database, inside a transaction
    - ``table`` -- ``product_frames`` or ``raw_frame_sets``
    - ``row`` -- the row, by column name
    - ``isKept`` -- *True* when the database already holds a row for this SOF
    """
    columns = [column for column in _table_columns(cursor, table) if column in row]
    if not isKept:
        cursor.execute(
            f"INSERT INTO {table} ({', '.join(_quoted(c) for c in columns)}) "  # noqa: S608
            f"VALUES ({', '.join('?' for _ in columns)})",
            [row[column] for column in columns],
        )
        return
    refreshed = [column for column in columns if column != "sof" and not _is_kept_on_refresh(table, column)]
    cursor.execute(
        f"UPDATE {table} SET {', '.join(_quoted(c) + ' = ?' for c in refreshed)} "  # noqa: S608
        "WHERE recipe = ? AND sof = ?",
        [row[column] for column in refreshed] + [JOIN_RECIPE, row["sof"]],
    )


def _join_sofs_in(cursor: sqlite3.Cursor, table: str) -> set[str]:
    """*list the SOFs that a table holds a join row for*

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    - ``table`` -- ``product_frames`` or ``raw_frame_sets``

    **Return:**

    - ``sofs`` -- the SOF names
    """
    table = validate_sql_identifier(table, "table name")
    return {row[0] for row in cursor.execute(f"SELECT DISTINCT sof FROM {table} WHERE recipe = ?", (JOIN_RECIPE,))}  # noqa: S608


def _listed_by_other_sessions(cursor: sqlite3.Cursor, sofMapTable: str, sofs: set[str]) -> set[str]:
    """*find the SOFs that the SOF map of another session lists*

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database
    - ``sofMapTable`` -- the table of this session, which is not searched
    - ``sofs`` -- the SOF names to look for

    **Return:**

    - ``listed`` -- the names that another session lists
    """
    listed: set[str] = set()
    for table in _other_session_tables(cursor, sofMapTable):
        for sof in sofs:
            if cursor.execute(f"SELECT 1 FROM {table} WHERE sof = ? LIMIT 1", (sof,)).fetchone():  # noqa: S608
                listed.add(sof)
    return listed


def write_join_plans(conn: sqlite3.Connection, plans: list[join_plan], sofMapTable: str, recipeOrder: int) -> list[str]:
    """*write the join SOFs into the session's SOF map and the shared product and set tables, in one transaction*

    ``product_frames`` and ``raw_frame_sets`` are shared by every session. The session's SOF map holds nothing but the
    lines of the SOFs it wants, rewritten at every build, as the merged spectra they list can move. A join SOF that
    this session lists and no longer wants is set incomplete, unless another session lists it too. A join SOF no
    session of this build touches is left alone. A SOF of this session with a row in one table and not the other is a
    broken write: its rows are deleted and written again, unless it is no longer wanted and another session lists it.
    Another session's broken rows are not touched.
    A failure rolls back every change.

    **Key Arguments:**

    - ``conn`` -- the workspace database connection
    - ``plans`` -- the join SOFs this session wants
    - ``sofMapTable`` -- the name of the session's ``sof_map_<id>`` table
    - ``recipeOrder`` -- the ``recipe_order`` of the join recipe: after every recipe of the SOF map

    **Return:**

    - ``rewritten`` -- the names of the join SOFs of this session, whose SOF files the caller deletes and writes again
      from the SOF map once this has committed
    """
    sofMapTable = validate_sql_identifier(sofMapTable, "sof map table name")
    wanted = {plan.sof for plan in plans}
    with write_transaction(conn):
        cursor = conn.cursor()
        inProducts = _join_sofs_in(cursor, "product_frames")
        inSets = _join_sofs_in(cursor, "raw_frame_sets")
        listed = {
            row[0]
            for row in cursor.execute(
                f"SELECT DISTINCT sof FROM {sofMapTable} WHERE sof IN "  # noqa: S608
                "(SELECT sof FROM product_frames WHERE recipe = ? "
                "UNION SELECT sof FROM raw_frame_sets WHERE recipe = ?)",
                (JOIN_RECIPE, JOIN_RECIPE),
            )
        }
        broken = (inProducts ^ inSets) & (listed | wanted)
        abandoned = broken - wanted
        broken -= _listed_by_other_sessions(cursor, sofMapTable, abandoned)
        for table in ("product_frames", "raw_frame_sets"):
            cursor.executemany(
                f"DELETE FROM {table} WHERE recipe = ? AND sof = ?",  # noqa: S608
                [(JOIN_RECIPE, sof) for sof in sorted(broken)],
            )
        known = inProducts & inSets
        dropped = (listed - wanted) & known
        retired = dropped - _listed_by_other_sessions(cursor, sofMapTable, dropped)
        for table in ("product_frames", "raw_frame_sets"):
            cursor.executemany(
                f"UPDATE {table} SET complete = 0 WHERE recipe = ? AND sof = ?",  # noqa: S608
                [(JOIN_RECIPE, sof) for sof in sorted(retired)],
            )
        cursor.executemany(f"DELETE FROM {sofMapTable} WHERE sof = ?", [(sof,) for sof in sorted(listed | wanted)])  # noqa: S608
        for plan in plans:
            productRow = _join_product_row(cursor, plan, recipeOrder)
            _write_row(cursor, "product_frames", productRow, plan.sof in known)
            _write_row(cursor, "raw_frame_sets", _join_set_row(cursor, plan, productRow), plan.sof in known)
            for arm in plan.arms:
                cursor.execute(
                    f"INSERT INTO {sofMapTable} (file, tag, sof, filepath, complete) VALUES (?, ?, ?, ?, 1)",  # noqa: S608
                    (os.path.basename(arm.filepath), arm.tag, plan.sof, arm.filepath),
                )
        cursor.close()
    return sorted(listed | wanted)


def join_recipe_order(conn: sqlite3.Connection, mapLength: int) -> int:
    """*the ``recipe_order`` of the join recipe: after the SOF map's last recipe and every set already written*

    A plain ``prep`` keeps the ``recipe_order`` of the ``raw_frame_sets`` rows it wrote before. A workspace prepared
    with a longer SOF map (before DY-2729 removed the offset standard entries) holds science sets numbered at or above
    the current map length, and the reducer runs the sets in ``recipe_order``. The join takes one more than the
    highest number of a set that is not a join set when that is higher than the map length.

    **Key Arguments:**

    - ``conn`` -- the workspace database connection
    - ``mapLength`` -- the number of entries of the instrument's SOF map

    **Return:**

    - ``recipeOrder`` -- the ``recipe_order`` of the join recipe
    """
    (highest,) = conn.execute(
        "SELECT MAX(recipe_order) FROM raw_frame_sets WHERE recipe != ?", (JOIN_RECIPE,)
    ).fetchone()
    if highest is None:
        return mapLength
    return max(mapLength, int(highest) + 1)


def build_join_sofs(
    conn: sqlite3.Connection,
    log: logging.Logger,
    sofMapTable: str,
    recipeOrder: int,
    supersededFilepaths: frozenset[str] = frozenset(),
) -> list[str]:
    """*plan and write the ``soxs-join`` SOFs of the session, and log what the pairing found*

    **Key Arguments:**

    - ``conn`` -- the workspace database connection
    - ``log`` -- logger. A spectrum that cannot be paired is logged as a warning
    - ``sofMapTable`` -- the name of the session's ``sof_map_<id>`` table
    - ``recipeOrder`` -- the ``recipe_order`` of the join recipe
    - ``supersededFilepaths`` -- the ``filepath`` of every product row the session never writes, which no join SOF
      lists. Default: none

    **Return:**

    - ``rewritten`` -- the names of the join SOF files the caller deletes before the SOF files are written again

    **Usage:**

    ```python
    rewritten = build_join_sofs(conn, log, "sof_map_base", 15)
    ```
    """
    log.debug("starting the ``build_join_sofs`` function")
    arms, readWarnings = read_science_arms(conn, sofMapTable, supersededFilepaths)
    existingNames, reservedNames = read_known_names(conn, sofMapTable)
    plans, planWarnings = plan_join_sofs(arms, existingNames, reservedNames)
    for warning in [*readWarnings, *planWarnings]:
        log.warning(warning)
    rewritten = write_join_plans(conn, plans, sofMapTable, recipeOrder)
    log.debug("completed the ``build_join_sofs`` function")
    return rewritten
