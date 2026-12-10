"""
*the frame types of a SOF map entry that `prep` groups into one set*

The X-Shooter UVB master flat stitches the flats of the two UVB lamps: the D2 lamp (`LAMP,DFLAT`) and the QTH lamp
(`LAMP,QFLAT`). One calibration template takes them one after the other, each lamp with its own exposure time, so
`prep` would otherwise split them into one SOF for each lamp, and the recipe stops on either SOF (DY-2704).

On the UVB arm these types are grouped as one set of the same setup and night: the frame type, lamp, exposure time,
object name and template do not split the set, and neither do the sets a workspace already holds for them. The
frames of the other arms, and every SOXS frame, are grouped as before, one type at a time.

- A merged set takes the values of its earliest frame for the keys that do not split it, so its SOF name carries
  the exposure time of its earliest frame, and its lamp names in the order of their first frames
  (`UVB_Low_D2_UVB_High` when the D2 flats came first).
- A merged set is written only when it holds every type of the merge, each with at least the `minimum frames` of
  its SOF map entry (1 for an entry without one). Any other merged set is dropped with a warning, so its frames stay
  ungrouped until the missing lamp arrives.
- A SOF of one session that holds only some of the types of a merge (a workspace prepared before DY-2704 holds one
  for each UVB lamp) is reset when the session is regrouped, and its `product_frames` rows are deleted, so its
  frames regroup as one set with a name of its own.

Author
: David Young

Date Created
: December 10, 2026
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from typing import TYPE_CHECKING

from soxspipe.commonutils.instrument_identifier import XSH_INSTRUMENT
from soxspipe.commonutils.sql_identifiers import validate_sql_identifier

if TYPE_CHECKING:
    import logging
    import sqlite3

    import pandas as pd


@dataclass(frozen=True)
class MergedTypes:
    """*frame types that one SOF map entry groups into one set on some arms*

    **Key Arguments:**

    - ``types`` -- the `eso dpr type` values of the set
    - ``arms`` -- the arms whose frames of these types are merged; the frames of other arms are grouped one type at
      a time
    """

    types: tuple[str, ...]
    arms: tuple[str, ...]


# THE FRAME TYPES OF EACH INSTRUMENT THAT ONE SOF MAP ENTRY GROUPS AS ONE SET
MERGED_FRAME_TYPES = {
    XSH_INSTRUMENT: (MergedTypes(types=("LAMP,DFLAT", "LAMP,QFLAT"), arms=("UVB",)),),
}
# THE GROUPING KEYS THAT DIFFER BETWEEN THE FRAME TYPES OF ONE MERGED SET, SO THEY DO NOT SPLIT IT
MERGED_TYPE_LOOSE_KEYS = ("eso dpr type", "lamp", "exptime", "object", "template", "eso tpl name")
# THE `rawGroups` COLUMN THAT HOLDS THE FRAME TYPE OF EACH FILE OF A SET, IN THE ORDER OF `filepaths`
FRAME_TYPES_COLUMN = "frame types"
# JOINS THE LAMP NAMES OF A MERGED SET INTO ITS `lamp` VALUE, WHICH NAMES THE SOF
LAMP_SEPARATOR = "_"


def type_query_sets(instrument: str, ttypes: Sequence[str]) -> list[tuple[str, ...]]:
    """*split the frame types of a SOF map entry into the sets of types that are queried together*

    **Key Arguments:**

    - ``instrument`` -- the instrument identifier, `soxs` or `xsh`
    - ``ttypes`` -- the `eso dpr type` values of the SOF map entry, in map order

    **Return:**

    - ``typeSets`` -- one tuple for each query: a merged set of types when the entry lists every type of it, in place
      of its first type, and every other type alone

    **Usage:**

    ```python
    type_query_sets("xsh", ["LAMP,FLAT", "LAMP,DFLAT", "LAMP,QFLAT"])
    # [("LAMP,FLAT",), ("LAMP,DFLAT", "LAMP,QFLAT")]
    ```
    """
    listed = set(ttypes)
    mergedByFirst = {}
    merged = set()
    for mergedTypes in MERGED_FRAME_TYPES.get(instrument, ()):
        if set(mergedTypes.types) <= listed:
            mergedByFirst[next(ttype for ttype in ttypes if ttype in mergedTypes.types)] = mergedTypes.types
            merged.update(mergedTypes.types)

    typeSets = []
    for ttype in ttypes:
        if ttype in mergedByFirst:
            typeSets.append(mergedByFirst[ttype])
        elif ttype not in merged:
            typeSets.append((ttype,))
    return typeSets


def merged_arms(instrument: str, types: Sequence[str]) -> tuple[str, ...]:
    """*the arms whose frames of ``types`` are grouped as one set*

    **Key Arguments:**

    - ``instrument`` -- the instrument identifier, `soxs` or `xsh`
    - ``types`` -- a set of types `type_query_sets` returned

    **Return:**

    - ``arms`` -- the arms of the merge whose types are exactly ``types``, empty when none is
    """
    for mergedTypes in MERGED_FRAME_TYPES.get(instrument, ()):
        if set(mergedTypes.types) == set(types):
            return mergedTypes.arms
    return ()


def joined_lamps(lamps: Iterable[str]) -> str:
    """*join the distinct lamp names of a merged set, in the order given*

    **Key Arguments:**

    - ``lamps`` -- the lamp name of each frame of the set, earliest frame first

    **Return:**

    - ``lamp`` -- the distinct names joined with `LAMP_SEPARATOR`, such as `UVB_Low_D2_UVB_High`
    """
    return LAMP_SEPARATOR.join(dict.fromkeys(lamps))


def drop_incomplete_merged_sets(
    rawGroups: pd.DataFrame,
    types: Sequence[str],
    arms: Sequence[str],
    minFrames: int | None,
    log: logging.Logger,
    loggedSkips: set[tuple[str, int]] | None = None,
) -> pd.DataFrame:
    """*drop the merged sets that lack a type, or have fewer than the minimum frames of one type*

    Each dropped set is logged as a warning with its SOF name and its frame count for each type.

    **Key Arguments:**

    - ``rawGroups`` -- the grouped raw frames, with the `eso seq arm`, `sof`, `counts` and `frame types` columns
    - ``types`` -- the types of the merge
    - ``arms`` -- the arms of the merge; sets of other arms are kept
    - ``minFrames`` -- the `minimum frames` of the SOF map entry, or ``None`` for an entry that has none (1)
    - ``log`` -- the logger for the warnings
    - ``loggedSkips`` -- the (SOF name, count) pairs already warned about, added to; without it every call warns

    **Return:**

    - ``rawGroups`` -- the sets that are kept, as a new dataframe
    """
    minimum = minFrames or 1
    keep = []
    for _, group in rawGroups.iterrows():
        if group["eso seq arm"] not in arms:
            keep.append(True)
            continue
        counts = {ttype: list(group[FRAME_TYPES_COLUMN]).count(ttype) for ttype in types}
        isComplete = all(count >= minimum for count in counts.values())
        keep.append(isComplete)
        skip = (group["sof"], int(group["counts"]))
        if isComplete or (loggedSkips is not None and skip in loggedSkips):
            continue
        if loggedSkips is not None:
            loggedSkips.add(skip)
        described = ", ".join(f"{count} {ttype}" for ttype, count in counts.items())
        log.warning(
            f"The set {group['sof']} is not written: it needs at least {minimum} frame(s) of each of "
            f"{', '.join(types)}, and has {described}"
        )
    return rawGroups.loc[keep]


def find_split_merged_sofs(connection: sqlite3.Connection, sofMapTable: str, instrument: str) -> dict:
    """*find the SOFs of one session that hold some, but not all, of the frame types of a merge*

    Only a workspace prepared before DY-2704 holds such SOFs (one for each UVB lamp), because a merged set that lacks a
    type is never written. They are regrouped as one set.

    **Key Arguments:**

    - ``connection`` -- open connection to the workspace database
    - ``sofMapTable`` -- the session's `sof_map_<id>` table (checked again by `validate_sql_identifier`)
    - ``instrument`` -- the instrument identifier, `soxs` or `xsh`

    **Return:**

    - ``splitSofs`` -- SOF name to (recipe, frozenset of the raw frame filepaths the SOF holds), as
      `late_frame_rejoin.find_rejoined_sofs` gives it
    """
    sofMapTable = validate_sql_identifier(sofMapTable, "sof map table name")
    splitSofs = {}
    for mergedTypes in MERGED_FRAME_TYPES.get(instrument, ()):
        typeMarks = ", ".join("?" for _ in mergedTypes.types)
        armMarks = ", ".join("?" for _ in mergedTypes.arms)
        # TABLE NAME CANNOT BE BOUND; CHECKED BY validate_sql_identifier ABOVE. ONLY LITERAL ? MARKS ARE INTERPOLATED
        sqlQuery = (
            "SELECT s.sof, s.filepath, r.`eso dpr type`, p.recipe "  # noqa: S608
            f"FROM (SELECT DISTINCT sof, filepath FROM {sofMapTable} WHERE sof IS NOT NULL) AS s "
            "JOIN raw_frames AS r ON r.filepath = s.filepath "
            "JOIN (SELECT sof, MIN(recipe) AS recipe FROM product_frames GROUP BY sof) AS p ON p.sof = s.sof "
            f"WHERE r.`eso dpr type` IN ({typeMarks}) AND r.`eso seq arm` IN ({armMarks})"
        )
        rows = connection.execute(sqlQuery, (*mergedTypes.types, *mergedTypes.arms)).fetchall()
        typesBySof: dict[str, set[str]] = {}
        claims: dict[str, tuple[str, set[str]]] = {}
        for sof, filepath, dprType, recipe in rows:
            typesBySof.setdefault(sof, set()).add(dprType)
            claims.setdefault(sof, (recipe, set()))[1].add(filepath)
        for sof, types in sorted(typesBySof.items()):
            if types != set(mergedTypes.types):
                recipe, members = claims[sof]
                splitSofs[sof] = (recipe, frozenset(members))
    return splitSofs


def delete_product_rows(connection: sqlite3.Connection, sofs: Iterable[str]) -> None:
    """*delete the `product_frames` rows of ``sofs``, whose sets no longer exist*

    **Key Arguments:**

    - ``connection`` -- open connection to the workspace database
    - ``sofs`` -- the SOF names
    """
    for sof in sorted(sofs):
        connection.execute("DELETE FROM product_frames WHERE sof = ?;", (sof,))
