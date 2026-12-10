"""
*the frame types of a SOF map entry that `prep` groups into one set*

The X-Shooter UVB master flat stitches the flats of the two UVB lamps: the D2 lamp (`LAMP,DFLAT`) and the QTH lamp
(`LAMP,QFLAT`). One calibration template takes them one after the other, each lamp with its own exposure time, so
`prep` would otherwise split them into one SOF for each lamp, and the recipe stops on either SOF (DY-2704). These
types are grouped as one set of the same setup and night: the frame type, lamp, exposure time, object name and
template do not split the set. Every other type of the SOF map, and every SOXS type, is grouped alone.

Author
: David Young

Date Created
: December 10, 2026
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence

from soxspipe.commonutils.instrument_identifier import XSH_INSTRUMENT

# THE FRAME TYPES OF EACH INSTRUMENT THAT ONE SOF MAP ENTRY GROUPS AS ONE SET
MERGED_FRAME_TYPES = {
    XSH_INSTRUMENT: (("LAMP,DFLAT", "LAMP,QFLAT"),),
}
# THE GROUPING KEYS THAT DIFFER BETWEEN THE FRAME TYPES OF ONE MERGED SET, SO THEY DO NOT SPLIT IT
MERGED_TYPE_LOOSE_KEYS = ("eso dpr type", "lamp", "exptime", "object", "template", "eso tpl name")
# THE `rawGroups` COLUMN THAT HOLDS THE FRAME TYPE OF EACH FILE OF A MERGED SET, IN THE ORDER OF `filepaths`
FRAME_TYPES_COLUMN = "frame types"
# JOINS THE LAMP NAMES OF A MERGED SET INTO ITS `lamp` VALUE, WHICH NAMES THE SOF
LAMP_SEPARATOR = "_"


def type_query_sets(instrument: str, ttypes: Sequence[str]) -> list[tuple[str, ...]]:
    """*split the frame types of a SOF map entry into the sets of types that are grouped together*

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
    for typeSet in MERGED_FRAME_TYPES.get(instrument, ()):
        if set(typeSet) <= listed:
            mergedByFirst[next(ttype for ttype in ttypes if ttype in typeSet)] = typeSet
            merged.update(typeSet)

    typeSets = []
    for ttype in ttypes:
        if ttype in mergedByFirst:
            typeSets.append(mergedByFirst[ttype])
        elif ttype not in merged:
            typeSets.append((ttype,))
    return typeSets


def joined_lamps(lamps: Iterable[str]) -> str:
    """*join the distinct lamp names of a merged set, in the order given*

    **Key Arguments:**

    - ``lamps`` -- the lamp name of each frame of the set, earliest frame first

    **Return:**

    - ``lamp`` -- the distinct names joined with `LAMP_SEPARATOR`, such as `UVB_Low_D2_UVB_High`
    """
    return LAMP_SEPARATOR.join(dict.fromkeys(lamps))
