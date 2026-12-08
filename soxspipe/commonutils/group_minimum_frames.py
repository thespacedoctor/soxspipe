"""
*the fewest frames a group of raw frames needs to become a SOF*

A SOXS mbias or mdark group must hold every exposure of its template (`ESO TPL NEXP`), and a SOXS mflat group at least
5 frames. `ESO TPL NEXP` of an X-Shooter template counts the frames of every arm, and archive downloads often hold part
of a template, so an X-Shooter group needs only the `minimum frames` of its SOF map entry (`xsh_sof_map.yaml`). An
entry with no such key has no minimum.

The X-Shooter entries that stack frames (mbias, mdark and mflat) also group by setup and night: the observation block
and the template size (`SETUP_AND_NIGHT_LOOSE_KEYS`) do not split their groups, so partial templates of one setup and
night make one group.

Author
: David Young

Date Created
: December 9, 2026
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils.instrument_identifier import SOXS_INSTRUMENT

if TYPE_CHECKING:
    import logging

    import pandas as pd

# THE SOF MAP KEY THAT HOLDS THE FEWEST FRAMES OF AN X-SHOOTER GROUP
MINIMUM_FRAMES_KEY = "minimum frames"
# THE FEWEST FLATS OF A SOXS GROUP; THE SOXS MAP HAS NO `minimum frames` KEY
SOXS_MIN_FLATS = 5
# THE GROUPING KEYS THAT DO NOT SPLIT AN X-SHOOTER GROUP OF STACKED CALIBRATION FRAMES. THE GROUP KEEPS THE FIRST VALUE
SETUP_AND_NIGHT_LOOSE_KEYS = ("eso obs id", "eso tpl nexp")


def entry_minimum_frames(name: str, entry: dict[str, Any]) -> int | None:
    """*read and check the `minimum frames` of a SOF map entry*

    **Key Arguments:**

    - ``name`` -- the name of the SOF map entry, for the error message
    - ``entry`` -- the SOF map entry

    **Return:**

    - ``minFrames`` -- the minimum, or ``None`` for an entry that has no `minimum frames` key

    **Usage:**

    ```python
    minFrames = entry_minimum_frames("bias_frame", {"recipe": "mbias", "minimum frames": 3})
    ```

    Raises ``ValueError`` when the value is not a positive whole number.
    """
    if MINIMUM_FRAMES_KEY not in entry:
        return None
    value = entry[MINIMUM_FRAMES_KEY]
    if isinstance(value, bool) or not isinstance(value, int) or value < 1:
        raise ValueError(
            f"the `{MINIMUM_FRAMES_KEY}` of the SOF map entry `{name}` must be a positive whole number, not {value!r}"
        )
    return value


def loose_keys(instrument: str, minFrames: int | None) -> tuple[str, ...]:
    """*name the grouping keys that do not split the groups of a SOF map entry*

    An X-Shooter entry with a minimum frame count (mbias, mdark and mflat) groups by setup and night. Every other
    entry, and every SOXS entry, groups by all the keys.

    **Key Arguments:**

    - ``instrument`` -- the instrument identifier, `soxs` or `xsh`
    - ``minFrames`` -- the `minimum frames` of the SOF map entry, or ``None`` for an entry that has none

    **Return:**

    - ``keys`` -- the `raw_frames` columns that are not grouping keys, empty for the entries that use all the keys
    """
    if instrument == SOXS_INSTRUMENT or minFrames is None:
        return ()
    return SETUP_AND_NIGHT_LOOSE_KEYS


@dataclass(frozen=True)
class SetupAndNightFrames:
    """*the frame types that group by setup and night: the (types, techniques) of the entries with loose keys*

    ``entries`` holds the `eso dpr type` values and the `eso dpr tech` values of each such SOF map entry. A
    technique of ``None`` means any technique. ``keys`` are the grouping keys these frames do not split on.
    """

    entries: tuple[tuple[frozenset[str], frozenset[str] | None], ...] = ()
    keys: tuple[str, ...] = SETUP_AND_NIGHT_LOOSE_KEYS

    def sql_condition(self, alias: str) -> tuple[str, list[str]]:
        """*build the `where` condition that selects these frames from a table, and its bound values*

        **Key Arguments:**

        - ``alias`` -- the table alias of the `raw_frames` rows, a plain SQL identifier

        **Return:**

        - ``sqlClause`` -- the parenthesised condition, `0` when there are no such frames
        - ``sqlParams`` -- the values to bind against ``sqlClause``
        """
        if not alias.isidentifier():
            raise ValueError(f"not a table alias: {alias!r}")
        clauses: list[str] = []
        params: list[str] = []
        for types, techs in self.entries:
            # ONLY LITERAL ? PLACEHOLDERS ARE INTERPOLATED; ALL VALUES ARE BOUND
            clause = f"{alias}.`eso dpr type` IN ({', '.join('?' for _ in types)})"
            params.extend(sorted(types))
            if techs is not None:
                clause += f" AND COALESCE({alias}.`eso dpr tech`, '--') IN ({', '.join('?' for _ in techs)})"
                params.extend(sorted(techs))
            clauses.append(f"({clause})")
        return (f"({' OR '.join(clauses)})" if clauses else "0"), params

    def mask(self, frames: pd.DataFrame) -> pd.Series:
        """*flag the rows of ``frames`` that are these frames*

        **Key Arguments:**

        - ``frames`` -- `raw_frames` rows, with the `eso dpr type` and `eso dpr tech` columns

        **Return:**

        - ``isLoose`` -- a boolean series, one flag for each row
        """
        import pandas as pd

        isLoose = pd.Series(False, index=frames.index)
        for types, techs in self.entries:
            matches = frames["eso dpr type"].isin(types)
            if techs is not None:
                matches = matches & frames["eso dpr tech"].fillna("--").isin(techs)
            isLoose = isLoose | matches
        return isLoose


def setup_and_night_frames(sofMapLookup: Mapping[str, Mapping[str, Any]], instrument: str) -> SetupAndNightFrames:
    """*list the frame types of a SOF map that group by setup and night*

    **Key Arguments:**

    - ``sofMapLookup`` -- the instrument's SOF map, entry name to entry
    - ``instrument`` -- the instrument identifier, `soxs` or `xsh`

    **Return:**

    - ``frames`` -- the entries that `loose_keys` gives loose keys. It holds none for SOXS

    **Usage:**

    ```python
    frames = setup_and_night_frames(self.sofMapLookup, self.instrument)
    ```
    """
    entries = []
    for name, entry in sofMapLookup.items():
        if not loose_keys(instrument, entry_minimum_frames(name, dict(entry))):
            continue
        techs = entry.get("eso dpr tech")
        entries.append((frozenset(entry["eso dpr type"]), frozenset(techs) if techs else None))
    return SetupAndNightFrames(tuple(entries))


def drop_small_groups(
    rawGroups: pd.DataFrame,
    instrument: str,
    log: logging.Logger,
    minFrames: int | None,
    loggedSkips: set[tuple[str, int]] | None = None,
) -> pd.DataFrame:
    """*drop the groups that have too few frames to become a SOF*

    Each X-Shooter group that is dropped is logged as a warning with its SOF name, which names its setup and night,
    and its count.

    **Key Arguments:**

    - ``rawGroups`` -- the grouped raw frames, with the `recipe`, `counts` and `sof` columns (and `eso tpl nexp` for
      SOXS)
    - ``instrument`` -- the instrument identifier, `soxs` or `xsh`
    - ``log`` -- the logger for the warnings
    - ``minFrames`` -- the `minimum frames` of the SOF map entry, or ``None`` for an entry that has none (every group
      is kept). It is not read for SOXS
    - ``loggedSkips`` -- the (SOF name, count) pairs already warned about. Pass the same set on each call of one
      session and a group is warned about once. The set is added to. Without it every call warns

    **Return:**

    - ``rawGroups`` -- the groups that are kept, as a new dataframe

    **Usage:**

    ```python
    rawGroups = drop_small_groups(rawGroups, "xsh", log, 3, loggedSkips)
    ```
    """
    if instrument == SOXS_INSTRUMENT:
        mask = (rawGroups["recipe"].isin(("mbias", "mdark"))) & (rawGroups["counts"] < rawGroups["eso tpl nexp"])
        mask = mask | ((rawGroups["recipe"] == "mflat") & (rawGroups["counts"] < SOXS_MIN_FLATS))
        return rawGroups.loc[~mask]

    if minFrames is None:
        return rawGroups
    mask = rawGroups["counts"] < minFrames
    for _, group in rawGroups.loc[mask].iterrows():
        skip = (group["sof"], int(group["counts"]))
        if loggedSkips is not None:
            if skip in loggedSkips:
                continue
            loggedSkips.add(skip)
        noun = "frame" if group["counts"] == 1 else "frames"
        log.warning(
            f"skipped the {group['recipe']} group `{group['sof']}`: it has {group['counts']} {noun}, below the "
            f"minimum of {minFrames} for an X-Shooter {group['recipe']} set"
        )
    return rawGroups.loc[~mask]
