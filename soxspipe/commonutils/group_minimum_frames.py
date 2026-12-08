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
