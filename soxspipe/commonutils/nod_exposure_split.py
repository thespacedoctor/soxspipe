"""
*warn about the nodding templates that `prep` splits into several SOFs because their exposure times differ*

Exposure time is a grouping key, so the A and B frames of a template go to separate SOFs when they have different
exposure times. Nod mode cannot pair frames of different SOFs, so the user must reduce these SOFs in stare mode
(DY-2702).

Author
: David Young

Date Created
: December 18, 2026
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING

from soxspipe.commonutils.nod_frames import STARE_MODE_HINT

if TYPE_CHECKING:
    import logging

    import pandas as pd

NODDING_TECHNIQUE = "ECHELLE,SLIT,NODDING"
# THE COLUMNS THAT IDENTIFY ONE RUN OF A TEMPLATE. ITS FRAMES OF EVERY ARM SHARE THEM
TEMPLATE_KEYS = ["eso tpl name", "eso tpl start", "eso obs id", "object"]
# THE TEXT `prep` PUTS IN A MISSING CARD
MISSING_VALUE = "--"
MISSING_EXPTIME = -99.99


def warn_of_split_nod_templates(
    rawFrames: pd.DataFrame, groupingKeys: Sequence[str], log: logging.Logger, loggedWarnings: set[str]
) -> None:
    """*log one warning for each nodding template that the exposure time splits into several SOFs*

    Only frames that share every other grouping key are compared, so the arms of a template can have different
    exposure times. A frame with no template start or no exposure time is left out.

    **Key Arguments:**

    - ``rawFrames`` -- the raw frames that were grouped, in observation order
    - ``groupingKeys`` -- the columns the frames were grouped by, `exptime` included
    - ``log`` -- the logger for the warnings
    - ``loggedWarnings`` -- the warnings already logged. Pass the same set on each call of one session and a template
      is warned about once. The set is added to

    **Usage:**

    ```python
    warn_of_split_nod_templates(rawFrames, groupingKeys, self.log, self.loggedNodSplits)
    ```
    """
    if not len(rawFrames.index):
        return
    isNod = (
        (rawFrames["eso dpr tech"] == NODDING_TECHNIQUE)
        & (rawFrames["eso tpl start"] != MISSING_VALUE)
        & rawFrames["eso tpl start"].notna()
        & (rawFrames["exptime"] != MISSING_EXPTIME)
        & rawFrames["exptime"].notna()
    )
    otherKeys = [key for key in groupingKeys if key != "exptime" and key not in TEMPLATE_KEYS]

    for (name, start, _, objectName), template in rawFrames.loc[isNod].groupby(TEMPLATE_KEYS, sort=False, dropna=False):
        splits: dict[str, list[float]] = {}
        for _, setup in template.groupby(otherKeys, sort=False, dropna=False):
            exptimes = setup["exptime"].unique()
            if len(exptimes) > 1:
                known = splits.setdefault(setup["eso seq arm"].iloc[0], [])
                known.extend(exptime for exptime in exptimes if exptime not in known)
        if not splits:
            continue
        found = "; ".join(
            f"{arm}: " + ", ".join(f"{exptime:.10g} s" for exptime in exptimes) for arm, exptimes in splits.items()
        )
        warning = (
            f"the frames of the nodding template `{name}` of `{objectName}`, started {start}, have different exposure "
            f"times ({found}), so they are in one SOF for each exposure time. Nod mode cannot pair A and B frames "
            f"that are in different SOFs. Reduce these SOFs in {STARE_MODE_HINT}."
        )
        if warning in loggedWarnings:
            continue
        loggedWarnings.add(warning)
        log.warning(warning)
