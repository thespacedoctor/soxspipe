"""*flag the offset-mode standard-star frames to ignore: SOXS and X-Shooter take no offset standards (DY-2729)*

Neither instrument observes a flux or telluric standard in offset mode (DY-2500), so no SOF map routes these frames and
no recipe reduces them. `prep` flags them in the `raw_frames` table, which `raw_frames_valid` filters on, so they form
no set and do not sit unprocessed with no report. The SKY frames of their template runs then match no run with a frame
of a reduced type, so they join no SOF either.
"""

from __future__ import annotations

import sqlite3
from typing import Any

from soxspipe.commonutils.offset_frames import OFFSET_TECHNIQUES

# THE DPR TYPES OF A STANDARD-STAR FRAME, AS THE NOD AND STARE ENTRIES OF THE SOF MAPS LIST THEM
OFFSET_STANDARD_DPR_TYPES = ("STD,FLUX", "STD", "STD,TELLURIC", "STD,SKY")

OFFSET_STANDARD_REASON = (
    "offset-mode standard frames are not reduced, because SOXS and X-Shooter take no offset standards "
    "(DY-2500, DY-2729)"
)


def reject_offset_standard_frames(conn: sqlite3.Connection, log: Any) -> int:
    """*flag the offset-mode standard-star frames to ignore, and log how many were newly flagged*

    A frame is an offset-mode standard when its `eso dpr type` is one of `OFFSET_STANDARD_DPR_TYPES` and its
    `eso dpr tech` is one of the offset techniques. Only frames not yet ignored are counted, so a later `prep` logs
    only the frames it adds.

    **Key Arguments:**

    - ``conn`` -- the connection to the workspace database
    - ``log`` -- the logger

    **Return:**

    - ``count`` -- the number of frames newly flagged

    **Usage:**

    ```python
    from soxspipe.commonutils.offset_standard_frames import reject_offset_standard_frames
    reject_offset_standard_frames(conn, log)
    ```
    """
    typePlaceholders = ", ".join("?" for _ in OFFSET_STANDARD_DPR_TYPES)
    techPlaceholders = ", ".join("?" for _ in OFFSET_TECHNIQUES)
    # ONLY LITERAL ? PLACEHOLDERS ARE INTERPOLATED; ALL VALUES ARE BOUND
    sqlQuery = (
        "UPDATE raw_frames SET ignore = 1 WHERE IFNULL(ignore, 0) = 0 "  # noqa: S608
        f"AND `eso dpr type` IN ({typePlaceholders}) AND `eso dpr tech` IN ({techPlaceholders})"
    )
    cursor = conn.execute(sqlQuery, (*OFFSET_STANDARD_DPR_TYPES, *OFFSET_TECHNIQUES))
    count = cursor.rowcount
    conn.commit()

    if count:
        log.info(f"ignored {count} offset-mode standard frames: {OFFSET_STANDARD_REASON}")
    return count
