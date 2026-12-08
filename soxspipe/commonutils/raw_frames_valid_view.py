"""
*the `raw_frames_valid` view of the workspace database*

`raw_frames_valid` lists the raw frames that `prep` may group into SOF files. A SOXS frame is valid when its template
is complete: the workspace holds every exposure the template declares (`ESO TPL NEXP`), with the exceptions that the
view spells out. An X-Shooter frame needs no complete template, because `ESO TPL NEXP` of an X-Shooter template counts
the exposures of every arm, so the frames of one arm never reach it, and an archive download often holds only part of
a template. `prep` groups X-Shooter frames by setup and night and skips a group that is below the minimum frame count
of its SOF map entry (`minimum frames`).

The view is defined here once. The packaged template `soxspipe/resources/soxspipe.db` holds it, and `soxspipe prep`
replaces the view of a workspace made from an older template.

This module imports only the instrument identifier module, so any module can import it without creating an import
cycle.

Author
: David Young

Date Created
: December 8, 2026
"""

from __future__ import annotations

import sqlite3

from soxspipe.commonutils.instrument_identifier import XSH_INSTRUMENT, header_values

VIEW_NAME = "raw_frames_valid"

# THE `INSTRUME` VALUES (UPPER CASE) OF THE FRAMES THAT NEED NO COMPLETE TEMPLATE. ANY OTHER VALUE FOLLOWS THE SOXS RULE
XSH_HEADER_VALUES = header_values(XSH_INSTRUMENT)

# THE SOXS FRAMES OF THE TEMPLATES ARE VALID WHEN THEY ARE COMPLETE; THE STARE, NODDING AND OFFSET EXCEPTIONS ARE OLDER
# THAN DY-2671 AND UNCHANGED
_SOXS_COMPLETENESS_RULE = (
    '(("eso dpr tech"  like "%STARE%") or (set_size = "eso tpl nexp") or ("eso dpr type" not like "%DARK%" '
    'and "eso dpr type" not like "%BIAS%" and set_size = "eso tpl nexp"/2) or ("eso dpr tech"  like "%NOD%" '
    'and set_size % 2 = 0) or ("eso dpr tech"  like "%OFFSET%" and set_size % 2 = 0))'
)


_VIEW_NAME_MARK = "<view name>"
_XSH_VALUES_MARK = "<xsh values>"
_SOXS_RULE_MARK = "<soxs rule>"
_VIEW_TEMPLATE = """CREATE VIEW <view name> as SELECT
	*
FROM
	raw_frames
WHERE
	"ignore" = 0 and simulation = 0
	and  (UPPER(TRIM(instrume)) in (<xsh values>) or <soxs rule>)
	and file not in ("SOXS.2026-01-11T02:55:15.959.fits","SOXS.2026-01-11T03:00:49.770.fits")
	order by "eso tpl start", "eso tpl expno" asc"""


def raw_frames_valid_sql() -> str:
    """*the `CREATE VIEW` statement of `raw_frames_valid`*

    **Return:**

    - ``statement`` -- the statement, which is also the text the packaged template stores for the view

    **Usage:**

    ```python
    cursor.execute(raw_frames_valid_sql())
    ```
    """
    xshValues = ",".join(f"'{value}'" for value in XSH_HEADER_VALUES)
    return (
        _VIEW_TEMPLATE.replace(_XSH_VALUES_MARK, xshValues)
        .replace(_VIEW_NAME_MARK, VIEW_NAME)
        .replace(_SOXS_RULE_MARK, _SOXS_COMPLETENESS_RULE)
    )


def ensure_raw_frames_valid_view(cursor: sqlite3.Cursor) -> None:
    """*make the `raw_frames_valid` view of a workspace database the current one*

    A view that is already current is left as it is. An older one is dropped and created again, so a workspace made
    from an older template needs no rebuild.

    **Key Arguments:**

    - ``cursor`` -- a cursor on the workspace database, which has a `raw_frames` table

    **Usage:**

    ```python
    ensure_raw_frames_valid_view(conn.cursor())
    ```
    """
    stored = cursor.execute("SELECT sql FROM sqlite_master WHERE type = 'view' AND name = ?", (VIEW_NAME,)).fetchone()
    current = raw_frames_valid_sql()
    if stored is not None and stored[0] == current:
        return
    cursor.execute(f"DROP VIEW IF EXISTS {VIEW_NAME}")
    cursor.execute(current)
