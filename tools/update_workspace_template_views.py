#!/usr/bin/env python
"""Add the per-arm raw and product views to the packaged workspace database template (DY-2669).

The views come from `soxspipe.commonutils.workspace_arm_views`, the same definition that `soxspipe prep` uses to bring
an existing workspace up to date. Run this after you add a view to that definition, from the repository root:

    python tools/update_workspace_template_views.py

A view that the template already has is left as it is, so the run only adds. Change a view that exists by dropping it
in the template first.
"""

from __future__ import annotations

import sqlite3
from contextlib import closing
from pathlib import Path

from soxspipe.commonutils.workspace_arm_views import ensure_arm_views

TEMPLATE_DB = Path(__file__).resolve().parent.parent / "soxspipe" / "resources" / "soxspipe.db"


def main() -> None:
    with closing(sqlite3.connect(TEMPLATE_DB)) as connection:
        before = connection.execute("SELECT count(*) FROM sqlite_master WHERE type = 'view'").fetchone()[0]
        with closing(connection.cursor()) as cursor:
            ensure_arm_views(cursor)
        connection.commit()
        after = connection.execute("SELECT count(*) FROM sqlite_master WHERE type = 'view'").fetchone()[0]
    print(f"{TEMPLATE_DB.name}: {before} views before, {after} after")


if __name__ == "__main__":
    main()
