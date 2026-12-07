#!/usr/bin/env python
"""Add the per-arm raw and product views to the packaged workspace database template (DY-2669).

The views come from `soxspipe.commonutils.workspace_arm_views`, the same definition that `soxspipe prep` uses to bring
an existing workspace up to date. Run this after you add a view to that definition:

    python tools/update_workspace_template_views.py

The script imports `soxspipe` from the repository that holds it, whatever the current directory is, and stops if it
finds another copy. A view that the template already has is left as it is, so the run only adds. To change a view
that exists, drop it in the template first.
"""

from __future__ import annotations

import sqlite3
import sys
from contextlib import closing
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
TEMPLATE_DB = REPO_ROOT / "soxspipe" / "resources" / "soxspipe.db"


def main() -> None:
    """*add the missing raw and product views of every arm to the packaged template database*

    **Raises:**

    - ``FileNotFoundError`` -- when the template database is not at its place in the repository
    - ``RuntimeError`` -- when `soxspipe` is imported from outside the repository that holds this script

    **Usage:**

        python tools/update_workspace_template_views.py
    """
    # PUT THIS REPOSITORY FIRST, SO `soxspipe` IS NOT THE COPY IN THE ENVIRONMENT OR IN ANOTHER WORKTREE
    sys.path.insert(0, str(REPO_ROOT))
    from soxspipe.commonutils import workspace_arm_views

    definitionPath = Path(workspace_arm_views.__file__).resolve()
    if REPO_ROOT not in definitionPath.parents:
        raise RuntimeError(f"the view definition came from `{definitionPath}`, not from `{REPO_ROOT}`")
    if not TEMPLATE_DB.is_file():
        raise FileNotFoundError(f"there is no template database at `{TEMPLATE_DB}`")

    with closing(sqlite3.connect(TEMPLATE_DB)) as connection:
        countSql = "SELECT count(*) FROM sqlite_master WHERE type = 'view'"
        before = connection.execute(countSql).fetchone()[0]
        with closing(connection.cursor()) as cursor:
            workspace_arm_views.ensure_arm_views(cursor)
        connection.commit()
        after = connection.execute(countSql).fetchone()[0]
    print(f"{TEMPLATE_DB.name}: {before} views before, {after} after")


if __name__ == "__main__":
    main()
