#!/usr/bin/env python
"""
*The ``product_frames`` row of a join SOF, and the single-arm products that a joined product retires*

The data organiser plans a join SOF with a placeholder file name, because it cannot know before the run whether the
product is joined or single-arm. ``set_product_row`` gives the row the real Phase 3 name. When a joined product is
written for an observation that earlier got a single-arm product, the organiser has retired the single-arm join SOF
(``complete`` is 0), and ``remove_orphan_products`` deletes that product, its ancillary files and its rows. A retired
row is only followed when its file is a ``_ph3`` product whose ``PROVi`` frames are all frames of the new product, so a
product of another observation is never deleted.

Author
: David Young

Date Created
: December 1, 2026
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import TYPE_CHECKING

from soxspipe.commonutils.join_sofs import JOIN_RECIPE
from soxspipe.commonutils.joined_keywords import indexed_values
from soxspipe.commonutils.on_target_frames import PROVENANCE_PATTERN
from soxspipe.commonutils.spectrum_names import PHASE3_STEM_SUFFIX, ancillary_file_names
from soxspipe.commonutils.workspace_paths import path_under_root

if TYPE_CHECKING:
    import sqlite3
    from collections.abc import Collection

PHASE3_SUFFIX = f"{PHASE3_STEM_SUFFIX}.fits"


def set_product_row(conn: sqlite3.Connection, sof: str, fileName: str) -> None:
    """*give the ``product_frames`` row of a join SOF the file name of its Phase 3 product*

    The row keeps its folder: only the file name of ``file`` and ``filepath`` changes.

    **Key Arguments:**

    - ``conn`` -- a connection to the workspace database
    - ``sof`` -- the name of the join SOF, with ``.sof``
    - ``fileName`` -- the file name of the Phase 3 product

    **Usage:**

    ```python
    set_product_row(conn, f"{self.sofName}.sof", path.name)
    ```
    """
    row = conn.execute(
        "SELECT filepath FROM product_frames WHERE recipe = ? AND sof = ?", (JOIN_RECIPE, sof)
    ).fetchone()
    if row is None:
        return
    filepath = f"{os.path.dirname(row[0])}/{fileName}"
    with conn:
        conn.execute(
            "UPDATE product_frames SET file = ?, filepath = ? WHERE recipe = ? AND sof = ?",
            (fileName, filepath, JOIN_RECIPE, sof),
        )


def _frames_of(path: Path) -> set[str]:
    """*the* ``PROVi`` *frames of a product, an empty set when the file cannot be read*"""
    from astropy.io import fits

    try:
        return set(indexed_values(fits.getheader(path, 0), PROVENANCE_PATTERN))
    except (OSError, ValueError):
        return set()


def _retired_phase3_rows(conn: sqlite3.Connection, keepName: str) -> list[tuple[str, str, str]]:
    """*the retired join rows (``complete`` 0) whose file is a ``_ph3`` product other than* ``keepName``"""
    rows = conn.execute(
        "SELECT sof, file, filepath FROM product_frames WHERE recipe = ? AND complete = 0 AND file LIKE ?",
        (JOIN_RECIPE, f"%{PHASE3_SUFFIX}"),
    ).fetchall()
    return [row for row in rows if row[1] != keepName]


def remove_orphan_products(
    conn: sqlite3.Connection | None,
    rootDir: str,
    session: str | None,
    keepName: str,
    frames: Collection[str],
) -> list[str]:
    """*delete the single-arm products that a new joined product retires*

    **Key Arguments:**

    - ``conn`` -- a connection to the workspace database, or *None* to delete nothing
    - ``rootDir`` -- the workspace root, which the ``filepath`` of a row belongs to
    - ``session`` -- the name of the session whose ``reduced`` folder holds the products, or *None*
    - ``keepName`` -- the file name of the new product, which is never deleted
    - ``frames`` -- the ``PROVi`` frames of the new product. A retired product is deleted only when all its own
      frames are among them

    **Return:**

    - ``removed`` -- the file names of the deleted ``_ph3`` products

    **Usage:**

    ```python
    removed = remove_orphan_products(conn, self.workspaceRootPath, self.currentSession, path.name, frames)
    ```
    """
    if conn is None:
        return []
    removed: list[str] = []
    for sof, file, filepath in _retired_phase3_rows(conn, keepName):
        if session:
            filepath = filepath.replace("./reduced", f"./sessions/{session}/reduced")
        path = Path(path_under_root(filepath, rootDir))
        orphanFrames = _frames_of(path) if path.is_file() else set()
        if not orphanFrames or not orphanFrames <= set(frames):
            continue
        names = ancillary_file_names(path.stem, os.listdir(path.parent))
        for name in (path.name, *names):
            (path.parent / name).unlink(missing_ok=True)
        with conn:
            conn.execute("DELETE FROM product_frames WHERE recipe = ? AND sof = ?", (JOIN_RECIPE, sof))
            conn.executemany("DELETE FROM product_frames WHERE file = ?", [(name,) for name in names])
        removed.append(file)
    return removed
