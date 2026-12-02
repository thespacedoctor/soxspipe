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
from soxspipe.commonutils.spectrum_names import PHASE3_STEM_SUFFIX, PRODUCT_CATEGORY, ancillary_file_names
from soxspipe.commonutils.workspace_paths import (
    expand_workspace_root,
    path_under_root,
    path_within,
    session_reduced_path,
)

if TYPE_CHECKING:
    import sqlite3
    from collections.abc import Collection, Sequence

PHASE3_SUFFIX = f"{PHASE3_STEM_SUFFIX}.fits"
# THE COLUMNS OF A COPIED ROW THAT THE COPY DOES NOT TAKE FROM THE ORIGINAL: ITS KEY AND THE PRODUCT IT NAMES
COPY_EXCLUDED_COLUMNS = ("uuid", "file", "filepath", "eso pro catg")


def set_product_rows(conn: sqlite3.Connection, sof: str, fileNames: Sequence[str]) -> None:
    """*give the ``product_frames`` rows of a join SOF the file names of its Phase 3 products*

    The first product takes the row the data organiser planned. Each further product (two uncalibrated arms give two
    products) gets a copy of that row with its own ``file`` and ``filepath``, so the orphan cleanup finds every
    product. The rows keep their folder, and each gets the ``eso pro catg`` of a Phase 3 spectrum. A row of an
    earlier run that no product takes is deleted.

    **Key Arguments:**

    - ``conn`` -- a connection to the workspace database
    - ``sof`` -- the name of the join SOF, with ``.sof``
    - ``fileNames`` -- the file names of the Phase 3 products

    **Usage:**

    ```python
    set_product_rows(conn, f"{self.sofName}.sof", [path.name for path in paths])
    ```
    """
    first = conn.execute(
        "SELECT uuid, filepath FROM product_frames WHERE recipe = ? AND sof = ? ORDER BY uuid LIMIT 1",
        (JOIN_RECIPE, sof),
    ).fetchone()
    if first is None or not fileNames:
        return
    uuid, firstPath = first
    folder = os.path.dirname(firstPath)
    columns = [
        f'"{row[1]}"'
        for row in conn.execute("PRAGMA table_info(product_frames)")
        if row[1] not in COPY_EXCLUDED_COLUMNS
    ]
    with conn:
        conn.execute("DELETE FROM product_frames WHERE recipe = ? AND sof = ? AND uuid != ?", (JOIN_RECIPE, sof, uuid))
        conn.execute(
            "UPDATE product_frames SET file = ?, filepath = ?, `eso pro catg` = ? WHERE uuid = ?",
            (fileNames[0], f"{folder}/{fileNames[0]}", PRODUCT_CATEGORY, uuid),
        )
        for name in fileNames[1:]:
            conn.execute(
                f"INSERT INTO product_frames ({', '.join(columns)}, file, filepath, `eso pro catg`) "  # noqa: S608
                f"SELECT {', '.join(columns)}, ?, ?, ? FROM product_frames WHERE uuid = ?",
                (name, f"{folder}/{name}", PRODUCT_CATEGORY, uuid),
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


def reduced_folders(rootDir: str, session: str | None) -> list[Path]:
    """*the ``reduced`` folders of a workspace that own its products: its own and the one of the session*

    **Key Arguments:**

    - ``rootDir`` -- the workspace root
    - ``session`` -- the name of the session, or *None* for no session folder

    **Return:**

    - ``folders`` -- the folders, to give to ``workspace_paths.path_within``

    **Usage:**

    ```python
    owner = path_within(self.productDir, reduced_folders(self.workspaceRootPath, self.currentSession))
    ```
    """
    root = Path(expand_workspace_root(rootDir))
    return [root / "reduced", *([root / "sessions" / session / "reduced"] if session else [])]


def owned_product_path(filepath: str, file: str, rootDir: str, session: str | None) -> Path | None:
    """*the resolved path of a product row, or* None *when the database row cannot be trusted*

    The ``filepath`` must be relative, free of ``..``, and resolve (symbolic links included) to a file named ``file``
    below the ``reduced`` folder of the workspace or of the session.

    **Key Arguments:**

    - ``filepath`` -- the ``filepath`` of the ``product_frames`` row
    - ``file`` -- the ``file`` of the row, which the resolved path must be named
    - ``rootDir`` -- the workspace root, which the ``filepath`` belongs to
    - ``session`` -- the name of the session whose ``reduced`` folder also owns products, or *None*

    **Return:**

    - ``path`` -- the resolved path, or *None* when the row is not safe to follow

    **Usage:**

    ```python
    path = owned_product_path(filepath, file, self.workspaceRootPath, self.currentSession)
    ```
    """
    if os.path.isabs(filepath) or ".." in Path(filepath).parts:
        return None
    owners = reduced_folders(rootDir, session)
    path = path_within(path_under_root(session_reduced_path(filepath, session), rootDir), owners)
    return path if path is not None and path.name == file else None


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
        path = owned_product_path(filepath, file, rootDir, session)
        if path is None:
            continue
        orphanFrames = _frames_of(path) if path.is_file() else set()
        if not orphanFrames or not orphanFrames <= set(frames):
            continue
        names = ancillary_file_names(path.stem, os.listdir(path.parent))
        with conn:
            conn.execute("DELETE FROM product_frames WHERE recipe = ? AND sof = ?", (JOIN_RECIPE, sof))
        for name in (path.name, *names):
            (path.parent / name).unlink(missing_ok=True)
        removed.append(file)
    return removed
