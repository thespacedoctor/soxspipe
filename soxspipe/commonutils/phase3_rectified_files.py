#!/usr/bin/env python
"""
*Find the rectified 2D spectra of the arms of a Phase 3 product and copy them beside it*

The stare, nod and offset recipes write a rectified 2D spectrum for each arm and record it in ``product_frames``
(DY-2367). ``find_rectified_sources`` reads those rows for the merged spectrum of an arm. A 2D file that a row names but
that is missing, or that the workspace does not own, is an error: a Phase 3 product never ships without its 2D files.
The copies are made in two steps, so a product that fails to write leaves the files of the product it replaces as they
were: ``stage_rectified_files`` writes each copy under a temporary name, and ``commit_rectified_files`` moves them into
place after the product is written. A copy takes the ``_ph3`` stem of the product, has its ``ORIGFILE`` set to the new
name, and in a joined product the NIR ``FLUX`` and ``ERR`` are multiplied by the NIR scale factor of the 1D spectrum, so
the 1D and 2D fluxes agree. A joined product has the 2D files of both arms, so their names carry the arm; a single-arm
product has the arm in its stem.

Author
: David Young

Date Created
: December 2, 2026
"""

from __future__ import annotations

import contextlib
import os
import uuid
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from soxspipe.commonutils.join_arm_status import arm_sof
from soxspipe.commonutils.join_product_rows import owned_product_path
from soxspipe.commonutils.join_sofs import JOIN_RECIPE, MODE_BY_RECIPE, NIR_ARM
from soxspipe.commonutils.rectified_spectrum_file import ERR_EXTNAME, FLUX_EXTNAME, PRODUCT_CATEGORY
from soxspipe.commonutils.spectrum_names import ARM_FIELDS, rectified_2d_file_name, rectified_2d_pro_catg
from soxspipe.commonutils.workspace_paths import path_under_root, session_reduced_path

if TYPE_CHECKING:
    import sqlite3
    from collections.abc import Sequence

# THE EXTENSIONS THAT THE NIR SCALE FACTOR MULTIPLIES, THE COMMENT OF THE ORIGFILE CARD OF A COPY, AND THE MODE WHOSE
# RECIPE ALSO WRITES THE 2D SPECTRUM BEFORE SKY SUBTRACTION
SCALED_EXTENSIONS = (FLUX_EXTNAME, ERR_EXTNAME)
ORIGFILE_COMMENT = "File name of this product"
UNSUBTRACTED_MODE = "STARE"
STAGED_SUFFIX = ".staged"
ARM_ORDER = tuple(ARM_FIELDS)


class RectifiedFilesError(ValueError):
    """*the 2D files of a Phase 3 product cannot be found or copied, so the join fails before it writes the product*"""


@dataclass(frozen=True)
class rectified_source:
    """*a rectified 2D spectrum of one arm, as the arm's recipe wrote it*

    **Key Arguments:**

    - ``path`` -- the path of the file
    - ``arm`` -- ``VIS`` or ``NIR``
    - ``isSkySubtracted`` -- *True* for the sky-subtracted spectrum, *False* for the one before sky subtraction
    """

    path: Path
    arm: str
    isSkySubtracted: bool


@dataclass(frozen=True)
class staged_file:
    """*a copy of a 2D file that is written under a temporary name, and the values of its association cards*

    **Key Arguments:**

    - ``path`` -- where the copy goes when it is committed
    - ``stagedPath`` -- the temporary file that holds the copy until then
    - ``name`` -- the file name of the copy, for ``ASSON<i>``
    - ``category`` -- ``ANCILLARY.2DSPECTRUM``, for ``ASSOC<i>``
    """

    path: Path
    stagedPath: Path
    name: str
    category: str


def _source_path(file: str, filepath: str | None, rootDir: str, session: str | None) -> tuple[Path | None, str]:
    """*the path of a 2D file that the workspace owns and that is on disk, or* None *and the problem with the row*"""
    if not filepath:
        return None, f"The row of the 2D spectrum {file} has no file path."
    candidate = Path(path_under_root(session_reduced_path(filepath, session), rootDir))
    path = None if candidate.is_symlink() else owned_product_path(filepath, file, rootDir, session)
    if path is None:
        return None, (
            f"The path {filepath!r} of the 2D spectrum {file} is not a safe path: it is a link, or it is not below "
            "the reduced folder of the workspace."
        )
    if not path.is_file():
        return None, f"The 2D spectrum {file} was not found at {path}."
    return path, ""


def _required_kinds(conn: sqlite3.Connection, sof: str, armFile: str) -> tuple[bool, ...]:
    """*which 2D files the recipe of an arm writes: the sky-subtracted one, and for a stare recipe the other too*"""
    row = conn.execute(
        "SELECT recipe FROM product_frames WHERE sof = ? AND file = ? AND recipe != ?", (sof, armFile, JOIN_RECIPE)
    ).fetchone()
    return (True, False) if MODE_BY_RECIPE.get(row[0]) == UNSUBTRACTED_MODE else (True,)


def find_rectified_sources(
    conn: sqlite3.Connection, armFile: str, rootDir: str, session: str | None, arm: str
) -> list[rectified_source]:
    """*find the rectified 2D spectra of an arm through the ``product_frames`` rows of its SOF*

    The sky-subtracted file is required of every arm, and the file before sky subtraction of an arm that a stare recipe
    reduced. A row is followed only when its path is not a link and the resolved file is below the ``reduced`` folder
    of the workspace.

    **Key Arguments:**

    - ``conn`` -- a connection to the workspace database
    - ``armFile`` -- the file name of the merged spectrum of the arm, which names its SOF
    - ``rootDir`` -- the workspace root, which the ``filepath`` of a row belongs to
    - ``session`` -- the name of the session whose ``reduced`` folder holds the products, or *None*
    - ``arm`` -- ``VIS`` or ``NIR``

    **Return:**

    - ``sources`` -- the ``rectified_source`` of each required 2D file, the sky-subtracted one first

    **Raises:**

    - ``RectifiedFilesError`` -- if the database does not know the merged spectrum, a required file has no row or more
      than one, or its file is missing or not safe to follow. The message lists every problem of the arm

    **Usage:**

    ```python
    sources = find_rectified_sources(conn, os.path.basename(arm.path), root, self.currentSession, arm.arm)
    ```
    """
    sof = arm_sof(conn, armFile)
    if sof is None:
        raise RectifiedFilesError(
            f"The database does not know the {arm} merged spectrum {armFile}, so its 2D files cannot be found."
        )
    sources: list[rectified_source] = []
    problems: list[str] = []
    for isSkySubtracted in _required_kinds(conn, sof, armFile):
        catg = rectified_2d_pro_catg(arm, isSkySubtracted)
        rows = conn.execute(
            "SELECT file, filepath FROM product_frames WHERE sof = ? AND recipe != ? AND `eso pro catg` = ?",
            (sof, JOIN_RECIPE, catg),
        ).fetchall()
        if len(rows) != 1:
            problems.append(f"The SOF {sof} has {len(rows)} product rows with the PRO CATG {catg}, and it needs 1.")
            continue
        path, problem = _source_path(*rows[0], rootDir, session)
        if path is None:
            problems.append(problem)
        else:
            sources.append(rectified_source(path, arm, isSkySubtracted))
    if problems:
        raise RectifiedFilesError(f"The {arm} arm lacks its 2D files. {' '.join(problems)}")
    return sources


def _write_copy(source: rectified_source, stagedPath: Path, name: str, scale: float | None) -> None:
    """*write a copy of a 2D file with its* ``ORIGFILE`` *set to the new name, and* ``FLUX`` *and* ``ERR`` *scaled*

    The temporary file is created exclusively, so a file that is already there raises ``FileExistsError`` and is never
    touched. A failure after the file is created deletes it again.
    """
    from astropy.io import fits

    from soxspipe.commonutils.atomic_fits import add_longstrn_cards
    from soxspipe.commonutils.fits_headers import set_header_card

    with fits.open(source.path, memmap=False) as hdus:
        set_header_card(hdus[0].header, "ORIGFILE", name, ORIGFILE_COMMENT)
        if scale is not None:
            for extension in SCALED_EXTENSIONS:
                hdus[extension].data = hdus[extension].data * scale
        # EXCLUSIVE CREATE: astropy does not accept the "xb" MODE OF open(). 0o666 LETS THE UMASK SET THE PERMISSIONS
        descriptor = os.open(stagedPath, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o666)
        try:
            with os.fdopen(descriptor, "wb") as handle:
                add_longstrn_cards(hdus)
                hdus.writeto(handle, checksum=True)
        except BaseException:
            stagedPath.unlink(missing_ok=True)
            raise


def _check_target(path: Path, mayReplace: bool) -> None:
    """*refuse a target that is a link, or that exists when the product it belongs to is not being replaced*"""
    if path.is_symlink():
        raise RectifiedFilesError(f"The 2D file {path.name} is a link, so it is not replaced.")
    if path.exists() and not mayReplace:
        raise RectifiedFilesError(f"The 2D file {path.name} already exists and does not belong to this product.")


def _ordered(sources: Sequence[rectified_source]) -> list[rectified_source]:
    """*the sources in the order of the association cards: the sky-subtracted files and then the others, VIS first*"""
    return sorted(sources, key=lambda source: (not source.isSkySubtracted, ARM_ORDER.index(source.arm)))


def stage_rectified_files(
    sources: Sequence[rectified_source],
    directory: str | os.PathLike[str],
    ph3Stem: str,
    isJoined: bool = False,
    nirScale: float | None = None,
    mayReplace: bool = False,
) -> list[staged_file]:
    """*write copies of 2D spectra under temporary names beside a Phase 3 product, named from its stem*

    Nothing is in place until ``commit_rectified_files``. A failure removes the copies already staged.

    **Key Arguments:**

    - ``sources`` -- the ``rectified_source`` of each file to copy
    - ``directory`` -- the folder of the Phase 3 product
    - ``ph3Stem`` -- the file name of the product without ``.fits``, ending in ``_ph3``
    - ``isJoined`` -- *True* for a joined product, whose 2D file names carry the arm and whose NIR ``FLUX`` and ``ERR``
      are multiplied by ``nirScale``. Default *False*
    - ``nirScale`` -- the NIR scale factor of a joined product. Default *None*
    - ``mayReplace`` -- *True* when the product is a re-reduction of the one on disk, whose 2D files may be replaced.
      Default *False*

    **Return:**

    - ``staged`` -- one ``staged_file`` for each source, in the order of the association cards: the sky-subtracted
      files (UV-VIS and then NIR) and then the files before sky subtraction

    **Raises:**

    - ``ValueError`` -- if ``isJoined`` is *True* and there is no ``nirScale``, or an arm is not ``VIS`` or ``NIR``
    - ``RectifiedFilesError`` -- if a target is a link, or exists and ``mayReplace`` is *False*

    **Usage:**

    ```python
    staged = stage_rectified_files(sources, path.parent, path.stem, isJoined=True, nirScale=scale)
    ```
    """
    if isJoined and nirScale is None:
        raise ValueError("A joined product needs the NIR scale factor to scale its NIR 2D files.")
    staged: list[staged_file] = []
    try:
        for source in _ordered(sources):
            name = rectified_2d_file_name(ph3Stem, source.isSkySubtracted, arm=source.arm if isJoined else None)
            path = Path(directory) / name
            _check_target(path, mayReplace)
            stagedPath = path.with_name(f".{name}.{uuid.uuid4().hex}{STAGED_SUFFIX}")
            _write_copy(source, stagedPath, name, nirScale if isJoined and source.arm == NIR_ARM else None)
            staged.append(staged_file(path, stagedPath, name, PRODUCT_CATEGORY))
    except BaseException:
        discard_rectified_files(staged)
        raise
    return staged


def commit_rectified_files(staged: Sequence[staged_file]) -> None:
    """*move staged copies into place, replacing a file of the same name*

    Each move is an ``os.replace`` inside one folder, so a file is never half written. The moves are not undone when
    one fails (a folder at the target, a read-only or immutable target, or a lost disk can make a move fail). The error
    is raised, the join marks the SOF failed, and a new run replaces every file of the product again. Until that run, a
    commit failure can leave a new product whose 2D links are missing or point to old files. Rolling back the 2D files
    alone would not give a consistent product, because the product itself is already in place.

    **Key Arguments:**

    - ``staged`` -- the ``staged_file`` list from ``stage_rectified_files``

    **Usage:**

    ```python
    commit_rectified_files(staged)
    ```
    """
    for file in staged:
        os.replace(file.stagedPath, file.path)


def discard_rectified_files(staged: Sequence[staged_file]) -> None:
    """*delete the temporary files of staged copies, and leave the files that are in place*

    **Key Arguments:**

    - ``staged`` -- the ``staged_file`` list from ``stage_rectified_files``

    **Usage:**

    ```python
    discard_rectified_files(staged)
    ```
    """
    for file in staged:
        with contextlib.suppress(OSError):
            file.stagedPath.unlink(missing_ok=True)
