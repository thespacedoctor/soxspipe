#!/usr/bin/env python
"""
*Find the rectified 2D spectra of the arms of a Phase 3 product and copy them beside it*

The stare, nod and offset recipes write a rectified 2D spectrum for each arm and record it in ``product_frames``
(DY-2367). ``find_rectified_sources`` reads those rows for the merged spectrum of an arm. ``copy_rectified_files``
copies each file next to the Phase 3 product with a name built from the ``_ph3`` stem of the product, sets its
``ORIGFILE`` to the new name, and gives its md5 sum for the ``ASSOMi`` card of the product. In a joined product the NIR
``FLUX`` and ``ERR`` are multiplied by the NIR scale factor of the 1D spectrum, so the 1D and 2D fluxes agree. A joined
product has the 2D files of both arms, so their names carry the arm; a single-arm product has the arm in its stem.

Author
: David Young

Date Created
: December 2, 2026
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from soxspipe.commonutils.file_checksum import md5_of_file
from soxspipe.commonutils.join_arm_status import arm_sof
from soxspipe.commonutils.join_sofs import JOIN_RECIPE, NIR_ARM
from soxspipe.commonutils.rectified_spectrum_file import ERR_EXTNAME, FLUX_EXTNAME, PRODUCT_CATEGORY
from soxspipe.commonutils.spectrum_names import rectified_2d_file_name, rectified_2d_pro_catg
from soxspipe.commonutils.workspace_paths import path_under_root, session_reduced_path

if TYPE_CHECKING:
    import os
    import sqlite3
    from collections.abc import Sequence

# THE EXTENSIONS THAT THE NIR SCALE FACTOR MULTIPLIES, AND THE COMMENT OF THE ORIGFILE CARD OF A COPY
SCALED_EXTENSIONS = (FLUX_EXTNAME, ERR_EXTNAME)
ORIGFILE_COMMENT = "File name of this product"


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
class ancillary_link:
    """*a 2D file that was copied beside a Phase 3 product, and the values of its association cards*

    **Key Arguments:**

    - ``path`` -- where the copy was written
    - ``name`` -- the file name, for ``ASSON<i>``
    - ``category`` -- ``ANCILLARY.2DSPECTRUM``, for ``ASSOC<i>``
    - ``md5`` -- the md5 sum of the copy, for ``ASSOM<i>``
    """

    path: Path
    name: str
    category: str
    md5: str


def find_rectified_sources(
    conn: sqlite3.Connection, armFile: str, rootDir: str, session: str | None, arm: str
) -> tuple[list[rectified_source], list[str]]:
    """*find the rectified 2D spectra of an arm through the ``product_frames`` rows of its SOF*

    **Key Arguments:**

    - ``conn`` -- a connection to the workspace database
    - ``armFile`` -- the file name of the merged spectrum of the arm, which names its SOF
    - ``rootDir`` -- the workspace root, which the ``filepath`` of a row belongs to
    - ``session`` -- the name of the session whose ``reduced`` folder holds the products, or *None*
    - ``arm`` -- ``VIS`` or ``NIR``

    **Return:**

    - ``sources`` -- the ``rectified_source`` of each 2D file that is on disk, the sky-subtracted one first
    - ``warnings`` -- one text for each row whose file is not found. A merged spectrum that the database does not know
      has no source and no warning

    **Usage:**

    ```python
    sources, warnings = find_rectified_sources(conn, os.path.basename(arm.path), root, self.currentSession, arm.arm)
    ```
    """
    sof = arm_sof(conn, armFile)
    if sof is None:
        return [], []
    sources: list[rectified_source] = []
    warnings: list[str] = []
    for isSkySubtracted in (True, False):
        rows = conn.execute(
            "SELECT file, filepath FROM product_frames WHERE sof = ? AND recipe != ? AND `eso pro catg` = ?",
            (sof, JOIN_RECIPE, rectified_2d_pro_catg(arm, isSkySubtracted)),
        ).fetchall()
        for file, filepath in rows:
            path = Path(path_under_root(session_reduced_path(filepath, session), rootDir))
            if path.is_file():
                sources.append(rectified_source(path, arm, isSkySubtracted))
            else:
                warnings.append(
                    f"The 2D spectrum {file} of the SOF {sof} was not found at {path}, so it is not copied."
                )
    return sources, warnings


def rectified_copy_name(source: rectified_source, ph3Stem: str, isJoined: bool) -> str:
    """*the file name of the copy of a 2D file beside a Phase 3 product*

    **Key Arguments:**

    - ``source`` -- the ``rectified_source`` to copy
    - ``ph3Stem`` -- the file name of the product without ``.fits``, ending in ``_ph3``
    - ``isJoined`` -- *True* for a joined product, whose 2D file names carry the arm

    **Return:**

    - ``fileName`` -- the name from ``spectrum_names.rectified_2d_file_name``
    """
    return rectified_2d_file_name(ph3Stem, source.isSkySubtracted, arm=source.arm if isJoined else None)


def _copy_one(source: rectified_source, target: Path, scale: float | None) -> None:
    """*write a copy of a 2D file with its* ``ORIGFILE`` *set to the new name, and* ``FLUX`` *and* ``ERR`` *scaled*"""
    from astropy.io import fits

    from soxspipe.commonutils.atomic_fits import write_hdulist_atomically
    from soxspipe.commonutils.fits_headers import set_header_card

    with fits.open(source.path, memmap=False) as hdus:
        set_header_card(hdus[0].header, "ORIGFILE", target.name, ORIGFILE_COMMENT)
        if scale is not None:
            for name in SCALED_EXTENSIONS:
                hdus[name].data = hdus[name].data * scale
        write_hdulist_atomically(hdus, target, checksum=True, overwrite=True)


def copy_rectified_files(
    sources: Sequence[rectified_source], directory: str | os.PathLike[str], ph3Stem: str, nirScale: float | None = None
) -> list[ancillary_link]:
    """*copy 2D spectra beside a Phase 3 product, named from its stem*

    **Key Arguments:**

    - ``sources`` -- the ``rectified_source`` of each file to copy, in the order of the association cards
    - ``directory`` -- the folder of the Phase 3 product
    - ``ph3Stem`` -- the file name of the product without ``.fits``, ending in ``_ph3``
    - ``nirScale`` -- the NIR scale factor of a joined product, which multiplies ``FLUX`` and ``ERR`` of the NIR files
      and puts the arm in each file name. Default *None*, for a single-arm product: no scaling and no arm in the name

    **Return:**

    - ``links`` -- one ``ancillary_link`` for each copy, in the order of ``sources``

    **Usage:**

    ```python
    links = copy_rectified_files(sources, path.parent, path.stem, nirScale=scale)
    ```
    """
    isJoined = nirScale is not None
    links: list[ancillary_link] = []
    for source in sources:
        name = rectified_copy_name(source, ph3Stem, isJoined)
        target = Path(directory) / name
        _copy_one(source, target, nirScale if source.arm == NIR_ARM else None)
        links.append(ancillary_link(target, name, PRODUCT_CATEGORY, md5_of_file(target)))
    return links
