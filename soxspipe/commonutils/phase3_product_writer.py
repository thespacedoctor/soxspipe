#!/usr/bin/env python
"""
*Write a built Phase 3 product with its preview, check it, and rename it ``_FAILED`` when it fails*

The writer refuses to replace a product of another observation: a ``_ph3`` file that already exists is replaced only
when its ``PROV1`` is the one of the new product, which is a re-reduction of the same observation. The preview is
drawn first, because its name and md5 sum go into the header (``ASSON1``, ``ASSOC1``, ``ASSOM1``). The per-arm 2D files
are copied next, with the NIR ones scaled in a joined product, and linked from ``ASSON2`` on. The Phase 3 checker is the
verdict on the file that is written. A failing product loses its preview, and it and its other ancillary files take the
``_FAILED`` name.

Author
: David Young

Date Created
: December 1, 2026
"""

from __future__ import annotations

import logging
import os
from pathlib import Path
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils.fits_headers import set_header_card
from soxspipe.commonutils.joined_keywords import NIR_SCALE_QC
from soxspipe.commonutils.phase3 import write_fits_table_to_disk
from soxspipe.commonutils.phase3_check import FAILURE, check_phase3
from soxspipe.commonutils.phase3_check_joined import check_joined_against_arms
from soxspipe.commonutils.phase3_preview import write_preview_png
from soxspipe.commonutils.phase3_rectified_files import (
    commit_rectified_files,
    discard_rectified_files,
    stage_rectified_files,
)
from soxspipe.commonutils.spectrum_names import (
    FAILED_SUFFIX,
    PHASE3_STEM_SUFFIX,
    ancillary_file_names,
    failed_file_name,
    preview_file_name,
)
from soxspipe.commonutils.workspace_paths import path_within

if TYPE_CHECKING:
    from collections.abc import Iterable, Sequence

    from astropy.io.fits import Header

    from soxspipe.commonutils.phase3_preview import preview_file
    from soxspipe.commonutils.phase3_product import phase3_product
    from soxspipe.commonutils.phase3_rectified_files import rectified_source, staged_file

EXTNAME = "SPECTRUM"
PROVENANCE_CARD = "PROV1"
JOINED_ARM_COUNT = 2
# THE PREVIEW IS ASSON1, SO THE COPIED 2D FILES ARE LINKED FROM ASSON2 ON
FIRST_RECTIFIED_INDEX = 2


class Phase3RenameError(ValueError):
    """*the files of a failed Phase 3 product cannot be renamed: one is a symbolic link, or a new name is taken*"""


class Phase3CollisionError(ValueError):
    """*a Phase 3 product of another observation already has the name of the new product*"""


def _existing_provenance(path: Path) -> str | None:
    """*the* ``PROV1`` *of a product that is already on disk, or* None *when the file cannot be read*"""
    from astropy.io import fits

    try:
        return fits.getheader(path, 0).get(PROVENANCE_CARD)
    except (OSError, ValueError):
        return None


def _check_no_collision(target: Path, product: phase3_product) -> None:
    """*raise a* ``Phase3CollisionError`` *when* ``target`` *exists with another* ``PROV1`` *than the product's*"""
    if not target.exists():
        return
    existing = _existing_provenance(target)
    if existing != product.header[PROVENANCE_CARD]:
        raise Phase3CollisionError(
            f"The Phase 3 product {target.name} already exists with {PROVENANCE_CARD} {existing!r}, and the new "
            f"product has {PROVENANCE_CARD} {product.header[PROVENANCE_CARD]!r}. The two observations have one name, "
            "so the file is not replaced."
        )


def check_products_do_not_collide(products: Iterable[phase3_product], directory: str | Path) -> None:
    """*raise a* ``Phase3CollisionError`` *if any product would replace the file of another observation*

    A join of two uncalibrated arms writes two products. Checking all of them before the first is written means a
    collision of the second leaves no file of the first on disk.

    **Key Arguments:**

    - ``products`` -- the ``phase3_product`` objects that are about to be written
    - ``directory`` -- the folder they are written into

    **Raises:**

    - ``Phase3CollisionError`` -- if a product's file exists with a different ``PROV1``. Nothing has been written

    **Usage:**

    ```python
    check_products_do_not_collide(products, self.productDir)
    ```
    """
    for product in products:
        _check_no_collision(Path(directory) / product.name, product)


def _nir_scale(product: phase3_product) -> float | None:
    """*the NIR scale factor of a joined product, from its* ``NIR SCALE`` *QC row*"""
    values = product.qc.loc[product.qc["qc_name"] == NIR_SCALE_QC, "qc_value"] if product.qc is not None else []
    if len(values) != 1:
        raise ValueError(
            f"The joined product has no single {NIR_SCALE_QC} QC row, so the NIR 2D files cannot be scaled."
        )
    return float(values.iloc[0])


def _set_association_cards(header: Header, preview: preview_file, staged: Sequence[staged_file]) -> None:
    """*link the preview (``ASSON1``, ``ASSOC1``, ``ASSOM1``) and the 2D files (``ASSON`` and ``ASSOC`` from 2) on*

    A FITS file takes no ``ASSOM`` card: the standard asks for the md5 sum of a non-FITS file only.
    """
    for keyword, value in (("ASSON1", preview.name), ("ASSOC1", preview.category), ("ASSOM1", preview.md5)):
        set_header_card(header, keyword, value, None)
    for index, file in enumerate(staged, start=FIRST_RECTIFIED_INDEX):
        set_header_card(header, f"ASSON{index}", file.name, None)
        set_header_card(header, f"ASSOC{index}", file.category, None)


def _restore_preview(path: Path, previous: bytes | None) -> None:
    """*put back the preview that a failed write replaced, or delete the one it made when there was none*"""
    if previous is None:
        path.unlink(missing_ok=True)
    else:
        path.write_bytes(previous)


def write_phase3_product(
    product: phase3_product,
    directory: str | Path,
    log: logging.Logger,
    settings: dict[str, Any],
    rectified: Sequence[rectified_source] = (),
    orderJoins: Sequence[float] = (),
) -> Path:
    """*write a Phase 3 product, its preview and its copied 2D files into a folder*

    **Key Arguments:**

    - ``product`` -- the ``phase3_product`` to write. The file's header gets the ``ASSON1``, ``ASSOC1`` and ``ASSOM1``
      cards of the preview, and the product is not changed
    - ``directory`` -- the folder of the product, which is made when it is not there
    - ``log`` -- the logger
    - ``settings`` -- the settings dictionary
    - ``rectified`` -- the per-arm 2D files to copy beside the product (see ``phase3_rectified_files``). Each copy is
      named from the stem of the product, and the header gets its ``ASSON`` and ``ASSOC`` cards from ``ASSON2`` on. A
      joined product multiplies the NIR ``FLUX`` and ``ERR`` of the copies by its ``NIR SCALE``. The copies are staged
      under temporary names and moved into place after the product is written, so a failed write leaves the 2D files
      of the product it replaces as they were. Default *()*
    - ``orderJoins`` -- the wavelength of each order join of the arms in nm, which the preview marks on its spectrum
      row. Default *()*, for no marks

    **Return:**

    - ``path`` -- the path of the written product

    **Raises:**

    - ``Phase3CollisionError`` -- if the file already exists with a different ``PROV1``. Nothing is written
    - ``ValueError`` -- if a header value is over 68 characters, or the preview cannot be drawn, or a joined product
      has 2D files and no ``NIR SCALE`` row
    - Any failed write, an ``OSError`` or an interrupt too, puts back the old preview or deletes a new one, deletes new
      2D copies and temporary files, and is raised unchanged

    **Usage:**

    ```python
    path = write_phase3_product(product, self.productDir, self.log, self.settings)
    ```
    """
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    target = directory / product.name
    _check_no_collision(target, product)
    isNew = not target.exists()
    header = product.header.copy()
    isJoined = bool(rectified) and len(product.arms) >= JOINED_ARM_COUNT
    nirScale = _nir_scale(product) if isJoined else None
    previewPath = target.with_name(preview_file_name(target.stem))
    previousPreview = previewPath.read_bytes() if previewPath.is_file() else None
    staged: list[staged_file] = []
    try:
        staged = stage_rectified_files(rectified, directory, target.stem, isJoined, nirScale, mayReplace=not isNew)
        # THE PREVIEW DRAWS THE ORIGINAL SKY-SUBTRACTED 2D FILES, NOT THE NIR-SCALED COPIES THAT ARE STAGED
        preview = write_preview_png(
            product.projection,
            target,
            header,
            rectified=[source for source in rectified if source.isSkySubtracted],
            log=log,
            settings=settings,
            orderJoins=orderJoins,
        )
        _set_association_cards(header, preview, staged)
        write_fits_table_to_disk(
            log=log,
            settings=settings,
            header=header,
            tables=[product.table],
            filePath=target,
            qc=product.qc,
            phase3=product.writerMode,
            extname=EXTNAME,
            strict=True,
        )
        commit_rectified_files(staged)
    except BaseException:
        discard_rectified_files(staged)
        if isNew:
            for file in staged:
                file.path.unlink(missing_ok=True)
        try:
            _restore_preview(previewPath, previousPreview)
        except OSError as error:
            log.warning(f"The preview {previewPath.name} could not be put back after the failed write: {error}")
        raise
    return target


def failures_of(productPath: str | Path, armPaths: Sequence[str | Path]) -> list[str]:
    """*list what the Phase 3 checker finds wrong with a written product*

    **Key Arguments:**

    - ``productPath`` -- the written product
    - ``armPaths`` -- the merged spectra the product was made from. For a joined product, the UV-VIS spectrum and then
      the NIR spectrum, which the keywords of the product are checked against

    **Return:**

    - ``failures`` -- one text for each failure, naming the check. Warnings are not listed

    **Usage:**

    ```python
    failures = failures_of(path, [vis.path, nir.path])
    ```
    """
    findings = check_phase3(productPath)
    if len(armPaths) == JOINED_ARM_COUNT:
        findings = findings + check_joined_against_arms(productPath, armPaths[0], armPaths[1])
    return [f"[{finding.check}] {finding.message}" for finding in findings if finding.severity == FAILURE]


def _check_folder_has_no_links(folder: Path, owners: Iterable[Path]) -> None:
    """*raise ``Phase3RenameError`` unless the folder lies below an owner folder with no symbolic link on the way*

    The owner folders themselves may be links: the ``reduced`` folder of a workspace is a link to that of its session.
    The folder is followed from the owner down by its own name, so a link between the owner and the product folder, or
    the product folder itself, is found. The resolved folder must also lie below an owner (``path_within``). The folder
    is used as it is given: it must be absolute and have no ``..`` part, because the caller works on the same path.

    **Raises:**

    - ``Phase3RenameError`` -- if the folder is below no owner, resolves outside the owners, or has a link below its
      owner. Nothing has been changed
    """
    owners = [Path(os.path.abspath(owner)) for owner in owners]
    owner = next((owner for owner in owners if folder.is_relative_to(owner)), None)
    if owner is None or path_within(folder, owners) is None:
        raise Phase3RenameError(
            f"The folder {str(folder)!r} does not lie below a reduced folder of the workspace, so the failed product "
            "is not renamed."
        )
    for parent in [folder, *folder.parents]:
        if parent == owner:
            break
        if parent.is_symlink():
            raise Phase3RenameError(
                f"The folder {str(parent)!r} is a symbolic link, so the failed product is not renamed."
            )


def _rename_pairs(path: Path) -> tuple[list[tuple[Path, Path]], list[Path]]:
    """*pair each file of a failed product with its new name, and list the preview that is to be deleted*

    **Raises:**

    - ``Phase3RenameError`` -- if a file is a symbolic link, or a new name is already taken. Nothing has been changed
    """
    stem = path.stem
    previewName = preview_file_name(stem)
    names = ancillary_file_names(stem, os.listdir(path.parent))
    pairs = [(path.with_name(name), path.with_name(failed_file_name(name))) for name in names if name != previewName]
    pairs.append((path, path.with_name(failed_file_name(path.name))))
    previews = [path.with_name(name) for name in names if name == previewName]
    for source in [source for source, _ in pairs] + previews:
        if source.is_symlink():
            raise Phase3RenameError(
                f"The file {source.name!r} is a symbolic link, so the failed product {path.name!r} is not renamed."
            )
    for _, target in pairs:
        if target.exists() or target.is_symlink():
            raise Phase3RenameError(
                f"The file {target.name!r} already exists, so the failed product {path.name!r} is not renamed. "
                "Remove the files of the earlier failure first."
            )
    return pairs, previews


def _rename_all(pairs: list[tuple[Path, Path]]) -> None:
    """*rename each file, and put back the ones already renamed when a rename fails*

    **Raises:**

    - ``OSError`` -- the one that stopped the rename, after the files renamed before it were put back. A file that
      cannot be put back is named in a note of the error
    """
    done: list[tuple[Path, Path]] = []
    try:
        for source, target in pairs:
            source.rename(target)
            done.append((source, target))
    except OSError as error:
        for source, target in reversed(done):
            try:
                target.rename(source)
            except OSError:
                error.add_note(f"The file {target.name!r} could not be put back as {source.name!r}.")
        raise


def reject_failed_product(
    productPath: str | Path, owners: Iterable[str | Path], log: logging.Logger | None = None
) -> Path:
    """*rename a failing product and its ancillary files ``_FAILED``, and delete its preview*

    The rename is a plain file rename. No file is opened and no header is rewritten, so a renamed file keeps its
    ``ORIGFILE``, ``ASSON`` and ``ASSOM`` cards. The ancillary files are the ones ``ancillary_file_names`` picks from
    the product's folder, so the 2D spectra are covered. Every file takes the stem ``<ph3 stem>_FAILED``, such as
    ``<ph3 stem>_FAILED_2D.fits`` (see ``failed_file_name``). A failed product gets no preview: the preview is deleted
    after the other files are renamed, and its ``ASSON1`` card is not followed.

    The rename is checked before it starts: no file is changed when one of them is a symbolic link or when a new name
    is already taken (by the files of an earlier failure, for instance). When a rename fails halfway, the files already
    renamed are put back and the ``OSError`` is raised.

    **Key Arguments:**

    - ``productPath`` -- the path of the written ``_ph3.fits`` product
    - ``owners`` -- the ``reduced`` folders of the workspace (see ``join_product_rows.reduced_folders``). The product
      folder must lie below one of them with no symbolic link between
    - ``log`` -- the logger that names a preview that cannot be deleted. Default *None*, the logger of this module

    **Return:**

    - ``rejected`` -- the path of the ``_ph3_FAILED.fits`` file. A preview that cannot be deleted is a warning and does
      not change it

    **Raises:**

    - ``ValueError`` -- if the file is not a ``_ph3`` product, or is one that is already ``_FAILED``. Nothing is renamed
    - ``Phase3RenameError`` -- if the path has a ``..`` part, a file or the product folder is a symbolic link, the
      folder is outside ``owners``, or a new name is taken. Nothing is renamed
    - ``OSError`` -- if a rename fails. The files renamed before it are put back

    **Usage:**

    ```python
    rejected = reject_failed_product(path, reduced_folders(rootDir, session))
    ```
    """
    path = Path(productPath)
    stem = path.stem
    if stem.endswith(FAILED_SUFFIX) or not stem.endswith(PHASE3_STEM_SUFFIX):
        raise ValueError(f"The file {path.name!r} is not a Phase 3 product that can be renamed {FAILED_SUFFIX}.")
    if ".." in path.parts:
        raise Phase3RenameError(
            f"The path {str(path)!r} has a '..' part, which can lead out of the workspace behind a symbolic link, so "
            "the failed product is not renamed."
        )
    path = path.absolute()
    _check_folder_has_no_links(path.parent, [Path(owner) for owner in owners])
    pairs, previews = _rename_pairs(path)
    _rename_all(pairs)
    for preview in previews:
        try:
            preview.unlink(missing_ok=True)
        except OSError as error:
            (log or logging.getLogger(__name__)).warning(
                f"The preview {preview.name} of the failed product {path.name} could not be deleted: {error}"
            )
    return pairs[-1][1]
