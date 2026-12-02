#!/usr/bin/env python
"""
*Write a built Phase 3 product with its preview, check it, and rename it ``_FAILED`` when it fails*

The writer refuses to replace a product of another observation: a ``_ph3`` file that already exists is replaced only
when its ``PROV1`` is the one of the new product, which is a re-reduction of the same observation. The preview is
drawn first, because its name and md5 sum go into the header (``ASSON1``, ``ASSOC1``, ``ASSOM1``). The per-arm 2D files
are copied next, with the NIR ones scaled in a joined product, and linked from ``ASSON2`` on. The Phase 3 checker is the
verdict on the file that is written, and a failing product loses its preview and takes the ``_FAILED`` name.

Author
: David Young

Date Created
: December 1, 2026
"""

from __future__ import annotations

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
from soxspipe.commonutils.spectrum_names import FAILED_SUFFIX, PHASE3_STEM_SUFFIX, preview_file_name

if TYPE_CHECKING:
    import logging
    from collections.abc import Sequence

    from astropy.io.fits import Header

    from soxspipe.commonutils.phase3_preview import preview_file
    from soxspipe.commonutils.phase3_product import phase3_product
    from soxspipe.commonutils.phase3_rectified_files import rectified_source, staged_file

EXTNAME = "SPECTRUM"
PROVENANCE_CARD = "PROV1"
JOINED_ARM_COUNT = 2
# THE PREVIEW IS ASSON1, SO THE COPIED 2D FILES ARE LINKED FROM ASSON2 ON
FIRST_RECTIFIED_INDEX = 2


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
        preview = write_preview_png(product.projection, target, header)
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


def reject_failed_product(productPath: str | Path) -> Path:
    """*rename a failing product ``_FAILED`` and delete its preview*

    A failed product gets no preview, and its ``ASSON1`` card is not followed.

    **Key Arguments:**

    - ``productPath`` -- the path of the written ``_ph3.fits`` product

    **Return:**

    - ``rejected`` -- the path of the ``_ph3_FAILED.fits`` file

    **Usage:**

    ```python
    rejected = reject_failed_product(path)
    ```
    """
    path = Path(productPath)
    stem = path.stem
    if stem.endswith(FAILED_SUFFIX) or not stem.endswith(PHASE3_STEM_SUFFIX):
        raise ValueError(f"The file {path.name!r} is not a Phase 3 product that can be renamed {FAILED_SUFFIX}.")
    rejected = path.with_name(f"{stem}{FAILED_SUFFIX}{path.suffix}")
    path.replace(rejected)
    path.with_name(preview_file_name(stem)).unlink(missing_ok=True)
    return rejected
