#!/usr/bin/env python
"""
*Write a built Phase 3 product with its preview, check it, and rename it ``_FAILED`` when it fails*

The writer refuses to replace a product of another observation: a ``_ph3`` file that already exists is replaced only
when its ``PROV1`` is the one of the new product, which is a re-reduction of the same observation. The preview is
drawn first, because its name and md5 sum go into the header (``ASSON1``, ``ASSOC1``, ``ASSOM1``). The Phase 3 checker
is the verdict on the file that is written. A failing product loses its preview, and it and its other ancillary files
take the ``_FAILED`` name.

Author
: David Young

Date Created
: December 1, 2026
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils.fits_headers import set_header_card
from soxspipe.commonutils.phase3 import write_fits_table_to_disk
from soxspipe.commonutils.phase3_check import FAILURE, check_phase3
from soxspipe.commonutils.phase3_check_joined import check_joined_against_arms
from soxspipe.commonutils.phase3_preview import write_preview_png
from soxspipe.commonutils.spectrum_names import (
    FAILED_SUFFIX,
    PHASE3_STEM_SUFFIX,
    ancillary_file_names,
    failed_file_name,
    preview_file_name,
)

if TYPE_CHECKING:
    import logging
    from collections.abc import Sequence

    from soxspipe.commonutils.phase3_product import phase3_product

EXTNAME = "SPECTRUM"
PROVENANCE_CARD = "PROV1"
JOINED_ARM_COUNT = 2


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


def write_phase3_product(
    product: phase3_product, directory: str | Path, log: logging.Logger, settings: dict[str, Any]
) -> Path:
    """*write a Phase 3 product and its preview into a folder*

    **Key Arguments:**

    - ``product`` -- the ``phase3_product`` to write. The file's header gets the ``ASSON1``, ``ASSOC1`` and ``ASSOM1``
      cards of the preview, and the product is not changed
    - ``directory`` -- the folder of the product, which is made when it is not there
    - ``log`` -- the logger
    - ``settings`` -- the settings dictionary

    **Return:**

    - ``path`` -- the path of the written product

    **Raises:**

    - ``Phase3CollisionError`` -- if the file already exists with a different ``PROV1``. Nothing is written
    - ``ValueError`` -- if a header value is over 68 characters, or the preview cannot be drawn
    - Any failed write, an ``OSError`` too, deletes a new preview again and is raised unchanged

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
    preview = write_preview_png(product.projection, target, header)
    try:
        for keyword, value in (("ASSON1", preview.name), ("ASSOC1", preview.category), ("ASSOM1", preview.md5)):
            set_header_card(header, keyword, value, None)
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
    except Exception:
        if isNew:
            preview.path.unlink(missing_ok=True)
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
    """*rename a failing product and its ancillary files ``_FAILED``, and delete its preview*

    The rename is a plain file rename. No file is opened and no header is rewritten, so a renamed file keeps its
    ``ORIGFILE``, ``ASSON`` and ``ASSOM`` cards. The ancillary files are the ones ``ancillary_file_names`` picks from
    the product's folder, so the 2D spectra are covered. Each takes ``_FAILED`` at the end of its own stem, such as
    ``<ph3 stem>_2D_FAILED.fits``. A failed product gets no preview: the preview is deleted, and its ``ASSON1`` card is
    not followed.

    **Key Arguments:**

    - ``productPath`` -- the path of the written ``_ph3.fits`` product

    **Return:**

    - ``rejected`` -- the path of the ``_ph3_FAILED.fits`` file

    **Raises:**

    - ``ValueError`` -- if the file is not a ``_ph3`` product, or is one that is already ``_FAILED``. Nothing is renamed

    **Usage:**

    ```python
    rejected = reject_failed_product(path)
    ```
    """
    path = Path(productPath)
    stem = path.stem
    if stem.endswith(FAILED_SUFFIX) or not stem.endswith(PHASE3_STEM_SUFFIX):
        raise ValueError(f"The file {path.name!r} is not a Phase 3 product that can be renamed {FAILED_SUFFIX}.")
    previewName = preview_file_name(stem)
    for name in ancillary_file_names(stem, os.listdir(path.parent)):
        if name == previewName:
            path.with_name(name).unlink(missing_ok=True)
        else:
            path.with_name(name).replace(path.with_name(failed_file_name(name)))
    rejected = path.with_name(failed_file_name(path.name))
    path.replace(rejected)
    return rejected
