#!/usr/bin/env python
"""
*Join the UV-VIS and NIR merged spectra of one observation into the Phase 3 product*

The data organiser writes one ``soxs-join`` SOF for each observation. This recipe reads the merged spectra it lists,
decides which arms are good, and writes the Phase 3 ``_ph3`` product with its preview: a joined product for two good
arms, a single-arm product for one, and no file (and a failed SOF) for none. Two good arms that fail to join give a
single-arm product each, and a warning that gives the join error (see ``build_products``). The Phase 3 checker is the
verdict on each file. A failing product is renamed ``_FAILED`` and fails the SOF. The recipe is the only writer of
Phase 3 products.

Author
: David Young

Date Created
: December 1, 2026
"""

from __future__ import annotations

import logging
import os
from dataclasses import replace
from typing import TYPE_CHECKING, Any

from soxspipe.commonutils.join_arm_status import arm_qc_table, database_failure
from soxspipe.commonutils.join_inputs import load_arm, read_join_sof
from soxspipe.commonutils.join_product_rows import reduced_folders, remove_orphan_products, set_product_rows
from soxspipe.commonutils.join_products import build_products
from soxspipe.commonutils.join_settings import read_join_settings
from soxspipe.commonutils.join_spectra import NIR_ARM, VIS_ARM
from soxspipe.commonutils.joined_keywords import indexed_values
from soxspipe.commonutils.on_target_frames import PROVENANCE_PATTERN
from soxspipe.commonutils.phase3_product_writer import (
    Phase3RenameError,
    check_products_do_not_collide,
    failures_of,
    reject_failed_product,
    write_phase3_product,
)
from soxspipe.commonutils.phase3_rectified_files import RectifiedFilesError, find_rectified_sources
from soxspipe.commonutils.spectrum_names import FAILED_SUFFIX, mode_from_join_sof_name, preview_file_name
from soxspipe.commonutils.workspace_paths import expand_workspace_root, path_within

from .base_recipe import base_recipe

if TYPE_CHECKING:
    import sqlite3
    from collections.abc import Sequence
    from pathlib import Path

    import pandas as pd

    from soxspipe.commonutils.join_inputs import loaded_arm, sof_entry
    from soxspipe.commonutils.phase3_product import phase3_product
    from soxspipe.commonutils.phase3_rectified_files import rectified_source

ARMS = (VIS_ARM, NIR_ARM)
JOIN_QC_NAMES = ("NIR SCALE", "NIR SCALE ERR")
PRODUCT_LABEL = "PHASE3_SPECTRUM"
PREVIEW_LABEL = "PHASE3_PREVIEW"
DATABASE_NAME = "soxspipe.db"


def _order_joins_of_arms(product: phase3_product, armsByName: dict[str, loaded_arm]) -> tuple[float, ...]:
    """*the wavelengths of the order joins that the arm headers of a product hold, in nm, from blue to red*

    An arm reduced before the joins were saved (DY-2744), or one with no readable header, adds none.
    """
    from soxspipe.commonutils.toolkit import order_joins_from_header

    headers = [armsByName[name].header for name in product.arms]
    return tuple(sorted(wave for header in headers if header is not None for wave in order_joins_from_header(header)))


class JoinFailedError(RuntimeError):
    """*the join SOF has no good arm, or a product that the Phase 3 checker fails*"""


# THE FAILURES THAT FAIL THE SOF: THE JOIN, KEYWORD, COLLISION AND INPUT ERRORS ARE ALL VALUE ERRORS, AND SO IS A HEADER
# VALUE THAT THE WRITER REFUSES. THE RECIPE MARKS THE SOF FAILED IN THE DATABASE AND RAISES THEM UNCHANGED
SOF_FAILURES = (ValueError, JoinFailedError)


class soxs_join(base_recipe):
    """
    *The ``soxs_join`` recipe joins the UV-VIS and NIR merged spectra of one observation into the Phase 3 product.*

    **Key Arguments**

    - ``log`` -- logger
    - ``settings`` -- the settings dictionary
    - ``inputFrames`` -- the join SOF file, which lists one or two merged spectra
    - ``verbose`` -- verbose. True or False. Default *False*
    - ``overwrite`` -- overwrite the product file if it already exists. Default *False*
    - ``command`` -- the command called to run the recipe
    - ``debug`` -- debug mode. True or False. Default *False*
    - ``turnOffMP`` -- turn off multiprocessing. True or False. Default *False*

    **Usage**

    ```python
    from soxspipe.recipes import soxs_join
    productPaths, qc = soxs_join(log=log, settings=settings, inputFrames=sofPath).produce_product()
    ```
    """

    def __init__(
        self,
        log: logging.Logger,
        settings: dict[str, Any] | bool = False,
        inputFrames: str | list[str] | bool = False,
        verbose: bool = False,
        overwrite: bool = False,
        command: str | bool = False,
        debug: bool = False,
        turnOffMP: bool = False,
    ) -> None:
        super().__init__(
            log=log,
            settings=settings,
            inputFrames=inputFrames,
            overwrite=overwrite,
            recipeName="soxs-join",
            command=command,
            verbose=verbose,
            debug=debug,
            turnOffMP=turnOffMP,
        )
        self.inputFrames = inputFrames
        return

    def produce_product(self) -> tuple[list[str], pd.DataFrame]:
        """*write the Phase 3 product of the observation*

        **Return:**

        - ``productPaths`` -- the paths of the Phase 3 products: one, or two when both arms are uncalibrated
        - ``qc`` -- the QC table of the recipe

        **Raises:**

        - ``ValueError`` -- the SOF failed. This covers ``JoinInputError``, ``JoinedKeywordError`` (the arms are not of
          one observation), ``Phase3CollisionError``, ``RectifiedFilesError``, a header value that the writer refuses,
          and any other ``ValueError`` that the build raises, such as an astropy unit error
        - ``JoinFailedError`` -- the SOF failed: no arm is good, or the Phase 3 checker failed a product

          The recipe has marked the SOF failed in the database. It wrote no product, or renamed the product that
          failed the checker ``_FAILED``

        **Usage:**

        ```python
        productPaths, qc = recipe.produce_product()
        ```
        """
        self.log.debug("starting the ``produce_product`` method")
        conn = self._open_database()
        try:
            paths, products = self._join(conn)
        except SOF_FAILURES as error:
            self.flag_poor_data()
            self.clean_up(forceFail=str(error))
            raise
        finally:
            if conn is not None:
                conn.close()
        self._report_products(paths, products)
        qc = self.report_output()
        self.clean_up()
        self.log.debug("completed the ``produce_product`` method")
        return [str(path) for path in paths], qc

    def flag_poor_data(self) -> None:
        """*mark every QC row as passed: the join has no acceptable ranges, and its failures raise*"""
        self.qc.loc[self.qc["qc_order"].isna(), "qc_order"] = "-1"
        self.qc["qc_flag"] = "pass"

    def _open_database(self) -> sqlite3.Connection | None:
        """*open a connection of the recipe's own to the workspace database, or* None *when the workspace has none*

        The connection of ``base_recipe`` returns its rows as dictionaries, and is absent in a worker, so the join
        reads and writes through its own.
        """
        from soxspipe.commonutils.workspace_database import connect_workspace_database

        path = os.path.join(expand_workspace_root(self.settings["workspace-root-dir"]), DATABASE_NAME)
        if not self.currentSession or not os.path.isfile(path):
            return None
        return connect_workspace_database(path)

    def _join(self, conn: sqlite3.Connection | None) -> tuple[list[Path], list[phase3_product]]:
        """*read the SOF, build the products, write them and update the database*"""
        entries = read_join_sof(self.inputFrames, self.workspaceRootPath, self.currentSession)
        arms = self._load_arms(entries, conn)
        qcByArm = {arm.arm: arm_qc_table(conn, os.path.basename(arm.path)) for arm in arms if arm.spectrum}
        result = build_products(
            arms, read_join_settings(self.settings), mode_from_join_sof_name(self.sofName), self.kw, qcByArm
        )
        for text in {*result.failed.values(), *result.warnings}:
            self.log.warning(text)
        if not result.products:
            raise JoinFailedError(
                f"The join SOF has no good arm, so there is no product. {' '.join(result.failed.values())}"
            )
        paths = self._write_products(result.products, {arm.arm: arm for arm in arms}, conn)
        self._update_database(conn, paths, result.products)
        return paths, list(result.products)

    def _load_arms(self, entries: list[sof_entry], conn: sqlite3.Connection | None) -> list[loaded_arm]:
        """*load each arm, and fail the arm that the database says failed*"""
        from soxspipe.commonutils import detector_lookup

        lookup = detector_lookup(log=self.log, settings=self.settings)
        detectorParams = {arm: lookup.get(arm) for arm in ARMS}
        arms = []
        for entry in entries:
            arm = load_arm(entry, detectorParams, self.kw)
            reason = database_failure(conn, self.currentSession, os.path.basename(entry.path)) if arm.spectrum else None
            arms.append(replace(arm, spectrum=None, reason=reason) if reason else arm)
        return arms

    def _rectified_sources(
        self, conn: sqlite3.Connection | None, product: phase3_product, armsByName: dict[str, loaded_arm]
    ) -> list[rectified_source]:
        """*find the 2D files of the arms of a product through* ``product_frames``

        **Raises:**

        - ``RectifiedFilesError`` -- if there is no database, or an arm lacks a 2D file. A product never ships without
          its 2D files, so the join fails before it writes anything
        """
        if conn is None:
            raise RectifiedFilesError(
                "The workspace has no database to find the 2D files of the arms in, so the product is not written."
            )
        sources: list[rectified_source] = []
        for name in product.arms:
            sources.extend(
                find_rectified_sources(
                    conn, os.path.basename(armsByName[name].path), self.workspaceRootPath, self.currentSession, name
                )
            )
        return sources

    def _check_product_folder(self) -> None:
        """*raise a* ``RectifiedFilesError`` *unless the product folder, links resolved, is below a reduced folder*"""
        owners = reduced_folders(self.workspaceRootPath, self.currentSession)
        if path_within(self.productDir, owners) is None:
            raise RectifiedFilesError(
                f"The product folder {self.productDir} does not lie below a reduced folder of the workspace, "
                "so the product and its 2D files are not written."
            )

    def _write_products(
        self,
        products: Sequence[phase3_product],
        armsByName: dict[str, loaded_arm],
        conn: sqlite3.Connection | None = None,
    ) -> list[Path]:
        """*write each product with its 2D files, check it, and rename the ones the checker fails* ``_FAILED``

        The folder of the products must lie below a ``reduced`` folder of the workspace, and the 2D files of every
        product are found first, so a folder outside it or a missing file fails the SOF before any product is written.
        """
        self._check_product_folder()
        sourcesByProduct = [self._rectified_sources(conn, product, armsByName) for product in products]
        # BOTH COLLISION CHECKS STAY ON PURPOSE: THIS ONE SO NOTHING IS WRITTEN, THE WRITER'S FOR DIRECT CALLERS
        check_products_do_not_collide(products, self.productDir)
        paths: list[Path] = []
        failures: list[str] = []
        for product, sources in zip(products, sourcesByProduct, strict=True):
            path = write_phase3_product(
                product,
                self.productDir,
                self.log,
                self.settings,
                rectified=sources,
                orderJoins=_order_joins_of_arms(product, armsByName),
            )
            problems = failures_of(path, [armsByName[name].path for name in product.arms])
            if problems:
                failures.append(f"{self._reject(path)}: {'; '.join(problems)}")
            else:
                paths.append(path)
        if failures:
            raise JoinFailedError(f"The Phase 3 checker failed the product(s): {' | '.join(failures)}")
        return paths

    def _reject(self, path: Path) -> str:
        """*rename a failing product* ``_FAILED``, *and name the new file, or say that the rename was refused or failed*

        A refused rename (``Phase3RenameError``) and a rename that fails (``OSError``) are both reported in the text, so
        the SOF fails with the findings of the checker. A failed rename has put back the files renamed before it, and
        names the ones it could not put back in the notes of its error. The failure is logged.
        """
        owners = reduced_folders(self.workspaceRootPath, self.currentSession)
        try:
            return reject_failed_product(path, owners, self.log).name
        except Phase3RenameError as error:
            reason = str(error)
        except OSError as error:
            notes = ", ".join(getattr(error, "__notes__", [])) or "none"
            reason = (
                f"the {FAILED_SUFFIX} rename failed with {error}. "
                f"The files renamed before it were put back, except those named here: {notes}."
            )
            self.log.error(f"The {FAILED_SUFFIX} rename of {path.name} failed: {error}")
        return f"{path.name} (not renamed: {reason} {path.name} is still on disk although it failed, remove it)"

    def _update_database(
        self, conn: sqlite3.Connection | None, paths: list[Path], products: Sequence[phase3_product]
    ) -> None:
        """*give the join row the Phase 3 name, and remove the single-arm products that a joined product retires*"""
        if conn is None:
            return
        set_product_rows(conn, f"{self.sofName}.sof", [path.name for path in paths])
        for path, product in zip(paths, products, strict=True):
            if len(product.arms) > 1:
                frames = indexed_values(product.header, PROVENANCE_PATTERN)
                for name in remove_orphan_products(
                    conn, self.workspaceRootPath, self.currentSession, path.name, frames
                ):
                    self.log.info(f"Removed the single-arm product {name}, which the joined product replaces.")

    def _report_products(self, paths: list[Path], products: list[phase3_product]) -> None:
        """*add the products and the QC rows of the join to the tables the recipe reports*"""
        from soxspipe.commonutils.toolkit import utcnow_string

        utcnow = utcnow_string()
        for path, product in zip(paths, products, strict=True):
            self.add_product(
                PRODUCT_LABEL,
                path.name,
                str(path),
                f"Phase 3 spectrum of {'+'.join(product.arms)}",
                utcnow,
                fileType="FITS",
                label="PROD",
            )
            preview = path.with_name(preview_file_name(path.stem))
            self.add_product(
                PREVIEW_LABEL,
                preview.name,
                str(preview),
                "Preview of the Phase 3 spectrum",
                utcnow,
                fileType="PNG",
                label="QC",
            )
            if product.qc is not None:
                for name, value, comment in product.qc[["qc_name", "qc_value", "qc_comment"]].itertuples(index=False):
                    if name in JOIN_QC_NAMES:
                        self.add_qc(name, value, comment, utcnow, toHeader=False)
