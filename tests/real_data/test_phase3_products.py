"""Acceptance checks for the Phase 3 products of the real-data gate (DY-2375).

The gate reduces one UV-VIS and one NIR stare SOF that are the two arms of one template run, and joins them with
`soxs-join`. It also reduces the NIR arm of an offset observation alone, so its join SOF gives a single-arm product.
The Phase 3 checker has the last word on each product: a product it fails is renamed `_FAILED` by the recipe, and the
checker runs again here on every product that is left. Nod stays with the synthetic tests.
"""

from __future__ import annotations

import sqlite3
from pathlib import Path

import pytest
from astropy.io import fits

from soxspipe.commonutils.join_sofs import read_science_arms
from soxspipe.commonutils.join_spectra import NIR_ARM, VIS_ARM
from tests.real_data.phase3_products import (
    OFFSET_MODE,
    STARE_MODE,
    STARE_NIR_SOF,
    STARE_TPL_START,
    STARE_VIS_SOF,
    ExpectedProduct,
    find_phase3_files,
    find_product,
    phase3_product_problems,
)
from tests.real_data.reporting import report

pytestmark = pytest.mark.real_data

# THE DATA ORGANISER NAMES THE TABLE OF THE `base` SESSION THAT THE GATE REDUCES IN
SOF_MAP_TABLE = "sof_map_base"

JOINED_STARE = ExpectedProduct(arms=(VIS_ARM, NIR_ARM), mode=STARE_MODE)
NIR_OFFSET = ExpectedProduct(arms=(NIR_ARM,), mode=OFFSET_MODE)
EXPECTED_PRODUCTS = (JOINED_STARE, NIR_OFFSET)
# ONLY A JOINED PRODUCT HAS THESE: THE EXPOSURE TIMES OF THE ARMS AS A COLUMN, AND THE SCALE OF THE NIR ARM
JOINED_COLUMN = "EXPOSURE"
JOINED_CARD = "ESO QC NIR SCALE"


def _read_only(workspace: Path) -> sqlite3.Connection:
    # READ-ONLY, SO A MISSING DATABASE RAISES INSTEAD OF BEING CREATED EMPTY
    return sqlite3.connect(f"{(workspace / 'soxspipe.db').as_uri()}?mode=ro", uri=True)


def test_the_stare_arms_are_one_template_run(reduced_workspace: Path) -> None:
    # ARRANGE
    connection = _read_only(reduced_workspace)

    # ACT
    try:
        arms, warnings = read_science_arms(connection, SOF_MAP_TABLE)
    finally:
        connection.close()
    armsBySof = {arm.sof: arm for arm in arms}
    visArm = armsBySof[STARE_VIS_SOF]
    nirArm = armsBySof[STARE_NIR_SOF]
    report("stare template runs", sorted(visArm.templateRuns))

    # ASSERT
    assert not warnings
    assert (visArm.arm, nirArm.arm) == (VIS_ARM, NIR_ARM)
    assert (visArm.mode, nirArm.mode) == (STARE_MODE, STARE_MODE)
    assert visArm.unusableFrames == nirArm.unusableFrames == 0
    # ONE `(OBS ID, TPL START)` SET, AND NOT AN EMPTY ONE: THIS IS WHAT PAIRS THE ARMS IN A JOIN SOF
    assert visArm.templateRuns
    assert visArm.templateRuns == nirArm.templateRuns


def test_the_gate_writes_the_expected_phase_3_products_and_the_checker_passes_them(reduced_workspace: Path) -> None:
    # ACT
    problems = phase3_product_problems(reduced_workspace, EXPECTED_PRODUCTS)
    report("phase 3 products", [path.name for path in find_phase3_files(reduced_workspace)])
    report("phase 3 problems", len(problems))

    # ASSERT
    assert not problems, "Phase 3 product problems in the gate's workspace:\n" + "\n".join(problems)


def test_the_stare_product_joins_both_arms(reduced_workspace: Path) -> None:
    # ARRANGE
    product = find_product(reduced_workspace, JOINED_STARE)

    # ACT
    with fits.open(product) as hdus:
        columns = hdus[1].data.names
        nirScale = hdus[0].header[JOINED_CARD]
        tplStart = hdus[0].header["ESO TPL START"]
        report("joined columns", columns)
        report("joined NIR scale", nirScale)
        report("joined object", hdus[0].header["OBJECT"])

    # ASSERT
    assert JOINED_COLUMN in columns
    assert tplStart == STARE_TPL_START
    # THE JOIN SCALES THE NIR ARM TO THE UV-VIS ARM, SO A SCALE OF ZERO OR LESS IS A BROKEN JOIN
    assert nirScale > 0


def test_the_offset_product_holds_the_nir_arm_alone(reduced_workspace: Path) -> None:
    # ARRANGE
    product = find_product(reduced_workspace, NIR_OFFSET)

    # ACT
    with fits.open(product) as hdus:
        columns = hdus[1].data.names
        hasJoinedCard = JOINED_CARD in hdus[0].header
        report("single-arm columns", columns)

    # ASSERT
    assert JOINED_COLUMN not in columns
    assert not hasJoinedCard
