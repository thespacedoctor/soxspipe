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
from tests.real_data.phase3_products import (
    ExpectedProduct,
    find_phase3_files,
    parse_product_name,
    phase3_product_problems,
)
from tests.real_data.reporting import report

pytestmark = pytest.mark.real_data

VIS_STARE_SOF = "20260124T080811_VIS_1X1_1_STARE_OBJ_SLIT5_0_300_0S_SOXS_CD-325613.sof"
NIR_STARE_SOF = "20260124T080809_NIR_3_STARE_OBJ_SLIT5_0_150_0S_SOXS_CD-325613.sof"
# THE DATA ORGANISER NAMES THE TABLE OF THE `base` SESSION THAT THE GATE REDUCES IN
SOF_MAP_TABLE = "sof_map_base"

EXPECTED_PRODUCTS = (
    ExpectedProduct(arms=("VIS", "NIR"), mode="STARE"),
    ExpectedProduct(arms=("NIR",), mode="OFFSET"),
)
# ONLY A JOINED PRODUCT HAS THESE: THE EXPOSURE TIMES OF THE ARMS AS A COLUMN, AND THE SCALE OF THE NIR ARM
JOINED_COLUMN = "EXPOSURE"
JOINED_CARD = "ESO QC NIR SCALE"


def _read_only(workspace: Path) -> sqlite3.Connection:
    # READ-ONLY, SO A MISSING DATABASE RAISES INSTEAD OF BEING CREATED EMPTY
    return sqlite3.connect(f"{(workspace / 'soxspipe.db').as_uri()}?mode=ro", uri=True)


def _product_of(workspace: Path, arms: tuple[str, ...], mode: str) -> Path:
    paths = [
        path
        for path in find_phase3_files(workspace)
        if (name := parse_product_name(path.name)) and name.arms == arms and name.mode == mode and not name.isFailed
    ]
    assert len(paths) == 1, f"expected one {'+'.join(arms)} {mode} product, found {paths}"
    return paths[0]


def test_the_stare_arms_are_one_template_run(reduced_workspace: Path) -> None:
    connection = _read_only(reduced_workspace)
    try:
        arms, warnings = read_science_arms(connection, SOF_MAP_TABLE)
    finally:
        connection.close()
    armsBySof = {arm.sof: arm for arm in arms}
    visArm = armsBySof[VIS_STARE_SOF]
    nirArm = armsBySof[NIR_STARE_SOF]

    report("stare template runs", sorted(visArm.templateRuns))
    assert not warnings
    assert (visArm.arm, nirArm.arm) == ("VIS", "NIR")
    assert (visArm.mode, nirArm.mode) == ("STARE", "STARE")
    assert visArm.unusableFrames == nirArm.unusableFrames == 0
    # ONE `(OBS ID, TPL START)` SET, AND NOT AN EMPTY ONE: THIS IS WHAT PAIRS THE ARMS IN A JOIN SOF
    assert visArm.templateRuns
    assert visArm.templateRuns == nirArm.templateRuns


def test_the_gate_writes_the_expected_phase_3_products_and_the_checker_passes_them(reduced_workspace: Path) -> None:
    problems = phase3_product_problems(reduced_workspace, EXPECTED_PRODUCTS)

    report("phase 3 products", [path.name for path in find_phase3_files(reduced_workspace)])
    report("phase 3 problems", len(problems))
    assert not problems, "Phase 3 product problems in the gate's workspace:\n" + "\n".join(problems)


def test_the_stare_product_joins_both_arms(reduced_workspace: Path) -> None:
    product = _product_of(reduced_workspace, ("VIS", "NIR"), "STARE")

    with fits.open(product) as hdus:
        table = hdus[1].data
        nirScale = hdus[0].header[JOINED_CARD]
        report("joined columns", table.names)
        report("joined NIR scale", nirScale)
        report("joined object", hdus[0].header["OBJECT"])
        assert JOINED_COLUMN in table.names
        assert hdus[0].header["ESO TPL START"] == "2026-01-24T08:07:48"
    # THE JOIN SCALES THE NIR ARM TO THE UV-VIS ARM, SO A SCALE OF ZERO OR LESS IS A BROKEN JOIN
    assert nirScale > 0


def test_the_offset_product_holds_the_nir_arm_alone(reduced_workspace: Path) -> None:
    product = _product_of(reduced_workspace, ("NIR",), "OFFSET")

    with fits.open(product) as hdus:
        report("single-arm columns", hdus[1].data.names)
        assert JOINED_COLUMN not in hdus[1].data.names
        assert JOINED_CARD not in hdus[0].header
