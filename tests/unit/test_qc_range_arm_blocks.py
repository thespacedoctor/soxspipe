"""The QC-range writer of the data organiser writes the ranges of every arm block of a recipe, UVB included
(DY-2698)."""

from __future__ import annotations

import copy
import sqlite3
from pathlib import Path
from typing import Any

import pytest
import yaml

import soxspipe
from soxspipe.commonutils import data_organiser as data_organiser_class

pytestmark = pytest.mark.unit

PACKAGE_DIR = Path(soxspipe.__file__).resolve().parent
QC_RANGE_SQL_FRAGMENT = "set qc_value_min = ?, qc_value_max = ?"


def _organiser(settings: dict[str, Any]) -> Any:
    """A `data_organiser` carrying only the attributes the QC-range writer reads."""
    organiser = data_organiser_class.__new__(data_organiser_class)
    organiser.sessionId = "base"
    organiser.settings = settings
    return organiser


def _default_settings(instrument: str) -> dict[str, Any]:
    with open(PACKAGE_DIR / f"{instrument}_default_settings.yaml", encoding="utf-8") as stream:
        return yaml.safe_load(stream)


def _range_params(settings: dict[str, Any]) -> list[tuple]:
    """The bound parameters of every range-setting query, in the order the writer builds them."""
    queries = _organiser(settings)._qc_acceptable_range_queries()
    return [params for sql, params in queries if QC_RANGE_SQL_FRAGMENT in sql]


def _acq_vis_nir_range_params(settings: dict[str, Any]) -> list[tuple]:
    """The range parameters the writer built before DY-2698, when it looped over `acq`, `vis` and `nir` only."""
    params = []
    for recipe, recipeSettings in settings.items():
        if recipe[:5] != "soxs-":
            continue
        for arm in ["acq", "vis", "nir"]:
            if arm in recipeSettings and "qc-acceptable-ranges" in recipeSettings[arm]:
                for key, (low, high) in recipeSettings[arm]["qc-acceptable-ranges"].items():
                    params.append((low, high, recipe, f"%{arm.upper()}%", key.upper().replace("-", " ")))
        for key, (low, high) in recipeSettings.get("qc-acceptable-ranges", {}).items():
            params.append((low, high, recipe, key.upper().replace("-", " ")))
    return params


def _xsh_settings_with_uvb_ranges() -> dict[str, Any]:
    settings = copy.deepcopy(_default_settings("xsh"))
    settings["soxs-mflat"]["uvb"]["qc-acceptable-ranges"] = {"n-low-sens": [0, 50]}
    settings["soxs-mflat"]["vis"]["qc-acceptable-ranges"] = {"n-low-sens": [0, 70]}
    return settings


def test_the_writer_builds_a_query_for_a_uvb_range_of_x_shooter_settings() -> None:
    # ACT
    params = _range_params(_xsh_settings_with_uvb_ranges())

    # ASSERT
    assert (0, 50, "soxs-mflat", "%UVB%", "N LOW SENS") in params
    assert (0, 70, "soxs-mflat", "%VIS%", "N LOW SENS") in params


def test_the_writer_sets_a_uvb_range_on_the_uvb_rows_only_in_a_real_database() -> None:
    # ARRANGE
    connection = sqlite3.connect(":memory:")
    connection.execute(
        "create table quality_control (soxspipe_recipe text, qc_name text, qc_order text, qc_value_min real, "
        "qc_value_max real, qc_flag text, qc_value text, sof_name text)"
    )
    connection.executemany(
        "insert into quality_control values (?, ?, ?, ?, ?, ?, ?, ?)",
        [
            ("soxs-mflat", "N LOW SENS", "-1", None, None, "pass", "60", "2024.01.01_mflat_UVB_1x1_fast.sof"),
            ("soxs-mflat", "N LOW SENS", "-1", None, None, "pass", "60", "2024.01.01_mflat_VIS_1x1_fast.sof"),
        ],
    )
    connection.execute("create table product_frames (sof text, status_base text)")
    organiser = _organiser(_xsh_settings_with_uvb_ranges())

    # ACT
    for sqlQuery, sqlParams in organiser._qc_acceptable_range_queries():
        connection.execute(sqlQuery, sqlParams)

    # ASSERT
    rows = connection.execute(
        "select sof_name, qc_value_min, qc_value_max, qc_flag from quality_control order by sof_name"
    ).fetchall()
    connection.close()
    assert rows == [
        ("2024.01.01_mflat_UVB_1x1_fast.sof", 0, 50, "fail"),
        ("2024.01.01_mflat_VIS_1x1_fast.sof", 0, 70, "pass"),
    ]


def test_the_writer_builds_the_same_queries_for_the_soxs_default_settings_as_before() -> None:
    # ARRANGE
    settings = _default_settings("soxs")

    # ACT
    params = _range_params(settings)

    # ASSERT
    assert params == _acq_vis_nir_range_params(settings)


def test_the_writer_builds_the_same_queries_for_soxs_settings_with_an_acq_block_as_before() -> None:
    # ARRANGE
    settings = copy.deepcopy(_default_settings("soxs"))
    settings["soxs-mdark"] = {"acq": {"qc-acceptable-ranges": {"ron": [0, 9]}}, **settings["soxs-mdark"]}

    # ACT
    params = _range_params(settings)

    # ASSERT
    assert params == _acq_vis_nir_range_params(settings)
    assert (0, 9, "soxs-mdark", "%ACQ%", "RON") in params
