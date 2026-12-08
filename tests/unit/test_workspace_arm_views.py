"""The per-arm raw and product views of the workspace database come from one definition (DY-2669)."""

from __future__ import annotations

import sqlite3

import pytest

from soxspipe.commonutils.workspace_arm_views import (
    ARMS,
    _create_view_if_missing,
    arm_view_sql,
    ensure_arm_views,
)

pytestmark = pytest.mark.unit

RAW_COLUMNS = '"eso seq arm" text, "eso dpr type" text, "eso dpr tech" text, "eso dpr catg" text'
SORT_COLUMNS = 'binning text, rospeed text, slitmask text, "mjd-obs" real, file text'


def _arm_free_names(arm: str) -> set[str]:
    """The view names of ``arm`` with the arm token replaced, so the arms can be compared."""
    return {name.replace(f"_{arm.lower()}_", "_ARM_") for name in arm_view_sql(arm)}


@pytest.fixture(name="database")
def database_fixture():
    connection = sqlite3.connect(":memory:")
    connection.execute(f"create table raw_frames ({RAW_COLUMNS}, {SORT_COLUMNS})")
    connection.execute(f"create table product_frames ({RAW_COLUMNS}, recipe text, {SORT_COLUMNS})")
    yield connection
    connection.close()


def test_the_uvb_arm_has_a_counterpart_of_every_vis_view() -> None:
    assert _arm_free_names("UVB") == _arm_free_names("VIS")


def test_a_uvb_view_selects_uvb_frames_where_the_vis_view_selects_vis_frames() -> None:
    visSql = arm_view_sql("VIS")["raw_01_vis_mbias"]
    uvbSql = arm_view_sql("UVB")["raw_01_uvb_mbias"]

    assert uvbSql == visSql.replace("raw_01_vis_mbias", "raw_01_uvb_mbias").replace("'VIS'", "'UVB'")


def test_the_views_of_an_unknown_arm_are_refused() -> None:
    with pytest.raises(ValueError, match="XSH"):
        arm_view_sql("XSH")


def test_the_nir_arm_keeps_its_own_views_and_sort_keys() -> None:
    sql = arm_view_sql("NIR")

    assert "raw_02_nir_mdark" in sql
    assert "binning" not in sql["product_03_nir_dsol"]
    assert "binning, rospeed" in arm_view_sql("UVB")["product_03_uvb_dsol"]


def test_ensure_arm_views_creates_every_view_of_every_arm(database: sqlite3.Connection) -> None:
    ensure_arm_views(database.cursor())

    created = {row[0] for row in database.execute("select name from sqlite_master where type = 'view'")}
    assert created == {name for arm in ARMS for name in arm_view_sql(arm)}


def test_ensure_arm_views_stores_the_generated_text(database: sqlite3.Connection) -> None:
    ensure_arm_views(database.cursor())

    stored = dict(database.execute("select name, sql from sqlite_master where type = 'view'"))
    assert stored["raw_08_uvb_stare_science"] == arm_view_sql("UVB")["raw_08_uvb_stare_science"]


def test_ensure_arm_views_keeps_a_view_the_database_already_has(database: sqlite3.Connection) -> None:
    database.execute("create view `raw_01_vis_mbias` as select 1 as kept")

    ensure_arm_views(database.cursor())

    assert database.execute("select kept from raw_01_vis_mbias").fetchall() == [(1,)]
    assert database.execute("select count(*) from sqlite_master where name = 'raw_01_uvb_mbias'").fetchone() == (1,)


def test_ensure_arm_views_is_idempotent(database: sqlite3.Connection) -> None:
    ensure_arm_views(database.cursor())
    before = database.execute("select name, sql from sqlite_master order by name").fetchall()

    ensure_arm_views(database.cursor())

    assert database.execute("select name, sql from sqlite_master order by name").fetchall() == before


def test_a_uvb_view_returns_only_the_uvb_frames_of_its_type_in_binning_order(database: sqlite3.Connection) -> None:
    rows = [
        ("UVB", "BIAS", None, None, "2x2", "fast", "", 2.0, "uvb-b.fits"),
        ("UVB", "BIAS", None, None, "1x1", "fast", "", 1.0, "uvb-a.fits"),
        ("VIS", "BIAS", None, None, "1x1", "fast", "", 1.0, "vis.fits"),
        ("UVB", "DARK", None, None, "1x1", "fast", "", 1.0, "uvb-dark.fits"),
    ]
    database.executemany("insert into raw_frames values (?,?,?,?,?,?,?,?,?)", rows)
    ensure_arm_views(database.cursor())

    files = [row[0] for row in database.execute("select file from raw_01_uvb_mbias")]

    assert files == ["uvb-a.fits", "uvb-b.fits"]


def test_a_statement_that_does_not_create_a_view_is_refused() -> None:
    with pytest.raises(ValueError, match="not a `CREATE VIEW` statement"):
        _create_view_if_missing("DROP VIEW `raw_01_vis_mbias`")
