"""The `raw_frames_valid` view applies the template completeness rule to SOXS frames only (DY-2671)."""

from __future__ import annotations

import sqlite3
from collections.abc import Iterator
from contextlib import closing
from pathlib import Path

import pytest

from soxspipe.commonutils.raw_frames_valid_view import ensure_raw_frames_valid_view, raw_frames_valid_sql

pytestmark = pytest.mark.unit

TEMPLATE_DB = Path(__file__).resolve().parents[2] / "soxspipe" / "resources" / "soxspipe.db"
COLUMNS = (
    'instrume text, "ignore" integer, simulation integer, "eso dpr type" text, "eso dpr tech" text, '
    'set_size integer, "eso tpl nexp" integer, file text, "eso tpl start" text, "eso tpl expno" integer'
)
# THE VIEW BEFORE DY-2671, AS THE TEMPLATE HELD IT: EVERY INSTRUMENT HAD TO HOLD ALL `ESO TPL NEXP` EXPOSURES
LEGACY_SQL = (
    "CREATE VIEW raw_frames_valid as SELECT\n\t*\nFROM\n\traw_frames\nWHERE\n"
    '\t"ignore" = 0 and simulation = 0\n'
    '\tand  (("eso dpr tech"  like "%STARE%") or (set_size = "eso tpl nexp") '
    'or ("eso dpr type" not like "%DARK%" and "eso dpr type" not like "%BIAS%" and set_size = "eso tpl nexp"/2) '
    'or ("eso dpr tech"  like "%NOD%" and set_size % 2 = 0) '
    'or ("eso dpr tech"  like "%OFFSET%" and set_size % 2 = 0))\n'
    '\tand file not in ("SOXS.2026-01-11T02:55:15.959.fits","SOXS.2026-01-11T03:00:49.770.fits")\n'
    '\torder by "eso tpl start", "eso tpl expno" asc'
)
SOXS_FRAME_SHAPES = [
    (dprType, dprTech, setSize, nexp)
    for dprType in ("BIAS", "DARK", "LAMP,FLAT", "STD,FLUX", "OBJECT")
    for dprTech in ("IMAGE", "ECHELLE,SLIT", "ECHELLE,SLIT,STARE", "ECHELLE,SLIT,NODDING", "ECHELLE,SLIT,OFFSET")
    for setSize in (1, 2, 3, 4, 5)
    for nexp in (1, 2, 3, 4, 6, 10)
]


@pytest.fixture(name="database")
def database_fixture() -> Iterator[sqlite3.Connection]:
    connection = sqlite3.connect(":memory:")
    connection.execute(f"create table raw_frames ({COLUMNS})")
    yield connection
    connection.close()


def _add_frame(database: sqlite3.Connection, name: str, **values: object) -> None:
    row = {
        "instrume": "XSHOOTER",
        "ignore": 0,
        "simulation": 0,
        "eso dpr type": "BIAS",
        "eso dpr tech": "IMAGE",
        "set_size": 2,
        "eso tpl nexp": 10,
        "file": name,
        "eso tpl start": "2024-01-02T00:00:00",
        "eso tpl expno": 1,
        **values,
    }
    columns = ", ".join(f'"{column}"' for column in row)
    database.execute(f"insert into raw_frames ({columns}) values ({', '.join('?' for _ in row)})", list(row.values()))  # noqa: S608


def _valid_files(database: sqlite3.Connection) -> list[str]:
    return [row[0] for row in database.execute("select file from raw_frames_valid order by file")]


@pytest.mark.parametrize("rawInstrument", ["XSHOOTER", "SHOOT", "shoot"])
def test_the_view_admits_an_x_shooter_frame_of_an_incomplete_template(
    database: sqlite3.Connection, rawInstrument: str
) -> None:
    # ARRANGE
    database.execute(raw_frames_valid_sql())
    _add_frame(database, "incomplete.fits", instrume=rawInstrument, set_size=2)

    # ACT
    valid = _valid_files(database)

    # ASSERT
    assert valid == ["incomplete.fits"]


def test_the_view_drops_a_soxs_frame_of_an_incomplete_template(database: sqlite3.Connection) -> None:
    # ARRANGE
    database.execute(raw_frames_valid_sql())
    _add_frame(database, "incomplete.fits", instrume="SOXS", set_size=2, **{"eso tpl nexp": 3})

    # ACT
    valid = _valid_files(database)

    # ASSERT
    assert valid == []


def test_the_view_admits_a_soxs_frame_of_a_complete_template(database: sqlite3.Connection) -> None:
    # ARRANGE
    database.execute(raw_frames_valid_sql())
    _add_frame(database, "complete.fits", instrume="SOXS", set_size=3, **{"eso tpl nexp": 3})

    # ACT
    valid = _valid_files(database)

    # ASSERT
    assert valid == ["complete.fits"]


@pytest.mark.parametrize("column", ["ignore", "simulation"])
def test_the_view_drops_an_ignored_or_simulated_x_shooter_frame(database: sqlite3.Connection, column: str) -> None:
    # ARRANGE
    database.execute(raw_frames_valid_sql())
    _add_frame(database, "flagged.fits", **{column: 1})

    # ACT
    valid = _valid_files(database)

    # ASSERT
    assert valid == []


def test_the_view_selects_the_same_soxs_frames_as_the_view_before_dy_2671(database: sqlite3.Connection) -> None:
    # ARRANGE
    for index, (dprType, dprTech, setSize, nexp) in enumerate(SOXS_FRAME_SHAPES):
        _add_frame(
            database,
            f"soxs-{index:04d}.fits",
            instrume="SOXS",
            set_size=setSize,
            **{"eso dpr type": dprType, "eso dpr tech": dprTech, "eso tpl nexp": nexp},
        )
    database.execute(LEGACY_SQL)
    legacy = _valid_files(database)
    database.execute("drop view raw_frames_valid")
    database.execute(raw_frames_valid_sql())

    # ACT
    current = _valid_files(database)

    # ASSERT
    assert 0 < len(legacy) < len(SOXS_FRAME_SHAPES)
    assert current == legacy


def test_ensure_replaces_the_view_of_an_older_workspace(database: sqlite3.Connection) -> None:
    # ARRANGE
    database.execute(LEGACY_SQL)
    _add_frame(database, "incomplete.fits", set_size=2)
    assert _valid_files(database) == []

    # ACT
    ensure_raw_frames_valid_view(database.cursor())

    # ASSERT
    assert _valid_files(database) == ["incomplete.fits"]


def test_ensure_creates_the_view_when_the_database_has_none(database: sqlite3.Connection) -> None:
    # ARRANGE
    _add_frame(database, "incomplete.fits", set_size=2)

    # ACT
    ensure_raw_frames_valid_view(database.cursor())

    # ASSERT
    assert _valid_files(database) == ["incomplete.fits"]


def test_ensure_leaves_a_current_view_as_it_is(database: sqlite3.Connection) -> None:
    # ARRANGE
    ensure_raw_frames_valid_view(database.cursor())
    storedBefore = database.execute("select rowid, sql from sqlite_master where name = 'raw_frames_valid'").fetchall()

    # ACT
    ensure_raw_frames_valid_view(database.cursor())

    # ASSERT
    assert storedBefore
    storedAfter = database.execute("select rowid, sql from sqlite_master where name = 'raw_frames_valid'").fetchall()
    assert storedAfter == storedBefore


def test_the_packaged_template_holds_the_current_view() -> None:
    # ARRANGE
    with closing(sqlite3.connect(f"file:{TEMPLATE_DB}?mode=ro", uri=True)) as template:
        # ACT
        stored = template.execute("select sql from sqlite_master where name = 'raw_frames_valid'").fetchone()[0]

    # ASSERT
    assert stored == raw_frames_valid_sql()
