"""Unit tests for the table that records a recovery until its dependents have been rebuilt (DY-2513)."""

from __future__ import annotations

import sqlite3

import pytest

from soxspipe.commonutils.recovered_pending import (
    clear_recovered_pending,
    ensure_recovered_pending_table,
    pending_recoveries,
    prune_recovered_pending,
    write_recovered_pending,
)

pytestmark = pytest.mark.unit


@pytest.fixture
def connection():
    conn = sqlite3.connect(":memory:")
    conn.execute("create table product_frames (sof text)")
    conn.executemany("insert into product_frames values (?)", [("a.sof",), ("b.sof",), (None,)])
    yield conn
    conn.close()


def test_a_database_with_no_table_has_no_pending_recovery(connection) -> None:
    assert pending_recoveries(connection, "base") == frozenset()


def test_a_written_recovery_is_pending_in_its_own_session_only(connection) -> None:
    # ARRANGE
    cursor = connection.cursor()

    # ACT
    write_recovered_pending(cursor, "base", ["a.sof"])
    write_recovered_pending(cursor, "base", ["a.sof"])

    # ASSERT
    assert pending_recoveries(connection, "base") == frozenset({"a.sof"})
    assert pending_recoveries(connection, "other") == frozenset()


def test_ensure_can_run_twice(connection) -> None:
    cursor = connection.cursor()
    ensure_recovered_pending_table(cursor)
    ensure_recovered_pending_table(cursor)
    assert connection.execute("select count(*) from recovered_pending").fetchone() == (0,)


def test_a_cleared_recovery_is_no_longer_pending_and_the_other_session_keeps_its_row(connection) -> None:
    # ARRANGE
    cursor = connection.cursor()
    write_recovered_pending(cursor, "base", ["a.sof", "b.sof"])
    write_recovered_pending(cursor, "other", ["a.sof"])

    # ACT
    clear_recovered_pending(cursor, "base", ["a.sof"])

    # ASSERT
    assert pending_recoveries(connection, "base") == frozenset({"b.sof"})
    assert pending_recoveries(connection, "other") == frozenset({"a.sof"})


def test_pruning_deletes_the_rows_of_a_sof_the_database_no_longer_holds_despite_a_null_sof_row(connection) -> None:
    # ARRANGE
    cursor = connection.cursor()
    write_recovered_pending(cursor, "base", ["a.sof", "gone.sof"])

    # ACT
    prune_recovered_pending(cursor)

    # ASSERT
    assert pending_recoveries(connection, "base") == frozenset({"a.sof"})
