"""The scoped `sqlite3` stand-in replaces `connect` for one module and leaves the global `sqlite3` alone (DY-2630)."""

from __future__ import annotations

import sqlite3

import pytest

from soxspipe.commonutils import workspace_database
from tests.factories.sqlite_scope import sqlite3_with_connect

pytestmark = pytest.mark.unit


def test_the_stand_in_connect_replaces_connect_only_for_the_module_that_holds_the_stand_in(monkeypatch) -> None:
    # ARRANGE
    sentinel = object()
    monkeypatch.setattr(workspace_database, "sqlite3", sqlite3_with_connect(lambda *args, **kwargs: sentinel))

    # ACT
    scopedResult = workspace_database.sqlite3.connect(":memory:")
    globalConnection = sqlite3.connect(":memory:")
    globalConnection.close()

    # ASSERT
    assert scopedResult is sentinel
    assert isinstance(globalConnection, sqlite3.Connection)


def test_the_stand_in_forwards_every_other_name_to_the_real_sqlite3() -> None:
    # ACT
    standIn = sqlite3_with_connect(lambda *args, **kwargs: None)

    # ASSERT
    assert standIn.DatabaseError is sqlite3.DatabaseError
    assert standIn.Connection is sqlite3.Connection
