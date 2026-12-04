"""A `sqlite3` stand-in that replaces `connect` for one module, so a test never patches the global `sqlite3.connect`.

Coverage opens its own SQLite database at every test boundary. A test that patches the global `sqlite3.connect` can
still hold the patch at that moment, which breaks `--cov-context=test` (DY-2630). Set the stand-in on the name
`sqlite3` of the module under test with `monkeypatch.setattr(module, "sqlite3", sqlite3_with_connect(fake))`.
"""

from __future__ import annotations

import sqlite3
from collections.abc import Callable
from typing import Any


class _ScopedSqlite3:
    """Forward every attribute to the real `sqlite3`, except `connect`."""

    def __init__(self, connect: Callable[..., Any]) -> None:
        self.connect = connect

    def __getattr__(self, name: str) -> Any:
        return getattr(sqlite3, name)


def sqlite3_with_connect(connect: Callable[..., Any]) -> _ScopedSqlite3:
    """Return a `sqlite3` stand-in whose `connect` is `connect` and whose other names are the real ones."""
    return _ScopedSqlite3(connect)
