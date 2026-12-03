"""Unit contracts for the helpers that queue the dependents of a recovered calibration (DY-2513)."""

from __future__ import annotations

import sqlite3

import pytest

from soxspipe.commonutils.calibration_matching import FallbackUse
from soxspipe.commonutils.calibration_recovery import _partition_uses, recovered_products
from soxspipe.commonutils.late_frame_rejoin import PLACEHOLDER_PRODUCT_FILE

pytestmark = pytest.mark.unit


def _use(sof: str) -> FallbackUse:
    return FallbackUse(sof, "spat_solution", ("a",), ("a", "b"))


def test_a_use_is_queued_blocked_or_left_out_by_what_its_sof_is_doing() -> None:
    # ARRANGE
    uses = [_use("QUEUED.sof"), _use("RUNNING.sof"), _use("NOFRAMES.sof")]
    members = {"QUEUED.sof": ("stare_std", frozenset({"raw.fits"})), "RUNNING.sof": ("stare_std", frozenset())}

    # ACT
    queued, blocked, memberless = _partition_uses(uses, members, frozenset({"RUNNING.sof"}))

    # ASSERT
    assert [use.sof for use in queued] == ["QUEUED.sof"]
    assert [use.sof for use in blocked] == ["RUNNING.sof"]
    assert [use.sof for use in memberless] == ["NOFRAMES.sof"]


def test_a_sof_that_failed_its_qc_but_is_not_running_is_queued() -> None:
    queued, blocked, _ = _partition_uses([_use("QC.sof")], {"QC.sof": ("stare_std", frozenset())}, frozenset())

    assert [use.sof for use in queued] == ["QC.sof"]
    assert blocked == []


def test_only_passing_products_with_a_filepath_are_read_for_a_recovered_sof() -> None:
    # ARRANGE
    conn = sqlite3.connect(":memory:")
    conn.execute("CREATE TABLE product_frames (sof TEXT, file TEXT, filepath TEXT, status TEXT)")
    conn.executemany(
        "INSERT INTO product_frames VALUES (?, ?, ?, ?)",
        [
            ("A.sof", "a.fits", "./a.fits", "pass"),
            ("A.sof", "a2.fits", "./a2.fits", "fail"),
            ("A.sof", PLACEHOLDER_PRODUCT_FILE, "./placeholder", "pass"),
            ("B.sof", "b.fits", None, "pass"),
        ],
    )

    # ACT
    products = recovered_products(conn, ["A.sof", "B.sof"])
    conn.close()

    # ASSERT
    assert products == {"A.sof": ["./a.fits"]}
