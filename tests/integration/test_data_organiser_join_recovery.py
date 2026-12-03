"""Integration contracts for a join SOF built on a fallback calibration that later recovers (DY-2599).

A join SOF lists only the merged spectra of its science SOFs, never a raw frame. When a recovered calibration rebuilds
a science SOF, the join that uses its spectrum must be queued again too, or the Phase 3 product keeps the fallback
build. The state is the K4x state of DY-2513: two spatial solutions, a flux standard and a science stare.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from soxspipe.commonutils.join_sofs import JOIN_RECIPE
from soxspipe.commonutils.spectrum_names import FAILED_SUFFIX, preview_file_name, rectified_2d_file_name
from tests.factories import insert_frames
from tests.integration.test_data_organiser_interrupted_calibration import (
    SESSION,
    _fall_back_then_recover,
    _rebuilding_lines,
    _refresh,
    _science_stare,
    _warnings,
    k4x_workspace,  # noqa: F401
)
from tests.integration.test_data_organiser_late_frames import _seed_status, _status_row, _touch

pytestmark = pytest.mark.integration

PH3_STEM = "SOXS_VIS_20240102T080100_STARE_ph3"


def _join_sof(organiser):
    rows = organiser.conn.execute("SELECT DISTINCT sof FROM product_frames WHERE recipe = ?", (JOIN_RECIPE,)).fetchall()
    assert len(rows) == 1
    return rows[0][0]


def _run_join(organiser, join):
    """Record a passing join run: the recipe names its product with the Phase 3 stem and writes its ancillary files.

    Return the Phase 3 product and every ancillary file written beside it.
    """
    folder = Path(organiser.rootDir) / "reduced" / "2024-01-01" / "soxs-join"
    product = folder / f"{PH3_STEM}.fits"
    organiser.conn.execute(
        "UPDATE product_frames SET file = ?, filepath = ? WHERE sof = ?",
        (product.name, f"./reduced/2024-01-01/soxs-join/{product.name}", join),
    )
    organiser.conn.commit()
    _seed_status(organiser, SESSION, join, "pass")
    names = [
        product.name,
        preview_file_name(PH3_STEM),
        rectified_2d_file_name(PH3_STEM, isSkySubtracted=True),
        rectified_2d_file_name(PH3_STEM, isSkySubtracted=False),
        f"{PH3_STEM}{FAILED_SUFFIX}.fits",
    ]
    files = [folder / name for name in names]
    for path in files:
        _touch(path)
    return files


def _join_built_on_a_fallback(organiser):
    """Fall back, run the join on the fallback, then recover the calibration.

    Return the recovered SOF, the join SOF and the Phase 3 files the join wrote.
    """
    nearest, _, _, _ = _fall_back_then_recover(organiser)
    join = _join_sof(organiser)
    return nearest, join, _run_join(organiser, join)


def test_a_join_built_on_a_fallback_is_queued_again_when_the_calibration_recovers(k4x_workspace) -> None:  # noqa: F811
    # ARRANGE: THE STANDARD AND THE STARE FELL BACK, AND THE JOIN OF THE STANDARD'S SPECTRUM RAN ON THE FALLBACK
    organiser = k4x_workspace
    nearest, join, _ = _join_built_on_a_fallback(organiser)

    # ACT
    _refresh(organiser, failure=False, recoveredSofs=[nearest])

    # ASSERT: THE JOIN HAS NO STATUS AND IS COMPLETE, SO THE REDUCER RUNS IT AGAIN
    assert _status_row(organiser, join) == {(None, None, None, 1)}
    assert organiser.conn.execute("SELECT complete FROM raw_frame_sets WHERE sof = ?", (join,)).fetchall() == [(1,)]
    assert not any(join in message for message in _warnings(organiser))


def test_the_rebuild_of_a_join_writes_a_line_that_names_the_join_sof(k4x_workspace) -> None:  # noqa: F811
    # ARRANGE
    organiser = k4x_workspace
    nearest, join, _ = _join_built_on_a_fallback(organiser)

    # ACT
    _refresh(organiser, failure=False, recoveredSofs=[nearest])

    # ASSERT
    assert any(f"`{join}`" in line for line in _rebuilding_lines(organiser))


def test_a_requeued_join_deletes_its_phase3_product_and_ancillary_files(k4x_workspace) -> None:  # noqa: F811
    # ARRANGE
    organiser = k4x_workspace
    nearest, join, files = _join_built_on_a_fallback(organiser)
    assert all(path.exists() for path in files)

    # ACT
    _refresh(organiser, failure=False, recoveredSofs=[nearest])

    # ASSERT
    assert [path.name for path in files if path.exists()] == []


def test_a_requeued_join_keeps_its_sof_map_lines_and_its_phase3_file_name(k4x_workspace) -> None:  # noqa: F811
    # ARRANGE
    organiser = k4x_workspace
    nearest, join, _ = _join_built_on_a_fallback(organiser)
    listed = organiser.conn.execute(f"SELECT filepath FROM sof_map_{SESSION} WHERE sof = ?", (join,)).fetchall()  # noqa: S608

    # ACT
    _refresh(organiser, failure=False, recoveredSofs=[nearest])

    # ASSERT
    assert organiser.conn.execute(f"SELECT filepath FROM sof_map_{SESSION} WHERE sof = ?", (join,)).fetchall() == listed  # noqa: S608
    assert organiser.conn.execute("SELECT file FROM product_frames WHERE sof = ?", (join,)).fetchall() == [
        (f"{PH3_STEM}.fits",)
    ]


def test_a_late_science_frame_queues_the_join_of_its_spectrum_again(k4x_workspace) -> None:  # noqa: F811
    # ARRANGE: THE JOIN RAN, THEN A THIRD EXPOSURE OF THE SCIENCE STARE'S OB ARRIVES
    organiser = k4x_workspace
    join = _join_sof(organiser)
    files = _run_join(organiser, join)
    lateFrame = (
        _science_stare()
        .iloc[[1]]
        .assign(file="sci-3.fits", filepath="./raw/2024-01-01/sci-3.fits", **{"mjd-obs": 60311.4002})
    )
    insert_frames(organiser.conn, lateFrame)
    organiser.conn.commit()

    # ACT
    organiser.prepare(report=False)

    # ASSERT
    assert _status_row(organiser, join) == {(None, None, None, 1)}
    assert [path.name for path in files if path.exists()] == []
    assert not any(join in message for message in _warnings(organiser))
