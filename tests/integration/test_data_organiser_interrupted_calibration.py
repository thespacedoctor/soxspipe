"""Integration contracts for the dependents of an interrupted calibration and of a calibration that recovers (DY-2513).

The state is the K4x state of the DY-1711 hunt: two spatial solutions, a flux standard and a science stare. The
standard takes the two nearest spatial solutions, and the stare takes the standard's response.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from soxspipe.commonutils.interrupted_run import write_interrupted_marker
from soxspipe.commonutils.recovered_pending import pending_recoveries, write_recovered_pending
from soxspipe.commonutils.stale_files_pending import pending_stale_files
from tests.factories import (
    flux_standard_stare,
    pinhole_frame,
    raw_flat_run_table,
    raw_frame_table,
    spatial_solution_arc,
)
from tests.integration.test_data_organiser_late_frames import _product_paths, _seed_status, _status_row, _touch

pytestmark = pytest.mark.integration

SLIT = "SLIT5.0"
SESSION = "science"
QC_FAILURE = "QC check failed: a QC value is outside its acceptable range"


def _second_spatial_solution_arc():
    """Return a spatial-solution arc that is farther in time from the standard than the first one."""
    frame = pinhole_frame(raw_frame_table(), "spat-2", "LAMP,WAVE", "2024-01-02T10:04:00", "2024-01-02T10:04:05")
    frame["eso dpr tech"] = "ECHELLE,MULTI-PINHOLE"
    frame["mjd-obs"] = 60311.6
    return frame


def _wide_slit(frames):
    return frames.assign(slit=SLIT)


def _science_stare():
    """Return one OB of science stare exposures, taken after the standard."""
    frames = flux_standard_stare()
    return frames.assign(
        **{
            "eso dpr type": "OBJECT",
            "eso obs id": "301",
            "eso obs name": "TARGET",
            "eso obs targ name": "TARGET",
            "file": ["sci-1.fits", "sci-2.fits"],
            "filepath": ["./raw/2024-01-01/sci-1.fits", "./raw/2024-01-01/sci-2.fits"],
            "eso tpl start": "2024-01-02T09:00:00",
            "mjd-obs": [60311.4, 60311.4001],
            "set_first_file": "sci-1.fits",
            "slit": SLIT,
        }
    )


@pytest.fixture
def k4x_workspace(workspace_with_frames):
    """A prepared workspace holding two spatial solutions, a flux standard and a science stare."""
    return workspace_with_frames(
        raw_flat_run_table(range(1, 11), slit=SLIT),
        extraFrames=[
            spatial_solution_arc(),
            _second_spatial_solution_arc(),
            _wide_slit(flux_standard_stare()),
            _science_stare(),
        ],
    )


def _sof(organiser, recipe, order=0):
    rows = organiser.conn.execute(
        'SELECT DISTINCT sof FROM product_frames WHERE recipe = ? ORDER BY "mjd-obs", sof', (recipe,)
    ).fetchall()
    return rows[order][0]


def _calibrations(organiser, sof, recipe):
    """Return the files the SOF lists that were made by ``recipe``."""
    rows = organiser.conn.execute(
        f"SELECT DISTINCT m.file FROM sof_map_{SESSION} m JOIN product_frames p ON p.file = m.file "  # noqa: S608
        "WHERE m.sof = ? AND p.recipe = ?",
        (sof, recipe),
    ).fetchall()
    return {row[0] for row in rows}


def _is_listed(organiser, sof):
    return organiser.conn.execute(f"SELECT 1 FROM sof_map_{SESSION} WHERE sof = ?", (sof,)).fetchone() is not None  # noqa: S608


def _complete(organiser, sof):
    return {
        row[0] for row in organiser.conn.execute("SELECT DISTINCT complete FROM product_frames WHERE sof = ?", (sof,))
    }


def _interrupt(organiser, sof):
    """Leave ``sof`` as a run that was killed before it recorded a verdict: status `fail` and an interrupted marker."""
    _seed_status(organiser, SESSION, sof, "fail")
    write_interrupted_marker(organiser.conn.cursor(), SESSION, sof)
    organiser.conn.commit()


def _fail_qc(organiser, sof):
    _seed_status(organiser, SESSION, sof, "fail")
    organiser.conn.execute("UPDATE product_frames SET error_message = ? WHERE sof = ?", (QC_FAILURE, sof))
    organiser.conn.commit()


def _refresh(organiser, **kwargs):
    organiser.session_refresh(silent=True, **kwargs)


def test_no_fallback_while_the_nearest_spatial_solution_is_interrupted(k4x_workspace) -> None:
    # ARRANGE
    organiser = k4x_workspace
    standard = _sof(organiser, "stare_std")
    nearest = _sof(organiser, "spat_solution", 0)
    assert len(_calibrations(organiser, standard, "spat_solution")) == 2
    _interrupt(organiser, nearest)

    # ACT
    _refresh(organiser)

    # ASSERT: THE STANDARD WAITS; IT IS NOT REBUILT FROM THE OTHER SPATIAL SOLUTION
    assert _complete(organiser, standard) == {0}
    assert not _is_listed(organiser, standard)
    assert not (Path(organiser.sessionPath) / "sof" / standard).exists()


def test_the_science_stare_waits_while_the_standard_waits_for_an_interrupted_calibration(k4x_workspace) -> None:
    # ARRANGE
    organiser = k4x_workspace
    stare = _sof(organiser, "stare_obj")
    _interrupt(organiser, _sof(organiser, "spat_solution", 0))

    # ACT
    _refresh(organiser)

    # ASSERT
    assert _complete(organiser, stare) == {0}


def test_a_spatial_solution_that_failed_its_qc_still_makes_the_standard_fall_back(k4x_workspace) -> None:
    # ARRANGE
    organiser = k4x_workspace
    standard = _sof(organiser, "stare_std")
    failed, other = _sof(organiser, "spat_solution", 0), _sof(organiser, "spat_solution", 1)
    _fail_qc(organiser, failed)

    # ACT
    _refresh(organiser)

    # ASSERT
    assert _complete(organiser, standard) == {1}
    listed = _calibrations(organiser, standard, "spat_solution")
    assert listed and all(other.split("_SPAT")[0] in name for name in listed)


def test_the_standard_is_built_once_the_interrupted_spatial_solution_passes(k4x_workspace) -> None:
    # ARRANGE
    organiser = k4x_workspace
    standard = _sof(organiser, "stare_std")
    nearest = _sof(organiser, "spat_solution", 0)
    _interrupt(organiser, nearest)
    _refresh(organiser)
    _seed_status(organiser, SESSION, nearest, "pass")

    # ACT
    _refresh(organiser, failure=False)

    # ASSERT
    assert _complete(organiser, standard) == {1}
    assert len(_calibrations(organiser, standard, "spat_solution")) == 2


def _fall_back_then_recover(organiser):
    """Fail the nearest spatial solution's QC so the standard and the stare fall back, then recover it.

    Return the recovered SOF, the standard and the stare, and the stale products that were written for the last two.
    """
    nearest = _sof(organiser, "spat_solution", 0)
    standard, stare = _sof(organiser, "stare_std"), _sof(organiser, "stare_obj")
    _fail_qc(organiser, nearest)
    _refresh(organiser)
    assert len(_calibrations(organiser, standard, "spat_solution")) == 2
    for sof in (standard, stare):
        _seed_status(organiser, SESSION, sof, "pass")
    stale = []
    for sof in (standard, stare):
        for product in _product_paths(organiser, sof):
            _touch(product)
            stale.append(product)
    _seed_status(organiser, SESSION, nearest, "pass")
    organiser.conn.execute("UPDATE product_frames SET error_message = NULL WHERE sof = ?", (nearest,))
    organiser.conn.commit()
    return nearest, standard, stare, stale


def test_a_recovered_spatial_solution_rebuilds_the_standard_and_the_stare_from_it(k4x_workspace) -> None:
    # ARRANGE
    organiser = k4x_workspace
    nearest, standard, stare, _ = _fall_back_then_recover(organiser)
    fallback = _calibrations(organiser, standard, "spat_solution")

    # ACT
    _refresh(organiser, failure=False, recoveredSofs=[nearest])

    # ASSERT: BOTH ARE QUEUED AGAIN AND COMPLETE ON THE RECOVERED SPATIAL SOLUTION
    assert [_status_row(organiser, sof) for sof in (standard, stare)] == [{(None, None, None, 1)}] * 2
    rebuilt = _calibrations(organiser, standard, "spat_solution")
    assert rebuilt and rebuilt.isdisjoint(fallback)
    assert all(nearest.split("_SPAT")[0] in name for name in rebuilt)


def test_a_recovered_spatial_solution_deletes_the_stale_products_of_its_dependents(k4x_workspace) -> None:
    # ARRANGE
    organiser = k4x_workspace
    nearest, _, _, stale = _fall_back_then_recover(organiser)
    assert stale and all(path.exists() for path in stale)

    # ACT
    _refresh(organiser, failure=False, recoveredSofs=[nearest])

    # ASSERT
    assert not any(path.exists() for path in stale)


def test_the_rebuild_says_which_sof_is_rebuilt_and_which_calibration_it_now_uses(k4x_workspace) -> None:
    # ARRANGE
    organiser = k4x_workspace
    nearest, standard, stare, _ = _fall_back_then_recover(organiser)
    recoveredFile = nearest.replace("_SPAT_SOLUTION_", "_SSOL_").replace(".sof", ".fits")

    # ACT
    _refresh(organiser, failure=False, recoveredSofs=[nearest])

    # ASSERT
    lines = [message for level, message in organiser.log.messages if level == "print" and "Rebuilding" in message]
    standardLine = next(line for line in lines if standard in line)
    assert recoveredFile in standardLine
    assert any(stare in line for line in lines)


def test_a_recovery_rebuilds_nothing_for_dependents_that_already_use_the_calibration(k4x_workspace) -> None:
    # ARRANGE
    organiser = k4x_workspace
    nearest = _sof(organiser, "spat_solution", 0)
    standard = _sof(organiser, "stare_std")
    _seed_status(organiser, SESSION, standard, "pass")
    stale = list(_product_paths(organiser, standard))
    for product in stale:
        _touch(product)

    # ACT
    _refresh(organiser, failure=False, recoveredSofs=[nearest])

    # ASSERT
    assert _status_row(organiser, standard) == {("pass", "pass", None, 1)}
    assert all(path.exists() for path in stale)


def test_a_plain_refresh_leaves_a_dependent_on_its_fallback(k4x_workspace) -> None:
    # ARRANGE
    organiser = k4x_workspace
    nearest, standard, _, stale = _fall_back_then_recover(organiser)
    fallback = _calibrations(organiser, standard, "spat_solution")

    # ACT
    _refresh(organiser)

    # ASSERT: ONLY A RECOVERY REBUILDS, SO A NEARER CALIBRATION THAT ARRIVES LATER DOES NOT CHURN BUILT PRODUCTS
    assert _calibrations(organiser, standard, "spat_solution") == fallback
    assert all(path.exists() for path in stale)


def _record_recovery(organiser, sof):
    """Write the recovery row that a recipe writes together with its `pass`, and stop before the refresh."""
    write_recovered_pending(organiser.conn.cursor(), SESSION, [sof])
    organiser.conn.commit()


def _set_row_counts(organiser, *sofs):
    return {
        sof: organiser.conn.execute("SELECT COUNT(*) FROM raw_frame_sets WHERE sof = ?", (sof,)).fetchone()[0]
        for sof in sofs
    }


def _warnings(organiser):
    return [message for level, message in organiser.log.messages if level == "warning"]


def _rebuilding_lines(organiser):
    return [message for level, message in organiser.log.messages if level == "print" and "Rebuilding" in message]


def test_a_recovery_recorded_before_a_kill_rebuilds_the_dependents_on_the_next_refresh(k4x_workspace) -> None:
    # ARRANGE: THE RECIPE PASSED AND WROTE ITS ROW, THEN THE PROCESS DIED BEFORE THE REFRESH
    organiser = k4x_workspace
    nearest, standard, stare, _ = _fall_back_then_recover(organiser)
    fallback = _calibrations(organiser, standard, "spat_solution")
    _record_recovery(organiser, nearest)

    # ACT: THE NEXT REFRESH IS TOLD NOTHING
    _refresh(organiser, failure=False)

    # ASSERT
    assert [_status_row(organiser, sof) for sof in (standard, stare)] == [{(None, None, None, 1)}] * 2
    assert _calibrations(organiser, standard, "spat_solution").isdisjoint(fallback)


def test_a_rebuild_deletes_the_recovery_row_once_it_is_committed(k4x_workspace) -> None:
    # ARRANGE
    organiser = k4x_workspace
    nearest, _, _, _ = _fall_back_then_recover(organiser)
    _record_recovery(organiser, nearest)

    # ACT
    _refresh(organiser, failure=False)

    # ASSERT
    assert pending_recoveries(organiser.conn, SESSION) == frozenset()


def test_a_rebuild_leaves_one_set_row_for_each_rebuilt_sof(k4x_workspace) -> None:
    # ARRANGE
    organiser = k4x_workspace
    nearest, standard, stare, _ = _fall_back_then_recover(organiser)
    before = _set_row_counts(organiser, standard, stare)

    # ACT
    _refresh(organiser, failure=False, recoveredSofs=[nearest])

    # ASSERT
    assert before == {standard: 1, stare: 1}
    assert _set_row_counts(organiser, standard, stare) == before


def test_a_dependent_that_is_running_is_not_reset_and_its_recovery_stays_pending(k4x_workspace) -> None:
    # ARRANGE: THE STANDARD IS RUNNING AGAIN, SO IT HAS A MARKER AND A `fail` STATUS
    organiser = k4x_workspace
    nearest, standard, stare, stale = _fall_back_then_recover(organiser)
    fallback = _calibrations(organiser, standard, "spat_solution")
    _interrupt(organiser, standard)
    _record_recovery(organiser, nearest)

    # ACT
    _refresh(organiser, failure=False)

    # ASSERT
    assert _calibrations(organiser, standard, "spat_solution") == fallback
    assert standard not in "".join(_rebuilding_lines(organiser))
    assert any(standard in message for message in _warnings(organiser))
    assert pending_recoveries(organiser.conn, SESSION) == frozenset({nearest})
    assert any(path.exists() for path in stale)


def test_a_dependent_that_finished_is_rebuilt_by_a_later_refresh_that_kept_the_recovery_pending(k4x_workspace) -> None:
    # ARRANGE
    organiser = k4x_workspace
    nearest, standard, _, _ = _fall_back_then_recover(organiser)
    fallback = _calibrations(organiser, standard, "spat_solution")
    _interrupt(organiser, standard)
    _record_recovery(organiser, nearest)
    _refresh(organiser, failure=False)
    _seed_status(organiser, SESSION, standard, "pass")
    organiser.conn.execute("DELETE FROM interrupted_runs WHERE sof = ?", (standard,))
    organiser.conn.commit()

    # ACT
    _refresh(organiser, failure=False)

    # ASSERT
    assert _calibrations(organiser, standard, "spat_solution").isdisjoint(fallback)
    assert pending_recoveries(organiser.conn, SESSION) == frozenset()


def test_a_dependent_with_no_frames_in_the_sof_map_is_warned_about_and_not_announced_as_rebuilt(
    k4x_workspace,
) -> None:
    # ARRANGE: AN OLDER BUILD LEFT THE STANDARD WITH PRODUCT LISTINGS BUT NONE OF ITS RAW FRAMES IN THE MAP
    organiser = k4x_workspace
    nearest, standard, _, _ = _fall_back_then_recover(organiser)
    organiser.conn.execute(
        f"DELETE FROM sof_map_{SESSION} WHERE sof = ? AND filepath IN (SELECT filepath FROM raw_frames)",  # noqa: S608
        (standard,),
    )
    organiser.conn.commit()

    # ACT
    _refresh(organiser, failure=False, recoveredSofs=[nearest])

    # ASSERT
    assert not any(standard in line and "passes now" in line for line in _rebuilding_lines(organiser))
    assert any(standard in message for message in _warnings(organiser))
    assert pending_recoveries(organiser.conn, SESSION) == frozenset()


def test_a_sof_built_from_a_rebuilt_consumer_is_rebuilt_too(k4x_workspace) -> None:
    # ARRANGE: A THIRD SOF, TWO LEVELS BELOW THE STANDARD, TAKES THE STARE'S PRODUCT AS AN INPUT
    organiser = k4x_workspace
    nearest, standard, stare, _ = _fall_back_then_recover(organiser)
    deeper = "DEEPER.sof"
    stareProduct = organiser.conn.execute("SELECT filepath FROM product_frames WHERE sof = ?", (stare,)).fetchone()[0]
    rawFilepath = organiser.conn.execute(
        f"SELECT filepath FROM sof_map_{SESSION} WHERE sof = ? AND filepath IN (SELECT filepath FROM raw_frames)",  # noqa: S608
        (stare,),
    ).fetchone()[0]
    organiser.conn.executemany(
        f"INSERT INTO sof_map_{SESSION} (sof, filepath) VALUES (?, ?)",  # noqa: S608
        [(deeper, rawFilepath), (deeper, stareProduct)],
    )
    organiser.conn.execute(
        "INSERT INTO product_frames (sof, file, filepath, recipe, complete, status_science) "
        "VALUES (?, 'deeper.fits', './reduced/deeper.fits', 'stare_obj', 1, 'pass')",
        (deeper,),
    )
    organiser.conn.commit()

    # ACT
    _refresh(organiser, failure=False, recoveredSofs=[nearest])

    # ASSERT
    assert deeper in "".join(_rebuilding_lines(organiser))
    assert organiser.conn.execute(
        "SELECT complete, status_science FROM product_frames WHERE sof = ?", (deeper,)
    ).fetchall() == [(0, None)]


def test_the_incomplete_sets_report_says_which_interrupted_calibration_a_stare_waits_for(k4x_workspace) -> None:
    # ARRANGE
    organiser = k4x_workspace
    nearest = _sof(organiser, "spat_solution", 1)
    _interrupt(organiser, nearest)
    _refresh(organiser)

    # ACT
    groups = organiser._missing_calibrations_by_group()

    # ASSERT
    reasons = [reasonsByType for _, _, reasonsByType, _ in groups if "spat_solution" in reasonsByType]
    assert reasons
    assert all(reason["spat_solution"] == f"interrupted, waiting for {nearest}" for reason in reasons)


def test_a_dependent_that_failed_its_qc_on_the_fallback_is_rebuilt_from_the_recovered_calibration(
    k4x_workspace,
) -> None:
    # ARRANGE: THE STANDARD FAILED ITS QC (NO MARKER), SO IT IS NOT RUNNING
    organiser = k4x_workspace
    nearest, standard, _, _ = _fall_back_then_recover(organiser)
    fallback = _calibrations(organiser, standard, "spat_solution")
    _fail_qc(organiser, standard)
    _record_recovery(organiser, nearest)

    # ACT
    _refresh(organiser, failure=False)

    # ASSERT
    assert _calibrations(organiser, standard, "spat_solution").isdisjoint(fallback)
    assert any(standard in line for line in _rebuilding_lines(organiser))
    assert pending_recoveries(organiser.conn, SESSION) == frozenset()


def test_a_requeue_that_fails_part_way_changes_nothing_and_keeps_the_recovery_pending(
    k4x_workspace, monkeypatch
) -> None:
    # ARRANGE: THE LAST WRITE OF THE REQUEUE RAISES AFTER THE SOFS WERE RESET
    organiser = k4x_workspace
    nearest, standard, stare, stale = _fall_back_then_recover(organiser)
    fallback = _calibrations(organiser, standard, "spat_solution")
    _record_recovery(organiser, nearest)

    def fail(*args, **kwargs):
        raise RuntimeError("disk full")

    monkeypatch.setattr("soxspipe.commonutils.calibration_recovery.clear_recovered_pending", fail)

    # ACT
    with pytest.raises(RuntimeError, match="disk full"):
        _refresh(organiser, failure=False)

    # ASSERT: THE RESET WAS ROLLED BACK AND NO PRODUCT WAS DELETED
    assert not organiser.conn.in_transaction
    assert _calibrations(organiser, standard, "spat_solution") == fallback
    assert [_status_row(organiser, sof) for sof in (standard, stare)] == [{("pass", "pass", None, 1)}] * 2
    assert pending_recoveries(organiser.conn, SESSION) == frozenset({nearest})
    assert all(path.exists() for path in stale)


class _Killed(BaseException):
    """Stands in for the signal that kills the process; a `BaseException`, so no `except Exception` catches it."""


def _kill_before_the_stale_files_are_deleted(monkeypatch):
    """Make the requeue die after its transaction commits and before any stale file is deleted (DY-2597)."""

    def die(*args, **kwargs):
        raise _Killed

    monkeypatch.setattr("soxspipe.commonutils.calibration_recovery.delete_stale_files", die)


def test_a_kill_between_the_requeue_commit_and_the_file_delete_still_rebuilds_the_dependents(
    k4x_workspace, monkeypatch
) -> None:
    # ARRANGE: THE REQUEUE COMMITS, THEN THE PROCESS IS KILLED BEFORE THE STALE PRODUCTS ARE DELETED
    organiser = k4x_workspace
    nearest, standard, stare, stale = _fall_back_then_recover(organiser)
    fallback = _calibrations(organiser, standard, "spat_solution")
    _record_recovery(organiser, nearest)
    with monkeypatch.context() as patch:
        _kill_before_the_stale_files_are_deleted(patch)
        with pytest.raises(_Killed):
            _refresh(organiser, failure=False)
    assert all(path.exists() for path in stale)
    recorded = {Path(staleFile.filepath).name for staleFile in pending_stale_files(organiser.conn, SESSION)}
    assert {path.name for path in stale} <= recorded

    # ACT: THE NEXT RUN IS TOLD NOTHING
    _refresh(organiser, failure=False)

    # ASSERT: NO STALE PRODUCT IS LEFT TO MAKE THE RECIPE REFUSE, AND BOTH SOFS ARE QUEUED ON THE RECOVERED CALIBRATION
    assert not any(path.exists() for path in stale)
    assert [_status_row(organiser, sof) for sof in (standard, stare)] == [{(None, None, None, 1)}] * 2
    rebuilt = _calibrations(organiser, standard, "spat_solution")
    assert rebuilt and rebuilt.isdisjoint(fallback)


def test_a_stale_file_that_cannot_be_deleted_is_warned_about_and_deleted_by_the_next_refresh(
    k4x_workspace, monkeypatch
) -> None:
    # ARRANGE: THE FIRST DELETE OF ONE STALE PRODUCT FAILS
    organiser = k4x_workspace
    nearest, _, _, stale = _fall_back_then_recover(organiser)
    stuck = stale[0].resolve()
    realUnlink = Path.unlink

    def refuse(path, *args, **kwargs):
        if path == stuck:
            raise PermissionError("read-only file system")
        return realUnlink(path, *args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(Path, "unlink", refuse)
        _refresh(organiser, failure=False, recoveredSofs=[nearest])
    assert stuck.exists()
    assert any(stuck.name in message for message in _warnings(organiser))

    # ACT
    _refresh(organiser, failure=False)

    # ASSERT
    assert not any(path.exists() for path in stale)
