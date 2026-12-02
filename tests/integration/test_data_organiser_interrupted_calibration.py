"""Integration contracts for the dependents of an interrupted calibration and of a calibration that recovers (DY-2513).

The state is the K4x state of the DY-1711 hunt: two spatial solutions, a flux standard and a science stare. The
standard takes the two nearest spatial solutions, and the stare takes the standard's response.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from soxspipe.commonutils.interrupted_run import write_interrupted_marker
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
    assert _status_row(organiser, standard) == {(None, "pass", None, 1)} or _status_row(organiser, standard) == {
        ("pass", "pass", None, 1)
    }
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
