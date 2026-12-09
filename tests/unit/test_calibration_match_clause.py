"""Unit contracts for `calibration_match_clause`, the SQL that mirrors the matcher's hard matches in a report."""

from __future__ import annotations

import pytest

from soxspipe.commonutils.instrument_identifier import SOXS_INSTRUMENT, XSH_INSTRUMENT
from soxspipe.commonutils.missing_calibrations import calibration_match_clause

pytestmark = pytest.mark.unit


def test_xshooter_nir_clause_ignores_a_read_speed_the_set_holds():
    # ARRANGE: THE SET HOLDS A READ SPEED, BUT THE X-SHOOTER NIR MATCH DOES NOT USE ONE
    calibrationType = "mdark"

    # ACT
    clause, params = calibration_match_clause(calibrationType, "NIR", None, "3", None, instrument=XSH_INSTRUMENT)

    # ASSERT
    assert clause == ""
    assert params == []


def test_xshooter_vis_clause_still_gates_on_the_read_speed():
    # ARRANGE
    calibrationType = "mbias"

    # ACT
    clause, params = calibration_match_clause(calibrationType, "VIS", "1x1", "fast", 1.75, instrument=XSH_INSTRUMENT)

    # ASSERT
    assert clause == " AND rospeed = ? AND binning = ? AND gain = ?"
    assert params == ["fast", "1x1", 1.75]


def test_soxs_nir_clause_still_gates_on_the_read_speed():
    # ARRANGE
    calibrationType = "mdark"

    # ACT
    clause, params = calibration_match_clause(calibrationType, "NIR", None, "3", None, instrument=SOXS_INSTRUMENT)

    # ASSERT
    assert clause == " AND rospeed = ?"
    assert params == ["3"]
