"""Integration contract: `prepare` turns NIR header cards into the simulation and ignore flags (DY-2394, DY-2714)."""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import Any

import pandas as pd
import pytest
from astropy.io import fits

from soxspipe.commonutils.data_organiser import data_organiser
from tests.conftest import RecordingLogger
from tests.factories import harvestable_raw_fits, workspace_organiser

pytestmark = pytest.mark.integration

# THE MJD OF THE FIRST DARK OF EACH TEMPLATE, ALL IN THE NIGHT STARTING 2024-01-02, AND THE STEP BETWEEN TWO DARKS
TEMPLATE_STARTS_MJD = {"normal": 60311.70, "band": 60311.75, "short": 60311.80}
EXPOSURE_STEP_MJD = 0.008
DARKS_PER_TEMPLATE = 3
LONG_DIT = 600.0
BAND_ONLY_DIT = 300.0
SHORT_DIT = 10.0
SCIENCE_MJD = 60311.85
WARNING_TEXT = "band of light along order 10"


def _nir_dark(path: Path, *, mode: str, temperature: float, slitWheelSimulates: bool, slit: str) -> None:
    """Write a NIR dark whose header holds the cards the DY-2394 rules read."""
    harvestable_raw_fits(path)
    with fits.open(path, mode="update") as hdus:
        header = hdus[0].header
        header["ESO SEQ ARM"] = "NIR"
        header["ESO DET3 CAM NAME"] = "NIR"
        header["ESO DPR TYPE"] = "DARK"
        header["ESO DPR TECH"] = "IMAGE"
        header["ESO DET SOFW MODE"] = mode
        header["ESO INS TEMP217 VAL"] = temperature
        header["ESO INS NISE SWSIM"] = slitWheelSimulates
        header["ESO INS NISE NAME"] = slit


def test_prepare_flags_simulated_and_warm_nir_darks_and_keeps_a_good_dark_behind_an_undefined_slit(
    tmp_path, log, monkeypatch
) -> None:
    # ARRANGE
    organiser = workspace_organiser(tmp_path, log=log)
    rootPath = Path(organiser.rootDir)
    _nir_dark(rootPath / "good.fits", mode="NORMAL", temperature=45.0, slitWheelSimulates=True, slit="UNDEFINED")
    _nir_dark(rootPath / "hwsim.fits", mode="HW-SIM", temperature=48.5, slitWheelSimulates=False, slit="BLANK")
    _nir_dark(rootPath / "warm.fits", mode="NORMAL", temperature=250.0, slitWheelSimulates=False, slit="BLANK")
    monkeypatch.chdir(rootPath)

    # ACT
    organiser.prepare(report=False)

    # ASSERT
    frames = pd.read_sql('SELECT file, simulation, ignore, "nir temp k" FROM raw_frames ORDER BY file', organiser.conn)
    flags = {row.file: (int(row.simulation), int(row.ignore)) for row in frames.itertuples()}
    assert flags == {"good.fits": (0, 0), "hwsim.fits": (1, 1), "warm.fits": (0, 1)}


def _dark_template(rootPath: Path, label: str, *, dit: float, slitWheelSimulates: bool) -> None:
    """Write one complete template of good NIR darks."""
    startMjd = TEMPLATE_STARTS_MJD[label]
    for index, name in enumerate(_names(label)):
        _nir_dark(rootPath / name, mode="NORMAL", temperature=45.0, slitWheelSimulates=slitWheelSimulates, slit="BLANK")
        with fits.open(rootPath / name, mode="update") as hdus:
            header = hdus[0].header
            header["EXPTIME"] = dit
            header["MJD-OBS"] = startMjd + index * EXPOSURE_STEP_MJD
            header["ESO TPL START"] = f"{label}-template"
            header["ESO TPL EXPNO"] = index + 1
            header["ESO TPL NEXP"] = DARKS_PER_TEMPLATE


def _science_frame(rootPath: Path, *, dit: float) -> None:
    """Write one NIR stare science frame."""
    path = rootPath / "science.fits"
    _nir_dark(path, mode="NORMAL", temperature=45.0, slitWheelSimulates=False, slit="SLIT1.0")
    with fits.open(path, mode="update") as hdus:
        header = hdus[0].header
        header["ESO DPR CATG"] = "SCIENCE"
        header["ESO DPR TYPE"] = "OBJECT"
        header["ESO DPR TECH"] = "ECHELLE,SLIT,STARE"
        header["EXPTIME"] = dit
        header["MJD-OBS"] = SCIENCE_MJD
        header["ESO TPL START"] = "science-template"
        header["ESO TPL EXPNO"] = 1
        header["ESO TPL NEXP"] = 1


def _prepared(tmp_path: Path, monkeypatch, writeFrames: Callable[[Path], None]) -> tuple[data_organiser, Any]:
    """Prepare a workspace that holds the frames ``writeFrames`` writes; return the organiser and its logger."""
    log = RecordingLogger()
    organiser = workspace_organiser(tmp_path, log=log)
    rootPath = Path(organiser.rootDir)
    writeFrames(rootPath)
    monkeypatch.chdir(rootPath)
    organiser.prepare(report=False)
    return organiser, log


def _dark_sofs(organiser: data_organiser) -> list[list[str]]:
    """Return the frame names each master-dark SOF on disk lists, sorted."""
    sofFolder = Path(organiser.rootDir) / "sessions" / "base" / "sof"
    return sorted(
        sorted(Path(line.split()[0]).name for line in sofPath.read_text().splitlines())
        for sofPath in sofFolder.glob("*MDARK*.sof")
    )


def _band_warnings(log: Any) -> list[str]:
    """Return the warnings that name the darks left out for their band of light."""
    return [message for level, message in log.messages if level == "warning" and WARNING_TEXT in message]


def _names(label: str) -> list[str]:
    """Return the frame names of one dark template."""
    return [f"{label}-{index + 1}.fits" for index in range(DARKS_PER_TEMPLATE)]


def _science_dark_exptimes(organiser: data_organiser) -> list[float]:
    """Return the exposure times of the master darks the science SOF is matched to."""
    rows = organiser.conn.execute(
        "SELECT DISTINCT p.exptime FROM calibration_matches m JOIN product_frames p ON p.filepath = m.filepath "
        "WHERE m.upstream_recipe = 'mdark' AND m.downstream_recipe = 'stare_obj'"
    ).fetchall()
    return [float(row[0]) for row in rows]


def test_a_mixed_dark_set_keeps_only_its_normal_frames_and_names_the_others_in_one_warning(
    tmp_path, monkeypatch
) -> None:
    # ARRANGE: THE TWO LONG TEMPLATES SHARE EVERY GROUPING KEY, SO WITHOUT THE RULE THEY ARE ONE SET OF SIX FRAMES
    def write_frames(rootPath: Path) -> None:
        _dark_template(rootPath, "normal", dit=LONG_DIT, slitWheelSimulates=False)
        _dark_template(rootPath, "band", dit=LONG_DIT, slitWheelSimulates=True)

    # ACT
    organiser, log = _prepared(tmp_path, monkeypatch, write_frames)

    # ASSERT
    assert _dark_sofs(organiser) == [_names("normal")]
    ignored = pd.read_sql("SELECT file FROM raw_frames WHERE ignore = 1 ORDER BY file", organiser.conn)
    assert ignored["file"].tolist() == _names("band")
    warnings = _band_warnings(log)
    assert len(warnings) == 1
    assert all(name in warnings[0] for name in _names("band"))
    assert not any(name in warnings[0] for name in _names("normal"))


def test_short_darks_with_a_simulated_slit_wheel_still_make_a_master_dark_sof(tmp_path, monkeypatch) -> None:
    # ARRANGE, ACT
    organiser, log = _prepared(
        tmp_path,
        monkeypatch,
        lambda rootPath: _dark_template(rootPath, "short", dit=SHORT_DIT, slitWheelSimulates=True),
    )

    # ASSERT
    assert _dark_sofs(organiser) == [_names("short")]
    assert _band_warnings(log) == []


def test_science_is_matched_to_another_dark_when_its_own_dark_set_is_left_out(tmp_path, monkeypatch) -> None:
    # ARRANGE: THE LEFT-OUT SET HAS THE EXPOSURE TIME OF THE SCIENCE FRAME, SO WITHOUT THE RULE IT IS THE MATCH
    def write_frames(rootPath: Path) -> None:
        _dark_template(rootPath, "normal", dit=LONG_DIT, slitWheelSimulates=False)
        _dark_template(rootPath, "band", dit=BAND_ONLY_DIT, slitWheelSimulates=True)
        _science_frame(rootPath, dit=BAND_ONLY_DIT)

    # ACT
    organiser, _ = _prepared(tmp_path, monkeypatch, write_frames)

    # ASSERT
    assert _dark_sofs(organiser) == [_names("normal")]
    assert _science_dark_exptimes(organiser) == [LONG_DIT]


@pytest.mark.parametrize("hasBandDarks", [True, False])
def test_science_whose_only_darks_are_left_out_is_handled_like_science_with_no_dark(
    tmp_path, monkeypatch, hasBandDarks
) -> None:
    # ARRANGE
    def write_frames(rootPath: Path) -> None:
        if hasBandDarks:
            _dark_template(rootPath, "band", dit=BAND_ONLY_DIT, slitWheelSimulates=True)
        _science_frame(rootPath, dit=BAND_ONLY_DIT)

    # ACT
    organiser, _ = _prepared(tmp_path, monkeypatch, write_frames)

    # ASSERT
    assert _dark_sofs(organiser) == []
    assert _science_dark_exptimes(organiser) == []
    science = organiser.conn.execute("SELECT complete FROM raw_frame_sets WHERE recipe = 'stare_obj'").fetchall()
    assert science == [(0,)]
    incompleteSets = organiser.get_incomplete_raw_frames_set()
    assert incompleteSets["missing calibrations"].str.contains("master dark").tolist() == [True]
