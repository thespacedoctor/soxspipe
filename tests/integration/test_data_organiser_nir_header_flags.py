"""Integration contract: `prepare` turns NIR header cards into the simulation and ignore flags (DY-2394, DY-2714)."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest
from astropy.io import fits

from tests.conftest import RecordingLogger
from tests.factories import harvestable_raw_fits, workspace_organiser

pytestmark = pytest.mark.integration

# THE MJD OF THE FIRST DARK OF EACH TEMPLATE, ALL IN THE NIGHT STARTING 2024-01-02, AND THE STEP BETWEEN TWO DARKS
TEMPLATE_STARTS_MJD = {"normal": 60311.70, "band": 60311.75, "short": 60311.80}
EXPOSURE_STEP_MJD = 0.008
DARKS_PER_TEMPLATE = 3
LONG_DIT = 600.0
SHORT_DIT = 10.0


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


def _dark_template(rootPath: Path, label: str, *, dit: float, slitWheelSimulates: bool) -> list[str]:
    """Write one complete template of good NIR darks and return the frame names."""
    names = []
    startMjd = TEMPLATE_STARTS_MJD[label]
    for index in range(DARKS_PER_TEMPLATE):
        name = f"{label}-{index + 1}.fits"
        _nir_dark(rootPath / name, mode="NORMAL", temperature=45.0, slitWheelSimulates=slitWheelSimulates, slit="BLANK")
        with fits.open(rootPath / name, mode="update") as hdus:
            header = hdus[0].header
            header["EXPTIME"] = dit
            header["MJD-OBS"] = startMjd + index * EXPOSURE_STEP_MJD
            header["ESO TPL START"] = f"{label}-template"
            header["ESO TPL EXPNO"] = index + 1
            header["ESO TPL NEXP"] = DARKS_PER_TEMPLATE
        names.append(name)
    return names


def test_prepare_leaves_long_slit_wheel_simulated_nir_darks_out_of_the_master_dark_sofs(tmp_path, monkeypatch) -> None:
    # ARRANGE
    log = RecordingLogger()
    organiser = workspace_organiser(tmp_path, log=log)
    rootPath = Path(organiser.rootDir)
    normal = _dark_template(rootPath, "normal", dit=LONG_DIT, slitWheelSimulates=False)
    band = _dark_template(rootPath, "band", dit=LONG_DIT, slitWheelSimulates=True)
    short = _dark_template(rootPath, "short", dit=SHORT_DIT, slitWheelSimulates=True)
    monkeypatch.chdir(rootPath)

    # ACT
    organiser.prepare(report=False)

    # ASSERT
    sofFolder = rootPath / "sessions" / "base" / "sof"
    listed = sorted(
        sorted(Path(line.split()[0]).name for line in sofPath.read_text().splitlines())
        for sofPath in sofFolder.glob("*MDARK*.sof")
    )
    assert listed == sorted([normal, short])
    ignored = pd.read_sql("SELECT file FROM raw_frames WHERE ignore = 1 ORDER BY file", organiser.conn)
    assert ignored["file"].tolist() == band
    warnings = [message for level, message in log.messages if level == "warning" and "thermal band" in message]
    assert len(warnings) == 1
    assert all(name in warnings[0] for name in band)
    assert not any(name in warnings[0] for name in normal + short)
