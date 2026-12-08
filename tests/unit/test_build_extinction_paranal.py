"""*tests for the developer script that builds the X-Shooter Paranal extinction file*

The ESO source table is replaced by a small synthetic one, so the build runs offline in milliseconds.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from tests.unit._tools_loader import load_tool

build_tool = load_tool("build_extinction_paranal")

pytestmark = pytest.mark.unit

SOURCE_ORIGFILE = "XS_GEXT_TEST_UVB.fits"
SOURCE_ARCFILE = "M.TEST.2019-04-04T00:00:00.000.fits"
SOURCE_DATAMD5 = "0123456789abcdef0123456789abcdef"
SOURCE_TABLE_CHECKSUM = "AAAAAAAAAAAAAAAA"
# THE SYNTHETIC SOURCE STEPS 0.05 nm FROM 300.00 nm TO 300.35 nm, A FALL OF 0.1 MAG/AIRMASS EVERY 0.5 ANGSTROM
SOURCE_WAVE_NM = np.array([300.0, 300.05, 300.10, 300.15, 300.20, 300.25, 300.30, 300.35], dtype=np.float32)
SOURCE_MAG = np.array([1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3], dtype=np.float32)


def _write_source(path: Path) -> Path:
    primary = fits.PrimaryHDU()
    primary.header["DATAMD5"] = SOURCE_DATAMD5
    primary.header["ORIGFILE"] = SOURCE_ORIGFILE
    primary.header["ARCFILE"] = SOURCE_ARCFILE
    table = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="LAMBDA", format="E", array=SOURCE_WAVE_NM),
            fits.Column(name="EXTINCTION", format="E", array=SOURCE_MAG),
        ]
    )
    table.header["CHECKSUM"] = SOURCE_TABLE_CHECKSUM
    fits.HDUList([primary, table]).writeto(path)
    return path


def test_build_resamples_the_source_to_whole_angstrom_and_records_it(tmp_path: Path) -> None:
    # ARRANGE
    source = _write_source(tmp_path / "source.fits")
    out = tmp_path / "extinction_test.fits"

    # ACT
    status = build_tool.main(["--source", str(source), "--out", str(out)])

    # ASSERT
    assert status == 0
    with fits.open(out) as hdus:
        wave = hdus[1].data["WAVE"]
        mag = hdus[1].data["MAG_AIRMASS"]
        header = hdus[1].header
        votable = hdus[0].data.tobytes().decode()
    assert list(wave) == [3000, 3001, 3002, 3003]
    assert mag == pytest.approx([1.0, 0.8, 0.6, 0.4], abs=1e-4)
    assert header["ORIGFILE"] == SOURCE_ORIGFILE
    assert header["ARCFILE"] == SOURCE_ARCFILE
    assert header["SRCDMD5"] == SOURCE_DATAMD5
    assert header["SRCCHKSM"] == SOURCE_TABLE_CHECKSUM
    assert 'nrows="4"' in votable
    assert 'name="extinction_test.csv"' in votable


def test_build_records_the_eso_note_about_the_la_silla_column(tmp_path: Path) -> None:
    # ARRANGE
    source = _write_source(tmp_path / "source.fits")
    out = tmp_path / "extinction_paranal.fits"

    # ACT
    build_tool.main(["--source", str(source), "--out", str(out)])

    # ASSERT
    with fits.open(out) as hdus:
        history = " ".join(str(line) for line in hdus[1].header["HISTORY"])
    assert "xsh_aerosol_par_interp_uvb.fits" in history
    assert "LA_SILLA" in history
    assert "xsh_paranal_extinct_model" in history


def test_build_votable_fails_when_the_template_lacks_a_string_it_replaces() -> None:
    # ARRANGE
    changedTemplate = '<TABLE name="other.csv" nrows="40">'

    # ACT / ASSERT
    with pytest.raises(ValueError, match="extinction_lasilla.csv"):
        build_tool.build_votable(changedTemplate, rowCount=10, tableName="extinction_paranal.csv")


def test_missing_source_argument_stops_with_a_usage_error(capsys: pytest.CaptureFixture[str]) -> None:
    # ARRANGE / ACT
    with pytest.raises(SystemExit) as stop:
        build_tool.main([])

    # ASSERT
    assert stop.value.code == 2
    assert "--source" in capsys.readouterr().err
