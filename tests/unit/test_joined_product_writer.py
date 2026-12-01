"""A joined spectrum goes through the real Phase 3 writer with the keywords of the join (DY-2369).

Tests of the join that mock the writer once hid a crash in every reduction, so this one writes a file: the header
carry-over of the joined mode, the joined cards and the QC rows have to arrive in the file together.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from astropy.io import fits

from tests.factories.joined_keywords import JOINED_NAME, joined_product_file

pytestmark = pytest.mark.unit


@pytest.fixture(name="written")
def _written(tmp_path: Path, log: object) -> fits.Header:
    path = joined_product_file(tmp_path / JOINED_NAME, log)
    return fits.getheader(path, 0)


def test_the_written_joined_file_carries_the_obs_tpl_and_tel_cards_of_the_vis_arm(written: fits.Header) -> None:
    # ASSERT
    assert written["ESO OBS ID"] == 42
    assert written["ESO TPL START"] == "2026-01-02T03:04:05"
    assert written["ESO TEL TARG ALPHA"] == 123456.789


def test_the_written_joined_file_drops_the_det_ins_and_seq_cards_and_the_arm_qcs(written: fits.Header) -> None:
    # ASSERT
    droppedPrefixes = ("ESO DET ", "ESO INS ", "ESO SEQ ")
    assert not [key for key in written if key.startswith(droppedPrefixes)]
    assert "ESO QC RON" not in written


def test_the_written_joined_file_holds_the_qc_rows_of_the_join(written: fits.Header) -> None:
    # ASSERT
    qcCards = sorted(key for key in written if key.startswith("ESO QC "))
    assert qcCards == [
        "ESO QC NIR APERTURE",
        "ESO QC NIR SCALE",
        "ESO QC NIR SCALE ERR",
        "ESO QC VRAD BARYCOR",
        "ESO QC VRAD HELICOR",
    ]
    assert written["ESO QC NIR SCALE"] == pytest.approx(2.0, rel=1e-9)
    assert written["ESO QC VRAD BARYCOR"] == pytest.approx(-23.92, abs=1e-12)


def test_the_written_joined_file_holds_the_joined_cards_in_the_primary_header(written: fits.Header) -> None:
    # ASSERT
    assert written["INSTRUME"] == "SOXS"
    assert written["NCOMBINE"] == 4
    assert written["EXPTIME"] == 1800.0
    assert written["PROV4"] == "SOXS.2026-01-02T03:14:16.678"
    assert written["ORIGFILE"] == JOINED_NAME
    assert "EXTNAME" not in written


def test_the_written_joined_file_names_its_table_spectrum_and_holds_the_exposure_column(
    tmp_path: Path, log: object
) -> None:
    # ARRANGE
    path = joined_product_file(tmp_path / JOINED_NAME, log)

    # ACT
    with fits.open(path) as hdus:
        extension = hdus[1]

        # ASSERT
        assert extension.name == "SPECTRUM"
        assert "EXPOSURE" in extension.columns.names


def test_the_written_joined_file_holds_the_extension_cards_in_the_table_header_only(
    tmp_path: Path, log: object
) -> None:
    # ARRANGE
    path = joined_product_file(tmp_path / JOINED_NAME, log)

    # ACT
    primary, extension = fits.getheader(path, 0), fits.getheader(path, 1)

    # ASSERT
    assert extension["APERTURE"] == pytest.approx(1.0 / 3600.0, rel=1e-12)
    assert extension["TELAPSE"] > 0
    assert extension["TMID"] > 61000.0
    assert not [card for card in ("APERTURE", "TELAPSE", "TMID") if card in primary]
