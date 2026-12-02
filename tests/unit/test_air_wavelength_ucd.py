"""Every product with a wavelength column records that its wavelengths are in air (DY-2256).

A FITS table marks its wavelength column with ``TUCDn = 'em.wl;obs.atmos'`` (ESO SDP Req-8), and an ASCII spectrum
says "air" in a comment line. Only header cards and comment lines change: the data stay as they were.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest
from astropy.io import ascii as astropy_ascii
from astropy.io import fits
from astropy.table import Table

from soxspipe.commonutils import air_wavelength
from soxspipe.commonutils.air_wavelength import AIR_WAVELENGTH_COLUMNS, mark_air_wavelength_columns
from soxspipe.commonutils.create_dispersion_map import create_dispersion_map
from soxspipe.commonutils.keyword_lookup import keyword_lookup
from soxspipe.commonutils.phase3 import JOINED_MODE, PER_ARM_MODE, write_fits_table_to_disk
from soxspipe.commonutils.response_function import response_function
from soxspipe.commonutils.spectrum_ascii import write_ascii_spectrum
from soxspipe.recipes import soxs_nod
from tests.factories import instrument_header, pipeline_settings, product_table, qc_table, response_product_fits
from tests.factories.flux_calibration import KEYWORDS as FLUX_CALIBRATION_KEYWORDS
from tests.factories.flux_calibration import bare_flux_calibration
from tests.factories.joined_keywords import joined_product_file
from tests.factories.phase3_products import phase3_spectrum_file
from tests.factories.stacking_recipes import stacking_recipe, stacking_spectrum

pytestmark = pytest.mark.unit

AIR_UCD = "em.wl;obs.atmos"
INSTRUMENTS = ("soxs", "xsh")


def _column_ucds(path: Path, extension: int = 1) -> dict[str, str | None]:
    """*the ``TUCD`` of each column of a table extension, by column name*"""
    with fits.open(path) as hdus:
        header = hdus[extension].header
        return {header[f"TTYPE{n}"]: header.get(f"TUCD{n}") for n in range(1, header["TFIELDS"] + 1)}


def _header() -> fits.Header:
    return fits.Header({"OBJECT": "SYNTHETIC"})


def _kw(log: Any, instrument: str = "soxs") -> Any:
    return keyword_lookup(log=log, settings={"instrument": instrument}).get


# THE KEYWORDS YAML


@pytest.mark.parametrize("instrument", INSTRUMENTS)
def test_the_ucd_keyword_and_air_value_come_from_the_keywords_yaml(log: Any, instrument: str) -> None:
    # ACT
    kw = _kw(log, instrument)

    # ASSERT
    assert kw("TUCD") == "TUCD"
    assert kw("SDP_COLUMN_WAVE_UCD") == AIR_UCD


# THE SHARED TABLE WRITER


SPECTRUM_TABLES = {
    "merged spectrum": {"WAVE": [500.0, 500.1], "FLUX_COUNTS": [10.0, 11.0], "ERR_COUNTS": [1.0, 1.1]},
    "flux-calibrated spectrum": {"WAVE": [500.0, 500.1], "FLUX": [1e-16, 2e-16], "ERR": [1e-17, 2e-17]},
    "efficiency": {"WAVE": [500.0, 500.1], "EFFICIENCY": [0.2, 0.21]},
    "extracted orders": {"order": [12, 12], "wavelengthMean": [500.0, 500.1], "extractedFluxOptimal": [1.0, 2.0]},
}


@pytest.mark.parametrize("instrument", INSTRUMENTS)
@pytest.mark.parametrize("phase3", [None, PER_ARM_MODE], ids=["plain", "per-arm"])
@pytest.mark.parametrize("product", sorted(SPECTRUM_TABLES))
def test_the_table_writer_marks_the_wavelength_column_as_air(
    tmp_path: Path, log: Any, instrument: str, phase3: str | None, product: str
) -> None:
    # ARRANGE
    table = Table(SPECTRUM_TABLES[product])
    filePath = tmp_path / "SOXS_product.fits"

    # ACT
    write_fits_table_to_disk(
        log=log,
        settings=pipeline_settings(tmp_path, instrument=instrument),
        header=_header(),
        tables=[table],
        filePath=filePath,
        phase3=phase3,
    )

    # ASSERT: ONLY THE WAVELENGTH COLUMN HAS A UCD
    ucds = _column_ucds(filePath)
    waveColumn = next(name for name in table.colnames if name in AIR_WAVELENGTH_COLUMNS)
    assert ucds[waveColumn] == AIR_UCD
    assert [name for name, ucd in ucds.items() if ucd is not None] == [waveColumn]


def test_the_air_card_has_a_comment(tmp_path: Path, log: Any) -> None:
    # ARRANGE
    filePath = tmp_path / "SOXS_product.fits"

    # ACT
    write_fits_table_to_disk(
        log=log,
        settings=pipeline_settings(tmp_path),
        header=_header(),
        tables=[Table({"FLUX": [1.0], "WAVE": [500.0]})],
        filePath=filePath,
    )

    # ASSERT
    with fits.open(filePath) as hdus:
        assert hdus[1].header.comments["TUCD2"] == "Air wavelength"


def test_a_table_with_no_wavelength_column_gets_no_ucd(tmp_path: Path, log: Any) -> None:
    # ARRANGE: A DISPERSION-SOLUTION COEFFICIENT TABLE
    filePath = tmp_path / "SOXS_DISP_TAB.fits"

    # ACT
    write_fits_table_to_disk(
        log=log,
        settings=pipeline_settings(tmp_path),
        header=_header(),
        tables=[Table({"axis": ["x", "y"], "order_deg": [3, 3], "wavelength_deg": [4, 4]})],
        filePath=filePath,
    )

    # ASSERT
    assert set(_column_ucds(filePath).values()) == {None}


def test_every_table_extension_gets_its_own_wavelength_ucd(tmp_path: Path, log: Any) -> None:
    # ARRANGE: THE WAVELENGTH IS THE SECOND COLUMN OF THE SECOND TABLE
    filePath = tmp_path / "SOXS_product.fits"
    tables = [Table({"WAVE": [500.0]}), Table({"order": [12], "wavelength": [500.0]})]

    # ACT
    write_fits_table_to_disk(
        log=log, settings=pipeline_settings(tmp_path), header=_header(), tables=tables, filePath=filePath
    )

    # ASSERT
    assert _column_ucds(filePath, 1) == {"WAVE": AIR_UCD}
    assert _column_ucds(filePath, 2) == {"order": None, "wavelength": AIR_UCD}


def test_the_writer_keeps_a_wavelength_ucd_the_caller_set(tmp_path: Path, log: Any) -> None:
    # ARRANGE: THE PHASE 3 PROJECTION SETS ITS OWN COLUMN CARDS
    table = Table({"WAVE": [500.0]})
    table.meta["TUCD1"] = "em.wl"
    filePath = tmp_path / "SOXS_product.fits"

    # ACT
    write_fits_table_to_disk(
        log=log, settings=pipeline_settings(tmp_path), header=_header(), tables=[table], filePath=filePath
    )

    # ASSERT
    assert _column_ucds(filePath) == {"WAVE": "em.wl"}


def test_the_data_written_are_byte_identical_to_the_table(tmp_path: Path, log: Any) -> None:
    # ARRANGE
    table = Table(SPECTRUM_TABLES["merged spectrum"])
    filePath = tmp_path / "SOXS_product.fits"

    # ACT
    write_fits_table_to_disk(
        log=log,
        settings=pipeline_settings(tmp_path),
        header=_header(),
        tables=[table],
        filePath=filePath,
        phase3=PER_ARM_MODE,
        extname="SPECTRUM",
    )

    # ASSERT: THE TABLE DATA ARE THE BYTES ASTROPY WRITES FOR THE SAME TABLE
    referencePath = tmp_path / "reference.fits"
    fits.HDUList([fits.PrimaryHDU(), fits.table_to_hdu(table)]).writeto(referencePath)
    with fits.open(filePath) as hdus, fits.open(referencePath) as reference:
        assert hdus[1].data.tobytes() == reference[1].data.tobytes()


def test_real_shaped_headers_keep_the_air_card_through_verify_fix(tmp_path: Path, log: Any) -> None:
    # ARRANGE: A RAW-FRAME HEADER WITH HIERARCH CARDS, AND A SPECTRUM WITH UNITS
    header = instrument_header()
    header["HIERARCH ESO SEQ ARM"] = "VIS"
    header["HIERARCH ESO PRO CATG"] = "SCI_SLIT_FLUX_VIS"
    table = Table(SPECTRUM_TABLES["merged spectrum"])
    table["WAVE"].unit = "nm"
    filePath = tmp_path / "SOXS_product_SPECTRUM.fits"
    write_fits_table_to_disk(
        log=log,
        settings=pipeline_settings(tmp_path),
        header=header,
        tables=[table],
        filePath=filePath,
        phase3=PER_ARM_MODE,
        extname="SPECTRUM",
    )

    # ACT
    with fits.open(filePath) as hdus:
        hdus.verify("fix")
        verified = hdus[1].header.copy()
        hdus.verify("exception")

    # ASSERT
    assert verified["TTYPE1"] == "WAVE"
    assert verified["TUCD1"] == AIR_UCD


# THE MARKING HELPER


def test_marking_names_the_wavelength_columns_of_any_position(log: Any) -> None:
    # ARRANGE
    hdu = fits.table_to_hdu(Table({"order": [1], "wavelength": [500.0], "WAVE": [500.0]}))

    # ACT
    mark_air_wavelength_columns(hdu, _kw(log))

    # ASSERT
    assert "TUCD1" not in hdu.header
    assert hdu.header["TUCD2"] == AIR_UCD
    assert hdu.header["TUCD3"] == AIR_UCD


# THE STACKED SPECTRUM


@pytest.fixture
def nod(log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Any:
    return stacking_recipe(soxs_nod, log, tmp_path, monkeypatch, "")


@pytest.mark.parametrize("notFlattened", [False, True], ids=["flattened", "not-flattened"])
def test_the_stacked_spectrum_marks_its_wavelength_as_air(nod: Any, notFlattened: bool) -> None:
    # ACT
    _, filePath = nod.stack_extractions([stacking_spectrum(10.0), stacking_spectrum(20.0)], notFlattened=notFlattened)

    # ASSERT
    assert _column_ucds(Path(filePath))["WAVE"] == AIR_UCD


def test_the_not_flattened_stack_ascii_says_air_and_keeps_its_columns(nod: Any) -> None:
    # ACT
    _, filePath = nod.stack_extractions([stacking_spectrum(10.0), stacking_spectrum(20.0)], notFlattened=True)

    # ASSERT
    asciiPath = Path(filePath.replace(".fits", ".txt"))
    text = asciiPath.read_text()
    assert text.startswith("#") and "air" in text.splitlines()[0]
    asciiTable = astropy_ascii.read(asciiPath)
    fitsTable = Table.read(filePath)
    assert asciiTable.colnames == fitsTable.colnames
    np.testing.assert_allclose(asciiTable["WAVE"], np.round(np.asarray(fitsTable["WAVE"]) * 10, 2))
    np.testing.assert_array_equal(asciiTable["FLUX_COUNTS"], fitsTable["FLUX_COUNTS"])


# THE ASCII SPECTRUM


def test_the_ascii_spectrum_says_its_wavelengths_are_in_air(tmp_path: Path) -> None:
    # ARRANGE
    source = Table({"WAVE": [500.0, 500.02], "FLUX_COUNTS": [20.0, 40.0], "SNR": [5.0, 5.0]})
    sourcePath = tmp_path / "STEM_SPECTRUM.fits"
    source.write(sourcePath)
    asciiPath = tmp_path / "STEM_SPECTRUM.txt"

    # ACT
    write_ascii_spectrum(str(sourcePath), str(asciiPath))

    # ASSERT: ONE COMMENT LINE SAYS AIR, AND THE NUMERIC COLUMNS READ BACK UNCHANGED
    lines = asciiPath.read_text().splitlines()
    assert lines[0].startswith("#") and "air" in lines[0]
    assert lines[1] == "WAVE FLUX_COUNTS SNR"
    readBack = astropy_ascii.read(asciiPath)
    assert readBack.colnames == ["WAVE", "FLUX_COUNTS", "SNR"]
    assert list(readBack["WAVE"]) == [5000.0, 5000.2]
    assert list(readBack["FLUX_COUNTS"]) == [20.0, 40.0]
    assert list(readBack["SNR"]) == [5.0, 5.0]


# THE FLUX-CALIBRATED SPECTRUM


def test_the_flux_calibration_marks_the_calibrated_spectrum_wavelength_as_air(tmp_path: Path, log: Any) -> None:
    # ARRANGE: THE REAL CALIBRATION, WITH THE KEYWORDS THE NIR ARM NEEDS
    merged = pd.DataFrame(
        {
            "WAVE": [500.0, 600.0, 700.0],
            "FLUX_COUNTS": [10.0, 20.0, 30.0],
            "ERR_COUNTS": [1.0, 2.0, 3.0],
            "SNR": [10.0, 10.0, 10.0],
        }
    )
    calibration = bare_flux_calibration(
        log=log,
        settings=pipeline_settings(tmp_path),
        responseFunction=str(response_product_fits(tmp_path / "RESP.fits")),
        extractedSpectrum=merged,
        exptime=10.0,
        airmass=1.0,
        extinctionPath="",
        arm="NIR",
        header=fits.Header({"DATE-OBS": "2024-01-02T03:04:05"}),
        recipeName="soxs-stare",
        sofName="SYNTHETIC",
        productDir=str(tmp_path),
        kw=FLUX_CALIBRATION_KEYWORDS.__getitem__,
    )

    # ACT
    filePath, _ = calibration.calibrate()

    # ASSERT
    assert _column_ucds(Path(filePath))["WAVE"] == AIR_UCD


# THE RESPONSE FUNCTION


def test_the_response_curve_marks_its_wavelength_as_air(tmp_path: Path, log: Any) -> None:
    # ARRANGE
    response = object.__new__(response_function)
    response.log = log
    response.arm = "VIS"
    response.kw = _kw(log)
    response.sofName = "SYNTHETIC"
    response.header = fits.Header({"OBJECT": "Synthetic standard"})
    response.texp = 30.0
    response.productDir = str(tmp_path)
    response.qc = qc_table()
    response.products = product_table().iloc[0:0]
    response.recipeName = "soxs-response"
    response.dateObs = "2024-01-02T03:04:05"
    wavelength = np.array([500.0, 600.0])
    curve = np.array([250.5, 302.0])

    # ACT
    filePath = response.write_response_function_to_file(wavelength=wavelength, response=curve)

    # ASSERT
    assert _column_ucds(Path(filePath)) == {"WAVE": AIR_UCD, "RESPONSE": None}
    np.testing.assert_array_equal(Table.read(filePath, hdu="RESPONSE")["WAVE"], wavelength)


# THE DISPERSION-SOLUTION LINE TABLES


def _mapper(log: Any, tmp_path: Path) -> create_dispersion_map:
    mapper = create_dispersion_map.__new__(create_dispersion_map)
    mapper.log = log
    mapper.kw = _kw(log)
    mapper.settings = {"tune-pipeline": False}
    mapper.qcDir = str(tmp_path)
    mapper.products = pd.DataFrame()
    mapper.recipeName = "soxs-disp-solution"
    mapper.dateObs = "2024-01-01T00:00:00"
    mapper.arm = "VIS"
    return mapper


LINES = pd.DataFrame(
    {
        "wavelength": [500.0, 600.0],
        "order": [12, 13],
        "slit_index": [0, 0],
        "slit_position": [0.0, 0.0],
        "detector_x": [10.0, 20.0],
        "detector_y": [30.0, 40.0],
    }
)


def test_the_fitted_lines_table_marks_its_wavelength_as_air(tmp_path: Path, log: Any) -> None:
    # ARRANGE
    mapper = _mapper(log, tmp_path)

    # ACT
    mapper._write_fitted_lines_file(LINES.copy(), "fitted.fits", "2024-01-02")

    # ASSERT
    ucds = _column_ucds(tmp_path / "fitted.fits")
    assert ucds["wavelength"] == AIR_UCD
    assert [name for name, ucd in ucds.items() if ucd is not None] == ["wavelength"]
    assert Table.read(tmp_path / "fitted.fits").to_pandas().equals(LINES)


def test_the_missing_lines_table_marks_its_wavelength_as_air(tmp_path: Path, log: Any) -> None:
    # ARRANGE
    mapper = _mapper(log, tmp_path)

    # ACT
    mapper._write_missing_lines_file(LINES.copy(), "missing.fits", "2024-01-02")

    # ASSERT
    assert _column_ucds(tmp_path / "missing.fits")["wavelength"] == AIR_UCD
    assert Table.read(tmp_path / "missing.fits").to_pandas().equals(LINES)


def test_the_line_table_data_are_the_bytes_table_write_gives(tmp_path: Path, log: Any) -> None:
    # ARRANGE: A FITTED-LINES TABLE WITH A STRING COLUMN, AS THE REAL ONE HAS
    table = Table.from_pandas(LINES.assign(ion=["Ar", "HgI"]))
    referencePath = tmp_path / "reference.fits"
    table.write(referencePath)

    # ACT
    _mapper(log, tmp_path)._write_line_table(table, str(tmp_path / "lines.fits"))

    # ASSERT
    with fits.open(tmp_path / "lines.fits") as written, fits.open(referencePath) as reference:
        assert written[1].data.tobytes() == reference[1].data.tobytes()
        assert written[1].columns.names == reference[1].columns.names
        assert written[1].columns.formats == reference[1].columns.formats


# THE PHASE 3 AND JOINED PRODUCTS


def _extension_cards(path: Path) -> dict[str, tuple[Any, str]]:
    """*the cards of the first table extension, without the checksums, which follow the content*"""
    with fits.open(path) as hdus:
        return {
            card.keyword: (card.value, card.comment)
            for card in hdus[1].header.cards
            if card.keyword not in ("CHECKSUM", "DATASUM")
        }


def _write_with_and_without_the_marker(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, write: Any
) -> tuple[dict[str, tuple[Any, str]], dict[str, tuple[Any, str]]]:
    marked = _extension_cards(write(tmp_path / "marked" / "SYNTHETIC_ph3.fits"))
    monkeypatch.setattr(air_wavelength, "mark_air_wavelength_columns", lambda hdu, kw: None)
    unmarked = _extension_cards(write(tmp_path / "unmarked" / "SYNTHETIC_ph3.fits"))
    return marked, unmarked


@pytest.mark.parametrize("mode", [PER_ARM_MODE, JOINED_MODE])
def test_the_marker_leaves_a_phase3_product_as_it_was(
    tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch, mode: str
) -> None:
    # ARRANGE
    def write(path: Path) -> Path:
        path.parent.mkdir()
        return phase3_spectrum_file(path, log, mode=mode)

    # ACT
    marked, unmarked = _write_with_and_without_the_marker(tmp_path, monkeypatch, write)

    # ASSERT: THE PROJECTION SETS ITS OWN TUCD OF WAVE, SO THE MARKER ADDS NOTHING
    assert marked == unmarked
    assert AIR_UCD in [value for value, _ in marked.values()]


def test_the_marker_adds_only_the_wave_ucd_to_a_joined_bin_table(
    tmp_path: Path, log: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE JOINED BIN TABLE SETS NO COLUMN UCDS OF ITS OWN
    def write(path: Path) -> Path:
        path.parent.mkdir()
        return joined_product_file(path, log)

    # ACT
    marked, unmarked = _write_with_and_without_the_marker(tmp_path, monkeypatch, write)

    # ASSERT
    added = {keyword: card for keyword, card in marked.items() if keyword not in unmarked}
    waveIndex = next(keyword for keyword, (value, _) in unmarked.items() if value == "WAVE")[len("TTYPE") :]
    assert added == {f"TUCD{waveIndex}": (AIR_UCD, "Air wavelength")}
    assert {keyword: card for keyword, card in marked.items() if keyword in unmarked} == unmarked
