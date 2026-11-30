"""Controlled polynomial contracts for dispersion-map conversion."""

from __future__ import annotations

from collections.abc import Iterator
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits
from astropy.table import Table

from soxspipe.commonutils import dispersion_map_to_pixel_arrays
from soxspipe.commonutils.dispersion_map_to_pixel_arrays import (
    _ABSENT_RAMPS_LOGGED,
    _read_wavelength_ramps,
    read_wavelength_ramps,
)
from tests.factories import dispersion_map_fits
from tests.factories.dataframes import dispersion_table

pytestmark = pytest.mark.unit


def _coordinates() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "order": [1.0, 2.0, -100.0],
            "wavelength": [2.0, 3.0, 1.0],
            "slit_position": [-0.5, 0.0, 0.5],
            "source": ["first", "second", "off detector"],
        }
    )


def test_conversion_evaluates_coefficients_and_preserves_columns(
    tmp_path: Path,
    log: object,
) -> None:
    dispersionPath = dispersion_map_fits(tmp_path / "dispersion.fits")

    converted = dispersion_map_to_pixel_arrays(
        log=log,
        dispersionMapPath=str(dispersionPath),
        orderPixelTable=_coordinates(),
        removeOffDetectorLocation=False,
    )

    np.testing.assert_allclose(
        converted["fit_x"],
        [1.212, 1.326, 0.0],
        rtol=1e-6,
        atol=1e-7,
    )
    np.testing.assert_allclose(
        converted["fit_y"],
        [2.424, 2.652, 0.0],
        rtol=1e-6,
        atol=1e-7,
    )
    assert converted["fit_x"].dtype == np.float32
    assert converted["fit_y"].dtype == np.float32
    assert list(converted["source"]) == ["first", "second", "off detector"]


def test_conversion_filters_off_detector_rows_and_trims_columns(
    tmp_path: Path,
    log: object,
) -> None:
    dispersionPath = dispersion_map_fits(tmp_path / "dispersion.fits")

    converted = dispersion_map_to_pixel_arrays(
        log=log,
        dispersionMapPath=str(dispersionPath),
        orderPixelTable=_coordinates(),
        removeOffDetectorLocation=True,
        trimColumns=True,
    )

    assert list(converted.columns) == [
        "order",
        "wavelength",
        "slit_position",
        "fit_x",
        "fit_y",
    ]
    assert list(converted["order"]) == [1.0, 2.0]


RAMP_JOINT_NM = 1549.097
RAMP_SLOPE_ANGSTROM_PER_NM = 0.040
# TRUE 1565.0 NM IS POLYNOMIAL 1549.097 + 15.903 / 1.004 NM WHEN THE RAMP ADDS 0.040 A/NM BEYOND 1549.097 NM
POLYNOMIAL_NM_AT_1565 = 1564.9366


def _dispersion_map_with_header(destination: Path, cards: dict[str, object]) -> Path:
    """*write the minimal dispersion map with the given cards in its primary header*"""
    header = fits.Header()
    for keyword, value in cards.items():
        header[f"HIERARCH {keyword}"] = value
    table = fits.table_to_hdu(Table.from_pandas(dispersion_table()))
    fits.HDUList([fits.PrimaryHDU(header=header), table]).writeto(destination)
    return destination


def _ramped_dispersion_map(destination: Path) -> Path:
    """*write the minimal dispersion map with the order 13 ramp of DY-2473 in its primary header*"""
    return _dispersion_map_with_header(
        destination,
        {"ESO PRO WLRAMP13 JOINT": RAMP_JOINT_NM, "ESO PRO WLRAMP13 SLOPE": RAMP_SLOPE_ANGSTROM_PER_NM},
    )


def _soxs_nir_map(destination: Path, *, technique: str = "ECHELLE,MULTI-PINHOLE", arm: str = "NIR") -> Path:
    """*write a ramp-free map whose header says it is a SOXS spatial solution of the given arm and technique*"""
    path = _dispersion_map_with_header(destination, {"ESO SEQ ARM": arm, "ESO PRO TECH": technique})
    with fits.open(path, mode="update") as hdus:
        hdus[0].header["INSTRUME"] = "SOXS"
    return path


@pytest.fixture(autouse=True)
def clear_ramp_caches() -> Iterator[None]:
    """*start and end every test with empty ramp caches and an empty missing-ramp log record*"""
    _read_wavelength_ramps.cache_clear()
    _ABSENT_RAMPS_LOGGED.clear()
    yield
    _read_wavelength_ramps.cache_clear()
    _ABSENT_RAMPS_LOGGED.clear()


def _convert_at(log: object, path: Path, order: float, wavelength: float) -> pd.DataFrame:
    coordinates = pd.DataFrame({"order": [order], "wavelength": [wavelength], "slit_position": [0.0]})
    return dispersion_map_to_pixel_arrays(
        log=log, dispersionMapPath=str(path), orderPixelTable=coordinates, removeOffDetectorLocation=False
    )


def test_a_wavelength_beyond_the_ramp_joint_lands_where_the_polynomial_puts_its_ramp_free_wavelength(
    tmp_path: Path, log: object
) -> None:
    # ARRANGE
    plainPath = dispersion_map_fits(tmp_path / "plain.fits")
    rampedPath = _ramped_dispersion_map(tmp_path / "ramped.fits")
    expected = _convert_at(log, plainPath, 13.0, POLYNOMIAL_NM_AT_1565)

    # ACT
    converted = _convert_at(log, rampedPath, 13.0, 1565.0)

    # ASSERT
    assert converted["fit_x"].iloc[0] == pytest.approx(expected["fit_x"].iloc[0], abs=1e-4)
    assert converted["fit_y"].iloc[0] == pytest.approx(expected["fit_y"].iloc[0], abs=1e-4)
    assert converted["wavelength"].iloc[0] == 1565.0


def test_a_wavelength_below_the_ramp_joint_is_converted_as_before(tmp_path: Path, log: object) -> None:
    # ARRANGE
    plainPath = dispersion_map_fits(tmp_path / "plain.fits")
    rampedPath = _ramped_dispersion_map(tmp_path / "ramped.fits")
    expected = _convert_at(log, plainPath, 13.0, 1500.0)

    # ACT
    converted = _convert_at(log, rampedPath, 13.0, 1500.0)

    # ASSERT
    assert converted["fit_x"].iloc[0] == expected["fit_x"].iloc[0]
    assert converted["fit_y"].iloc[0] == expected["fit_y"].iloc[0]


def test_an_order_without_a_ramp_is_converted_as_before(tmp_path: Path, log: object) -> None:
    # ARRANGE
    plainPath = dispersion_map_fits(tmp_path / "plain.fits")
    rampedPath = _ramped_dispersion_map(tmp_path / "ramped.fits")
    expected = _convert_at(log, plainPath, 12.0, 1565.0)

    # ACT
    converted = _convert_at(log, rampedPath, 12.0, 1565.0)

    # ASSERT
    assert converted["fit_x"].iloc[0] == expected["fit_x"].iloc[0]
    assert converted["fit_y"].iloc[0] == expected["fit_y"].iloc[0]


def test_the_ramp_leaves_the_callers_wavelength_column_alone(tmp_path: Path, log: object) -> None:
    # ARRANGE
    rampedPath = _ramped_dispersion_map(tmp_path / "ramped.fits")
    coordinates = pd.DataFrame({"order": [13.0], "wavelength": [1565.0], "slit_position": [0.0]})

    # ACT
    dispersion_map_to_pixel_arrays(
        log=log, dispersionMapPath=str(rampedPath), orderPixelTable=coordinates, removeOffDetectorLocation=False
    )

    # ASSERT
    assert coordinates["wavelength"].tolist() == [1565.0]


def _info_lines(log: object) -> list[str]:
    return [text for level, text in log.messages if level == "info"]


def test_the_ramps_read_from_a_map_cannot_be_changed_by_the_caller(tmp_path: Path) -> None:
    # ARRANGE
    ramps = read_wavelength_ramps(str(_ramped_dispersion_map(tmp_path / "ramped.fits")))

    # ACT AND ASSERT
    assert list(ramps) == [13]
    with pytest.raises(TypeError):
        ramps[14] = ramps[13]


def test_a_soxs_nir_spatial_solution_without_ramp_cards_logs_one_info_line_per_map(tmp_path: Path, log: object) -> None:
    # ARRANGE
    mapPath = _soxs_nir_map(tmp_path / "ssol.fits")

    # ACT
    _convert_at(log, mapPath, 13.0, 1565.0)
    _convert_at(log, mapPath, 14.0, 1450.0)

    # ASSERT
    lines = _info_lines(log)
    assert len(lines) == 1
    assert "ssol.fits" in lines[0]
    assert "ramp" in lines[0]
    assert not [level for level, _ in log.messages if level in ("warning", "error")]


def test_a_second_soxs_nir_spatial_solution_without_ramp_cards_logs_its_own_line(tmp_path: Path, log: object) -> None:
    # ARRANGE
    first = _soxs_nir_map(tmp_path / "first.fits")
    second = _soxs_nir_map(tmp_path / "second.fits")

    # ACT
    _convert_at(log, first, 13.0, 1565.0)
    _convert_at(log, second, 13.0, 1565.0)

    # ASSERT
    assert len(_info_lines(log)) == 2


@pytest.mark.parametrize(
    "technique, arm",
    [("ECHELLE,PINHOLE", "NIR"), ("ECHELLE,MULTI-PINHOLE", "VIS")],
)
def test_a_map_that_is_not_a_soxs_nir_spatial_solution_logs_no_missing_ramp_line(
    tmp_path: Path, log: object, technique: str, arm: str
) -> None:
    # ARRANGE
    mapPath = _soxs_nir_map(tmp_path / "other.fits", technique=technique, arm=arm)

    # ACT
    _convert_at(log, mapPath, 13.0, 1565.0)

    # ASSERT
    assert _info_lines(log) == []


def test_a_map_of_another_instrument_logs_no_missing_ramp_line(tmp_path: Path, log: object) -> None:
    # ARRANGE
    mapPath = _soxs_nir_map(tmp_path / "xsh.fits")
    with fits.open(mapPath, mode="update") as hdus:
        hdus[0].header["INSTRUME"] = "XSHOOTER"

    # ACT
    _convert_at(log, mapPath, 13.0, 1565.0)

    # ASSERT
    assert _info_lines(log) == []


def test_a_soxs_nir_spatial_solution_with_ramp_cards_logs_no_missing_ramp_line(tmp_path: Path, log: object) -> None:
    # ARRANGE
    mapPath = _dispersion_map_with_header(
        tmp_path / "ramped.fits",
        {
            "ESO SEQ ARM": "NIR",
            "ESO PRO TECH": "ECHELLE,MULTI-PINHOLE",
            "ESO PRO WLRAMP13 JOINT": RAMP_JOINT_NM,
            "ESO PRO WLRAMP13 SLOPE": RAMP_SLOPE_ANGSTROM_PER_NM,
        },
    )
    with fits.open(mapPath, mode="update") as hdus:
        hdus[0].header["INSTRUME"] = "SOXS"

    # ACT
    _convert_at(log, mapPath, 13.0, 1565.0)

    # ASSERT
    assert _info_lines(log) == []
