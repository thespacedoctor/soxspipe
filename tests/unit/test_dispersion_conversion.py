"""Controlled polynomial contracts for dispersion-map conversion."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits
from astropy.table import Table

from soxspipe.commonutils import dispersion_map_to_pixel_arrays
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
# TRUE 1565.0 nm IS POLYNOMIAL 1549.097 + 15.903 / 1.004 nm WHEN THE RAMP ADDS 0.040 A/nm BEYOND 1549.097 nm
POLYNOMIAL_NM_AT_1565 = 1564.9366


def _ramped_dispersion_map(destination: Path) -> Path:
    """*write the minimal dispersion map with the order 13 ramp of DY-2473 in its primary header*"""
    header = fits.Header()
    header["HIERARCH ESO PRO WLRAMP13 JOINT"] = RAMP_JOINT_NM
    header["HIERARCH ESO PRO WLRAMP13 SLOPE"] = RAMP_SLOPE_ANGSTROM_PER_NM
    table = fits.table_to_hdu(Table.from_pandas(dispersion_table()))
    fits.HDUList([fits.PrimaryHDU(header=header), table]).writeto(destination)
    return destination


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
