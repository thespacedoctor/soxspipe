"""Public dispersion-map behavior with synthetic projection collaborators."""

from __future__ import annotations

import importlib
from pathlib import Path
from types import SimpleNamespace

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from astropy import units as u
from astropy.io import fits
from astropy.nddata import CCDData
from astropy.table import Table

from soxspipe.commonutils.create_dispersion_map import (
    create_dispersion_map,
    measure_line_position,
    plot_xy_residual_histogram,
)
from soxspipe.commonutils.detector_lookup import detector_lookup
from soxspipe.commonutils.toolkit import read_spectral_format
from tests.factories import qc_table
from tests.unit._plot_spies import image_interpolations, probe_on_savefig, table_extents

pytestmark = pytest.mark.unit


def test_create_new_static_line_list_expands_ranked_atlas_lines_to_detector_positions(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """A first-pass map produces a stable detector-positioned line list."""
    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.arm = "VIS"
    mapper.settings = {"instrument": "soxs"}
    mapper.detectorParams = {"line-atlas": "atlas.fits"}
    mapper.firstGuessMap = False
    calibrationRoot = tmp_path / "calibrations"
    calibrationRoot.mkdir()
    Table(
        {
            "ion": [b"ArI", b"NeI", b"ArI"],
            "source": [b"NIST", b"NIST", b"NIST"],
            "wave": [500.123456, 501.0, 650.0],
            "amplitude": [20.0, 10.0, 100.0],
        }
    ).write(calibrationRoot / "atlas.fits")
    module = importlib.import_module("soxspipe.commonutils.create_dispersion_map")
    commonutilsModule = importlib.import_module("soxspipe.commonutils")
    toolkitModule = importlib.import_module("soxspipe.commonutils.toolkit")
    monkeypatch.setattr(module, "get_calibrations_path", lambda **_: str(calibrationRoot))
    monkeypatch.setattr(
        toolkitModule,
        "read_spectral_format",
        lambda **_: (np.array([10]), np.array([499.0]), np.array([502.0])),
    )

    def project_lines(*, orderPixelTable: pd.DataFrame, **_: object) -> pd.DataFrame:
        return orderPixelTable.assign(
            fit_x=orderPixelTable["wavelength"] - 490.0,
            fit_y=orderPixelTable["order"] + orderPixelTable["slit_index"],
        )

    monkeypatch.setattr(commonutilsModule, "dispersion_map_to_pixel_arrays", project_lines)

    result = mapper.create_new_static_line_list("first-pass-map.fits")

    assert result["ion"].tolist() == ["ArI", "NeI"]
    assert result["slit_index"].tolist() == [4, 4]
    assert result["slit_position"].tolist() == [0.0, 0.0]
    np.testing.assert_allclose(result["detector_x"], [10.12346, 11.0])
    np.testing.assert_allclose(result["detector_y"], [14.0, 14.0])
    assert (tmp_path / "Hg.fits").exists()


@pytest.mark.parametrize("arm", ["UVB", "VIS"])
def test_create_new_static_line_list_keeps_an_xsh_atlas_line_in_every_order(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    arm: str,
) -> None:
    """The packaged X-Shooter atlas and spectral format leave no UVB or VIS order without a line (DY-2255)."""
    # ARRANGE
    settings = {"instrument": "xsh"}
    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.arm = arm
    mapper.settings = settings
    mapper.detectorParams = detector_lookup(log=log, settings=settings).get(arm)
    mapper.firstGuessMap = False
    orderNums, _, _ = read_spectral_format(log=log, settings=settings, arm=arm)
    commonutilsModule = importlib.import_module("soxspipe.commonutils")

    def project_lines(*, orderPixelTable: pd.DataFrame, **_: object) -> pd.DataFrame:
        return orderPixelTable.assign(fit_x=0.0, fit_y=0.0)

    monkeypatch.setattr(commonutilsModule, "dispersion_map_to_pixel_arrays", project_lines)

    # ACT
    result = mapper.create_new_static_line_list("first-pass-map.fits")

    # ASSERT
    linesPerOrder = result.groupby("order").size()
    assert sorted(set(orderNums.tolist()) - set(linesPerOrder.index.tolist())) == []


def test_map_to_image_combines_orders_and_writes_three_extension_fits_product(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """Serial map conversion sums order images into the established FITS layout."""
    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.arm = "VIS"
    mapper.settings = {"instrument": "soxs"}
    mapper.kw = lambda key: key
    mapper.detectorParams = {}
    mapper.recipeSettings = {"map_to_image_displacement_threshold": 0.3}
    mapper.debug = False
    mapper.turnOffMP = True
    mapper.productDir = str(tmp_path)
    mapper.dispMapHeader = fits.Header({"ORIGIN": "synthetic"})
    module = importlib.import_module("soxspipe.commonutils.create_dispersion_map")
    toolkitModule = importlib.import_module("soxspipe.commonutils.toolkit")
    fundamentalsModule = importlib.import_module("fundamentals")
    monkeypatch.setattr(
        module,
        "read_spectral_format",
        lambda **_: (np.array([10, 11]), np.array([500.0, 600.0]), np.array([501.0, 601.0])),
    )
    monkeypatch.setattr(toolkitModule, "frame_to_32", lambda frame: frame)

    def ccd(value: float) -> CCDData:
        return CCDData(np.full((2, 2), value), unit=u.electron)

    mapper.create_placeholder_images = lambda reverse: (ccd(0.0), ccd(0.0), ccd(7.0))
    received: dict[str, object] = {}

    def run_orders(**kwargs: object) -> list[tuple[CCDData, CCDData]]:
        received.update(kwargs)
        return [(ccd(1.0), ccd(10.0)), (ccd(2.0), ccd(20.0))]

    monkeypatch.setattr(fundamentalsModule, "fmultiprocess", run_orders)

    result = mapper.map_to_image("synthetic-map.fits", orders=[11, 10])

    assert received["turnOffMP"] is True
    assert received["inputArray"] == [(10, 500.0, 501.0), (11, 600.0, 601.0)]
    with fits.open(result) as hdus:
        assert [hdu.name for hdu in hdus] == ["WAVELENGTH", "SLIT", "ORDER"]
        np.testing.assert_allclose(hdus[0].data, 30.0)
        np.testing.assert_allclose(hdus[1].data, 3.0)
        np.testing.assert_allclose(hdus[2].data, 7.0)
        assert hdus[0].header["PRO_CATG"] == "DISP_IMAGE_VIS"


def test_convert_and_fit_places_nearest_valid_projection_in_detector_maps(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Projected grid points fill valid pixels and retain unmatched candidates."""
    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.dispersionMapPath = "synthetic.fits"
    mapper.map_to_image_displacement_threshold = 0.3
    slitMap = SimpleNamespace(data=np.full((3, 3), np.nan, dtype=float))
    wavelengthMap = SimpleNamespace(data=np.full((3, 3), np.nan, dtype=float))
    module = importlib.import_module("soxspipe.commonutils.create_dispersion_map")

    def project(*, orderPixelTable: pd.DataFrame, **_: object) -> pd.DataFrame:
        return orderPixelTable.assign(fit_x=[1.1, 3.6], fit_y=[1.1, 0.2])

    monkeypatch.setattr(module, "dispersion_map_to_pixel_arrays", project)

    remaining, remainingCount = mapper.convert_and_fit(
        order=10,
        bigWlArray=np.array([500.0, 501.0]),
        bigSlitArray=np.array([0.0, 1.0]),
        slitMap=slitMap,
        wlMap=wavelengthMap,
        iteration=1,
    )

    assert remainingCount == 1
    assert remaining["wavelength"].tolist() == [501.0]
    assert wavelengthMap.data[1, 1] == pytest.approx(500.0)
    assert slitMap.data[1, 1] == pytest.approx(0.0)


def test_order_to_image_stops_after_a_terminal_projection_pass(log: object) -> None:
    """One terminal projection pass returns the mapper's two detector images."""
    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.detectorParams = {"slit_length": 2.0}
    mapper.create_placeholder_images = lambda order: (
        SimpleNamespace(data=np.full((2, 2), np.nan)),
        SimpleNamespace(data=np.ones((2, 2))),
        SimpleNamespace(data=np.zeros((2, 2))),
    )
    calls: list[dict[str, object]] = []

    def convert_and_fit(**kwargs: object) -> tuple[pd.DataFrame, int]:
        calls.append(kwargs)
        return pd.DataFrame(), 0

    mapper.convert_and_fit = convert_and_fit

    slitMap, wavelengthMap = mapper.order_to_image((10, 500.0, 502.0))

    assert len(calls) == 1
    assert calls[0]["order"] == 10
    assert calls[0]["iteration"] == 1
    assert slitMap.data.shape == (2, 2)
    assert wavelengthMap.data.shape == (2, 2)


def test_update_static_line_list_projects_each_unique_line_at_each_slit_position(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Expand each unique predicted line through every configured slit position."""
    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.uniqueSlitPos = [-0.5, 0.5]
    inputLines = pd.DataFrame(
        {
            "order": [10, 10, 11],
            "wavelength": [500.0, 500.0, 600.0],
            "ignored": ["first", "duplicate", "second"],
        }
    )
    commonutilsModule = importlib.import_module("soxspipe.commonutils")

    def project_lines(*, orderPixelTable: pd.DataFrame, **_: object) -> pd.DataFrame:
        return orderPixelTable.assign(
            fit_x=orderPixelTable["order"] * 10 + orderPixelTable["slit_index"],
            fit_y=orderPixelTable["wavelength"] + orderPixelTable["slit_position"],
        )

    monkeypatch.setattr(commonutilsModule, "dispersion_map_to_pixel_arrays", project_lines)

    result = mapper.update_static_line_list_detector_positions(
        inputLines,
        "synthetic-dispersion-map.fits",
    )

    assert result.to_dict("records") == [
        {
            "wavelength": 500.0,
            "order": 10,
            "slit_index": 0,
            "slit_position": -0.5,
            "detector_x": 100,
            "detector_y": 499.5,
        },
        {
            "wavelength": 600.0,
            "order": 11,
            "slit_index": 0,
            "slit_position": -0.5,
            "detector_x": 110,
            "detector_y": 599.5,
        },
        {
            "wavelength": 500.0,
            "order": 10,
            "slit_index": 1,
            "slit_position": 0.5,
            "detector_x": 101,
            "detector_y": 500.5,
        },
        {
            "wavelength": 600.0,
            "order": 11,
            "slit_index": 1,
            "slit_position": 0.5,
            "detector_x": 111,
            "detector_y": 600.5,
        },
    ]


@pytest.mark.parametrize(
    ("brightest", "expectedX"),
    [(False, 1.0), (True, 3.0)],
)
def test_measure_line_position_selects_nearest_or_brightest_source_and_handles_iraf_failure(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    brightest: bool,
    expectedX: float,
) -> None:
    """Single-source mode chooses by policy and degrades cleanly without IRAF FWHM."""
    photutilsModule = importlib.import_module("photutils")
    sources = Table(
        {
            "xcentroid": [1.0, 3.0],
            "ycentroid": [1.0, 3.0],
            "sharpness": [0.1, 0.2],
            "roundness1": [0.1, 0.2],
            "roundness2": [0.1, 0.2],
            "npix": [4, 5],
            "sky": [0.0, 0.0],
            "peak": [10.0, 100.0],
            "flux": [10.0, 100.0],
        }
    )
    monkeypatch.setattr(photutilsModule, "DAOStarFinder", lambda **_: lambda *args, **kwargs: sources)
    monkeypatch.setattr(
        photutilsModule,
        "IRAFStarFinder",
        lambda **_: (_ for _ in ()).throw(RuntimeError("unavailable")),
    )
    stamp = CCDData(np.arange(36.0).reshape(6, 6), unit=u.adu)

    # THE FIRST GUESS SITS AT STAMP (1.2, 1.2). THE STAMP CENTRE (2, 2) IS EQUIDISTANT FROM BOTH SOURCES, SO
    # MEASURING FROM IT WOULD MAKE THE NEAREST CASE AMBIGUOUS (DY-2207)
    result = measure_line_position(
        (stamp, 4, 10, 8, 14, 5.2, 9.2),
        log,
        windowHalf=2,
        iraf=True,
        sigmaLimit=3,
        iteration=1,
        brightest=brightest,
        returnAll=False,
    )

    assert len(result) == 1
    assert result[0]["observed_x"] == pytest.approx(expectedX + 4.0)
    assert np.isnan(result[0]["fwhm_pin_px"])


def _map_writer(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    recipeSettings: dict[str, object],
) -> tuple[create_dispersion_map, dict[str, object]]:
    """Return a mapper that writes its dispersion map into ``captured`` instead of to disk."""
    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.arm = "VIS"
    mapper.kw = lambda key: key
    mapper.sofName = "SYNTHETIC"
    mapper.pinholeFrame = type(
        "Frame",
        (),
        {"header": fits.Header({"DPR_TECH": "ARC", "DPR_CATG": "CALIB", "DPR_TYPE": "LAMP"})},
    )()
    mapper.productDir = "/products"
    mapper.settings = {}
    mapper.recipeSettings = recipeSettings
    mapper.qc = pd.DataFrame(columns=["qc_name", "qc_value", "qc_unit", "qc_comment"])
    phase3Module = importlib.import_module("soxspipe.commonutils.phase3")
    captured: dict[str, object] = {}
    monkeypatch.setattr(
        phase3Module,
        "write_fits_table_to_disk",
        lambda **kwargs: captured.update(kwargs),
    )
    return mapper, captured


def test_write_map_to_file_serializes_per_axis_coefficients_and_metadata(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Serialize asymmetric axis degrees without writing a real FITS product."""
    mapper, captured = _map_writer(log, monkeypatch, {})

    result = mapper.write_map_to_file(
        xcoeff=[1.0, 2.0],
        ycoeff=[3.0, 4.0, 5.0, 6.0],
        orderDeg=[1, 0],
        wavelengthDeg=[0, 1],
        slitDeg=[0, 1],
    )

    table = captured["tables"][0].to_pandas()
    assert result == "/products/SYNTHETIC.fits"
    assert table["axis"].tolist() == ["x", "y"]
    assert table["order_deg"].tolist() == [1, 0]
    assert table["wavelength_deg"].tolist() == [0, 1]
    assert table["slit_deg"].tolist() == [0, 1]
    assert table.loc[0, "c000"] == pytest.approx(1.0)
    assert table.loc[0, "c100"] == pytest.approx(2.0)
    assert table.loc[1, "c000"] == pytest.approx(3.0)
    assert table.loc[1, "c001"] == pytest.approx(4.0)
    assert table.loc[1, "c010"] == pytest.approx(5.0)
    assert table.loc[1, "c011"] == pytest.approx(6.0)
    assert captured["header"]["PRO_TECH"] == "ECHELLE,MULTI-PINHOLE"
    assert captured["header"]["SEQ_ARM"] == "VIS"
    assert captured["header"]["PRO_TYPE"] == "REDUCED"
    assert captured["header"]["PRO_CATG"] == "DISP_TAB_VIS"


def test_write_map_to_file_carries_the_wavelength_ramps_of_the_recipe_settings_in_the_header(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The spatial solution's ramps travel with its dispersion map (DY-2473)."""
    ramps = {
        13: {"joint-nm": 1549.097, "slope-angstrom-per-nm": 0.040},
        14: {"joint-nm": 1436.499, "slope-angstrom-per-nm": 0.016},
    }
    mapper, captured = _map_writer(log, monkeypatch, {"wavelength-ramps": {"apply": True, "orders": ramps}})

    mapper.write_map_to_file(xcoeff=[1.0], ycoeff=[2.0], orderDeg=0, wavelengthDeg=0, slitDeg=0)

    header = captured["header"]
    assert header["ESO PRO WLRAMP13 JOINT"] == pytest.approx(1549.097)
    assert header["ESO PRO WLRAMP13 SLOPE"] == pytest.approx(0.040)
    assert header["ESO PRO WLRAMP14 JOINT"] == pytest.approx(1436.499)
    assert header["ESO PRO WLRAMP14 SLOPE"] == pytest.approx(0.016)


def test_write_map_to_file_writes_no_ramp_card_when_the_recipe_settings_have_no_ramps(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A dispersion solution, or a spatial solution of an older workspace, writes a map with no ramp."""
    mapper, captured = _map_writer(log, monkeypatch, {})

    mapper.write_map_to_file(xcoeff=[1.0], ycoeff=[2.0], orderDeg=0, wavelengthDeg=0, slitDeg=0)

    assert [key for key in captured["header"] if "WLRAMP" in key] == []


def test_write_map_to_file_writes_no_ramp_card_when_the_ramps_are_switched_off(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """``apply: false`` keeps the orders in the settings but writes no ramp (DY-2473)."""
    orders = {13: {"joint-nm": 1549.097, "slope-angstrom-per-nm": 0.040}}
    mapper, captured = _map_writer(log, monkeypatch, {"wavelength-ramps": {"apply": False, "orders": orders}})

    mapper.write_map_to_file(xcoeff=[1.0], ycoeff=[2.0], orderDeg=0, wavelengthDeg=0, slitDeg=0)

    assert [key for key in captured["header"] if "WLRAMP" in key] == []


def _fitting_mapper(log: object) -> create_dispersion_map:
    """Return a mapper configured for one linear synthetic fitting pass."""
    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.arm = "VIS"
    mapper.recipeName = "soxs-disp-solution"
    mapper.settings = {}
    mapper.detectorParams = {}
    mapper.recipeSettings = {
        "poly-fitting-residual-clipping-sigma": 4.0,
        "poly-clipping-iteration-limit": 2,
    }
    return mapper


def _synthetic_fitted_lines() -> pd.DataFrame:
    """Return two retained lines and one explicitly dropped line."""
    return pd.DataFrame(
        {
            "order": [10.0, 10.0, 11.0],
            "wavelength": [500.0, 501.0, 600.0],
            "slit_position": [0.0, 0.0, 0.0],
            "observed_x": [100.0, 101.0, 200.0],
            "observed_y": [20.0, 21.0, 30.0],
            "dropped": [False, False, True],
        }
    )


@pytest.mark.parametrize("error", [ValueError, RuntimeError, TypeError, np.linalg.LinAlgError])
def test_fit_polynomials_returns_axis_error_when_first_fit_fails(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    error: type[Exception],
) -> None:
    """Report an x-axis fitting failure before residual processing begins."""
    mapper = _fitting_mapper(log)
    polynomialsModule = importlib.import_module("soxspipe.commonutils.polynomials")
    monkeypatch.setattr(
        polynomialsModule,
        "solve_linear_poly_coefficients",
        lambda **kwargs: (_ for _ in ()).throw(error("fit failed")),
    )

    result = mapper.fit_polynomials(
        _synthetic_fitted_lines(),
        wavelengthDeg=0,
        orderDeg=0,
        slitDeg=0,
    )

    assert result == ("xerror", None, None, None)


@pytest.mark.parametrize("error", [ValueError, RuntimeError, TypeError, np.linalg.LinAlgError])
def test_fit_polynomials_returns_y_axis_error_after_a_successful_x_fit(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    error: type[Exception],
) -> None:
    """Preserve the distinct y-fit failure result used by degree fallback."""
    mapper = _fitting_mapper(log)
    polynomialsModule = importlib.import_module("soxspipe.commonutils.polynomials")
    fitResults = iter([[1.0], error("y fit failed")])

    def fit(**kwargs: object) -> list[float]:
        result = next(fitResults)
        if isinstance(result, Exception):
            raise result
        return result

    monkeypatch.setattr(polynomialsModule, "solve_linear_poly_coefficients", fit)

    result = mapper.fit_polynomials(
        _synthetic_fitted_lines(),
        wavelengthDeg=0,
        orderDeg=0,
        slitDeg=0,
    )

    assert result == (None, "yerror", None, None)


def test_fit_polynomials_retains_dropped_lines_and_runs_final_qc_fit(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Fit retained lines, retain dropped rows, and request final QC residuals."""
    mapper = _fitting_mapper(log)
    polynomialsModule = importlib.import_module("soxspipe.commonutils.polynomials")
    fitResults = iter([[1.5], [2.5]])
    monkeypatch.setattr(polynomialsModule, "solve_linear_poly_coefficients", lambda **kwargs: next(fitResults))
    qcCalls: list[bool] = []

    def calculate_residuals(**kwargs: object) -> tuple[float, float, float, pd.DataFrame]:
        qcCalls.append(bool(kwargs["writeQCs"]))
        table = kwargs["orderPixelTable"].copy()
        return (
            0.0,
            0.0,
            0.0,
            table.assign(
                residuals_x=0.0,
                residuals_y=0.0,
                residuals_xy=0.0,
            ),
        )

    mapper.calculate_residuals = calculate_residuals

    xcoeff, ycoeff, retainedLines, clippedLines = mapper.fit_polynomials(
        _synthetic_fitted_lines(),
        wavelengthDeg=0,
        orderDeg=0,
        slitDeg=0,
    )

    assert xcoeff == [1.5]
    assert ycoeff == [2.5]
    assert retainedLines["wavelength"].tolist() == [500.0, 501.0]
    assert clippedLines["wavelength"].tolist() == [600.0]
    assert qcCalls == [False, True]


def _cap_exit_lines() -> pd.DataFrame:
    """Twenty lines at a constant position with three gross outliers in x, none in y."""
    lineCount = 20
    observedX = 100.0 + 0.1 * np.sin(np.arange(lineCount))
    observedX[[3, 9, 15]] += [80.0, -90.0, 70.0]
    return pd.DataFrame(
        {
            "order": 10.0,
            "wavelength": np.linspace(500.0, 600.0, lineCount),
            "slit_position": 0.0,
            "observed_x": observedX,
            "observed_y": 20.0 + 0.1 * np.cos(np.arange(lineCount)),
            "dropped": False,
        }
    )


def _record_residual_calls(mapper: create_dispersion_map) -> list[dict[str, object]]:
    """Replace calculate_residuals with a constant-model version that records each call."""
    calls: list[dict[str, object]] = []

    def calculate_residuals(**kwargs: object) -> tuple[float, float, float, pd.DataFrame]:
        table = kwargs["orderPixelTable"].copy()
        table["residuals_x"] = kwargs["xcoeff"][0] - table["observed_x"]
        table["residuals_y"] = kwargs["ycoeff"][0] - table["observed_y"]
        table["residuals_xy"] = np.hypot(table["residuals_x"], table["residuals_y"])
        calls.append(
            {
                "writeQCs": kwargs["writeQCs"],
                "xcoeff": np.asarray(kwargs["xcoeff"]),
                "ycoeff": np.asarray(kwargs["ycoeff"]),
                "lineCount": len(table),
            }
        )
        return 0.0, 0.0, 0.0, table

    mapper.calculate_residuals = calculate_residuals
    return calls


def test_fit_polynomials_refits_the_surviving_lines_when_the_iteration_cap_is_reached(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Return coefficients fitted to the kept lines, not to the lines the last pass rejected."""
    mapper = _fitting_mapper(log)
    mapper.recipeSettings["poly-clipping-iteration-limit"] = 1
    mapper.recipeSettings["poly-fitting-residual-clipping-sigma"] = 2.0
    calls = _record_residual_calls(mapper)
    lines = _cap_exit_lines()

    xcoeff, ycoeff, keptLines, clippedLines = mapper.fit_polynomials(lines, wavelengthDeg=0, orderDeg=0, slitDeg=0)

    assert len(clippedLines) > 0
    assert set(lines.loc[[3, 9, 15], "wavelength"]).issubset(set(clippedLines["wavelength"]))
    assert xcoeff[0] == pytest.approx(keptLines["observed_x"].mean(), abs=1e-6)
    assert ycoeff[0] == pytest.approx(keptLines["observed_y"].mean(), abs=1e-6)
    assert calls[-1]["writeQCs"] is True
    assert calls[-1]["lineCount"] == len(keptLines)
    capMessages = [message for level, message in log.messages if level == "info" and "iteration limit" in message]
    assert len(capMessages) == 1
    assert f"{len(clippedLines)} lines still being clipped" in capMessages[0]


def test_fit_polynomials_does_not_refit_when_a_pass_clips_nothing(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Keep the converged coefficients and stay silent when the loop ends before the cap."""
    mapper = _fitting_mapper(log)
    mapper.recipeSettings["poly-clipping-iteration-limit"] = 10
    mapper.recipeSettings["poly-fitting-residual-clipping-sigma"] = 2.0
    calls = _record_residual_calls(mapper)

    mapper.fit_polynomials(_cap_exit_lines(), wavelengthDeg=0, orderDeg=0, slitDeg=0)

    assert not [message for level, message in log.messages if "iteration limit" in message]
    assert calls[-1]["writeQCs"] is True
    assert len(calls) == sum(1 for call in calls if not call["writeQCs"]) + 1


def _line_table(lineCount: int) -> pd.DataFrame:
    """Return distinct, undropped lines whose positions vary smoothly with wavelength."""
    return pd.DataFrame(
        {
            "order": 10.0,
            "wavelength": np.linspace(500.0, 600.0, lineCount),
            "slit_position": 0.0,
            "observed_x": np.linspace(100.0, 200.0, lineCount),
            "observed_y": np.linspace(20.0, 30.0, lineCount),
            "dropped": False,
        }
    )


def test_fit_polynomials_returns_xerror_when_clipping_leaves_fewer_lines_than_coefficients(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Report the degree-reduction marker when a later pass has fewer lines than coefficients."""
    mapper = _fitting_mapper(log)
    mapper.recipeSettings["poly-fitting-residual-clipping-sigma"] = 1.0
    mapper.recipeSettings["poly-clipping-iteration-limit"] = 5
    calls: list[int] = []

    def calculate_residuals(**kwargs: object) -> tuple[float, float, float, pd.DataFrame]:
        # THE LAST LINE IS THE ONLY OUTLIER, SO EACH PASS CLIPS EXACTLY ONE LINE
        table = kwargs["orderPixelTable"].copy()
        residuals = np.zeros(len(table))
        residuals[-1] = 10.0
        table["residuals_x"] = residuals
        table["residuals_y"] = residuals
        table["residuals_xy"] = residuals
        calls.append(len(table))
        return 0.0, 0.0, 0.0, table

    mapper.calculate_residuals = calculate_residuals

    # A QUADRATIC IN WAVELENGTH HAS THREE COEFFICIENTS PER AXIS
    result = mapper.fit_polynomials(_line_table(4), wavelengthDeg=2, orderDeg=0, slitDeg=0)

    assert calls == [4, 3]
    assert result == ("xerror", None, None, None)


def test_fit_polynomials_returns_yerror_when_only_the_y_polynomial_has_too_many_coefficients(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Report the y-axis marker when two lines fit the x polynomial but not the y polynomial."""
    mapper = _fitting_mapper(log)
    # X IS LINEAR IN WAVELENGTH (TWO COEFFICIENTS) AND Y IS QUADRATIC (THREE COEFFICIENTS)
    result = mapper.fit_polynomials(_line_table(2), wavelengthDeg=[1, 2], orderDeg=[0, 0], slitDeg=[0, 0])

    assert result == (None, "yerror", None, None)


def test_detect_pinhole_arc_lines_uses_shifted_positions_and_collects_measurements(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Build bounded stamps and retain each candidate measurement set per line."""
    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.pinholeFrameMasked = np.arange(48.0).reshape(6, 8)
    mapper.windowHalf = 2
    mapper.debug = False
    mapper.turnOffMP = False
    inputLines = pd.DataFrame(
        {
            "detector_x": [7.0, 0.0],
            "detector_y": [5.0, 0.0],
            "detector_x_shifted": [1.1, 5.8],
            "detector_y_shifted": [0.5, 4.4],
        }
    )
    fundamentalsModule = importlib.import_module("fundamentals")
    captured: dict[str, object] = {}
    metricNames = [
        "sharpness",
        "roundness1",
        "roundness2",
        "npix",
        "sky",
        "peak",
        "flux",
        "observed_x",
        "observed_y",
        "fwhm_pin_px",
    ]
    measurements = [
        [dict.fromkeys(metricNames, 10.0)],
        [dict.fromkeys(metricNames, 20.0)],
    ]

    def measure_stamps(**kwargs: object) -> list[list[dict[str, float]]]:
        captured.update(kwargs)
        return measurements

    monkeypatch.setattr(fundamentalsModule, "fmultiprocess", measure_stamps)

    result = mapper.detect_pinhole_arc_lines(
        inputLines,
        iraf=False,
        sigmaLimit=5,
        iteration=2,
        brightest=True,
        exclude_border=True,
        returnAll=True,
    )

    stamps = captured["inputArray"]
    assert [(stamp[1], stamp[2], stamp[3], stamp[4]) for stamp in stamps] == [
        (0, 3, 0, 2),
        (4, 8, 2, 6),
    ]
    np.testing.assert_array_equal(stamps[0][0], np.arange(48.0).reshape(6, 8)[0:2, 0:3])
    assert captured["turnOffMP"] is True
    assert captured["iraf"] is False
    assert captured["sigmaLimit"] == 5
    assert captured["iteration"] == 2
    assert captured["brightest"] is True
    assert captured["exclude_border"] is True
    assert captured["returnAll"] is True
    assert result["observed_x"].tolist() == [[10.0], [20.0]]
    assert result["fwhm_pin_px"].tolist() == [[10.0], [20.0]]


def test_get_writes_the_fitted_map_and_returns_workflow_products(log: object) -> None:
    """Run the public map workflow with deterministic detection and output seams."""
    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.lineDetectionTable = pd.DataFrame(
        {
            "wavelength": [500.0, 501.0],
            "order": [10, 10],
            "slit_position": [0.0, 0.0],
            "observed_x": [100.0, 101.0],
        }
    )
    mapper.recipeName = "soxs-disp-solution"
    mapper.recipeSettings = {"mph_line_set_min": 1}
    mapper.settings = {"tune-pipeline": False}
    mapper.firstGuessMap = False
    mapper.orderTable = False
    mapper.create2DMap = False
    mapper.qc = pd.DataFrame()
    mapper.products = pd.DataFrame()
    mapper.dateObs = "2025-01-02T03:04:05"

    predictedLines = mapper.lineDetectionTable.copy()
    clippedLines = predictedLines.iloc[0:0].copy()
    calls: list[str] = []
    mapper._initialize_recipe_settings = lambda: (False, False, 1, 1, 0)
    mapper.get_predicted_line_list = lambda: predictedLines.copy()
    mapper._prepare_pinhole_frame = lambda: "prepared-frame"
    mapper._generate_quicklook_and_debug_plots = lambda *args: calls.append("quicklook")
    mapper._clip_on_measured_line_metrics = lambda table: table
    mapper.fit_polynomials = lambda **kwargs: (
        np.array([1.0]),
        np.array([2.0]),
        predictedLines.copy(),
        clippedLines.copy(),
    )
    mapper._get_output_filenames = lambda: ("good.fits", "missing.fits")
    mapper._write_qc_metrics = lambda *args: calls.append("metrics")
    mapper._write_line_list_qc = lambda *args: calls.append("line-qc")
    mapper._prepare_line_list_columns = lambda *args: (predictedLines.copy(), predictedLines.copy())
    mapper._write_fitted_lines_file = lambda *args: calls.append("fitted")
    mapper._write_missing_lines_file = lambda *args: calls.append("missing")
    mapper.write_map_to_file = lambda *args: "/tmp/synthetic-dispersion-map.fits"
    mapper._create_dispersion_map_qc_plot = lambda **kwargs: ["residuals.pdf"]

    result = mapper.get()

    assert result[0:3] == ("/tmp/synthetic-dispersion-map.fits", None, ["residuals.pdf"])
    assert result[3] is mapper.qc
    assert result[4] is mapper.products
    assert result[5].equals(mapper.lineDetectionTable)
    assert calls == ["quicklook", "metrics", "line-qc", "fitted", "missing"]


def test_get_raises_arithmetic_error_when_no_reduced_degree_fit_succeeds(log: object) -> None:
    """Stop at constant polynomials with the helpful error instead of lowering a degree below zero."""
    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.lineDetectionTable = pd.DataFrame(
        {
            "wavelength": [500.0, 501.0],
            "order": [10, 10],
            "slit_position": [0.0, 0.0],
            "observed_x": [100.0, 101.0],
        }
    )
    mapper.recipeName = "soxs-disp-solution"
    mapper.recipeSettings = {"mph_line_set_min": 1}
    mapper.settings = {"tune-pipeline": False}
    mapper.firstGuessMap = False
    mapper.orderTable = False
    mapper.create2DMap = False
    mapper.qc = pd.DataFrame()
    mapper.products = pd.DataFrame()
    mapper.dateObs = "2025-01-02T03:04:05"
    attemptedDegrees: list[tuple[int, int, int]] = []

    def fit_polynomials(**kwargs: object) -> tuple[str, None, None, None]:
        attemptedDegrees.append((kwargs["wavelengthDeg"], kwargs["orderDeg"], kwargs["slitDeg"]))
        return "xerror", None, None, None

    mapper._initialize_recipe_settings = lambda: (False, False, 1, 1, 0)
    mapper.get_predicted_line_list = lambda: mapper.lineDetectionTable.copy()
    mapper._prepare_pinhole_frame = lambda: "prepared-frame"
    mapper._generate_quicklook_and_debug_plots = lambda *args: None
    mapper._clip_on_measured_line_metrics = lambda table: table
    mapper.fit_polynomials = fit_polynomials

    with pytest.raises(ArithmeticError, match="Could not converge on a good fit"):
        mapper.get()

    assert attemptedDegrees == [(1, 1, 0), (0, 1, 0), (0, 0, 0)]


def test_get_detects_and_shifts_lines_before_fitting(log: object) -> None:
    """Run the three-pass detector branch before the deterministic fitting seam."""
    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.lineDetectionTable = False
    mapper.recipeName = "soxs-disp-solution"
    mapper.recipeSettings = {"mph_line_set_min": 1}
    mapper.settings = {"tune-pipeline": False}
    mapper.firstGuessMap = False
    mapper.orderTable = False
    mapper.create2DMap = False
    mapper.qc = pd.DataFrame()
    mapper.products = pd.DataFrame()
    mapper.dateObs = "2025-01-02T03:04:05"
    mapper.arm = "VIS"
    mapper.inst = "SOXS"
    mapper.debug = False

    lines = pd.DataFrame(
        {
            "wavelength": [500.0, 501.0],
            "order": [10, 10],
            "slit_position": [0.0, 0.0],
            "detector_x": [100.0, 101.0],
            "detector_y": [20.0, 21.0],
            "observed_x": [100.2, 101.2],
            "observed_y": [20.1, 21.1],
        }
    )
    detectedIterations: list[tuple[int, bool]] = []
    mapper._initialize_recipe_settings = lambda: (False, False, 1, 1, 0)
    mapper.get_predicted_line_list = lambda: lines.copy()
    mapper._prepare_pinhole_frame = lambda: "prepared-frame"
    mapper._generate_quicklook_and_debug_plots = lambda *args: None
    mapper._get_detection_parameters = lambda iteration, tight: (3, 5, False, False, False)

    def detect(*args: object, **kwargs: object) -> pd.DataFrame:
        detectedIterations.append((int(kwargs["iteration"]), bool(kwargs["iraf"])))
        return lines.copy()

    mapper.detect_pinhole_arc_lines = detect
    mapper._explode_multiple_detections = lambda table: table
    mapper._calculate_position_differences = lambda table: table
    mapper._find_and_apply_cluster_shift = lambda table, mask: (table, 0.2, 0.1)
    mapper._calculate_order_shift_statistics = lambda table, mask: (0.2, 0.1, 0.01, 0.01, 0.3, 0.02)
    mapper._clip_on_measured_line_metrics = lambda table: table
    mapper.fit_polynomials = lambda **kwargs: (
        np.array([1.0]),
        np.array([2.0]),
        lines.copy(),
        lines.iloc[0:0].copy(),
    )
    mapper._get_output_filenames = lambda: ("good.fits", "missing.fits")
    mapper._write_qc_metrics = lambda *args: None
    mapper._write_line_list_qc = lambda *args: None
    mapper._prepare_line_list_columns = lambda *args: (lines.copy(), lines.copy())
    mapper._write_fitted_lines_file = lambda *args: None
    mapper._write_missing_lines_file = lambda *args: None
    mapper.write_map_to_file = lambda *args: "/tmp/synthetic-dispersion-map.fits"
    mapper._create_dispersion_map_qc_plot = lambda **kwargs: []

    result = mapper.get()

    assert detectedIterations == [(0, False), (1, True), (2, True)]
    assert result[0] == "/tmp/synthetic-dispersion-map.fits"
    assert result[5]["shift_group"].tolist() == [10, 10]
    assert result[5]["detector_x_shifted"].tolist() == [100.0, 101.0]


def test_get_bootstraps_a_spatial_map_then_writes_its_image_product(log: object) -> None:
    """Bootstrap once, retain complete pinhole sets, and return the map image."""
    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    lines = pd.DataFrame(
        {
            "wavelength": [500.0] * 9,
            "order": [13] * 9,
            "slit_position": np.linspace(-1.0, 1.0, 9),
            "observed_x": np.arange(100.0, 109.0),
        }
    )
    mapper.lineDetectionTable = lines.copy()
    mapper.recipeName = "soxs-spat-solution"
    mapper.recipeSettings = {"mph_line_set_min": 1}
    mapper.settings = {"tune-pipeline": False}
    mapper.firstGuessMap = "first-guess.fits"
    mapper.orderTable = "orders.fits"
    mapper.create2DMap = True
    mapper.qc = pd.DataFrame()
    mapper.products = pd.DataFrame()
    mapper.dateObs = "2025-01-02T03:04:05"
    mapper.inst = "SOXS"

    mapWrites: list[str] = []
    mapper._initialize_recipe_settings = lambda: (True, False, 1, 1, 1)
    mapper.get_predicted_line_list = lambda: lines.copy()
    mapper._prepare_pinhole_frame = lambda: "prepared-frame"
    mapper._generate_quicklook_and_debug_plots = lambda *args: None
    mapper._clip_on_measured_line_metrics = lambda table: table
    mapper.fit_polynomials = lambda **kwargs: (
        np.array([1.0]),
        np.array([2.0]),
        lines.copy(),
        lines.iloc[0:0].copy(),
    )
    mapper.create_new_static_line_list = lambda **kwargs: lines.copy()
    mapper._get_output_filenames = lambda: ("good.fits", "missing.fits")
    mapper._write_qc_metrics = lambda *args: None
    mapper._write_line_list_qc = lambda *args: None
    mapper._prepare_line_list_columns = lambda *args: (lines.copy(), lines.copy())
    mapper._write_fitted_lines_file = lambda *args: None
    mapper._write_missing_lines_file = lambda *args: None

    def write_map(*args: object) -> str:
        mapWrites.append("map")
        return "/tmp/synthetic-dispersion-map.fits"

    mapper.write_map_to_file = write_map
    mapper.map_to_image = lambda **kwargs: "/tmp/synthetic-dispersion-map_IMAGE.fits"
    mapper._create_dispersion_map_qc_plot = lambda **kwargs: ["residuals.pdf"]

    result = mapper.get()

    assert mapWrites == ["map", "map"]
    assert result[0:3] == (
        "/tmp/synthetic-dispersion-map.fits",
        "/tmp/synthetic-dispersion-map_IMAGE.fits",
        ["residuals.pdf"],
    )
    assert mapper.minpin == 9
    assert mapper.qc["qc_name"].tolist() == ["PINHOLE COUNT MIN"]
    assert mapper.qc["qc_value"].tolist() == [9]
    assert isinstance(mapper.qc["qc_value"].iloc[0], (int, np.integer))


def test_map_to_image_writes_wavelength_slit_and_order_extensions(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: object,
) -> None:
    """Combine per-order synthetic maps into the public three-extension FITS product."""
    from astropy import units as u
    from astropy.io import fits
    from astropy.nddata import CCDData

    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.kw = lambda name: name
    mapper.detectorParams = {}
    mapper.arm = "VIS"
    mapper.recipeSettings = {"map_to_image_displacement_threshold": 0.25}
    mapper.settings = {}
    mapper.debug = False
    mapper.turnOffMP = True
    mapper.productDir = str(tmp_path)
    mapper.dispMapHeader = fits.Header({"ORIGIN": "synthetic"})
    module = importlib.import_module("soxspipe.commonutils.create_dispersion_map")
    fundamentalsModule = importlib.import_module("fundamentals")
    monkeypatch.setattr(module, "read_spectral_format", lambda **_: ([10, 11], [500.0, 600.0], [501.0, 601.0]))
    monkeypatch.setattr(
        fundamentalsModule,
        "fmultiprocess",
        lambda **kwargs: [kwargs["function"](item) for item in kwargs["inputArray"]],
    )

    def placeholders(*, reverse: bool = False, order: int | bool = False) -> tuple[CCDData, CCDData, CCDData]:
        if reverse:
            return (
                CCDData(np.full((3, 3), 1000.0), unit=u.adu),
                CCDData(np.full((3, 3), 2000.0), unit=u.adu),
                CCDData(np.full((3, 3), 3000.0), unit=u.adu),
            )
        value = float(order)
        return tuple(CCDData(np.full((3, 3), value), unit=u.adu) for _ in range(3))

    mapper.create_placeholder_images = placeholders
    mapper.order_to_image = lambda info: (
        CCDData(np.full((3, 3), float(info[0])), unit=u.adu),
        CCDData(np.full((3, 3), float(info[1])), unit=u.adu),
    )

    result = mapper.map_to_image("synthetic-map.fits", orders=[11])

    assert result == str(tmp_path / "synthetic-map_IMAGE.fits")
    with fits.open(result) as hdul:
        assert [hdu.header["EXTNAME"] for hdu in hdul] == ["WAVELENGTH", "SLIT", "ORDER"]
        np.testing.assert_allclose(hdul[0].data, 2600.0)
        np.testing.assert_allclose(hdul[1].data, 1011.0)
        np.testing.assert_allclose(hdul[2].data, 3000.0)
        assert hdul[0].header["PRO_CATG"] == "DISP_IMAGE_VIS"


def test_convert_and_fit_keeps_nearest_model_value_per_detector_pixel(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Map analytic samples into the closest detector pixels and report remaining rows."""
    from astropy import units as u
    from astropy.nddata import CCDData

    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.dispersionMapPath = "synthetic-map.fits"
    mapper.map_to_image_displacement_threshold = 0.5
    module = importlib.import_module("soxspipe.commonutils.create_dispersion_map")

    def project(**kwargs: object) -> pd.DataFrame:
        table = kwargs["orderPixelTable"].copy()
        return table.assign(fit_x=[1.1, 1.2, 8.6], fit_y=[1.1, 1.2, 8.6])

    monkeypatch.setattr(module, "dispersion_map_to_pixel_arrays", project)
    slitMap = CCDData(np.full((3, 3), np.nan), unit=u.adu)
    wavelengthMap = CCDData(np.full((3, 3), np.nan), unit=u.adu)

    remaining, remainingCount = mapper.convert_and_fit(
        order=10,
        bigWlArray=np.array([500.0, 501.0, 502.0]),
        bigSlitArray=np.array([0.0, 0.1, 0.2]),
        slitMap=slitMap,
        wlMap=wavelengthMap,
        iteration=1,
    )

    assert remainingCount == 1
    assert remaining[["pixel_x", "pixel_y"]].values.tolist() == [[9, 9]]
    assert wavelengthMap.data[1, 1] == pytest.approx(500.0)
    assert slitMap.data[1, 1] == pytest.approx(0.0)


@pytest.mark.parametrize(
    "reverse, expectedInside, expectedOutside, expectedOrder",
    [(False, np.nan, 0.0, np.nan), (True, 0.0, np.nan, 10.0)],
)
def test_create_placeholder_images_marks_only_order_footprints(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    reverse: bool,
    expectedInside: float,
    expectedOutside: float,
    expectedOrder: float,
) -> None:
    """Build detector-sized placeholder maps with stable order-footprint semantics."""
    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.kw = lambda name: name
    mapper.orderTable = "synthetic-orders.fits"
    mapper.detectorParams = {
        "science-pixels": {"columns": {"start": 0, "end": 5}, "rows": {"start": 0, "end": 4}},
        "dispersion-axis": "x",
    }
    mapper.axisA = "x"
    mapper.axisB = "y"
    mapper.debug = False
    module = importlib.import_module("soxspipe.commonutils.create_dispersion_map")
    pixelTable = pd.DataFrame(
        {
            "order": [10, 10, 11],
            "ycoord": [1, 2, 1],
            "xcoord_edgeup": [4.0, 3.0, 2.0],
            "xcoord_edgelow": [1.0, 0.0, 0.0],
        }
    )
    monkeypatch.setattr(module, "unpack_order_table", lambda **_: (pd.DataFrame(), pixelTable, pd.DataFrame()))

    slitMap, wavelengthMap, orderMap = mapper.create_placeholder_images(reverse=reverse, order=10)

    assert wavelengthMap.shape == (4, 5)
    assert slitMap.data[1, 1] == pytest.approx(expectedInside, nan_ok=True)
    assert wavelengthMap.data[0, 0] == pytest.approx(expectedOutside, nan_ok=True)
    assert orderMap.data[1, 1] == pytest.approx(expectedOrder, nan_ok=True)


def test_predicted_line_list_loads_cleans_and_selects_the_mid_slit(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: object,
) -> None:
    """Load the calibration table through the public prediction workflow."""
    from types import SimpleNamespace

    from astropy.table import Table

    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.arm = "VIS"
    mapper.inst = "SOXS"
    mapper.firstGuessMap = False
    mapper.settings = {"instrument": "soxs"}
    mapper.kw = lambda name: name
    mapper.pinholeFrame = SimpleNamespace(header={"DPR_TECH": "ECHELLE,PINHOLE", "WIN_BINX": 1, "WIN_BINY": 1})
    mapper.detectorParams = {
        "mid_slit_index": 1,
        "science-pixels": {
            "columns": {"start": 0, "end": 8},
            "rows": {"start": 0, "end": 6},
        },
        "predicted pinhole lines": {"single": {"1x1": "predicted.fits"}},
    }
    calibrationPath = tmp_path / "calibrations"
    calibrationPath.mkdir()
    Table(
        {
            "ORDER": [10, 10, 10, 10],
            "WAVELENGTH": [500.0, 500.0, 501.0, 502.0],
            "slit_index": [1, 1, 0, 1],
            "slit_position": [0.0, 0.0, -1.0, 0.0],
            "detector_x": [10.0, 10.0, 11.0, 12.0],
            "detector_y": [20.0, 20.0, 21.0, 22.0],
            "ion": ["Ar", "Ar", "Ne", "Kr"],
            "delete": [0, 0, 0, 1],
        }
    ).write(calibrationPath / "predicted.fits")
    module = importlib.import_module("soxspipe.commonutils.create_dispersion_map")
    monkeypatch.setattr(module, "get_calibrations_path", lambda **_: str(calibrationPath))

    result = mapper.get_predicted_line_list()

    assert result.to_dict("records") == [
        {
            "order": 10.0,
            "wavelength": 500.0,
            "slit_index": 1,
            "slit_position": 0.0,
            "detector_x": 10.0,
            "detector_y": 20.0,
            "ion": "Ar",
            "delete": 0,
        }
    ]


def test_first_guess_corrections_shift_complete_multi_pinhole_sets(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Apply fitted first-guess offsets while removing incomplete line groups."""
    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.firstGuessMap = "first-guess.fits"
    mapper.detectorParams = {"mid_slit_index": 1}
    source = pd.DataFrame(
        {
            "wavelength": [500.0, 500.0, 501.0, 501.0, 600.0],
            "order": [10, 10, 10, 10, 11],
            "slit_index": [0, 1, 0, 1, 1],
            "detector_x": [10.0, 10.0, 20.0, 20.0, 30.0],
            "detector_y": [15.0, 15.0, 25.0, 25.0, 35.0],
        }
    )
    module = importlib.import_module("soxspipe.commonutils.create_dispersion_map")
    monkeypatch.setattr(
        module,
        "dispersion_map_to_pixel_arrays",
        lambda **kwargs: kwargs["orderPixelTable"].assign(
            fit_x=kwargs["orderPixelTable"]["detector_x"] - 0.5,
            fit_y=kwargs["orderPixelTable"]["detector_y"] + 0.25,
        ),
    )

    result = mapper._apply_first_guess_corrections(source)

    assert set(result["wavelength"]) == {500.0, 501.0}
    assert result["detector_x_shifted"].tolist() == pytest.approx([9.5, 9.5, 19.5, 19.5])
    assert result["detector_y_shifted"].tolist() == pytest.approx([15.25, 15.25, 25.25, 25.25])
    assert "fit_x" not in result
    assert "shift_x" not in result


def _qc_plot_mapper(
    log: object,
    tmp_path: Path,
    *,
    debug: bool = False,
    flip: bool = False,
    rows: int = 6,
) -> create_dispersion_map:
    """Return a mapper carrying just the state `_create_dispersion_map_qc_plot` reads, for a single pinhole."""
    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.arm = "VIS"
    mapper.kw = lambda key: key
    mapper.detectorParams = {"rotate-qc-plot": 0, "flip-qc-plot": flip}
    mapper.pinholeFrameMasked = CCDData(
        np.arange(rows * 12, dtype=float).reshape(rows, 12),
        unit=u.adu,
        mask=np.zeros((rows, 12), dtype=bool),
    )
    mapper.arcFrame = False
    mapper.firstGuessMap = False
    mapper.debug = debug
    mapper.axisA = "x"
    mapper.axisB = "y"
    mapper.meanFrameFlux = 20.0
    mapper.stdFrameFlux = 5.0
    mapper.sofName = "SYNTHETIC"
    mapper.qcDir = str(tmp_path)
    mapper.products = pd.DataFrame()
    mapper.recipeName = "soxs-disp-solution"
    mapper.dateObs = "2025-01-01T00:00:00"
    mapper.qc = pd.DataFrame(columns=["qc_name", "qc_value", "qc_unit", "qc_comment"])
    mapper.recipeSettings = {"sample_setting": 1}
    mapper.exptime = 1.0
    mapper.settings = {"tune-pipeline": False}
    return mapper


def _qc_plot_tables() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Return fresh fitted, clipped and missing line tables for `_create_dispersion_map_qc_plot`."""
    base = {
        "order": [10, 10, 11, 11],
        "wavelength": [500.0, 501.0, 600.0, 601.0],
        "observed_x": [1.0, 2.0, 3.0, 4.0],
        "observed_y": [1.0, 2.0, 2.0, 3.0],
        "detector_x": [1.1, 2.1, 3.1, 4.1],
        "detector_y": [1.1, 2.1, 2.1, 3.1],
        "detector_x_shifted": [1.0, 2.0, 3.0, 4.0],
        "detector_y_shifted": [1.0, 2.0, 2.0, 3.0],
        "fit_x": [1.05, 2.05, 3.05, 4.05],
        "fit_y": [1.05, 2.05, 2.05, 3.05],
        "residuals_x": [0.05, -0.05, 0.1, -0.1],
        "residuals_y": [0.05, -0.05, -0.1, 0.1],
        "fwhm_pin_px": [2.0, 2.1, 1.9, 2.0],
        "R_pin": [4000.0, 4100.0, 3900.0, 4050.0],
        "fwhm_slit_px": [2.0, 2.1, 1.9, 2.0],
        "R_slit": [4000.0, 4100.0, 3900.0, 4050.0],
    }
    fitted = pd.DataFrame(base)
    clipped = pd.DataFrame(base).assign(dropped=False)
    missing = pd.DataFrame(base).iloc[:1].copy()
    return fitted, clipped, missing


def _run_qc_plot(mapper: create_dispersion_map, **extra: object) -> str:
    """Call `_create_dispersion_map_qc_plot` on fresh synthetic line tables."""
    fitted, clipped, missing = _qc_plot_tables()
    return mapper._create_dispersion_map_qc_plot(
        xcoeff=[1.0],
        ycoeff=[1.0],
        orderDeg=1,
        wavelengthDeg=1,
        slitDeg=0,
        orderPixelTable=fitted,
        missingLines=missing,
        allClippedLines=clipped,
        **extra,
    )


@pytest.mark.parametrize(("debug", "flip"), [(False, False), (True, False), (False, True)])
def test_qc_plot_writes_single_pinhole_residual_product(
    debug: bool,
    flip: bool,
    log: object,
    tmp_path: Path,
) -> None:
    """A single-pinhole solution creates the established residual QC product."""
    mapper = _qc_plot_mapper(log, tmp_path, debug=debug, flip=flip)

    result = _run_qc_plot(mapper)

    assert result == "SYNTHETIC_RESIDUALS_110.pdf"
    assert (tmp_path / result).is_file()
    assert mapper.products.iloc[0]["product_label"] == "DISP_MAP_RES"


def _arc_qc_plot_mapper(log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> create_dispersion_map:
    """Return a mapper for an arc-lamp solution, with the order table and 2D map readers replaced by synthetic ones."""
    mapper = _qc_plot_mapper(log, tmp_path, rows=32)
    mapper.arcFrame = SimpleNamespace(header={"SLIT_VIS": "SLIT1.0x11"})
    mapper.pinholeFrame = None
    mapper.orderTable = "order-table.fits"
    mapper.uniqueSlitPos = [-7.0, 7.0]
    orderEdges = {10: (2, 6), 11: (10, 14)}
    rows = np.arange(10)
    geometry = pd.concat(
        [
            pd.DataFrame(
                {
                    "order": order,
                    "ycoord": rows,
                    "xcoord_edgelow": low + 0.2,
                    "xcoord_edgeup": up + 0.2,
                    "xcoord_centre": (low + up) / 2 + 0.2,
                }
            )
            for order, (low, up) in orderEdges.items()
        ],
        ignore_index=True,
    )
    dispersionMap = pd.concat(
        [
            pd.DataFrame(
                {
                    "x": edge,
                    "y": rows,
                    "order": order,
                    "wavelength": 500.0 + 100.0 * (order - 10) + rows,
                    "slit_position": slitPosition,
                    "flux": 1.0,
                    "pixelScale": 0.25,
                }
            )
            for order, edges in orderEdges.items()
            for edge, slitPosition in zip(edges, (-7.0, 7.0), strict=True)
        ],
        ignore_index=True,
    )
    module = importlib.import_module("soxspipe.commonutils.create_dispersion_map")
    toolkitModule = importlib.import_module("soxspipe.commonutils.toolkit")
    monkeypatch.setattr(module, "unpack_order_table", lambda **_: (None, geometry.copy(), None))
    monkeypatch.setattr(module, "twoD_disp_map_image_to_dataframe", lambda **_: (dispersionMap.copy(), None))
    monkeypatch.setattr(toolkitModule, "create_dispersion_solution_grid_lines_for_plot", lambda **_: (False, None))
    return mapper


@pytest.fixture
def savefig_table_probes(monkeypatch: pytest.MonkeyPatch):
    """Record the interpolation of every image and the table extents of the figure each time `plt.savefig` runs."""
    probes = probe_on_savefig(
        monkeypatch,
        lambda figure: {"interpolations": image_interpolations(figure), "tableExtents": table_extents(figure)},
    )
    yield probes
    plt.close("all")


def test_qc_plot_embeds_images_without_resampling(log: object, tmp_path: Path, savefig_table_probes: list) -> None:
    """Embed the pinhole frame at native resolution so vector line markers line up with its pixels when zoomed."""
    mapper = _qc_plot_mapper(log, tmp_path)

    _run_qc_plot(mapper)

    assert savefig_table_probes[0]["interpolations"] == ["none", "none"]


@pytest.mark.parametrize("isArcFrame", [False, True])
def test_qc_plot_tables_do_not_overlap(
    isArcFrame: bool,
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    savefig_table_probes: list,
) -> None:
    """Keep the QC table and the settings table apart, with and without the arc-lamp slit panels."""
    mapper = _arc_qc_plot_mapper(log, tmp_path, monkeypatch) if isArcFrame else _qc_plot_mapper(log, tmp_path)
    mapper.qc = pd.concat(
        [qc_table().assign(qc_name=f"QC {i}", qc_comment=f"[px] synthetic QC number {i}") for i in range(8)],
        ignore_index=True,
    )
    mapper.recipeSettings = {f"setting-number-{i}": i for i in range(14)}
    extra = {"dispMapImage": "map.fits"} if isArcFrame else {}

    _run_qc_plot(mapper, **extra)

    qcExtent, settingsExtent = savefig_table_probes[0]["tableExtents"]
    assert not qcExtent.overlaps(settingsExtent)


def test_qc_plot_flip_only_sends_pixel_row_r_to_row_n_minus_one_minus_r(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A flip without rotation maps observed and fitted rows to ``N - 1 - r`` on the flipped image."""
    rows = 32
    mapper = _qc_plot_mapper(log, tmp_path, flip=True, rows=rows)
    mapper.axisA = "y"
    mapper.axisB = "x"

    def probe(figure: plt.Figure) -> dict[str, list[float]]:
        panels = {ax.get_title(): ax for ax in figure.axes}
        observed = panels["observed arc-line positions (post-clipping)"].collections[-1]
        fitted = panels["global dispersion solution"].collections[0]
        return {
            "observedRows": sorted({float(r) for r in observed.get_offsets()[:, 1]}),
            "fittedRows": sorted({float(r) for r in fitted.get_offsets()[:, 1]}),
        }

    probes = probe_on_savefig(monkeypatch, probe)

    _run_qc_plot(mapper)
    plt.close("all")

    assert probes[0]["observedRows"] == [rows - 1 - 3.0, rows - 1 - 2.0, rows - 1 - 1.0]
    assert probes[0]["fittedRows"] == pytest.approx([rows - 1 - 3.05, rows - 1 - 2.05, rows - 1 - 1.05])


def test_fit_polynomials_clips_outliers_and_retains_previously_dropped_lines(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The iterative fit retains both input and residual-clipped line records."""
    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.arm = "VIS"
    mapper.settings = {}
    mapper.recipeName = "soxs-disp-solution"
    mapper.detectorParams = {}
    mapper.recipeSettings = {
        "poly-fitting-residual-clipping-sigma": 1.0,
        "poly-clipping-iteration-limit": 3,
    }
    source = pd.DataFrame(
        {
            "order": [10, 10, 10, 10, 10],
            "wavelength": [500.0, 501.0, 502.0, 503.0, 504.0],
            "slit_position": [0.0] * 5,
            "observed_x": [1.0, 2.0, 3.0, 4.0, 5.0],
            "observed_y": [5.0, 4.0, 3.0, 2.0, 1.0],
            "dropped": [False, False, False, False, True],
        }
    )
    polynomialsModule = importlib.import_module("soxspipe.commonutils.polynomials")
    monkeypatch.setattr(
        polynomialsModule,
        "solve_linear_poly_coefficients",
        lambda **kwargs: np.zeros(kwargs["nCoeff"]),
    )

    def residuals(**kwargs: object) -> tuple[float, float, float, pd.DataFrame]:
        table = kwargs["orderPixelTable"].copy()
        table["residuals_x"] = 0.1
        table["residuals_y"] = 0.1
        table["residuals_xy"] = np.hypot(0.1, 0.1)
        if len(table) > 3:
            table.loc[table.index[-1], "residuals_x"] = 10.0
            table.loc[table.index[-1], "residuals_xy"] = np.hypot(10.0, 0.1)
        return 0.1, 0.0, 0.1, table

    mapper.calculate_residuals = residuals

    xcoeff, ycoeff, fitted, clipped = mapper.fit_polynomials(
        source,
        wavelengthDeg=0,
        orderDeg=0,
        slitDeg=0,
    )

    np.testing.assert_allclose(xcoeff, [0.0])
    np.testing.assert_allclose(ycoeff, [0.0])
    assert len(fitted) == 3
    assert sorted(clipped["wavelength"].tolist()) == [503.0, 504.0]


def test_fit_polynomials_clips_an_entire_multi_pinhole_arc_line_set(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Reject every pinhole measurement for an anomalous arc-line group."""
    mapper = _fitting_mapper(log)
    mapper.recipeSettings = {
        "poly-fitting-residual-clipping-sigma": 1.0,
        "poly-clipping-iteration-limit": 3,
        "poly-clipping-pinhole-sets": True,
    }
    source = pd.DataFrame(
        {
            "order": [10] * 6,
            "wavelength": [500.0, 500.0, 501.0, 501.0, 502.0, 502.0],
            "slit_position": [-1.0, 1.0, -1.0, 1.0, -1.0, 1.0],
            "observed_x": [1.0, 1.0, 2.0, 2.0, 3.0, 3.0],
            "observed_y": [1.0, 1.0, 2.0, 2.0, 3.0, 3.0],
            "dropped": [False] * 6,
            "R_pin": [4000.0] * 6,
        }
    )
    polynomialsModule = importlib.import_module("soxspipe.commonutils.polynomials")
    monkeypatch.setattr(
        polynomialsModule,
        "solve_linear_poly_coefficients",
        lambda **kwargs: np.zeros(kwargs["nCoeff"]),
    )

    def residuals(**kwargs: object) -> tuple[float, float, float, pd.DataFrame]:
        table = kwargs["orderPixelTable"].copy()
        table["residuals_x"] = np.where(table["wavelength"] == 502.0, 20.0, 0.1)
        table["residuals_y"] = 0.1
        table["residuals_xy"] = np.hypot(table["residuals_x"], table["residuals_y"])
        return 0.1, 0.0, 0.1, table

    mapper.calculate_residuals = residuals

    _, _, retained, clipped = mapper.fit_polynomials(
        source,
        wavelengthDeg=0,
        orderDeg=0,
        slitDeg=0,
    )

    assert retained["wavelength"].tolist() == [500.0, 500.0, 501.0, 501.0]
    assert clipped["wavelength"].tolist() == [502.0, 502.0]


def test_qc_plot_with_an_arc_frame_measures_slit_geometry(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """Arc-frame QC includes the order-edge slit and inter-order diagnostics."""
    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.arm = "VIS"
    mapper.kw = lambda key: key
    mapper.detectorParams = {"rotate-qc-plot": 0, "flip-qc-plot": False}
    mapper.pinholeFrameMasked = CCDData(
        np.arange(72, dtype=float).reshape(6, 12),
        unit=u.adu,
        mask=np.zeros((6, 12), dtype=bool),
    )
    mapper.arcFrame = CCDData(np.ones((6, 12)), unit=u.adu, meta={"SLIT_VIS": "SLIT0.5x11"})
    mapper.firstGuessMap = False
    mapper.debug = False
    mapper.axisA = "x"
    mapper.axisB = "y"
    mapper.meanFrameFlux = 20.0
    mapper.stdFrameFlux = 5.0
    mapper.sofName = "ARC"
    mapper.qcDir = str(tmp_path)
    mapper.orderTable = "synthetic-order-table.fits"
    mapper.products = pd.DataFrame()
    mapper.recipeName = "soxs-disp-solution"
    mapper.dateObs = "2025-01-01T00:00:00"
    mapper.qc = pd.DataFrame(columns=["qc_name", "qc_value", "qc_unit", "qc_comment"])
    mapper.recipeSettings = {"sample_setting": 1}
    mapper.exptime = 1.0
    mapper.settings = {"tune-pipeline": False}
    lines = pd.DataFrame(
        {
            "order": [10, 10, 11, 11],
            "wavelength": [500.0, 501.0, 600.0, 601.0],
            "observed_x": [1.0, 2.0, 3.0, 4.0],
            "observed_y": [1.0, 2.0, 2.0, 3.0],
            "detector_x": [1.1, 2.1, 3.1, 4.1],
            "detector_y": [1.1, 2.1, 2.1, 3.1],
            "detector_x_shifted": [1.0, 2.0, 3.0, 4.0],
            "detector_y_shifted": [1.0, 2.0, 2.0, 3.0],
            "fit_x": [1.05, 2.05, 3.05, 4.05],
            "fit_y": [1.05, 2.05, 2.05, 3.05],
            "residuals_x": [0.05, -0.05, 0.1, -0.1],
            "residuals_y": [0.05, -0.05, -0.1, 0.1],
            "fwhm_slit_px": [2.0, 2.1, 1.9, 2.0],
            "R_slit": [4000.0, 4100.0, 3900.0, 4050.0],
        }
    )
    module = importlib.import_module("soxspipe.commonutils.create_dispersion_map")
    geometry = pd.DataFrame(
        {
            "order": [10, 11],
            "xcoord_edgeup": [4.0, 5.0],
            "xcoord_edgelow": [0.0, 1.0],
            "xcoord_centre": [2.0, 3.0],
            "ycoord": [1.0, 1.0],
        }
    )
    mapData = pd.DataFrame(
        {
            "order": [10, 10, 11, 11],
            "x": [0.0, 4.0, 1.0, 5.0],
            "y": [1.0, 1.0, 1.0, 1.0],
            "wavelength": [500.0, 501.0, 600.0, 601.0],
            "slit_position": [-1.0, 1.0, -1.0, 1.0],
            "flux": [1.0] * 4,
            "pixelScale": [1.0] * 4,
        }
    )
    monkeypatch.setattr(
        module,
        "unpack_order_table",
        lambda **_: (pd.DataFrame(), geometry.copy(), pd.DataFrame()),
    )
    monkeypatch.setattr(
        module,
        "twoD_disp_map_image_to_dataframe",
        lambda **_: (mapData.copy(), np.zeros((1, 1), dtype=bool)),
    )

    result = mapper._create_dispersion_map_qc_plot(
        xcoeff=[1.0],
        ycoeff=[1.0],
        orderDeg=1,
        wavelengthDeg=1,
        slitDeg=0,
        orderPixelTable=lines,
        missingLines=lines.iloc[:1].copy(),
        allClippedLines=lines.assign(dropped=False),
        dispMapImage=False,
    )

    assert result == "ARC_RESIDUALS_110.pdf"
    assert (tmp_path / result).is_file()


def test_metric_clipping_marks_line_sets_with_each_pre_fit_diagnostic(
    log: object,
) -> None:
    """Multi-pinhole line metrics add the established clipping diagnostic flags."""
    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.firstGuessMap = True
    mapper.debug = False
    rows = []
    for wavelength in range(500, 508):
        for slitIndex in (0, 1):
            rows.append(
                {
                    "wavelength": float(wavelength),
                    "order": 10,
                    "ion": "Ar",
                    "dropped": False,
                    "fwhm_pin_px": 2.0 + slitIndex * 0.1,
                    "flux": 100.0 + wavelength,
                    "peak": 200.0 + wavelength,
                    "x_diff": 0.1 * slitIndex,
                    "y_diff": 0.2 * slitIndex,
                    "xy_diff": 0.3 * slitIndex,
                }
            )
    rows[-1]["fwhm_pin_px"] = 30.0

    result = mapper._clip_on_measured_line_metrics(pd.DataFrame(rows))

    assert {
        "droppedOnScatter",
        "droppedOnFWHM",
        "droppedOnFlux",
        "droppedOnPeak",
    }.issubset(result.columns)
    assert result["dropped"].dtype == bool


@pytest.mark.parametrize("returnAll", [True, False])
def test_measure_line_position_detects_a_synthetic_arc_feature(
    log: object,
    returnAll: bool,
) -> None:
    """Photutils line detection returns detector coordinates and source metrics."""
    y, x = np.mgrid[:11, :11]
    data = 1000.0 * np.exp(-((x - 5.0) ** 2 + (y - 5.0) ** 2) / 2.0)
    stamp = CCDData(data, unit=u.adu, mask=np.zeros_like(data, dtype=bool))

    detected = measure_line_position(
        (stamp, 10, 21, 20, 31),
        log=log,
        windowHalf=5,
        iraf=False,
        sigmaLimit=3,
        iteration=0,
        returnAll=returnAll,
    )

    assert len(detected) == 1
    assert detected[0]["observed_x"] == pytest.approx(15.0, abs=0.2)
    assert detected[0]["observed_y"] == pytest.approx(25.0, abs=0.2)
    assert detected[0]["flux"] > 0


def _metric_clip_mapper(log: object, *, firstGuessMap: bool = True) -> create_dispersion_map:
    """Return a mapper carrying just the state `_clip_on_measured_line_metrics` reads."""
    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.firstGuessMap = firstGuessMap
    mapper.debug = False
    return mapper


def _multi_pinhole_line_table(*, dropped: bool = False) -> pd.DataFrame:
    """Return eight two-line multi-pinhole sets with the columns the pre-fit clip reads."""
    rows = [
        {
            "wavelength": float(wavelength),
            "order": 10,
            "ion": "Ar",
            "dropped": dropped,
            "fwhm_pin_px": 2.0 + slitIndex * 0.1,
            "flux": 100.0 + wavelength,
            "peak": 200.0 + wavelength,
            "x_diff": 0.1 * slitIndex,
            "y_diff": 0.2 * slitIndex,
            "xy_diff": 0.3 * slitIndex,
        }
        for wavelength in range(500, 508)
        for slitIndex in (0, 1)
    ]
    return pd.DataFrame(rows)


def test_metric_clipping_survives_every_set_clipped_on_scatter(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Clipping every multi-pinhole set on scatter returns a table with every line dropped."""
    module = importlib.import_module("soxspipe.commonutils.create_dispersion_map")
    realClip = module.sigma_clip_stable
    scatterColumns = {"x_diff", "y_diff", "xy_diff"}

    def clip_all_scatter(data: pd.Series, **kwargs: object) -> np.ma.MaskedArray:
        if data.name in scatterColumns:
            return np.ma.masked_array(data.to_numpy(), mask=np.ones(len(data), dtype=bool))
        return realClip(data, **kwargs)

    monkeypatch.setattr(module, "sigma_clip_stable", clip_all_scatter)
    mapper = _metric_clip_mapper(log)

    result = mapper._clip_on_measured_line_metrics(_multi_pinhole_line_table())

    assert result["dropped"].all()
    assert len(result.index) == 16


@pytest.mark.parametrize("firstGuessMap", [True, False])
def test_metric_clipping_survives_no_undropped_lines_entering(log: object, firstGuessMap: bool) -> None:
    """A table whose lines are all dropped before the clip passes through without raising."""
    mapper = _metric_clip_mapper(log, firstGuessMap=firstGuessMap)

    result = mapper._clip_on_measured_line_metrics(_multi_pinhole_line_table(dropped=True))

    assert result["dropped"].all()
    assert len(result.index) == 16


def test_get_stops_before_fitting_when_no_lines_survive_the_pre_fit_clip(log: object) -> None:
    """An empty post-clip line set raises a clear error and never reaches the polynomial fit."""
    mapper = object.__new__(create_dispersion_map)
    mapper.log = log
    mapper.lineDetectionTable = pd.DataFrame(
        {
            "wavelength": [500.0, 501.0, 502.0],
            "order": [10, 10, 10],
            "slit_position": [0.0, 0.0, 0.0],
            "observed_x": [100.0, 101.0, 102.0],
        }
    )
    mapper.recipeName = "soxs-disp-solution"
    mapper.recipeSettings = {"mph_line_set_min": 1}
    mapper.settings = {"tune-pipeline": False}
    mapper.firstGuessMap = False
    mapper.orderTable = False
    mapper.create2DMap = False
    mapper.qc = pd.DataFrame()
    mapper.products = pd.DataFrame()
    mapper.dateObs = "2025-01-02T03:04:05"
    fitCalls: list[dict[str, object]] = []

    def clip_everything(table: pd.DataFrame) -> pd.DataFrame:
        return table.assign(dropped=True)

    mapper._initialize_recipe_settings = lambda: (False, False, 1, 1, 0)
    mapper.get_predicted_line_list = lambda: mapper.lineDetectionTable.copy()
    mapper._prepare_pinhole_frame = lambda: "prepared-frame"
    mapper._generate_quicklook_and_debug_plots = lambda *args: None
    mapper._clip_on_measured_line_metrics = clip_everything
    mapper.fit_polynomials = lambda **kwargs: fitCalls.append(kwargs)

    with pytest.raises(ArithmeticError, match="No usable arc lines") as excinfo:
        mapper.get()

    assert "Could not converge" not in str(excinfo.value)
    assert "3 detected" in str(excinfo.value)
    assert "3 clipped" in str(excinfo.value)
    assert fitCalls == []


@pytest.mark.parametrize("values", [[], [np.nan, np.inf]])
def test_residual_histogram_shows_a_note_when_no_finite_residuals_exist(values: list[float]) -> None:
    """The xy residual panel carries a "no lines" note instead of raising on an empty series."""
    fig, ax = plt.subplots()

    plot_xy_residual_histogram(ax, pd.Series(values, dtype=float))

    assert [text.get_text() for text in ax.texts] == ["no lines"]
    assert ax.get_xlabel() == "xy residual"
    plt.close(fig)


def test_residual_histogram_draws_bars_when_residuals_exist() -> None:
    """The xy residual panel is a histogram, with no note, when residuals exist."""
    fig, ax = plt.subplots()

    plot_xy_residual_histogram(ax, pd.Series([0.1, 0.2, 0.2, 0.3, 0.4]))

    assert len(ax.texts) == 0
    assert len(ax.patches) > 0
    plt.close(fig)
