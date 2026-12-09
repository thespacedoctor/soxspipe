"""Contracts for the telluric-line shift QC of the Horne extraction (DY-1969)."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

import soxspipe
from soxspipe.commonutils.horne_extraction import FlatPassHandoff
from soxspipe.commonutils.telluric_shift import load_telluric_lines
from tests.unit._horne_nir_scene import build_extractor
from tests.unit.test_horne_extraction_helpers import _configure_synthetic_orchestration

pytestmark = pytest.mark.unit

PACKAGE_DIR = Path(soxspipe.__file__).parent
SETTING = "measure-telluric-shift"
EXTRACTION_RECIPES = ["soxs-stare", "soxs-stare-std", "soxs-nod", "soxs-nod-std", "soxs-offset", "soxs-offset-std"]
SHIFT_NM = -0.05
BAND = "H2O_1130"


def _telluric_orders(log: object, shiftNm: float) -> tuple[pd.DataFrame, pd.DataFrame]:
    """One order that covers the whole H2O_1130 band, with every shipped line of the band shifted by ``shiftNm``."""
    lines = load_telluric_lines(log, {"instrument": "soxs"}, "NIR")
    bandLines = lines.loc[lines["BAND"] == BAND]
    wavelength = np.arange(1105.0, 1165.0, 0.02)
    flux = np.ones_like(wavelength)
    for centre in bandLines["WAVELENGTH"]:
        flux -= 0.3 * np.exp(-0.5 * ((wavelength - centre - shiftNm) / 0.1) ** 2)
    orders = pd.DataFrame({"order": 12, "wavelengthMean": wavelength, "extractedFluxOptimal": flux * 1000.0})
    return orders, bandLines


def _extractor(log: object, tmp_path: Path, recipeSettings: dict | None = None, products: object = False) -> object:
    extractor = build_extractor(log, tmp_path)
    extractor.settings = {"instrument": "soxs"}
    extractor.recipeSettings = {} if recipeSettings is None else recipeSettings
    extractor.notFlattened = ""
    extractor.products = products
    extractor.filenameTemplate = "frame.fits"
    extractor.noddingSequence = ""
    extractor.qcDir = str(tmp_path)
    return extractor


def _qc_names(extractor: object) -> list[str]:
    return list(extractor.qc["qc_name"]) if len(extractor.qc.index) else []


def test_the_extraction_reports_the_telluric_shift_of_the_star(log: object, tmp_path: Path) -> None:
    # ARRANGE
    orders, _ = _telluric_orders(log, SHIFT_NM)
    extractor = _extractor(log, tmp_path)

    # ACT
    extractor._measure_telluric_shift(orders, "NIR")

    # ASSERT
    qc = extractor.qc.set_index("qc_name")
    assert qc.loc["TELL SHIFT", "qc_value"] == pytest.approx(SHIFT_NM, abs=0.01)
    assert qc.loc["TELL NLINES", "qc_value"] >= 5
    assert qc.loc[f"TELL SHIFT {BAND}", "qc_value"] == pytest.approx(SHIFT_NM, abs=0.01)
    assert qc.loc["TELL SHIFT H2O_1450", "qc_value"] == "not measured"


def test_the_measurement_leaves_the_wavelengths_of_the_extraction_unchanged(log: object, tmp_path: Path) -> None:
    # ARRANGE
    orders, _ = _telluric_orders(log, SHIFT_NM)
    before = orders.copy(deep=True)
    extractor = _extractor(log, tmp_path)

    # ACT
    extractor._measure_telluric_shift(orders, "NIR")

    # ASSERT
    pd.testing.assert_frame_equal(orders, before)


def test_the_setting_switches_the_measurement_off(log: object, tmp_path: Path) -> None:
    # ARRANGE
    orders, _ = _telluric_orders(log, SHIFT_NM)
    extractor = _extractor(log, tmp_path, {SETTING: False})

    # ACT
    extractor._measure_telluric_shift(orders, "NIR")

    # ASSERT
    assert _qc_names(extractor) == []


def test_a_setting_that_is_not_true_or_false_warns_and_measures_as_if_on(log: object, tmp_path: Path) -> None:
    # ARRANGE
    orders, _ = _telluric_orders(log, SHIFT_NM)
    extractor = _extractor(log, tmp_path, {SETTING: "yes"})

    # ACT
    extractor._measure_telluric_shift(orders, "NIR")

    # ASSERT
    assert "TELL SHIFT" in _qc_names(extractor)
    warnings = [message for level, message in log.messages if level == "warning"]
    assert any(SETTING in message and "'yes'" in message for message in warnings)


def test_a_packaging_defect_in_the_line_list_is_logged_as_an_error_and_never_stops_the_recipe(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    orders, _ = _telluric_orders(log, SHIFT_NM)
    extractor = _extractor(log, tmp_path)
    monkeypatch.setattr(
        "soxspipe.commonutils.toolkit.get_calibrations_path", lambda log, settings: str(tmp_path / "nowhere")
    )

    # ACT
    extractor._measure_telluric_shift(orders, "NIR")

    # ASSERT
    assert _qc_names(extractor) == []
    errors = [message for level, message in log.messages if level == "error"]
    assert any("telluric_lines.fits" in message for message in errors)


def test_a_non_table_qc_skips_the_measurement_and_logs_a_debug_line(log: object, tmp_path: Path) -> None:
    # ARRANGE
    orders, _ = _telluric_orders(log, SHIFT_NM)
    extractor = _extractor(log, tmp_path)
    extractor.qc = False

    # ACT
    extractor._measure_telluric_shift(orders, "NIR")

    # ASSERT
    assert extractor.qc is False
    debugs = [message for level, message in log.messages if level == "debug"]
    assert any("no QC table" in message for message in debugs)


def test_an_instrument_without_a_telluric_line_list_measures_nothing_and_says_so(log: object, tmp_path: Path) -> None:
    # ARRANGE
    orders, _ = _telluric_orders(log, SHIFT_NM)
    extractor = _extractor(log, tmp_path)
    extractor.settings = {"instrument": "xsh"}

    # ACT
    extractor._measure_telluric_shift(orders, "NIR")

    # ASSERT
    assert _qc_names(extractor) == []
    printed = [message for level, message in log.messages if level == "print"]
    assert any("No telluric line list for this instrument" in message for message in printed)


def test_the_not_flattened_extraction_measures_nothing(log: object, tmp_path: Path) -> None:
    # ARRANGE
    orders, _ = _telluric_orders(log, SHIFT_NM)
    extractor = _extractor(log, tmp_path)
    extractor.notFlattened = "_NOTFLAT"

    # ACT
    extractor._measure_telluric_shift(orders, "NIR")

    # ASSERT
    assert _qc_names(extractor) == []


def test_a_failed_measurement_is_logged_and_never_stops_the_recipe(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    orders, _ = _telluric_orders(log, SHIFT_NM)
    extractor = _extractor(log, tmp_path)

    def broken(*args: object, **kwargs: object) -> None:
        raise RuntimeError("fit exploded")

    monkeypatch.setattr("soxspipe.commonutils.telluric_shift.measure_telluric_shift", broken)

    # ACT
    extractor._measure_telluric_shift(orders, "NIR")

    # ASSERT
    assert _qc_names(extractor) == []
    warnings = [message for level, message in log.messages if level == "warning"]
    assert any("fit exploded" in message for message in warnings)


def test_a_band_with_too_little_signal_is_reported_not_measured_and_the_recipe_goes_on(
    log: object, tmp_path: Path
) -> None:
    # ARRANGE
    orders, _ = _telluric_orders(log, SHIFT_NM)
    flat = orders.assign(extractedFluxOptimal=1000.0)
    extractor = _extractor(log, tmp_path)

    # ACT
    extractor._measure_telluric_shift(flat, "NIR")

    # ASSERT
    qc = extractor.qc.set_index("qc_name")
    assert qc.loc["TELL NLINES", "qc_value"] == 0
    assert qc.loc["TELL SHIFT", "qc_value"] == "not measured"
    assert qc.loc[["TELL SHIFT", "TELL SHIFT ERR", "TELL NLINES"], "to_header"].all()
    assert qc.loc[f"TELL SHIFT {BAND}", "qc_value"] == "not measured"


def test_the_qc_plot_is_registered_as_a_qc_product(log: object, tmp_path: Path) -> None:
    # ARRANGE
    orders, _ = _telluric_orders(log, SHIFT_NM)
    products = pd.DataFrame()
    extractor = _extractor(log, tmp_path, products=products)

    # ACT
    extractor._measure_telluric_shift(orders, "NIR")

    # ASSERT
    row = extractor.products.iloc[0]
    assert row["product_label"] == "TELLURIC_SHIFT_QC_PLOT"
    assert row["file_name"] == "frame_TELLURIC_SHIFT_QC_PLOT.pdf"
    assert row["label"] == "QC"
    assert Path(row["file_path"]).read_bytes().startswith(b"%PDF")


@pytest.mark.parametrize("recipe", EXTRACTION_RECIPES)
def test_each_soxs_extraction_recipe_block_measures_the_telluric_shift_by_default(recipe: str) -> None:
    # ACT
    settings = yaml.safe_load((PACKAGE_DIR / "soxs_default_settings.yaml").read_text())

    # ASSERT
    assert settings[recipe][SETTING] is True


def test_extract_measures_the_orders_after_the_sky_tuning_and_before_the_merge(
    log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=False)
    seen: list[tuple[list[float], str]] = []
    extractor._correct_wavelengths = lambda orders, arm: orders.assign(wavelengthMean=orders["wavelengthMean"] + 100.0)
    extractor._measure_telluric_shift = lambda orders, arm: seen.append((orders["wavelengthMean"].tolist(), arm))

    # ACT
    extractor.extract()

    # ASSERT
    # THE PIXEL WITH AN UNREALISTIC PIXEL SCALE IS FILTERED OUT BEFORE THE TUNING
    assert seen == [([600.0, 602.0], "VIS")]


# THE TELLURIC CORRECTION (DY-2462)
APPLY = "apply-telluric-shift"
SLIT_KEYWORDS = {"SLIT_NIR": "ESO INS NISE NAME", "SLIT_VIS": "ESO INS VISE NAME"}
PIXEL_SCALE_NM = 0.02


def _correctable_extractor(log: object, tmp_path: Path, slit: str = "SLIT5.0", settings: dict | None = None) -> object:
    extractor = _extractor(log, tmp_path, {APPLY: True} if settings is None else settings)
    extractor.kw = SLIT_KEYWORDS.__getitem__
    extractor.skySubtractedFrame.header["ESO INS NISE NAME"] = slit
    extractor.skySubtractedFrame.header["ESO INS VISE NAME"] = slit
    extractor.flatPassHandoff = FlatPassHandoff(skyShiftsNm={}, objectTracePath=None)
    return extractor


def _scaled_orders(log: object) -> pd.DataFrame:
    orders, _ = _telluric_orders(log, SHIFT_NM)
    return orders.assign(pixelScaleNm=PIXEL_SCALE_NM)


def _measure_and_apply(extractor: object, orders: pd.DataFrame, arm: str = "NIR") -> pd.DataFrame:
    result = extractor._measure_telluric_shift(orders, arm)
    return extractor._apply_telluric_shift(orders, arm, result)


def test_a_nir_5_arcsec_extraction_removes_the_telluric_shift_from_its_wavelengths(log: object, tmp_path: Path) -> None:
    # ARRANGE
    orders = _scaled_orders(log)
    extractor = _correctable_extractor(log, tmp_path)

    # ACT
    corrected = _measure_and_apply(extractor, orders)

    # ASSERT
    removedNm = (orders["wavelengthMean"] - corrected["wavelengthMean"]).to_numpy()
    np.testing.assert_allclose(removedNm, SHIFT_NM, atol=0.01)
    qc = extractor.qc.set_index("qc_name")
    assert bool(qc.loc["TELL CORR", "qc_value"]) is True
    assert qc.loc[f"TELL CORR {BAND}", "qc_value"] == pytest.approx(SHIFT_NM, abs=0.01)
    assert extractor.flatPassHandoff.telluricCorrection is extractor.telluricCorrection
    assert extractor.telluricCorrection.offsetPx == pytest.approx(SHIFT_NM / PIXEL_SCALE_NM, abs=0.5)


def test_the_corrected_spectrum_reads_its_telluric_lines_at_their_catalogue_wavelengths(
    log: object, tmp_path: Path
) -> None:
    # ARRANGE
    extractor = _correctable_extractor(log, tmp_path)
    corrected = _measure_and_apply(extractor, _scaled_orders(log))
    (tmp_path / "again").mkdir()
    remeasure = _correctable_extractor(log, tmp_path / "again")

    # ACT
    result = remeasure._measure_telluric_shift(corrected, "NIR")

    # ASSERT
    assert result.shiftNm == pytest.approx(0.0, abs=0.005)


@pytest.mark.parametrize(
    ("arm", "slit", "settings"),
    [
        ("VIS", "SLIT5.0", {APPLY: True}),
        ("NIR", "SLIT1.0", {APPLY: True}),
        ("NIR", "SLIT5.0", {APPLY: False}),
        ("NIR", "SLIT5.0", {}),
    ],
)
def test_vis_other_slits_and_the_setting_off_leave_the_wavelengths_unchanged(
    log: object, tmp_path: Path, arm: str, slit: str, settings: dict
) -> None:
    # ARRANGE
    orders = _scaled_orders(log)
    before = orders.copy(deep=True)
    extractor = _correctable_extractor(log, tmp_path, slit, settings)

    # ACT
    corrected = _measure_and_apply(extractor, orders, arm)

    # ASSERT
    pd.testing.assert_frame_equal(corrected, before)
    qc = extractor.qc.set_index("qc_name")
    assert bool(qc.loc["TELL CORR", "qc_value"]) is False
    assert extractor.telluricCorrection is None
    assert extractor.flatPassHandoff.telluricCorrection is None


def test_a_gate_failure_leaves_the_wavelengths_unchanged_and_records_false(log: object, tmp_path: Path) -> None:
    # ARRANGE
    flat = _scaled_orders(log).assign(extractedFluxOptimal=1000.0)
    before = flat.copy(deep=True)
    extractor = _correctable_extractor(log, tmp_path)

    # ACT
    corrected = _measure_and_apply(extractor, flat)

    # ASSERT
    pd.testing.assert_frame_equal(corrected, before)
    assert bool(extractor.qc.set_index("qc_name").loc["TELL CORR", "qc_value"]) is False
    printed = [message for level, message in log.messages if level == "print"]
    assert any("no telluric band passed the gate" in message for message in printed)


def test_a_failed_fit_is_logged_and_leaves_the_wavelengths_unchanged(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    orders = _scaled_orders(log)
    before = orders.copy(deep=True)
    extractor = _correctable_extractor(log, tmp_path)

    def broken(*args: object, **kwargs: object) -> None:
        raise RuntimeError("offset fit exploded")

    monkeypatch.setattr("soxspipe.commonutils.telluric_correction.fit_telluric_correction", broken)

    # ACT
    corrected = _measure_and_apply(extractor, orders)

    # ASSERT
    pd.testing.assert_frame_equal(corrected, before)
    warnings = [message for level, message in log.messages if level == "warning"]
    assert any("offset fit exploded" in message for message in warnings)


@pytest.mark.parametrize(
    ("pixelScaleNm", "isShiftNan"),
    [(np.nan, False), (0.0, False), (PIXEL_SCALE_NM, True)],
    ids=["nan-pixel-scale", "zero-pixel-scale", "nan-band-shift"],
)
def test_a_non_finite_fit_input_leaves_the_wavelengths_unchanged_and_records_false(
    log: object, tmp_path: Path, pixelScaleNm: float, isShiftNan: bool
) -> None:
    # ARRANGE
    orders = _scaled_orders(log).assign(pixelScaleNm=pixelScaleNm)
    before = orders.copy(deep=True)
    extractor = _correctable_extractor(log, tmp_path)
    result = extractor._measure_telluric_shift(orders, "NIR")
    if isShiftNan:
        result = replace(result, bands=result.bands.assign(shiftNm=np.nan))

    # ACT
    corrected = extractor._apply_telluric_shift(orders, "NIR", result)

    # ASSERT
    pd.testing.assert_frame_equal(corrected, before)
    assert bool(extractor.qc.set_index("qc_name").loc["TELL CORR", "qc_value"]) is False
    assert extractor.telluricCorrection is None
    assert extractor.flatPassHandoff.telluricCorrection is None


@pytest.mark.parametrize(
    ("settings", "expectedNames"),
    [({APPLY: True, SETTING: False}, ["TELL CORR"]), ({SETTING: False}, [])],
    ids=["correcting-recipe-records-false", "vis-records-nothing"],
)
def test_nothing_measured_applies_nothing_and_records_false_only_where_the_recipe_corrects(
    log: object, tmp_path: Path, settings: dict, expectedNames: list[str]
) -> None:
    # ARRANGE: THE MEASUREMENT IS OFF, SO THERE IS NO RESULT
    orders = _scaled_orders(log)
    extractor = _correctable_extractor(log, tmp_path, settings=settings)

    # ACT
    corrected = _measure_and_apply(extractor, orders)

    # ASSERT: A STACK THAT MIXES THIS EXTRACTION WITH CORRECTED ONES SEES THE F AND KEEPS THE SKY-SHIFT ERROR
    pd.testing.assert_frame_equal(corrected, orders)
    assert _qc_names(extractor) == expectedNames
    if expectedNames:
        assert bool(extractor.qc.set_index("qc_name").loc["TELL CORR", "qc_value"]) is False


def test_a_frame_without_a_slit_keyword_is_not_corrected(log: object, tmp_path: Path) -> None:
    # ARRANGE: THE INSTRUMENT HAS NO SLIT KEYWORD FOR THE ARM
    orders = _scaled_orders(log)
    extractor = _correctable_extractor(log, tmp_path)
    extractor.kw = {}.__getitem__

    # ACT
    corrected = _measure_and_apply(extractor, orders)

    # ASSERT
    pd.testing.assert_frame_equal(corrected, orders)
    assert extractor.telluricCorrection is None


def test_the_not_flattened_extraction_applies_the_flattened_extractions_correction(log: object, tmp_path: Path) -> None:
    # ARRANGE
    flattened = _correctable_extractor(log, tmp_path)
    orders = _scaled_orders(log)
    expected = _measure_and_apply(flattened, orders)
    (tmp_path / "notflat").mkdir()
    notFlattened = _correctable_extractor(log, tmp_path / "notflat")
    notFlattened.notFlattened = "_NOTFLAT"
    notFlattened.flatPass = flattened.flatPassHandoff

    # ACT
    corrected = _measure_and_apply(notFlattened, orders)

    # ASSERT
    pd.testing.assert_frame_equal(corrected, expected)
    assert _qc_names(notFlattened) == []
    assert notFlattened.telluricCorrection == flattened.telluricCorrection


def test_the_hand_off_with_a_correction_survives_a_pickle_round_trip(log: object, tmp_path: Path) -> None:
    # ARRANGE
    import pickle

    extractor = _correctable_extractor(log, tmp_path)
    _measure_and_apply(extractor, _scaled_orders(log))

    # ACT
    copied = pickle.loads(pickle.dumps(extractor.flatPassHandoff))  # noqa: S301 - ROUND-TRIPS AN OBJECT THIS TEST BUILT

    # ASSERT
    assert copied == extractor.flatPassHandoff
    assert copied.telluricCorrection.offsetPx == extractor.telluricCorrection.offsetPx


@pytest.mark.parametrize("recipe", EXTRACTION_RECIPES)
def test_each_soxs_extraction_recipe_applies_the_telluric_shift_in_nir_only(recipe: str) -> None:
    # ACT
    settings = yaml.safe_load((PACKAGE_DIR / "soxs_default_settings.yaml").read_text())

    # ASSERT
    assert settings[recipe]["nir"][APPLY] is True
    assert APPLY not in settings[recipe]["vis"]
    assert APPLY not in settings[recipe]
