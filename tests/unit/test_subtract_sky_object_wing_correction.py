"""Object light must stay out of the sky model: the object-wing correction refits the sky without it (DY-1279).

The synthetic orders have a flat sky and a bright star with Moffat wings along the slit. The first tests drive an order
through the per-order steps of ``subtract_sky.subtract``, because the share of object light in the model is read from
the clipping flags of the fitted pixels. The last tests run ``subtract`` itself through the real ``__init__``.
"""

from __future__ import annotations

import copy
import importlib
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import pandas as pd
import pytest
import yaml
from astropy import units as u
from astropy.nddata import CCDData, StdDevUncertainty

import soxspipe
import soxspipe.commonutils.toolkit as toolkit
from soxspipe.commonutils.subtract_sky import subtract_sky
from tests.factories import instrument_header

pytestmark = pytest.mark.unit

subtractSkyModule = importlib.import_module("soxspipe.commonutils.subtract_sky")

STAR_ORDER = 12
SKY_ORDER = 13
COLUMNS = 800
SLIT_PIXELS = 40
SLIT_HALF_LENGTH = 5.5
SKY_LEVEL = 20.0
READ_NOISE = 3.3
OBJECT_CENTRE = 0.4
SEEING_FWHM = 1.0
BRIGHT_STAR_FLUX_PER_COLUMN = 10000.0
# A STAR AS BRIGHT AS THE SPECTROPHOTOMETRIC STANDARDS THE CORRECTION IS MEANT FOR
STANDARD_STAR_FLUX_PER_COLUMN = 100000.0
# A STAR WHOSE WINGS LEAK FAR LESS THAN THE NOISE OF ONE SKY PIXEL INTO THE FIRST MODEL, BELOW THE SHIPPED GATE
FAINT_STAR_FLUX_PER_COLUMN = 300.0
# THE SYNTHETIC MOFFAT IS ABOUT 15 TIMES BRIGHTER AT 1 TO 1.5 ARCSEC FROM THE CENTRE THAN BEYOND 3 ARCSEC; WINGS PUT ON
# THE WRONG ROWS ARE FLAT ALONG THE SLIT
NEAR_TO_FAR_WING_RATIO = 5.0
# THE ATMOSPHERIC-TURBULENCE MOFFAT INDEX (TRUJILLO ET AL. 2001)
TURBULENCE_BETA = 4.765
# THE FRACTION OF A STANDARD STAR'S FLUX THAT MAY GO INTO THE SKY MODEL (DY-1279 ACCEPTANCE)
MAX_OBJECT_FLUX_IN_MODEL = 0.001
# THE SHARE OF A STANDARD STAR'S FLUX THAT THE CORRECTION MAY TAKE OUT OF THE SKY MODEL BEYOND THE OBJECT LIGHT IN IT
MAX_OVER_CORRECTION = 0.0002
# THE SYNTHETIC STAR'S WINGS PUT ABOUT 3% OF THE SKY LEVEL INTO THE FIRST MODEL; A GATE OF 0 MAKES THESE TESTS MEASURE
# THE CORRECTION ITSELF, AND THE GATE IS TESTED WITH THE WING MODEL (tests/unit/test_object_wing_model.py)
OPEN_GATE = 0.0

DEFAULT_SETTINGS = Path(soxspipe.__file__).parent / "soxs_default_settings.yaml"


def _sky_settings(**overrides: Any) -> dict[str, Any]:
    """The shipped SOXS VIS stare-std sky-subtraction settings, with the QC plot turned off."""
    with DEFAULT_SETTINGS.open() as stream:
        settings = yaml.safe_load(stream)
    skySettings = copy.deepcopy(settings["soxs-stare-std"]["vis"]["sky-subtraction"])
    skySettings["sky_model_qc_plot"] = False
    skySettings.update(overrides)
    return skySettings


def _bare_subtractor(log: Any, **overrides: Any) -> subtract_sky:
    """A subtract_sky with only the attributes the per-order steps read."""
    subtractor = subtract_sky.__new__(subtract_sky)
    subtractor.log = log
    subtractor.arm = "VIS"
    subtractor.debug = False
    subtractor.binx = 1
    subtractor.biny = 1
    subtractor.axisA = "x"
    subtractor.axisB = "y"
    subtractor.ron = READ_NOISE
    subtractor.recipeSettings = {
        "sky-subtraction": _sky_settings(**{"object_wing_min_leak_sigma": OPEN_GATE, **overrides})
    }
    subtractor.bspline_order = subtractor.recipeSettings["sky-subtraction"]["bspline_order"]
    subtractor.qcPlotOrder = -1
    return subtractor


def _moffat_slit_profile(slitPosition: np.ndarray) -> np.ndarray:
    """A Moffat profile along the slit, normalised to sum to 1 over one wavelength column."""
    alpha = SEEING_FWHM / (2.0 * np.sqrt(2.0 ** (1.0 / TURBULENCE_BETA) - 1.0))
    profile = (1.0 + ((slitPosition - OBJECT_CENTRE) / alpha) ** 2) ** -TURBULENCE_BETA
    return profile / profile.sum()


def _order(
    order: int, objectFluxPerColumn: float, firstRow: int = 0, seed: int = 1279, skyLevel: float = SKY_LEVEL
) -> pd.DataFrame:
    """One synthetic order on a flat sky; ``object_flux`` holds each pixel's noiseless object flux.

    The slit is tilted slightly against the wavelength axis, so neighbouring columns interleave in wavelength.
    """
    rng = np.random.default_rng(seed)
    column, slitPixel = np.meshgrid(np.arange(COLUMNS), np.arange(SLIT_PIXELS), indexing="ij")
    column = column.ravel()
    slitPixel = slitPixel.ravel()
    slitGrid = np.linspace(-SLIT_HALF_LENGTH, SLIT_HALF_LENGTH, SLIT_PIXELS)
    slitPosition = slitGrid[slitPixel]
    objectFlux = objectFluxPerColumn * _moffat_slit_profile(slitGrid)[slitPixel]
    noiseless = skyLevel + objectFlux
    error = np.sqrt(noiseless + READ_NOISE**2)
    frame = pd.DataFrame(
        {
            # THE 2D MAP STORES THE ORDER NUMBER AS A FLOAT
            "order": float(order),
            "x": column,
            "y": slitPixel + firstRow,
            "wavelength": 400.0 + 0.01 * column + 0.002 * slitPosition + 100.0 * (order - STAR_ORDER),
            "slit_position": slitPosition,
            "flux": noiseless + rng.standard_normal(noiseless.size) * error,
            "error": error,
            "mask": False,
            "object_flux": objectFlux,
        }
    )
    return frame.sort_values("wavelength", kind="stable").reset_index(drop=True)


def _modelled(subtractor: subtract_sky, order: pd.DataFrame) -> pd.DataFrame:
    """Run the per-order steps of ``subtract`` on one order and return the modelled order."""
    settings = subtractor.recipeSettings["sky-subtraction"]
    clipped = subtractor.get_over_sampled_sky_from_order(
        order.copy(), clipBPs=True, clipSlitEdge=settings["clip-slit-edge-fraction"]
    )
    clipped = subtractor.clip_object_slit_positions([clipped], aggressive=settings["aggressive_object_masking"])
    fittedOrders, _, _ = subtractor._fit_sky_to_orders(clipped)
    return fittedOrders[0]


def _object_flux_fraction_in_model(modelled: pd.DataFrame) -> float:
    """The share of the object flux in the sky model: the model's excess over the true flat sky, summed over the order.

    A negative share means the model is below the true sky, so the correction took out more than the object light.
    """
    return float((modelled["sky_model"] - SKY_LEVEL).sum() / modelled["object_flux"].sum())


@pytest.mark.parametrize("seed", [1279, 1, 2, 3])
def test_a_standard_star_puts_under_a_tenth_of_a_percent_of_its_flux_into_the_sky_model_at_the_shipped_gate(
    log: Any, seed: int
) -> None:
    # THE OPEN-GATE CHECK, ON THE SAME FIT, IS IN
    # test_the_correction_takes_almost_no_more_than_a_standard_stars_wing_light_out_of_the_sky_model
    minLeakSigma = _sky_settings()["object_wing_min_leak_sigma"]
    modelled = _modelled(
        _bare_subtractor(log, object_wing_min_leak_sigma=minLeakSigma),
        _order(STAR_ORDER, STANDARD_STAR_FLUX_PER_COLUMN, seed=seed),
    )

    assert abs(_object_flux_fraction_in_model(modelled)) < MAX_OBJECT_FLUX_IN_MODEL


@pytest.mark.parametrize("seed", [1279, 1, 2, 3])
def test_the_correction_takes_almost_no_more_than_a_standard_stars_wing_light_out_of_the_sky_model(
    log: Any, seed: int
) -> None:
    modelled = _modelled(_bare_subtractor(log), _order(STAR_ORDER, STANDARD_STAR_FLUX_PER_COLUMN, seed=seed))

    assert "object_wing_model" in modelled
    assert _object_flux_fraction_in_model(modelled) > -MAX_OVER_CORRECTION
    # THE OPEN-GATE CASE OF THE TEST ABOVE: UNDER A TENTH OF A PERCENT OF THE STAR'S FLUX STAYS IN THE SKY MODEL
    assert abs(_object_flux_fraction_in_model(modelled)) < MAX_OBJECT_FLUX_IN_MODEL


def test_without_the_correction_a_bright_star_puts_more_than_a_tenth_of_a_percent_into_the_sky_model(
    log: Any,
) -> None:
    modelled = _modelled(
        _bare_subtractor(log, object_wing_correction=False), _order(STAR_ORDER, BRIGHT_STAR_FLUX_PER_COLUMN)
    )

    assert _object_flux_fraction_in_model(modelled) > MAX_OBJECT_FLUX_IN_MODEL


def test_in_an_order_listed_in_pixel_order_the_wing_model_follows_the_slit_profile(log: Any) -> None:
    # THE 2D MAP LISTS PIXELS IN DETECTOR ORDER, NOT BY WAVELENGTH. THE WINGS MUST STILL SIT ON THE ROWS THEY WERE
    # COMPUTED FOR. ROW-ORDER INDEPENDENCE OF THE SKY MODEL IS TESTED IN
    # test_the_sky_model_and_clip_flags_do_not_depend_on_the_row_order_of_the_order (DY-1528)
    order = _order(STAR_ORDER, BRIGHT_STAR_FLUX_PER_COLUMN).sample(frac=1.0, random_state=1279).reset_index(drop=True)

    modelled = _modelled(_bare_subtractor(log), order)

    distance = np.abs(modelled["slit_position"] - OBJECT_CENTRE)
    nearWings = modelled.loc[(distance > 1.0) & (distance < 1.5), "object_wing_model"].mean()
    farWings = modelled.loc[distance > 3.0, "object_wing_model"].mean()
    assert nearWings > NEAR_TO_FAR_WING_RATIO * abs(farWings)


@pytest.mark.parametrize("isWingCorrected", [False, True], ids=["correction-off", "correction-on"])
def test_the_sky_model_and_clip_flags_do_not_depend_on_the_row_order_of_the_order(
    log: Any, isWingCorrected: bool
) -> None:
    # DY-1528: THE ROLLING-WINDOW CLIPPING RAN OVER RAW ROW ORDER, SO A SHUFFLED ORDER GAVE A DIFFERENT SKY MODEL
    order = _order(STAR_ORDER, BRIGHT_STAR_FLUX_PER_COLUMN)
    shuffled = order.sample(frac=1.0, random_state=1528)

    sortedRun = _modelled(_bare_subtractor(log, object_wing_correction=isWingCorrected), order).sort_index()
    shuffledRun = _modelled(_bare_subtractor(log, object_wing_correction=isWingCorrected), shuffled).sort_index()

    assert ("object_wing_model" in sortedRun) == isWingCorrected
    pd.testing.assert_index_equal(shuffledRun.index, sortedRun.index)
    np.testing.assert_array_equal(shuffledRun["sky_model"], sortedRun["sky_model"])
    np.testing.assert_array_equal(shuffledRun["flagged_all_clipped"], sortedRun["flagged_all_clipped"])


def test_a_refit_that_fails_keeps_the_first_fit_and_logs_a_warning(log: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    subtractor = _bare_subtractor(log)
    order = _order(STAR_ORDER, BRIGHT_STAR_FLUX_PER_COLUMN)
    uncorrected = _modelled(_bare_subtractor(log, object_wing_correction=False), order)
    firstFit = subtract_sky.fit_bspline_curve_to_sky
    calls = []

    def fit_then_fail(self: subtract_sky, imageMapOrder: pd.DataFrame) -> Any:
        calls.append(1)
        if len(calls) > 1:
            raise ValueError("FITPACK FAILED")
        return firstFit(self, imageMapOrder)

    monkeypatch.setattr(subtract_sky, "fit_bspline_curve_to_sky", fit_then_fail)

    modelled = _modelled(subtractor, order)

    assert len(calls) == 2
    pd.testing.assert_frame_equal(modelled, uncorrected)
    warnings = [message for level, message in log.messages if level == "warning"]
    assert any("FITPACK FAILED" in message and f"order {STAR_ORDER}" in message for message in warnings)


# A SECOND STAR ON THE SLIT, 3 ARCSEC FROM THE FIRST AND HALF AS BRIGHT (DY-1933)
COMPANION_OFFSET_ARCSEC = 3.0
COMPANION_FRACTION = 0.5


def _crowded_order() -> pd.DataFrame:
    """The bright-star order with a companion star added to its flux."""
    order = _order(STAR_ORDER, BRIGHT_STAR_FLUX_PER_COLUMN)
    slitGrid = np.linspace(-SLIT_HALF_LENGTH, SLIT_HALF_LENGTH, SLIT_PIXELS)
    companion = (
        COMPANION_FRACTION * BRIGHT_STAR_FLUX_PER_COLUMN * _moffat_slit_profile(slitGrid - COMPANION_OFFSET_ARCSEC)
    )
    slitPixel = np.rint((order["slit_position"] + SLIT_HALF_LENGTH) / (slitGrid[1] - slitGrid[0])).astype(int)
    order["flux"] = order["flux"] + companion[slitPixel]
    return order


def test_a_crowded_slit_is_not_corrected_and_the_skip_is_logged_with_its_reason(log: Any) -> None:
    order = _crowded_order()
    uncorrected = _modelled(_bare_subtractor(log, object_wing_correction=False), order)

    modelled = _modelled(_bare_subtractor(log), order)

    pd.testing.assert_frame_equal(modelled, uncorrected)
    printed = [message for level, message in log.messages if level == "print"]
    assert any(f"ORDER {STAR_ORDER}" in message and "2 SOURCES" in message for message in printed)


def test_at_the_shipped_gate_a_leak_of_a_few_percent_of_the_sky_is_corrected_and_a_faint_star_is_not(log: Any) -> None:
    # DY-1964: THE OLD GATE AT 10 PERCENT OF THE SKY SKIPPED THE BRIGHT STAR, WHOSE LEAK IS ABOUT 3 PERCENT OF THE SKY
    # BUT A TENTH OF THE NOISE OF A SKY PIXEL
    shippedGate = _sky_settings()["object_wing_min_leak_sigma"]
    bright = _modelled(
        _bare_subtractor(log, object_wing_min_leak_sigma=shippedGate), _order(STAR_ORDER, BRIGHT_STAR_FLUX_PER_COLUMN)
    )
    faint = _modelled(
        _bare_subtractor(log, object_wing_min_leak_sigma=shippedGate), _order(STAR_ORDER, FAINT_STAR_FLUX_PER_COLUMN)
    )

    assert "object_wing_model" in bright
    assert "object_wing_model" not in faint


def test_the_corrected_order_keeps_its_real_flux_and_subtracts_the_refitted_sky(log: Any) -> None:
    order = _order(STAR_ORDER, BRIGHT_STAR_FLUX_PER_COLUMN)

    modelled = _modelled(_bare_subtractor(log), order)

    realFlux = order.set_index(["x", "y"])["flux"]
    np.testing.assert_array_equal(modelled.set_index(["x", "y"])["flux"].reindex(realFlux.index), realFlux)
    np.testing.assert_allclose(modelled["sky_subtracted_flux"], modelled["flux"] - modelled["sky_model"])
    assert (modelled["object_wing_model"] != 0).any()


def test_a_sky_only_order_is_left_exactly_as_without_the_correction(log: Any) -> None:
    corrected = _modelled(_bare_subtractor(log), _order(SKY_ORDER, 0.0))
    uncorrected = _modelled(_bare_subtractor(log, object_wing_correction=False), _order(SKY_ORDER, 0.0))

    assert "object_wing_model" not in corrected
    pd.testing.assert_frame_equal(corrected, uncorrected)


def test_settings_without_the_object_wing_keys_use_the_shipped_defaults(log: Any) -> None:
    subtractor = _bare_subtractor(log)
    del subtractor.recipeSettings["sky-subtraction"]["object_wing_correction"]
    del subtractor.recipeSettings["sky-subtraction"]["object_wing_min_leak_sigma"]

    del subtractor.recipeSettings["sky-subtraction"]["object_wing_min_sky_sigma"]

    assert subtractor._object_wing_settings() == (True, 0.03, 1.0)


def test_an_old_workspace_gate_fraction_is_ignored(log: Any) -> None:
    subtractor = _bare_subtractor(log, object_wing_gate_fraction=0.1)
    del subtractor.recipeSettings["sky-subtraction"]["object_wing_min_leak_sigma"]

    assert subtractor._object_wing_settings() == (True, 0.03, 1.0)


def test_the_min_sky_sigma_setting_is_read(log: Any) -> None:
    subtractor = _bare_subtractor(log, object_wing_min_sky_sigma=2.5)

    assert subtractor._object_wing_settings()[2] == 2.5


@pytest.mark.parametrize("minSkySigma", [-0.1, float("nan"), float("inf")])
def test_an_invalid_min_sky_sigma_raises(log: Any, minSkySigma: float) -> None:
    subtractor = _bare_subtractor(log, object_wing_min_sky_sigma=minSkySigma)

    with pytest.raises(ValueError, match="object_wing_min_sky_sigma"):
        subtractor._object_wing_settings()


# ----- THE SKY GATE AND THE LOG LINE (DY-1975) -----


def test_an_order_with_no_sky_and_a_significant_leak_is_not_corrected_and_the_skip_is_logged(log: Any) -> None:
    order = _order(STAR_ORDER, BRIGHT_STAR_FLUX_PER_COLUMN, skyLevel=0.0)
    uncorrected = _modelled(_bare_subtractor(log, object_wing_correction=False), order)

    modelled = _modelled(_bare_subtractor(log), order)

    pd.testing.assert_frame_equal(modelled, uncorrected)
    printed = [message for level, message in log.messages if level == "print"]
    assert any(f"ORDER {STAR_ORDER}" in message and "SKY MODEL MEDIAN" in message for message in printed)
    assert not any("FIRST SKY MODEL CARRIED" in message for message in printed)


def test_the_sky_gate_alone_stops_the_correction_of_the_order_with_no_sky(log: Any) -> None:
    order = _order(STAR_ORDER, BRIGHT_STAR_FLUX_PER_COLUMN, skyLevel=0.0)

    modelled = _modelled(_bare_subtractor(log, object_wing_min_sky_sigma=0.0), order)

    assert "object_wing_model" in modelled


def test_an_order_with_real_sky_and_the_same_star_is_still_corrected_at_the_shipped_sky_gate(log: Any) -> None:
    modelled = _modelled(_bare_subtractor(log), _order(STAR_ORDER, BRIGHT_STAR_FLUX_PER_COLUMN))

    assert "object_wing_model" in modelled
    # THE SAME ORDER ALSO PASSES THE SKY-TO-CORE GATE (DY-2120): NO SKIP IS PRINTED
    printed = [message for level, message in log.messages if level == "print"]
    assert not any("SKY-TO-CORE RATIO" in message for message in printed)


# ----- THE SKY-TO-CORE GATE (DY-2120) -----

# THE SKY IS A FEW TIMES DEEPER THAN THE CORE OF THE STAR, AS IN THE THERMAL WATER BAND OF NIR ORDER 10
DEEP_SKY_LEVEL = 3000.0


def test_an_order_whose_sky_is_deeper_than_the_core_is_not_corrected_and_the_skip_is_logged_with_its_ratio(
    log: Any,
) -> None:
    order = _order(STAR_ORDER, BRIGHT_STAR_FLUX_PER_COLUMN, skyLevel=DEEP_SKY_LEVEL)
    uncorrected = _modelled(_bare_subtractor(log, object_wing_correction=False), order)

    modelled = _modelled(_bare_subtractor(log), order)

    pd.testing.assert_frame_equal(modelled, uncorrected)
    printed = [message for level, message in log.messages if level == "print"]
    assert any(
        f"ORDER {STAR_ORDER}" in message and "NO OBJECT-WING CORRECTION" in message and "SKY-TO-CORE RATIO" in message
        for message in printed
    )
    assert not any("FIRST SKY MODEL CARRIED" in message for message in printed)


# A FULLY CORRECTED ORDER BELOW THE START OF THE SKY-TO-CORE TAPER (DY-2453)
FULL_WEIGHT = {"skyToCoreRatio": 0.1, "wingWeight": 1.0}


def _star_sky_with_weight(log: Any, monkeypatch: pytest.MonkeyPatch, weight: float) -> np.ndarray:
    """The sky model of the bright-star order when the sky-to-core taper gives ``weight``."""
    from soxspipe.commonutils import object_wing_model

    monkeypatch.setattr(object_wing_model, "sky_to_core_weight", lambda ratio: weight)
    order = _order(STAR_ORDER, BRIGHT_STAR_FLUX_PER_COLUMN)
    return _modelled(_bare_subtractor(log), order).sort_index()["sky_model"].to_numpy()


def test_a_correction_weight_near_zero_gives_the_sky_model_of_no_correction(
    log: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    order = _order(STAR_ORDER, BRIGHT_STAR_FLUX_PER_COLUMN)
    uncorrected = _modelled(_bare_subtractor(log, object_wing_correction=False), order).sort_index()["sky_model"]
    corrected = _star_sky_with_weight(log, monkeypatch, 1.0)

    # ACT
    nearlyOff = _star_sky_with_weight(log, monkeypatch, 1.0e-6)

    # ASSERT
    step = np.abs(corrected - uncorrected.to_numpy()).max()
    assert step > 0
    np.testing.assert_allclose(nearlyOff, uncorrected.to_numpy(), atol=1.0e-3 * step)


def test_a_half_weight_correction_takes_half_the_wing_light_out_of_the_sky_model(
    log: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    order = _order(STAR_ORDER, BRIGHT_STAR_FLUX_PER_COLUMN)
    uncorrected = _modelled(_bare_subtractor(log, object_wing_correction=False), order).sort_index()["sky_model"]
    corrected = _star_sky_with_weight(log, monkeypatch, 1.0)

    # ACT
    half = _star_sky_with_weight(log, monkeypatch, 0.5)

    # ASSERT
    # THE REFIT CLIPS A FEW PIXELS DIFFERENTLY, SO THE SHIFT IS COMPARED BY ITS MEDIAN, NOT PIXEL BY PIXEL
    fullShift = np.median(corrected - uncorrected.to_numpy())
    halfShift = np.median(half - uncorrected.to_numpy())
    assert fullShift < 0
    assert halfShift / fullShift == pytest.approx(0.5, abs=0.02)


def test_a_partly_corrected_order_is_logged_with_its_ratio_weight_and_scaled_flux_share() -> None:
    estimate = SimpleNamespace(
        biasLevel=0.6,
        skyLevel=24.0,
        slitLossFraction=0.16,
        chunks=(),
        isThermalSingleProfile=False,
        skyToCoreRatio=1.01,
        wingWeight=0.475,
    )

    # ACT
    line = subtractSkyModule._object_wing_log_line(13, estimate)

    # ASSERT
    assert "PARTIAL" in line
    assert "S/G 1.01" in line
    assert "WEIGHT 0.475" in line
    assert "0.8 TO 1.2" in line
    assert "REMOVING ABOUT 7.60% OF THE OBJECT FLUX" in line


def test_a_fully_corrected_order_is_logged_with_its_ratio_and_not_as_partial() -> None:
    estimate = SimpleNamespace(
        biasLevel=0.6, skyLevel=24.0, slitLossFraction=0.16, chunks=(), isThermalSingleProfile=False, **FULL_WEIGHT
    )

    # ACT
    line = subtractSkyModule._object_wing_log_line(16, estimate)

    # ASSERT
    assert "PARTIAL" not in line
    assert "S/G 0.1" in line
    assert "REMOVING ABOUT 16.00% OF THE OBJECT FLUX" in line


def test_a_corrected_order_without_a_measured_ratio_is_logged_as_unmeasured() -> None:
    # ARRANGE
    estimate = SimpleNamespace(
        biasLevel=0.6,
        skyLevel=24.0,
        slitLossFraction=0.16,
        chunks=(),
        isThermalSingleProfile=False,
        skyToCoreRatio=float("nan"),
        wingWeight=1.0,
    )

    # ACT
    line = subtractSkyModule._object_wing_log_line(16, estimate)

    # ASSERT
    assert "S/G UNMEASURED" in line
    assert "nan" not in line.lower()


@pytest.mark.parametrize("skyLevel", [0.0, -5.0, 1e-12])
def test_the_log_line_reports_the_leak_in_electrons_only_when_the_sky_is_near_zero(skyLevel: float) -> None:
    estimate = SimpleNamespace(
        biasLevel=14.7,
        skyLevel=skyLevel,
        slitLossFraction=0.98,
        chunks=(),
        isThermalSingleProfile=False,
        **FULL_WEIGHT,
    )

    line = subtractSkyModule._object_wing_log_line(23, estimate)

    assert "14.7 e- OF OBJECT LIGHT" in line
    assert "OF THE SKY" not in line
    assert "ABOUT 98.00%" in line


def test_the_log_line_gives_the_leak_as_a_share_of_a_real_sky() -> None:
    estimate = SimpleNamespace(
        biasLevel=0.6,
        skyLevel=24.0,
        slitLossFraction=0.16,
        chunks=(),
        isThermalSingleProfile=False,
        **FULL_WEIGHT,
    )

    line = subtractSkyModule._object_wing_log_line(16, estimate)

    assert "0.6 e- OF OBJECT LIGHT (2% OF THE SKY)" in line


def test_the_log_line_counts_the_wavelength_chunks_that_use_the_whole_order_profile() -> None:
    chunks = tuple(SimpleNamespace(isFallback=isFallback) for isFallback in (True, False, False, True, False, False))
    estimate = SimpleNamespace(
        biasLevel=0.6,
        skyLevel=24.0,
        slitLossFraction=0.16,
        chunks=chunks,
        isThermalSingleProfile=False,
        **FULL_WEIGHT,
    )

    line = subtractSkyModule._object_wing_log_line(16, estimate)

    assert "2 OF 6 WAVELENGTH CHUNKS USE THE WHOLE-ORDER PROFILE" in line


def test_the_log_line_says_a_thermal_order_used_the_single_profile() -> None:
    chunks = (SimpleNamespace(isFallback=True),)
    estimate = SimpleNamespace(
        biasLevel=0.6,
        skyLevel=24.0,
        slitLossFraction=0.16,
        chunks=chunks,
        isThermalSingleProfile=True,
        **FULL_WEIGHT,
    )

    line = subtractSkyModule._object_wing_log_line(10, estimate)

    assert "THERMAL ORDER ABOVE 1900 nm, SO IT USED THE SINGLE WHOLE-ORDER PROFILE" in line
    assert "WAVELENGTH CHUNKS USE" not in line


@pytest.mark.parametrize("minLeakSigma", [-0.1, float("nan"), float("inf")])
def test_an_invalid_min_leak_sigma_raises(log: Any, minLeakSigma: float) -> None:
    subtractor = _bare_subtractor(log, object_wing_min_leak_sigma=minLeakSigma)

    with pytest.raises(ValueError, match="object_wing_min_leak_sigma"):
        subtractor._object_wing_settings()


# ----- subtract() THROUGH THE REAL __init__ -----

FRAME_SHAPE = (2 * SLIT_PIXELS, COLUMNS)


def _map_table() -> pd.DataFrame:
    star = _order(STAR_ORDER, BRIGHT_STAR_FLUX_PER_COLUMN)
    sky = _order(SKY_ORDER, 0.0, firstRow=SLIT_PIXELS, seed=1280)
    return pd.concat([star, sky], ignore_index=True)


@pytest.fixture
def map_table() -> pd.DataFrame:
    return _map_table()


@pytest.fixture
def collaborators(monkeypatch: pytest.MonkeyPatch, tmp_path: Path, map_table: pd.DataFrame) -> None:
    """Replace the file-reading and plotting collaborators; the keyword and detector lookups stay real."""
    monkeypatch.setattr(
        subtractSkyModule,
        "twoD_disp_map_image_to_dataframe",
        lambda **_: (map_table.drop(columns="object_flux"), np.zeros(FRAME_SHAPE, dtype=bool)),
    )
    monkeypatch.setattr(subtractSkyModule, "quicklook_image", lambda **_: None)
    monkeypatch.setattr(subtractSkyModule, "filenamer", lambda **_: "SYNTHETIC.fits")
    monkeypatch.setattr(toolkit, "utility_setup", lambda **_: (str(tmp_path / "qc"), str(tmp_path / "products")))


def _object_frame(map_table: pd.DataFrame) -> CCDData:
    data = np.zeros(FRAME_SHAPE)
    data[map_table["y"], map_table["x"]] = map_table["flux"]
    return CCDData(
        data,
        unit=u.electron,
        mask=np.zeros(FRAME_SHAPE, dtype=bool),
        uncertainty=StdDevUncertainty(np.full(FRAME_SHAPE, 5.0)),
        meta=instrument_header(arm="VIS", overrides={"ESO INS VISE NAME": "SLIT1.0"}),
    )


def _subtract(log: Any, map_table: pd.DataFrame, **overrides: Any) -> tuple[CCDData, CCDData]:
    subtractor = subtract_sky(
        log=log,
        settings={"instrument": "soxs"},
        recipeSettings={"sky-subtraction": _sky_settings(**{"object_wing_min_leak_sigma": OPEN_GATE, **overrides})},
        objectFrame=_object_frame(map_table),
        twoDMap="two-d-map.fits",
        qcTable=pd.DataFrame(),
        productsTable=pd.DataFrame(),
    )
    model, subtracted, _, _, _ = subtractor.subtract()
    return model, subtracted


@pytest.mark.usefixtures("collaborators")
def test_subtract_corrects_only_the_star_order_and_logs_it_once(log: Any, map_table: pd.DataFrame) -> None:
    modelOn, subtractedOn = _subtract(log, map_table)
    messages = [message for _, message in log.messages if "OBJECT-WING CORRECTION" in message]
    modelOff, subtractedOff = _subtract(log, map_table, object_wing_correction=False)

    starRows, skyRows = slice(0, SLIT_PIXELS), slice(SLIT_PIXELS, None)
    np.testing.assert_array_equal(modelOn.data[skyRows], modelOff.data[skyRows])
    np.testing.assert_array_equal(subtractedOn.data[skyRows], subtractedOff.data[skyRows])
    assert not np.array_equal(modelOn.data[starRows], modelOff.data[starRows])
    assert len(messages) == 1
    assert f"ORDER {STAR_ORDER}:" in messages[0]


@pytest.mark.usefixtures("collaborators")
def test_subtract_returns_the_object_frame_minus_the_corrected_sky_model(log: Any, map_table: pd.DataFrame) -> None:
    model, subtracted = _subtract(log, map_table)

    rows, columns = map_table["y"].to_numpy(), map_table["x"].to_numpy()
    np.testing.assert_allclose(
        subtracted.data[rows, columns], map_table["flux"].to_numpy() - model.data[rows, columns], rtol=1e-6, atol=1e-3
    )
