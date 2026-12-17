"""Contracts for the ``SKY SHIFT O<n> ERR`` QCs of the SOXS NIR orders and the ``SPEC_SYE`` they give (DY-2360).

The formula follows the classification of each order's shift (DY-2461) and the design of DY-2307:

- a global-fit order with its own offset: the standard error of that offset;
- any other order of a global fit (``global``, and ``own-seed`` which keeps its own measured shift): ``SKY FIT RMS PX``
  times the dispersion, with no root of n (Dave, 2026-11-29);
- an order that was not shifted, and every order of a per-order fallback or of the per-order tuning, which has no
  ``SKY FIT RMS PX``: the per-arm ``untuned`` value of the detector parameters;
- every order of a frame with an attached arc: the ``untuned`` value too, as the NIR has no ``attached-arc`` value
  (Dave, 2026-11-29).

VIS has the same QC (DY-2359, ``test_horne_sky_shift_error.py``), and the two share the recording, the untuned
handling and the ``SPEC_SYE`` rule.
"""

from __future__ import annotations

import math
import re
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml
from astropy.io import fits

from soxspipe.commonutils import nir_sky_refit, nir_sky_velocity
from soxspipe.commonutils.horne_extraction import horne_extraction
from soxspipe.commonutils.phase3 import fit_card_comment
from soxspipe.commonutils.wavelength_keywords import spec_sye_cards
from tests.unit._horne_nir_scene import DISPERSION, ORDERS, build_extractor, build_orders, nir_parameters
from tests.unit._horne_vis_scene import KEYWORDS, qc_by_name, without_flexure_model

pytestmark = pytest.mark.unit

ERROR_CARD = re.compile(r"^SKY SHIFT O(\d+) ERR$")
SHIFT_CARD = re.compile(r"^SKY SHIFT O(\d+)$")
# THE VALUE OF THE SHIPPED NIR DETECTOR PARAMETERS (nm)
UNTUNED_NM = 0.2191
ERROR_DECIMALS = 5
ABSOLUTE_DISPERSION = abs(DISPERSION)
OFFSET_ORDER = 12
GENUINE_OFFSETS = {OFFSET_ORDER: 8.0}
# THE ORDERS OF THE own-correction-orders SETTING KEEP THE PIXEL MODEL, THE REST TAKE ONE VELOCITY (DY-2477)
OWN_ORDER = 11
# THESE TESTS TAKE ORDER 12 AS A VELOCITY ORDER (ORDER 12 HAS AN 8 px OFFSET IN SOME, SO ITS OFFSET IS WHAT MAKES THE
# VELOCITY FIT FALL BACK), WHICH WAS THE own-correction-orders DEFAULT [10, 11] UNTIL DY-2498 ADDED ORDER 12
# THE TILT OF THE RED ORDERS (DY-2502) IS OFF, SO THESE TESTS SEE ONE SHARED VELOCITY; THE TESTS OF THE TILT SET IT
VELOCITY_ORDER_12_TUNING = {"own-correction-orders": [10, 11], "own-tilt-min-order": None}


def _extractor(log: object, tmp_path: Path, sky_tuning: dict | None = None, **kwargs) -> horne_extraction:
    """An extractor with order 12 in the velocity fit, unless ``sky_tuning`` sets ``own-correction-orders``."""
    return build_extractor(log, tmp_path, sky_tuning={**VELOCITY_ORDER_12_TUNING, **(sky_tuning or {})}, **kwargs)


def _errors(extractor: horne_extraction) -> dict[int, float]:
    if "qc_name" not in extractor.qc:
        return {}
    return {
        int(ERROR_CARD.match(name).group(1)): value
        for name, value in zip(extractor.qc["qc_name"], extractor.qc["qc_value"], strict=True)
        if ERROR_CARD.match(name)
    }


def _tune(extractor: horne_extraction, scene: pd.DataFrame) -> pd.DataFrame:
    return extractor._tune_or_skip(scene.copy(), "NIR")


def _spy_fit_results(monkeypatch: pytest.MonkeyPatch) -> list:
    results: list = []
    original = nir_sky_velocity.fit_nir_sky_corrections

    def spy(*args, **kwargs):
        result = original(*args, **kwargs)
        results.append(result)
        return result

    monkeypatch.setattr(nir_sky_velocity, "fit_nir_sky_corrections", spy)
    return results


def _velocity_rms_px(result) -> float:
    """The rms (px) of the kept lines of the velocity orders about the velocity of their order, from the raw columns.

    It does not read ``residualPx`` or ``modelPx``: each line's offset from the velocity of its order (the shared one,
    plus the order's own offset and slope from the order given by ``own-tilt-min-order``, DY-2502) is ``catalogueNm -
    observedNm - observedNm * v(observedNm)``, in px on the line's own ``pixelScaleNm``.
    """
    velocities = {o: c.velocity for o, c in result.corrections.items() if c.velocity is not None}
    lines = result.lines
    kept = lines.loc[lines["order"].isin(list(velocities)) & ~lines["clipped"]]
    observedNm = kept["observedNm"].to_numpy(dtype=float)
    fractions = np.array([velocities[o].fraction_at(w) for o, w in zip(kept["order"], observedNm, strict=True)])
    offsetNm = kept["catalogueNm"].to_numpy(dtype=float) - observedNm - observedNm * fractions
    return float(np.sqrt(np.mean((offsetNm / kept["pixelScaleNm"].to_numpy(dtype=float)) ** 2)))


# THE GLOBAL FIT


def test_a_pixel_fit_order_with_its_own_offset_has_the_standard_error_of_that_offset(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    extractor = _extractor(log, tmp_path)
    results = _spy_fit_results(monkeypatch)

    # ACT
    _tune(extractor, build_orders(offsets=GENUINE_OFFSETS))

    # ASSERT: THE 8 px OFFSET MAKES THE VELOCITY FIT FALL BACK, SO EVERY ORDER TAKES THE PIXEL CORRECTION
    assert results[0].velocityFallbackReason is not None
    correction = extractor.skyCorrections[OFFSET_ORDER]
    assert correction.source == "own-offset"
    expected = correction.offsetErrorPx * ABSOLUTE_DISPERSION
    assert expected > 0
    assert _errors(extractor)[OFFSET_ORDER] == pytest.approx(expected, abs=10**-ERROR_DECIMALS)
    assert qc_by_name(extractor, f"SKY SHIFT O{OFFSET_ORDER} SRC")["qc_value"] == "model"


def test_after_a_velocity_only_fallback_an_order_without_its_own_offset_has_the_pixel_fit_rms_times_the_dispersion(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    extractor = _extractor(log, tmp_path)
    results = _spy_fit_results(monkeypatch)

    # ACT
    _tune(extractor, build_orders(offsets=GENUINE_OFFSETS))

    # ASSERT: WITH NO ROOT OF n, WHATEVER THE LINE COUNT OF THE ORDER
    assert results[0].velocity is None
    assert results[0].velocityFallbackReason is not None
    globalOrders = [o for o, c in extractor.skyCorrections.items() if c.source == "global"]
    assert globalOrders
    expected = results[0].rmsPx * ABSOLUTE_DISPERSION
    assert expected > 0
    for order in globalOrders:
        assert _errors(extractor)[order] == pytest.approx(expected, abs=10**-ERROR_DECIMALS)


def test_a_velocity_order_has_the_velocity_fit_rms_times_the_dispersion(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    extractor = _extractor(log, tmp_path)
    results = _spy_fit_results(monkeypatch)

    # ACT
    _tune(extractor, build_orders())

    # ASSERT: EVERY ORDER BUT THE own-correction ORDER TAKES THE VELOCITY, AND ITS ERROR IS THE SCATTER ABOUT IT
    assert results[0].velocity is not None
    velocityOrders = [o for o in ORDERS if o != OWN_ORDER]
    assert all(extractor.skyCorrections[o].velocity is not None for o in velocityOrders)
    expected = _velocity_rms_px(results[0]) * ABSOLUTE_DISPERSION
    assert expected > 0
    # NOT THE POOLED RMS OF SKY FIT RMS PX, WHICH ALSO COUNTS THE LINES OF THE PIXEL ORDER
    assert _velocity_rms_px(results[0]) != pytest.approx(results[0].rmsPx, rel=0.01)
    for order in velocityOrders:
        assert _errors(extractor)[order] == pytest.approx(expected, abs=10**-ERROR_DECIMALS)
        assert qc_by_name(extractor, f"SKY SHIFT O{order} SRC")["qc_value"] == "model"
        assert qc_by_name(extractor, f"SKY SHIFT O{order} ERR")["qc_comment"] == "velocity-fit rms"
    assert qc_by_name(extractor, f"SKY SHIFT O{OWN_ORDER} ERR")["qc_comment"] == "global-fit rms"


def test_a_velocity_order_with_no_lines_of_its_own_has_the_velocity_fit_rms_times_the_dispersion(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE LAST ORDER HAS A FLAT SKY, SO IT TAKES THE VELOCITY AT ITS WAVELENGTHS
    quiet = ORDERS[-1]
    extractor = _extractor(log, tmp_path)
    results = _spy_fit_results(monkeypatch)

    # ACT
    _tune(extractor, build_orders(linelessOrders=(quiet,)))

    # ASSERT
    assert extractor.skyCorrections[quiet].nLines == 0
    assert extractor.skyCorrections[quiet].velocity is not None
    assert _errors(extractor)[quiet] == pytest.approx(
        _velocity_rms_px(results[0]) * ABSOLUTE_DISPERSION, abs=10**-ERROR_DECIMALS
    )


def test_a_velocity_order_has_the_pixel_fit_rms_when_the_velocity_fit_has_no_rms_of_its_own(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE VELOCITY FIT'S OWN RMS CANNOT BE FOUND
    monkeypatch.setattr(nir_sky_velocity, "velocity_fit_rms_px", lambda result: None)
    extractor = _extractor(log, tmp_path)
    results = _spy_fit_results(monkeypatch)

    # ACT
    _tune(extractor, build_orders())

    # ASSERT: THE RMS THE SKY FIT RMS PX QC REPORTS
    assert results[0].velocity is not None
    for order in (o for o in ORDERS if o != OWN_ORDER):
        assert _errors(extractor)[order] == pytest.approx(
            results[0].rmsPx * ABSOLUTE_DISPERSION, abs=10**-ERROR_DECIMALS
        )


def test_an_own_correction_order_without_an_offset_of_its_own_has_the_pixel_fit_rms_times_the_dispersion(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    extractor = _extractor(log, tmp_path)
    results = _spy_fit_results(monkeypatch)

    # ACT
    _tune(extractor, build_orders())

    # ASSERT
    correction = extractor.skyCorrections[OWN_ORDER]
    assert correction.velocity is None
    assert correction.source == "global"
    assert _errors(extractor)[OWN_ORDER] == pytest.approx(
        results[0].rmsPx * ABSOLUTE_DISPERSION, abs=10**-ERROR_DECIMALS
    )


def test_an_own_correction_order_with_an_offset_has_that_offsets_standard_error_while_the_rest_take_the_velocity(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: A 1 px OFFSET OF ORDER 11 DOES NOT STOP THE VELOCITY FIT OF THE OTHERS
    extractor = _extractor(log, tmp_path)
    results = _spy_fit_results(monkeypatch)

    # ACT
    _tune(extractor, build_orders(offsets={OWN_ORDER: 1.0}))

    # ASSERT
    assert results[0].velocity is not None
    correction = extractor.skyCorrections[OWN_ORDER]
    assert correction.source == "own-offset"
    assert _errors(extractor)[OWN_ORDER] == pytest.approx(
        correction.offsetErrorPx * ABSOLUTE_DISPERSION, abs=10**-ERROR_DECIMALS
    )
    for order in (o for o in ORDERS if o != OWN_ORDER):
        assert _errors(extractor)[order] == pytest.approx(
            _velocity_rms_px(results[0]) * ABSOLUTE_DISPERSION, abs=10**-ERROR_DECIMALS
        )


def test_a_tilted_order_adds_the_standard_error_of_its_own_offset_to_the_velocity_fit_rms(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE SHIPPED DEFAULT BLOCK, WHICH GIVES ORDERS 15 AND UP AN OFFSET AND A SLOPE OF THEIR OWN (DY-2502)
    block = yaml.safe_load((Path(nir_sky_refit.__file__).parent.parent / "soxs_default_settings.yaml").read_text())
    shipped = block["soxs-stare"]["nir"]["sky-tuning"]
    extractor = build_extractor(log, tmp_path, sky_tuning={**shipped, "own-correction-orders": [10, 11]})
    results = _spy_fit_results(monkeypatch)

    # ACT
    _tune(extractor, build_orders(offsets={17: 1.0}))

    # ASSERT
    corrections = extractor.skyCorrections
    rmsPx = _velocity_rms_px(results[0])
    tilted = [o for o in ORDERS if o >= 15]
    assert tilted
    for order in tilted:
        assert corrections[order].velocity != corrections[13].velocity
        expectedPx = math.hypot(rmsPx, corrections[order].offsetErrorPx)
        assert _errors(extractor)[order] == pytest.approx(expectedPx * ABSOLUTE_DISPERSION, abs=10**-ERROR_DECIMALS)
        assert qc_by_name(extractor, f"SKY SHIFT O{order} SRC")["qc_value"] == "model"
        assert qc_by_name(extractor, f"SKY SHIFT O{order} ERR")["qc_comment"] == "velocity rms + offset SE"
    for order in (o for o in ORDERS if o not in tilted and o != OWN_ORDER):
        assert corrections[order].velocity == corrections[13].velocity
        assert _errors(extractor)[order] == pytest.approx(rmsPx * ABSOLUTE_DISPERSION, abs=10**-ERROR_DECIMALS)
        assert qc_by_name(extractor, f"SKY SHIFT O{order} ERR")["qc_comment"] == "velocity-fit rms"


def test_an_order_that_keeps_its_own_measured_shift_has_the_fit_rms_times_the_dispersion(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: LIKE THE REAL O10: AN own-correction ORDER WITH 3 SKY LINES, 8 px FROM THE DETECTOR SHIFT
    extractor = _extractor(log, tmp_path)
    results = _spy_fit_results(monkeypatch)

    # ACT
    _tune(extractor, build_orders(offsets={OWN_ORDER: 8.0}, lineCounts={OWN_ORDER: 3}))

    # ASSERT: NOT THE STANDARD ERROR OF ITS MEDIAN
    assert extractor.skyCorrections[OWN_ORDER].source == "own-seed"
    assert _errors(extractor)[OWN_ORDER] == pytest.approx(
        results[0].rmsPx * ABSOLUTE_DISPERSION, abs=10**-ERROR_DECIMALS
    )
    assert qc_by_name(extractor, f"SKY SHIFT O{OWN_ORDER} SRC")["qc_value"] == "measured"


def test_a_global_fit_order_with_no_correction_has_the_untuned_value(log: object, tmp_path: Path) -> None:
    # ARRANGE: THE LAST ORDER HAS NO DISPERSION, SO NO SHIFT IS APPLIED TO IT
    unsigned = ORDERS[-1]
    extractor = _extractor(log, tmp_path)
    realDispersions = extractor._signed_order_dispersions
    extractor._signed_order_dispersions = lambda df, orders: {
        o: d for o, d in realDispersions(df, orders).items() if o != unsigned
    }

    # ACT
    _tune(extractor, build_orders())

    # ASSERT
    assert qc_by_name(extractor, f"SKY SHIFT O{unsigned} SRC")["qc_value"] == "none"
    assert _errors(extractor)[unsigned] == UNTUNED_NM


def test_every_nir_order_with_a_shift_card_has_an_error_card(log: object, tmp_path: Path) -> None:
    # ARRANGE
    extractor = _extractor(log, tmp_path)

    # ACT
    _tune(extractor, build_orders(offsets=GENUINE_OFFSETS))

    # ASSERT
    shiftOrders = {int(SHIFT_CARD.match(n).group(1)) for n in extractor.qc["qc_name"] if SHIFT_CARD.match(n)}
    assert shiftOrders == set(ORDERS)
    assert set(_errors(extractor)) == shiftOrders


def test_an_error_card_is_a_per_order_header_qc_in_nm_with_a_comment_that_fits_its_card(
    log: object, tmp_path: Path
) -> None:
    # ARRANGE
    extractor = _extractor(log, tmp_path)

    # ACT
    _tune(extractor, build_orders(offsets={OFFSET_ORDER: 8.0, 13: 8.0}, lineCounts={13: 3}))

    # ASSERT: ORDERS OF BOTH FIT FORMULAS
    rows = extractor.qc.loc[extractor.qc["qc_name"].str.match(ERROR_CARD)]
    assert len(rows) == len(ORDERS)
    assert set(rows["qc_unit"]) == {"nm"}
    assert rows["to_header"].all()
    values = pd.to_numeric(rows["qc_value"])
    assert (values == values.round(ERROR_DECIMALS)).all()
    assert len(set(rows["qc_comment"])) >= 2
    for name, value, comment in zip(rows["qc_name"], rows["qc_value"], rows["qc_comment"], strict=True):
        assert fit_card_comment(f"ESO QC {name}", value, comment) == comment, name


def test_an_own_offset_order_with_no_offset_error_takes_the_fit_rms_and_logs_it_at_debug(
    log: object, tmp_path: Path
) -> None:
    # ARRANGE: AN OFFSET WITH NO ERROR CANNOT COME FROM THE FIT, SO THIS IS THE DEFENSIVE PATH
    extractor = _extractor(log, tmp_path)
    _tune(extractor, build_orders(offsets=GENUINE_OFFSETS))
    correction = replace(extractor.skyCorrections[OFFSET_ORDER], offsetErrorPx=None)

    # ACT
    error = extractor._nir_correction_error(correction, 0.2)

    # ASSERT
    assert error.valueNm == pytest.approx(0.2 * ABSOLUTE_DISPERSION)
    assert any(level == "debug" and f"order {OFFSET_ORDER}" in m and "offset" in m for level, m in log.messages)


# THE PER-ORDER FALLBACK


def test_every_order_of_a_per_order_fallback_has_the_untuned_value_as_there_is_no_fit_rms(
    log: object, tmp_path: Path
) -> None:
    # ARRANGE: ONE ORDER HAS LINES, TOO FEW FOR THE GLOBAL FIT, SO NO SKY FIT RMS PX EXISTS
    extractor = without_flexure_model(_extractor(log, tmp_path))

    # ACT
    _tune(extractor, build_orders(linesOnly=ORDERS[:1]))

    # ASSERT: THE ORDER THAT MEASURED LINES AND THE ORDERS THAT DID NOT
    assert qc_by_name(extractor, "SKY TUNING")["qc_value"] == "skylines-per-order"
    assert qc_by_name(extractor, f"SKY SHIFT O{ORDERS[0]} SRC")["qc_value"] == "measured"
    assert qc_by_name(extractor, f"SKY SHIFT O{ORDERS[1]} SRC")["qc_value"] == "none"
    assert _errors(extractor) == dict.fromkeys(ORDERS, UNTUNED_NM)


def test_a_global_fit_rejected_for_its_rms_leaves_every_order_the_untuned_value_not_the_rejected_rms(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE LIMIT IS BELOW THE RMS OF EVEN THIS SMOOTH SCENE, SO THE FIT IS REJECTED WITH AN RMS IN HAND
    monkeypatch.setattr(nir_sky_refit, "MAX_GLOBAL_RMS_PX", 1e-9)
    monkeypatch.setattr(nir_sky_velocity, "MAX_GLOBAL_RMS_PX", 1e-9)
    extractor = _extractor(log, tmp_path)
    results = _spy_fit_results(monkeypatch)

    # ACT
    _tune(extractor, build_orders())

    # ASSERT
    assert "fit rms" in results[0].fallbackReason
    assert results[0].rmsPx * ABSOLUTE_DISPERSION != UNTUNED_NM
    assert results[0].rmsPx > 0
    assert qc_by_name(extractor, "SKY TUNING")["qc_value"] == "skylines-per-order"
    assert "SKY FIT RMS PX" not in set(extractor.qc["qc_name"])
    assert _errors(extractor) == dict.fromkeys(ORDERS, UNTUNED_NM)


def test_a_velocity_fit_rejected_for_its_rms_gives_every_order_the_pixel_rule(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: ONLY THE VELOCITY FIT IS REJECTED, SO EVERY ORDER KEEPS ITS PIXEL CORRECTION
    monkeypatch.setattr(nir_sky_velocity, "MAX_GLOBAL_RMS_PX", 1e-9)
    extractor = _extractor(log, tmp_path)
    results = _spy_fit_results(monkeypatch)

    # ACT
    _tune(extractor, build_orders())

    # ASSERT
    assert "fit rms" in results[0].velocityFallbackReason
    assert all(c.velocity is None for c in extractor.skyCorrections.values())
    expected = results[0].rmsPx * ABSOLUTE_DISPERSION
    assert _errors(extractor) == {o: pytest.approx(expected, abs=10**-ERROR_DECIMALS) for o in ORDERS}


def test_the_per_order_tuning_of_the_generic_path_writes_the_same_cards(log: object, tmp_path: Path) -> None:
    # ARRANGE: THE GLOBAL FIT IS SWITCHED OFF IN THE SETTINGS
    extractor = _extractor(log, tmp_path, sky_tuning={"global-fit": False})

    # ACT
    _tune(extractor, build_orders())

    # ASSERT
    assert qc_by_name(extractor, "SKY TUNING")["qc_value"] == "skylines"
    assert _errors(extractor) == dict.fromkeys(ORDERS, UNTUNED_NM)


# TUNING SKIPPED


def test_every_nir_order_has_the_untuned_value_when_tuning_is_switched_off(log: object, tmp_path: Path) -> None:
    # ARRANGE
    extractor = without_flexure_model(_extractor(log, tmp_path))
    extractor.recipeSettings = {"tune-wavelength-to-skylines": False, "apply-flexure-model": False}

    # ACT
    _tune(extractor, build_orders())

    # ASSERT
    assert _errors(extractor) == dict.fromkeys(ORDERS, UNTUNED_NM)
    assert qc_by_name(extractor, f"SKY SHIFT O{ORDERS[0]} ERR")["qc_unit"] == "nm"


def test_a_nir_frame_with_an_attached_arc_has_the_untuned_value_for_every_order_and_one_info_line(
    log: object, tmp_path: Path
) -> None:
    # ARRANGE: THE NIR YAML HAS NO attached-arc VALUE, AS IT WAS NOT MEASURED (DY-2378)
    assert "attached-arc" not in nir_parameters()["sky-shift-uncertainty-nm"]
    extractor = _extractor(log, tmp_path)
    extractor._arc_attachment = lambda: (1.0, 1.0)

    # ACT
    _tune(extractor, build_orders())

    # ASSERT
    assert _errors(extractor) == dict.fromkeys(ORDERS, UNTUNED_NM)
    notices = [m for level, m in log.messages if level in ("info", "warning") and "attached-arc" in m]
    assert len(notices) == 1
    assert "untuned" in notices[0]
    assert not [m for level, m in log.messages if level == "warning"]


def test_a_nir_frame_with_an_attached_arc_has_spec_sye_equal_to_the_untuned_value(log: object, tmp_path: Path) -> None:
    # ARRANGE
    extractor = _extractor(log, tmp_path)
    extractor._arc_attachment = lambda: (1.0, 1.0)
    _tune(extractor, build_orders())

    # ACT
    cards = spec_sye_cards(extractor.qc, "NIR", log)

    # ASSERT
    assert [(keyword, value) for keyword, value, _ in cards] == [("SPEC_SYE", UNTUNED_NM)]


def test_a_nir_frame_with_an_attached_arc_and_no_untuned_value_has_no_error_cards_and_one_warning(
    log: object, tmp_path: Path
) -> None:
    # ARRANGE
    extractor = _extractor(log, tmp_path)
    extractor.detectorParams = {k: v for k, v in nir_parameters().items() if k != "sky-shift-uncertainty-nm"}
    extractor._arc_attachment = lambda: (1.0, 1.0)

    # ACT
    _tune(extractor, build_orders())

    # ASSERT
    assert _errors(extractor) == {}
    warnings = [message for level, message in log.messages if level == "warning"]
    assert len(warnings) == 1
    assert "untuned" in warnings[0]


def test_a_nir_arm_without_the_untuned_value_has_no_card_for_the_orders_that_need_it_and_one_warning(
    log: object, tmp_path: Path
) -> None:
    # ARRANGE
    extractor = _extractor(log, tmp_path)
    extractor.detectorParams = {k: v for k, v in nir_parameters().items() if k != "sky-shift-uncertainty-nm"}
    unsigned = ORDERS[-1]
    realDispersions = extractor._signed_order_dispersions
    extractor._signed_order_dispersions = lambda df, orders: {
        o: d for o, d in realDispersions(df, orders).items() if o != unsigned
    }

    # ACT
    _tune(extractor, build_orders())

    # ASSERT
    assert set(_errors(extractor)) == set(ORDERS) - {unsigned}
    warnings = [message for level, message in log.messages if level == "warning"]
    assert len(warnings) == 1
    assert f"orders {unsigned}" in warnings[0]


# A RECIPE WITH MORE THAN ONE EXTRACTION KEEPS THE LARGEST ERROR OF EACH ORDER


def test_a_second_nir_extraction_keeps_the_larger_error_of_each_order_in_one_row(log: object, tmp_path: Path) -> None:
    # ARRANGE: THE FIRST EXTRACTION IS TUNED (SMALL ERRORS), THE SECOND IS NOT (THE UNTUNED VALUE)
    extractor = without_flexure_model(_extractor(log, tmp_path))
    _tune(extractor, build_orders())
    extractor.recipeSettings = {"tune-wavelength-to-skylines": False, "apply-flexure-model": False}

    # ACT
    _tune(extractor, build_orders())

    # ASSERT
    assert _errors(extractor) == dict.fromkeys(ORDERS, UNTUNED_NM)
    assert len(extractor.qc.loc[extractor.qc["qc_name"].str.match(ERROR_CARD)]) == len(ORDERS)


def test_a_second_nir_extraction_with_a_smaller_error_does_not_lower_it(log: object, tmp_path: Path) -> None:
    # ARRANGE
    extractor = without_flexure_model(_extractor(log, tmp_path))
    extractor.recipeSettings = {"tune-wavelength-to-skylines": False, "apply-flexure-model": False}
    _tune(extractor, build_orders())
    extractor.recipeSettings = {"apply-flexure-model": False}

    # ACT
    _tune(extractor, build_orders())

    # ASSERT
    assert _errors(extractor) == dict.fromkeys(ORDERS, UNTUNED_NM)


# OTHER INSTRUMENTS


def test_x_shooter_nir_writes_no_error_cards(log: object, tmp_path: Path) -> None:
    # ARRANGE
    extractor = _extractor(log, tmp_path, inst="xsh", sky_tuning={"global-fit": False})

    # ACT
    _tune(extractor, build_orders())

    # ASSERT
    assert _errors(extractor) == {}
    assert qc_by_name(extractor, f"SKY SHIFT O{ORDERS[0]} SRC")["qc_value"] == "measured"


def test_x_shooter_nir_writes_no_error_cards_from_the_global_fit(log: object, tmp_path: Path) -> None:
    # ARRANGE: X-SHOOTER HAS NO SKY-SHIFT ERROR FORMULAS AND NO `untuned` VALUE (DY-2682)
    extractor = _extractor(log, tmp_path, inst="xsh")

    # ACT
    _tune(extractor, build_orders())

    # ASSERT
    assert qc_by_name(extractor, "SKY TUNING")["qc_value"] == "skylines-global"
    assert _errors(extractor) == {}
    assert not [m for level, m in log.messages if level == "warning" and "sky-shift-uncertainty-nm" in m]


# SPEC_SYE


def test_a_nir_merged_spectrum_header_has_spec_sye_equal_to_the_largest_order_error(
    log: object, tmp_path: Path
) -> None:
    # ARRANGE
    extractor = _extractor(log, tmp_path)
    extractor.kw = {**KEYWORDS, "SLIT_NIR": "ESO INS OPTI5 NAME"}.__getitem__
    extractor.notFlattened = False
    extractor.onTargetFrames = None
    extractor.settings = {"instrument": "soxs"}
    _tune(extractor, build_orders(offsets=GENUINE_OFFSETS))

    # ACT
    header = extractor._merged_spectrum_header(fits.Header())

    # ASSERT: THE own-offset ORDER HAS THE LARGEST ERROR, THE STANDARD ERROR OF ITS OFFSET
    errors = _errors(extractor)
    assert header["SPEC_SYE"] == pytest.approx(max(errors.values()))
    assert extractor.skyCorrections[OFFSET_ORDER].source == "own-offset"
    assert max(errors, key=errors.get) == OFFSET_ORDER
    assert not [m for level, m in log.messages if level == "warning" and "SPEC_SYE" in m]


def test_spec_sye_of_a_nir_arm_with_the_untuned_value_for_every_order_is_that_value(
    log: object, tmp_path: Path
) -> None:
    # ARRANGE
    extractor = without_flexure_model(_extractor(log, tmp_path))
    extractor.recipeSettings = {"tune-wavelength-to-skylines": False, "apply-flexure-model": False}
    _tune(extractor, build_orders())

    # ACT
    cards = spec_sye_cards(extractor.qc, "NIR", log)

    # ASSERT
    assert [(keyword, value) for keyword, value, _ in cards] == [("SPEC_SYE", UNTUNED_NM)]


def test_an_order_12_offset_keeps_order_12_out_of_the_velocity_fit_by_default(
    log: object, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE DEFAULT own-correction-orders (DY-2498) NAMES ORDER 12, SO ITS 8 px OFFSET IS ITS OWN
    extractor = build_extractor(log, tmp_path)
    results = _spy_fit_results(monkeypatch)

    # ACT
    _tune(extractor, build_orders(offsets=GENUINE_OFFSETS))

    # ASSERT: THE VELOCITY FIT DOES NOT FALL BACK, AND ORDER 12 HAS THE STANDARD ERROR OF ITS OFFSET
    assert results[0].velocityFallbackReason is None
    correction = extractor.skyCorrections[OFFSET_ORDER]
    assert correction.velocity is None
    assert correction.source == "own-offset"
    assert _errors(extractor)[OFFSET_ORDER] == pytest.approx(
        correction.offsetErrorPx * ABSOLUTE_DISPERSION, abs=10**-ERROR_DECIMALS
    )
