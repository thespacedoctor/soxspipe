"""Contracts for the ``SKY FLEX PRED PX`` and ``SKY FLEX RESID PX`` QC cards of the Horne extraction (DY-2486).

The cards compare the sky-measured shift with the rotator-flexure model's prediction. They are informational: they
change no wavelength and have no acceptable range.
"""

from __future__ import annotations

from types import SimpleNamespace

import pandas as pd
import pytest
from astropy.io import fits

from soxspipe.commonutils.horne_extraction import (
    SHIFT_SOURCE_MEASURED,
    SHIFT_SOURCE_MODEL,
    SHIFT_SOURCE_NONE,
    horne_extraction,
    shift_source,
)
from soxspipe.commonutils.phase3 import add_qc_to_header
from tests.unit._horne_nir_scene import build_extractor as build_nir_extractor
from tests.unit._horne_nir_scene import build_orders as build_nir_orders
from tests.unit._horne_nir_scene import true_shift_px
from tests.unit._horne_vis_scene import KEYWORDS, build_extractor, build_sky_scene, qc_by_name, vis_parameters

pytestmark = pytest.mark.unit

PRED = "SKY FLEX PRED PX"
RESID = "SKY FLEX RESID PX"
# HAND VALUES AT ABSROT 90 deg: VIS i F = 0.55 - 1.446 = -0.896 px, NIR F = -3.17 + 2.09 = -1.08 px
VIS_I_PRED_AT_90 = -0.896
NIR_PRED_AT_90 = -1.08
# VIS i AT -182.755815 deg: F = 0.55 - 1.115 cos + (-1.446) sin = 1.594 px, SO F(90) - F(arc) = -0.896 - 1.594
VIS_I_NIGHT_ARC_DEG = -182.755815
VIS_I_PRED_AGAINST_NIGHT_ARC = -2.490
# THE NIR SCENE'S SKY LINES MOVE -3.0 px AT ITS MIDDLE ORDER AND THE SLOPE IS SYMMETRIC ABOUT IT
NIR_SCENE_SHIFT_PX = -3.0
SHIFT_TOLERANCE_PX = 0.15


def _header(absrot: float | None = 90.0) -> fits.Header:
    header = fits.Header()
    if absrot is not None:
        header[KEYWORDS["ABSROT"]] = absrot
        header[KEYWORDS["PAR_ANG_START"]] = -85.867
    return header


def _vis_extractor(log: object, tmp_path: object, absrot: float | None = 90.0, **kwargs: object) -> horne_extraction:
    extractor = build_extractor(log, tmp_path, dict(_header(absrot)), **kwargs)
    # A DAYTIME ARC: THE DISPERSION MAP'S PRIMARY HEADER HAS NO ABSROT
    extractor._dispersion_map_header = lambda: fits.Header()
    return extractor


def _nir_extractor(log: object, tmp_path: object, absrot: float | None = 90.0, **kwargs: object) -> horne_extraction:
    extractor = build_nir_extractor(log, tmp_path, **kwargs)
    extractor.skySubtractedFrame = SimpleNamespace(header=_header(absrot))
    extractor._dispersion_map_header = lambda: fits.Header({"ESO QC Y RES MEDIAN": 0.2})
    return extractor


def _names(extractor: horne_extraction) -> list[str]:
    return list(extractor.qc["qc_name"]) if "qc_name" in extractor.qc.columns else []


def _value(extractor: horne_extraction, name: str) -> float:
    return float(qc_by_name(extractor, name)["qc_value"])


def _messages(log: object, level: str) -> list[str]:
    return [message for kind, message in log.messages if kind == level and "flexure" in message]


def test_vis_frame_records_the_prediction_of_order_i_and_the_residual(log, tmp_path) -> None:
    # ARRANGE
    extractor = _vis_extractor(log, tmp_path)

    # ACT
    extractor._tune_or_skip(build_sky_scene(), "VIS")

    # ASSERT
    measuredPx = _value(extractor, "SKY SHIFT O4 PX")
    assert _value(extractor, PRED) == pytest.approx(VIS_I_PRED_AT_90, abs=1e-3)
    assert _value(extractor, RESID) == pytest.approx(measuredPx - VIS_I_PRED_AT_90, abs=2e-3)


def test_vis_frame_against_a_night_arc_predicts_the_differential_shift(log, tmp_path) -> None:
    # ARRANGE
    extractor = _vis_extractor(log, tmp_path)
    arcHeader = _header(VIS_I_NIGHT_ARC_DEG)
    extractor._dispersion_map_header = lambda: arcHeader

    # ACT
    extractor._tune_or_skip(build_sky_scene(), "VIS")

    # ASSERT
    assert _value(extractor, PRED) == pytest.approx(VIS_I_PRED_AGAINST_NIGHT_ARC, abs=1e-3)


def test_cards_carry_the_px_unit_and_reach_the_header(log, tmp_path) -> None:
    # ARRANGE
    extractor = _vis_extractor(log, tmp_path)
    extractor._tune_or_skip(build_sky_scene(), "VIS")

    # ACT
    header = add_qc_to_header(fits.Header(), extractor.qc)

    # ASSERT
    assert "ESO QC SKY FLEX PRED PX" in header
    assert "ESO QC SKY FLEX RESID PX" in header
    assert set(extractor.qc.loc[extractor.qc["qc_name"].isin([PRED, RESID]), "qc_unit"]) == {"px"}


def test_frame_without_a_usable_absrot_gets_no_cards_and_one_info_line(log, tmp_path) -> None:
    # ARRANGE
    extractor = _vis_extractor(log, tmp_path, absrot=None)

    # ACT
    extractor._tune_or_skip(build_sky_scene(), "VIS")

    # ASSERT
    assert PRED not in _names(extractor)
    assert RESID not in _names(extractor)
    assert "SKY SHIFT O4 PX" in _names(extractor)
    infoLines = _messages(log, "info")
    assert len(infoLines) == 1
    assert "ABSROT" in infoLines[0]


def test_vis_frame_whose_i_shift_was_not_measured_gets_the_prediction_only(log, tmp_path) -> None:
    # ARRANGE: NO SKY LINES IN i, SO ITS SHIFT IS NOT MEASURED (SRC none)
    extractor = _vis_extractor(log, tmp_path)

    # ACT
    extractor._tune_or_skip(build_sky_scene(iHeight=0.0), "VIS")

    # ASSERT
    assert _value(extractor, PRED) == pytest.approx(VIS_I_PRED_AT_90, abs=1e-3)
    assert RESID not in _names(extractor)


def test_switching_the_model_off_records_no_cards(log, tmp_path) -> None:
    # ARRANGE
    extractor = _vis_extractor(log, tmp_path)
    extractor.recipeSettings = {"apply-flexure-model": False}

    # ACT
    extractor._tune_or_skip(build_sky_scene(), "VIS")

    # ASSERT
    assert PRED not in _names(extractor)
    assert RESID not in _names(extractor)
    assert "SKY SHIFT O4 PX" in _names(extractor)


def test_arm_without_a_model_records_no_cards(log, tmp_path) -> None:
    # ARRANGE: AN X-SHOOTER-LIKE ARM, WITH NO rotator-flexure-model BLOCK
    parameters = {key: value for key, value in vis_parameters().items() if key != "rotator-flexure-model"}
    extractor = _vis_extractor(log, tmp_path, detectorParams=parameters)

    # ACT
    extractor._tune_or_skip(build_sky_scene(), "VIS")

    # ASSERT
    assert PRED not in _names(extractor)
    assert _messages(log, "info") == []


def test_residual_above_2_px_logs_a_warning_and_still_records_the_cards(log, tmp_path) -> None:
    # ARRANGE: A CURVE 3 px BELOW THE MEASURED SHIFT AT EVERY ANGLE
    parameters = vis_parameters()
    parameters["rotator-flexure-model"]["orders"][4] = {"c": -3.0, "cos": 0.0, "sin": 0.0, "rms_px": 0.56}
    extractor = _vis_extractor(log, tmp_path, detectorParams=parameters)

    # ACT
    extractor._tune_or_skip(build_sky_scene(), "VIS")

    # ASSERT
    assert _value(extractor, RESID) > 2.0
    assert len(_messages(log, "warning")) == 1


def test_residual_within_2_px_logs_no_warning(log, tmp_path) -> None:
    # ARRANGE
    extractor = _vis_extractor(log, tmp_path)

    # ACT
    extractor._tune_or_skip(build_sky_scene(), "VIS")

    # ASSERT
    assert _messages(log, "warning") == []


def test_card_never_changes_the_applied_shifts(log, tmp_path) -> None:
    # ARRANGE
    (tmp_path / "on").mkdir()
    (tmp_path / "off").mkdir()
    switchedOn = _vis_extractor(log, tmp_path / "on")
    switchedOff = _vis_extractor(log, tmp_path / "off")
    switchedOff.recipeSettings = {"apply-flexure-model": False}
    scene = build_sky_scene()

    # ACT
    withCards = switchedOn._tune_or_skip(scene.copy(), "VIS")
    withoutCards = switchedOff._tune_or_skip(scene.copy(), "VIS")

    # ASSERT
    pd.testing.assert_frame_equal(withCards, withoutCards)


def test_nir_global_fit_records_the_arm_wide_prediction_and_the_median_residual(log, tmp_path) -> None:
    # ARRANGE
    extractor = _nir_extractor(log, tmp_path)

    # ACT
    extractor._tune_or_skip(build_nir_orders(), "NIR")

    # ASSERT
    assert _value(extractor, PRED) == pytest.approx(NIR_PRED_AT_90, abs=1e-3)
    assert _value(extractor, RESID) == pytest.approx(NIR_SCENE_SHIFT_PX - NIR_PRED_AT_90, abs=SHIFT_TOLERANCE_PX)


def test_nir_per_order_fallback_records_the_same_cards(log, tmp_path) -> None:
    # ARRANGE
    extractor = _nir_extractor(log, tmp_path, sky_tuning={"global-fit": False})

    # ACT
    extractor._tune_or_skip(build_nir_orders(), "NIR")

    # ASSERT
    assert _value(extractor, PRED) == pytest.approx(NIR_PRED_AT_90, abs=1e-3)
    assert _value(extractor, RESID) == pytest.approx(NIR_SCENE_SHIFT_PX - NIR_PRED_AT_90, abs=SHIFT_TOLERANCE_PX)


def test_nir_median_is_weighted_by_the_lines_of_each_order(log, tmp_path) -> None:
    # ARRANGE: FIVE ORDERS WITH ONE LINE EACH SIT 3 px FROM THE THREE ORDERS WITH TEN LINES EACH. AN UNWEIGHTED
    # MEDIAN OF THE EIGHT SHIFTS FOLLOWS THE FIVE, THE LINE-COUNT-WEIGHTED ONE FOLLOWS THE THIRTY LINES
    extractor = _nir_extractor(log, tmp_path, sky_tuning={"global-fit": False})
    sparseOrders = range(11, 16)
    scene = build_nir_orders(offsets=dict.fromkeys(sparseOrders, 3.0), lineCounts=dict.fromkeys(sparseOrders, 1))

    # ACT
    extractor._tune_or_skip(scene, "NIR")

    # ASSERT: THE MIDDLE ORDER OF THE THREE LINE-RICH ORDERS (16, 17, 18)
    assert _value(extractor, RESID) == pytest.approx(true_shift_px(17) - NIR_PRED_AT_90, abs=SHIFT_TOLERANCE_PX)


def test_nod_extracting_twice_leaves_one_row_of_each_card(log, tmp_path) -> None:
    # ARRANGE
    extractor = _nir_extractor(log, tmp_path)

    # ACT
    extractor._tune_or_skip(build_nir_orders(), "NIR")
    extractor._tune_or_skip(build_nir_orders(), "NIR")

    # ASSERT
    assert _names(extractor).count(PRED) == 1
    assert _names(extractor).count(RESID) == 1


def test_attached_arc_skip_records_the_prediction_only(log, tmp_path) -> None:
    # ARRANGE
    extractor = _vis_extractor(log, tmp_path)
    extractor._arc_attachment = lambda: (1.0, 1.0)

    # ACT
    extractor._tune_or_skip(build_sky_scene(), "VIS")

    # ASSERT
    assert _value(extractor, PRED) == pytest.approx(VIS_I_PRED_AT_90, abs=1e-3)
    assert RESID not in _names(extractor)


def test_frame_with_a_boolean_qc_table_records_no_cards(log, tmp_path) -> None:
    # ARRANGE: A RECIPE RUN WITH NO QC TABLE
    extractor = _vis_extractor(log, tmp_path)
    extractor.qc = False

    # ACT
    extractor._record_flexure_qcs("VIS", [])

    # ASSERT
    assert extractor.qc is False


def test_later_extraction_without_a_check_drops_the_earlier_cards(log, tmp_path) -> None:
    # ARRANGE: THE FIRST EXTRACTION OF A NOD HAS AN ANGLE AND THE SECOND HAS NONE
    extractor = _nir_extractor(log, tmp_path)
    extractor._tune_or_skip(build_nir_orders(), "NIR")
    assert PRED in _names(extractor)
    extractor.skySubtractedFrame = SimpleNamespace(header=_header(None))

    # ACT
    extractor._tune_or_skip(build_nir_orders(), "NIR")

    # ASSERT
    assert PRED not in _names(extractor)
    assert RESID not in _names(extractor)
    assert "SKY SHIFT O11" in _names(extractor)


def test_only_orders_with_a_measured_source_count_towards_the_per_order_median() -> None:
    # ARRANGE: ORDER 12 IS MODELLED AND ORDER 13 HAS NO SHIFT. ONLY ORDERS 10 AND 11 ARE SKY-MEASURED
    sources = {
        10: shift_source(SHIFT_SOURCE_MEASURED, ""),
        11: shift_source(SHIFT_SOURCE_MEASURED, ""),
        12: shift_source(SHIFT_SOURCE_MODEL, ""),
        13: shift_source(SHIFT_SOURCE_NONE, ""),
    }
    shiftsNm = dict.fromkeys(sources, -0.1)
    dispersions = dict.fromkeys(sources, -0.05)
    orderStats = {o: {"nLines": 10 * (o - 9)} for o in sources}

    # ACT
    samples = horne_extraction._measured_flexure_samples(
        "NIR", list(sources), shiftsNm, sources, orderStats, dispersions
    )

    # ASSERT
    assert [sample.nLines for sample in samples] == [10, 20]
