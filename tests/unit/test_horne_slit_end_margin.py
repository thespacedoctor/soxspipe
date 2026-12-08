"""A flux standard whose object comes within a margin of a usable slit end fails (DY-2509).

The slit image moves along the slit with the rotator, so the slit ends of the rotator-0 flat and 2D map can sit under
the object of a night frame. The margin (arcsec) is converted to rows of the rectified order with that order's own slit
scale, and an object that holds half its peak anywhere between the usable slit end and the margin is flagged.
"""

from __future__ import annotations

import importlib

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.horne_extraction import (
    SLIT_END_MARGIN_SETTING,
    _near_slit_end_columns,
    _unsupported_pixel_mask,
    extract_single_order,
    horne_extraction,
    read_slit_end_margin_arcsec,
)
from tests.unit.test_horne_extraction_helpers import _configure_synthetic_orchestration

pytestmark = pytest.mark.unit

ROWS = 15
COLUMNS = 24
# ROWS 0 TO 2 ARE OFF THE ORDER, SO THE USABLE SLIT END IS 3 ROWS FROM THE TOP OF THE WINDOW
OFF_ORDER_ROWS = 3
OBJECT_SIGMA_ROWS = 1.5
MARGIN_ROWS = 4.0
# THE MARGIN POINT IS AT 3 + 4 = 7 ROWS FROM THE TOP. THE OBJECT HOLDS HALF ITS PEAK OUT TO 1.77 ROWS FROM ITS CENTRE
JUST_INSIDE_CENTRE_ROW = 8
JUST_OUTSIDE_CENTRE_ROW = 9


def _window(centreRow: int, flipRows: bool = False) -> dict[str, np.ndarray]:
    """A rectified order window: a Gaussian object on row ``centreRow`` and the top rows off the order."""
    rowCentres = np.arange(ROWS)[:, np.newaxis] + 0.5
    shape = np.exp(-0.5 * ((rowCentres - (centreRow + 0.5)) / OBJECT_SIGMA_ROWS) ** 2)
    flux = shape * (1000.0 + 5.0 * np.arange(COLUMNS))[np.newaxis, :]
    mask = np.zeros((ROWS, COLUMNS), dtype=bool)
    flux[:OFF_ORDER_ROWS, :] = np.nan
    mask[:OFF_ORDER_ROWS, :] = True
    if flipRows:
        flux, mask = flux[::-1].copy(), mask[::-1].copy()
    return {"fluxRaw": flux, "mask": mask}


def _near(images: dict[str, np.ndarray], marginRows: float = MARGIN_ROWS) -> np.ndarray:
    unsupported = _unsupported_pixel_mask(images["fluxRaw"], images["mask"])
    return _near_slit_end_columns(images["fluxRaw"], images["mask"], unsupported, marginRows)


@pytest.mark.parametrize("flipRows", [False, True], ids=["top-end", "bottom-end"])
def test_an_object_just_inside_the_margin_of_the_slit_end_is_flagged(flipRows: bool) -> None:
    near = _near(_window(JUST_INSIDE_CENTRE_ROW, flipRows))

    assert near.shape == (COLUMNS,)
    assert near.all()


@pytest.mark.parametrize("flipRows", [False, True], ids=["top-end", "bottom-end"])
def test_an_object_just_outside_the_margin_of_the_slit_end_is_not_flagged(flipRows: bool) -> None:
    near = _near(_window(JUST_OUTSIDE_CENTRE_ROW, flipRows))

    assert not near.any()


def test_an_object_between_the_slit_end_and_the_margin_is_flagged() -> None:
    # THE FLUX AT THE MARGIN POINT ITSELF IS LOW, BUT THE OBJECT IS CLOSER TO THE END THAN THE MARGIN
    near = _near(_window(centreRow=4))

    assert near.all()


def test_a_window_with_no_slit_end_is_not_flagged() -> None:
    images = _window(JUST_INSIDE_CENTRE_ROW)
    images["fluxRaw"][:OFF_ORDER_ROWS, :] = 1.0
    images["mask"][:OFF_ORDER_ROWS, :] = False

    assert not _near(images).any()


def test_a_wider_margin_flags_an_object_a_narrower_margin_passes() -> None:
    images = _window(JUST_OUTSIDE_CENTRE_ROW)

    assert not _near(images, marginRows=MARGIN_ROWS).any()
    assert _near(images, marginRows=MARGIN_ROWS + 1.5).all()


def test_the_margin_uses_the_flux_between_the_rows_it_falls_in() -> None:
    # THE HALF-PEAK POINT OF THE OBJECT IS 1.77 ROWS FROM ITS CENTRE AT ROW CENTRE 9.5, SO IT REACHES COORDINATE 7.73
    images = _window(JUST_OUTSIDE_CENTRE_ROW)

    assert not _near(images, marginRows=4.5).any()
    assert _near(images, marginRows=4.9).all()


def test_a_column_with_no_usable_flux_is_not_flagged() -> None:
    images = _window(JUST_INSIDE_CENTRE_ROW)
    images["fluxRaw"][:, 5] = np.nan
    images["mask"][:, 5] = True

    near = _near(images)

    assert not near[5]
    assert np.delete(near, 5).all()


def _order_inputs(centreRow: int) -> tuple[pd.DataFrame, dict[str, np.ndarray]]:
    images = _window(centreRow)
    images["bpMask"] = np.zeros((ROWS, COLUMNS), dtype=int)
    images["variance"] = np.ones((ROWS, COLUMNS))
    images["wavelength"] = np.tile(600.0 - 0.1 * np.arange(COLUMNS), (ROWS, 1))
    return pd.DataFrame({"order": [10] * COLUMNS}), images


def _extract(log: object, centreRow: int, rowArcsec: float, marginArcsec: float | None) -> pd.DataFrame:
    slices, images = _order_inputs(centreRow)
    result = extract_single_order(
        (slices, images, rowArcsec),
        log,
        slitHalfLength=ROWS / 2,
        clippingSigma=3.0,
        clippingIterationLimit=5,
        axisA="y",
        axisB="x",
        hornePolyOrder=0,
        slitEndMarginArcsec=marginArcsec,
    ).extractions
    assert result is not None
    return result


def test_the_margin_in_arcsec_becomes_rows_with_the_slit_scale_of_the_rectified_order(log: object) -> None:
    # 1.2 ARCSEC AT 0.3 ARCSEC PER ROW IS THE 4 ROWS OF THE TESTS ABOVE. AT 0.6 ARCSEC PER ROW IT IS 2 ROWS
    fineScale = _extract(log, JUST_INSIDE_CENTRE_ROW, rowArcsec=0.3, marginArcsec=1.2)
    coarseScale = _extract(log, JUST_INSIDE_CENTRE_ROW, rowArcsec=0.6, marginArcsec=1.2)

    assert fineScale["nearSlitEdge"].all()
    assert not coarseScale["nearSlitEdge"].any()


def test_an_extraction_with_no_margin_adds_no_near_slit_edge_column(log: object) -> None:
    result = _extract(log, JUST_INSIDE_CENTRE_ROW, rowArcsec=0.3, marginArcsec=None)

    assert "nearSlitEdge" not in result.columns


def test_a_margin_does_not_change_the_slit_edge_spill_flag(log: object) -> None:
    withMargin = _extract(log, JUST_INSIDE_CENTRE_ROW, rowArcsec=0.3, marginArcsec=1.2)
    withoutMargin = _extract(log, JUST_INSIDE_CENTRE_ROW, rowArcsec=0.3, marginArcsec=None)

    assert withMargin["slitEdgeTruncated"].tolist() == withoutMargin["slitEdgeTruncated"].tolist()
    assert withMargin.drop(columns=["nearSlitEdge"]).equals(withoutMargin)


@pytest.mark.parametrize(
    ("settings", "expected"),
    [
        ({}, None),
        ({SLIT_END_MARGIN_SETTING: None}, None),
        ({SLIT_END_MARGIN_SETTING: 1.2}, 1.2),
        ({SLIT_END_MARGIN_SETTING: 2}, 2.0),
    ],
    ids=["absent", "null", "float", "int"],
)
def test_the_margin_setting_is_read_and_null_or_absent_switches_it_off(
    settings: dict[str, object], expected: float | None
) -> None:
    assert read_slit_end_margin_arcsec(settings) == expected


@pytest.mark.parametrize("value", [0, -1.2, float("nan"), float("inf"), "1.2", True])
def test_a_margin_that_is_not_a_positive_finite_number_is_refused_naming_the_setting(value: object) -> None:
    with pytest.raises(ValueError, match=SLIT_END_MARGIN_SETTING):
        read_slit_end_margin_arcsec({SLIT_END_MARGIN_SETTING: value})


def _near_extraction(order: int, nearFraction: float, columns: int = 10, wlStart: float = 500.0) -> pd.DataFrame:
    nearCount = round(nearFraction * columns)
    return pd.DataFrame(
        {
            "order": [order] * columns,
            "wavelengthMean": wlStart + np.arange(columns, dtype=float),
            "nearSlitEdge": [True] * nearCount + [False] * (columns - nearCount),
        }
    )


def _margin_extractor(log: object, marginArcsec: float | None = 1.2, notFlattened: str = "") -> horne_extraction:
    extractor = object.__new__(horne_extraction)
    extractor.log = log
    extractor.notFlattened = notFlattened
    extractor.qc = pd.DataFrame()
    extractor.recipeName = "soxs-stare-std"
    extractor.dateObs = "2024-01-02T03:04:05"
    extractor.arm = "VIS"
    extractor.slitEndMarginArcsec = marginArcsec
    return extractor


def test_near_slit_edge_summary_records_the_orders_logs_one_error_and_adds_the_qc_row(log: object) -> None:
    extractor = _margin_extractor(log)
    extractions = [
        _near_extraction(1, 0.9, wlStart=538.0),
        _near_extraction(3, 0.2, wlStart=600.0),
        _near_extraction(4, 1.0, wlStart=671.0),
    ]

    cleaned = extractor._summarise_near_slit_edge(extractions)

    assert [o[0] for o in extractor.nearSlitEdgeOrders] == [1, 4]
    assert len(cleaned) == len(extractions)
    assert all("nearSlitEdge" not in e.columns for e in cleaned)
    errors = [message for level, message in log.messages if level == "error"]
    assert len(errors) == 1
    assert "order(s) 1 (r, 538.0-547.0 nm, 90% of slices), 4 (i, 671.0-680.0 nm, 100% of slices)" in errors[0]
    assert "1.2 arcsec" in errors[0]
    assert "moves with the rotator" in errors[0]
    assert SLIT_END_MARGIN_SETTING in errors[0]
    row = extractor.qc.iloc[0]
    assert (row["qc_name"], row["qc_value"]) == ("N ORDERS NEAR SLIT EDGE", 2)


def test_near_slit_edge_summary_reports_a_clean_extraction_with_a_zero_count_and_no_error(log: object) -> None:
    extractor = _margin_extractor(log)

    extractor._summarise_near_slit_edge([_near_extraction(1, 0.2), _near_extraction(3, 0.0)])

    assert extractor.nearSlitEdgeOrders == []
    assert [level for level, _ in log.messages if level == "error"] == []
    assert extractor.qc["qc_value"].tolist() == [0]


def test_near_slit_edge_summary_with_no_margin_adds_no_qc_and_changes_nothing(log: object) -> None:
    extractor = _margin_extractor(log, marginArcsec=None)
    extractions = [pd.DataFrame({"order": [1] * 3, "wavelengthMean": [500.0, 501.0, 502.0]})]

    cleaned = extractor._summarise_near_slit_edge(extractions)

    assert cleaned == extractions
    assert extractor.nearSlitEdgeOrders == []
    assert extractor.qc.empty
    assert log.messages == []


def test_near_slit_edge_summary_stays_silent_for_the_unflattened_re_extraction(log: object) -> None:
    extractor = _margin_extractor(log, notFlattened="_NOTFLAT")

    extractor._summarise_near_slit_edge([_near_extraction(1, 1.0)])

    assert [o[0] for o in extractor.nearSlitEdgeOrders] == [1]
    assert [level for level, _ in log.messages if level == "error"] == []
    assert extractor.qc.empty


def test_extract_hands_each_order_its_slit_scale_and_the_margin_and_records_the_orders_near_the_slit_end(
    log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    extractor, extraction, captured = _configure_synthetic_orchestration(log, monkeypatch, products=False)
    extractor.slitEndMarginArcsec = 1.2
    extraction["nearSlitEdge"] = True
    transformerClass = importlib.import_module("soxspipe.commonutils.image_transformer").image_transformer
    monkeypatch.setattr(transformerClass, "get_order_row_arcsec", lambda self: [0.28], raising=False)
    monkeypatch.setattr(transformerClass, "uniqueOrders", [10], raising=False)
    monkeypatch.setattr(transformerClass, "orderSlitCentreFallback", [False], raising=False)

    # ACT
    qc, _, _, _, _ = extractor.extract()

    # ASSERT
    multiprocessKwargs = captured["multiprocessKwargs"]
    assert multiprocessKwargs["slitEndMarginArcsec"] == 1.2
    assert [item[2] for item in multiprocessKwargs["inputArray"]] == [0.28]
    assert extractor.nearSlitEdgeOrders == [(10, 500.0, 502.0, 1.0)]
    assert qc.loc[qc["qc_name"] == "N ORDERS NEAR SLIT EDGE", "qc_value"].tolist() == [1]
    assert "nearSlitEdge" not in captured["extractions"][0].columns


def test_extract_without_a_margin_asks_for_no_slit_scale_and_adds_no_near_slit_edge_qc(
    log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE
    extractor, _, captured = _configure_synthetic_orchestration(log, monkeypatch, products=False)

    # ACT
    qc, _, _, _, _ = extractor.extract()

    # ASSERT
    multiprocessKwargs = captured["multiprocessKwargs"]
    assert multiprocessKwargs["slitEndMarginArcsec"] is None
    assert [item[2] for item in multiprocessKwargs["inputArray"]] == [None]
    assert "N ORDERS NEAR SLIT EDGE" not in qc["qc_name"].tolist()
    assert extractor.nearSlitEdgeOrders == []


def test_near_slit_edge_summary_leaves_a_missing_qc_table_alone(log: object) -> None:
    extractor = _margin_extractor(log)
    extractor.qc = False

    extractor._summarise_near_slit_edge([_near_extraction(1, 1.0)])

    assert extractor.qc is False
    assert len([level for level, _ in log.messages if level == "error"]) == 1


def test_a_boxcar_extraction_with_a_margin_flags_no_slice_as_near_the_slit_end(log: object) -> None:
    # ARRANGE: NO OBJECT TRACE, SO THE ORDER IS A BOXCAR AT THE SLIT CENTRE AND THERE IS NO OBJECT TO KEEP FROM THE END
    slices = pd.DataFrame({"order": [10] * 5})
    images = {
        "bpMask": np.zeros((2, 5), dtype=bool),
        "fluxRaw": np.array([[1.0, 2.0, 3.0, 4.0, 5.0], [1.0, 2.0, 3.0, 4.0, 5.0]]),
        "variance": np.ones((2, 5)),
        "wavelength": np.array([[504.0, 503.0, 502.0, 501.0, 500.0], [504.0, 503.0, 502.0, 501.0, 500.0]]),
    }

    # ACT
    result = extract_single_order(
        (slices, images, 0.3),
        log,
        slitHalfLength=1,
        clippingSigma=3.0,
        clippingIterationLimit=2,
        axisA="y",
        axisB="x",
        hornePolyOrder=0,
        boxcarOnly=True,
        slitEndMarginArcsec=1.2,
    ).extractions

    # ASSERT
    assert result is not None
    assert result["nearSlitEdge"].tolist() == [False, False, False]


def _extract_with_window(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    slitHalfLength: float,
    rowArcsec: float,
    margin: float | None,
    fallbackFlags: tuple[bool, ...] = (False,),
) -> list[str]:
    """Run ``extract()`` on the synthetic scene with the given window and return its warnings."""
    extractor, extraction, _ = _configure_synthetic_orchestration(log, monkeypatch, products=False)
    extractor.slitEndMarginArcsec = margin
    extractor.slitHalfLength = slitHalfLength
    if margin is not None:
        extraction["nearSlitEdge"] = False
    transformerClass = importlib.import_module("soxspipe.commonutils.image_transformer").image_transformer
    monkeypatch.setattr(transformerClass, "get_order_row_arcsec", lambda self: [rowArcsec], raising=False)
    monkeypatch.setattr(transformerClass, "uniqueOrders", [13], raising=False)
    monkeypatch.setattr(transformerClass, "orderSlitCentreFallback", list(fallbackFlags), raising=False)
    extractor.extract()
    return [message for level, message in log.messages if level == "warning"]


def test_extract_warns_when_the_window_is_narrower_than_the_slit_end_margin(
    log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: A 5.5 ROW HALF-WINDOW OF 0.2 ARCSEC ROWS REACHES 1.1 ARCSEC, SHORT OF THE 1.2 ARCSEC MARGIN

    # ACT
    warnings = _extract_with_window(log, monkeypatch, slitHalfLength=5.5, rowArcsec=0.2, margin=1.2)

    # ASSERT
    assert len(warnings) == 1
    for expected in ("13 (1.10 arcsec)", "1.2 arcsec", SLIT_END_MARGIN_SETTING, "horne-extraction-slit-length"):
        assert expected in warnings[0]


def test_extract_stays_silent_when_the_window_reaches_past_the_slit_end_margin(
    log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    warnings = _extract_with_window(log, monkeypatch, slitHalfLength=5.5, rowArcsec=0.273, margin=1.2)

    assert warnings == []


def test_extract_stays_silent_about_the_window_when_it_keeps_no_margin(
    log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    warnings = _extract_with_window(log, monkeypatch, slitHalfLength=1.0, rowArcsec=0.2, margin=None)

    assert warnings == []


def test_extract_warns_that_an_order_on_the_fallback_slit_centre_cannot_be_checked(
    log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: THE WINDOW OF A FALLBACK ORDER IS CENTRED ON THE GLOBAL SLIT CENTRE, NOT ON THE OBJECT

    # ACT
    warnings = _extract_with_window(log, monkeypatch, 5.5, 0.273, 1.2, fallbackFlags=(True,))

    # ASSERT
    assert len(warnings) == 1
    assert "Order(s) 13 use" in warnings[0]
    assert "fallback" in warnings[0]
    assert SLIT_END_MARGIN_SETTING in warnings[0]


def test_the_window_check_names_only_the_narrow_order_and_the_fallback_order_when_both_warnings_fire(
    log: object,
) -> None:
    # ARRANGE: ORDER 13 HAS 0.2 ARCSEC ROWS (1.1 ARCSEC REACH) AND ORDER 14 HAS 0.273 ARCSEC ROWS ON THE FALLBACK CENTRE
    extractor = _margin_extractor(log)
    extractor.slitHalfLength = 5.5
    transformer = type("transformer", (), {"uniqueOrders": [13, 14], "orderSlitCentreFallback": [False, True]})()

    # ACT
    extractor._warn_if_margin_cannot_be_checked(transformer, [0.2, 0.273])

    # ASSERT
    warnings = [message for level, message in log.messages if level == "warning"]
    assert len(warnings) == 2
    assert "order(s) 13 (1.10 arcsec) reaches" in warnings[0]
    assert "14 (" not in warnings[0]
    assert "Order(s) 14 use" in warnings[1]


def test_extract_measures_a_fractional_half_window_as_the_rows_it_builds(
    log: object, monkeypatch: pytest.MonkeyPatch
) -> None:
    # ARRANGE: A 3.75 ROW HALF-LENGTH BUILDS FLOOR(2 * 3.75 + 0.5) = 8 ROWS, 4 EACH SIDE, AND 4 * 0.25 ARCSEC
    # MEETS THE 1.0 ARCSEC MARGIN EXACTLY (3.75 * 0.25 WOULD FALL SHORT)

    # ACT
    warnings = _extract_with_window(log, monkeypatch, slitHalfLength=3.75, rowArcsec=0.25, margin=1.0)

    # ASSERT
    assert warnings == []
