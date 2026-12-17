"""A flux standard whose object centre comes within a margin of a usable slit end fails (DY-2509, DY-2739).

The slit image moves along the slit with the rotator, so the slit ends of the rotator-0 flat and 2D map can sit under
the object of a night frame. These tests pin the extractor's side of the check: the object trace it tests, the nod
positions it is given, and what it reports. ``test_slit_end_margin.py`` pins how the slit ends are found.
"""

from __future__ import annotations

import importlib
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from astropy import units as u
from astropy.nddata import CCDData, StdDevUncertainty

from soxspipe.commonutils.horne_extraction import (
    SLIT_END_MARGIN_SETTING,
    horne_extraction,
    read_slit_end_margin_arcsec,
)
from soxspipe.commonutils.slit_end_margin import object_position
from tests.factories.frames import instrument_header
from tests.unit.test_horne_extraction_helpers import _configure_synthetic_orchestration

pytestmark = pytest.mark.unit

LINES = 100
ARCSEC_PER_PIXEL = 0.25
# THE SLIT OF EACH ORDER IS LIT TO 5 ARCSEC EACH SIDE OF ITS CENTRE
LIT_HALF_LENGTH = 5.0
MARGIN = 1.2
JUST_INSIDE = LIT_HALF_LENGTH - 0.8
JUST_OUTSIDE = LIT_HALF_LENGTH - 1.6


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


def _two_d_map(orders: tuple[int, ...]) -> dict[str, SimpleNamespace]:
    """The 2D map of orders side by side, each on its own 48 columns, with 0.1 nm per detector row from 500 nm."""
    rows, columns = np.mgrid[0:LINES, 0 : 48 * len(orders)]
    slit = (columns % 48 - 23.5) * ARCSEC_PER_PIXEL
    isLit = np.abs(slit) <= LIT_HALF_LENGTH
    images = {"ORDER": np.asarray(orders)[columns // 48], "WAVELENGTH": 500.0 + 0.1 * rows, "SLIT": slit}
    return {name: SimpleNamespace(data=np.where(isLit, image, np.nan)) for name, image in images.items()}


def _extraction(order: int, slices: int = 50) -> pd.DataFrame:
    return pd.DataFrame(
        {"order": order, "wavelengthMean": np.linspace(500.5, 509.5, slices), "slitEdgeTruncated": False}
    )


def _extractor(log: object, orders: tuple[int, ...], marginArcsec: float | None = MARGIN) -> horne_extraction:
    extractor = object.__new__(horne_extraction)
    extractor.log = log
    extractor.notFlattened = ""
    extractor.qc = pd.DataFrame()
    extractor.recipeName = "soxs-stare-std"
    extractor.dateObs = "2024-01-02T03:04:05"
    extractor.arm = "VIS"
    extractor.dispersionAxis = "x"
    extractor.slitEndMarginArcsec = marginArcsec
    extractor.twoDMap = _two_d_map(orders)
    extractor.skySubtractedFrame = SimpleNamespace(mask=np.zeros(extractor.twoDMap["SLIT"].data.shape, dtype=bool))
    return extractor


def _check(
    extractor: horne_extraction,
    centres: dict[int, float],
    fallback: tuple[int, ...] = (),
    empty: tuple[int, ...] = (),
) -> None:
    """Run the margin check on orders whose object trace sits at a constant slit position."""
    transformer = SimpleNamespace(
        uniqueOrders=list(centres),
        orderSlitCentreCoeffs=[np.array([centre]) for centre in centres.values()],
        orderSlitCentreFallback=[order in fallback for order in centres],
    )
    extractor._check_slit_end_margin([_extraction(order) for order in centres if order not in empty], transformer)


def _messages(log: object, level: str) -> list[str]:
    return [message for messageLevel, message in log.messages if messageLevel == level]


def test_the_orders_whose_object_centre_is_within_the_margin_are_recorded_reported_and_counted(log: object) -> None:
    extractor = _extractor(log, (1, 3, 4))

    _check(extractor, {1: JUST_INSIDE, 3: JUST_OUTSIDE, 4: -JUST_INSIDE})

    assert [near.order for near in extractor.nearSlitEdgeOrders] == [1, 4]
    [error] = _messages(log, "error")
    assert "order(s) 1 (r, 500.5-509.5 nm, 100% of slices), 4 (i, 500.5-509.5 nm, 100% of slices)" in error
    for expected in ("1.2 arcsec", "at +4.20 arcsec", "moves with the rotator", SLIT_END_MARGIN_SETTING):
        assert expected in error
    row = extractor.qc.iloc[0]
    assert (row["qc_name"], row["qc_value"]) == ("N ORDERS NEAR SLIT EDGE", 2)


def test_an_object_clear_of_the_margin_gives_a_zero_count_and_no_message(log: object) -> None:
    # THE OBJECT IS 1.6 ARCSEC FROM THE END: ITS WING REACHES THE MARGIN, ITS CENTRE DOES NOT
    extractor = _extractor(log, (3,))

    _check(extractor, {3: JUST_OUTSIDE})

    assert extractor.nearSlitEdgeOrders == []
    assert _messages(log, "error") == _messages(log, "warning") == []
    assert extractor.qc["qc_value"].tolist() == [0]


def test_the_band_that_shift_and_add_masks_in_a_combined_nod_frame_is_not_a_slit_end(log: object) -> None:
    # ARRANGE: THE COMBINED FRAME IS MASKED FROM 0.5 ARCSEC UPWARDS, 1 ARCSEC ABOVE THE OBJECT. THE DIFFERENCES ARE NOT
    extractor = _extractor(log, (3,))
    with np.errstate(invalid="ignore"):
        extractor.skySubtractedFrame.mask = extractor.twoDMap["SLIT"].data > 0.5
    extractor.objectPositions = [object_position("A", None), object_position("B", None, {3: JUST_OUTSIDE + 0.5})]

    # ACT
    _check(extractor, {3: -0.5})

    # ASSERT
    assert extractor.nearSlitEdgeOrders == []


def test_a_nod_failure_names_position_b_and_the_real_slit_end(log: object) -> None:
    extractor = _extractor(log, (3,))
    extractor.objectPositions = [object_position("A", None), object_position("B", None, {3: JUST_INSIDE + 0.5})]

    _check(extractor, {3: -0.5})

    [near] = extractor.nearSlitEdgeOrders
    assert near.position == "B"
    [error] = _messages(log, "error")
    assert "nod position B is at +4.20 arcsec" in error
    assert f"the usable slit end at {near.slitEndArcsec:+.2f} arcsec" in error
    assert near.slitEndArcsec == pytest.approx(LIT_HALF_LENGTH, abs=ARCSEC_PER_PIXEL)


def test_no_margin_adds_no_qc_and_reports_nothing(log: object) -> None:
    extractor = _extractor(log, (1,), marginArcsec=None)

    _check(extractor, {1: JUST_INSIDE})

    assert extractor.nearSlitEdgeOrders == []
    assert extractor.qc.empty
    assert log.messages == []


def test_the_unflattened_re_extraction_records_the_orders_and_stays_silent(log: object) -> None:
    extractor = _extractor(log, (1,))
    extractor.notFlattened = "_NOTFLAT"

    _check(extractor, {1: JUST_INSIDE})

    assert [near.order for near in extractor.nearSlitEdgeOrders] == [1]
    assert _messages(log, "error") == []
    assert extractor.qc.empty


def test_a_missing_qc_table_is_left_alone(log: object) -> None:
    extractor = _extractor(log, (1,))
    extractor.qc = False

    _check(extractor, {1: JUST_INSIDE})

    assert extractor.qc is False
    assert len(_messages(log, "error")) == 1


def test_an_extraction_with_no_object_trace_has_no_object_near_the_end(log: object) -> None:
    extractor = _extractor(log, (1,))
    extractor.traceFallback = True

    _check(extractor, {1: JUST_INSIDE})

    assert extractor.nearSlitEdgeOrders == []
    assert extractor.qc["qc_value"].tolist() == [0]
    [warning] = _messages(log, "warning")
    assert "no object trace" in warning


def test_an_order_on_the_fallback_slit_centre_and_one_with_no_usable_slit_are_named_in_a_warning(log: object) -> None:
    # ARRANGE: ORDER 14 IS MASKED FROM END TO END, AND ORDER 13 HAS NO OBJECT CENTRE OF ITS OWN
    extractor = _extractor(log, (12, 13, 14))
    extractor.skySubtractedFrame.mask = extractor.twoDMap["ORDER"].data == 14

    # ACT
    _check(extractor, {12: 0.0, 13: 0.0, 14: 0.0}, fallback=(13,))

    # ASSERT
    [warning] = _messages(log, "warning")
    assert "order 13 (fallback slit centre), order 14 (0% of the slices checked)" in warning
    assert SLIT_END_MARGIN_SETTING in warning


def test_a_failure_at_one_nod_position_stands_when_the_other_cannot_be_checked(log: object) -> None:
    extractor = _extractor(log, (3,))
    allMasked = np.ones(extractor.twoDMap["SLIT"].data.shape, dtype=bool)
    extractor.objectPositions = [object_position("A", None), object_position("B", allMasked, {3: 5.5})]

    _check(extractor, {3: -JUST_INSIDE})

    assert [near.position for near in extractor.nearSlitEdgeOrders] == ["A"]
    [warning] = _messages(log, "warning")
    assert "order 3 at nod position B (0% of the slices checked)" in warning


@pytest.mark.parametrize(
    ("maskedLines", "warningCount"), [(40, 0), (80, 1)], ids=["most-slices-checked", "under-half-checked"]
)
def test_an_order_checked_in_under_half_of_its_slices_warns_and_can_still_fail(
    log: object, maskedLines: int, warningCount: int
) -> None:
    # ARRANGE: LONGER THAN THE SMOOTHING WINDOW, SO THAT MOST OF THE MASKED LINES LIE FAR FROM A MEASURED END
    extractor = _extractor(log, (3,))
    extractor.skySubtractedFrame.mask[LINES - maskedLines :] = True

    # ACT
    _check(extractor, {3: JUST_INSIDE})

    # ASSERT
    assert [near.order for near in extractor.nearSlitEdgeOrders] == [3]
    assert len(_messages(log, "error")) == 1
    assert len(_messages(log, "warning")) == warningCount


def test_an_order_with_no_extracted_slice_is_named_in_the_warning(log: object) -> None:
    extractor = _extractor(log, (12, 13))

    _check(extractor, {12: 0.0, 13: 0.0}, empty=(13,))

    [warning] = _messages(log, "warning")
    assert "order 13 (no extracted slice)" in warning


@pytest.mark.parametrize(("margin", "expected"), [(MARGIN, [1]), (None, [])], ids=["margin", "no-margin"])
def test_extract_checks_the_margin_only_when_there_is_one(
    log: object, monkeypatch: pytest.MonkeyPatch, margin: float | None, expected: list[int]
) -> None:
    # ARRANGE
    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=False)
    extractor.slitEndMarginArcsec = margin
    extractor.dispersionAxis = "x"
    extractor.twoDMap = _two_d_map((10,))
    shape = extractor.twoDMap["SLIT"].data.shape
    extractor.skySubtractedFrame = CCDData(
        np.full(shape, 10.0),
        unit=u.electron,
        meta=instrument_header(),
        mask=np.zeros(shape, dtype=bool),
        uncertainty=StdDevUncertainty(np.ones(shape), unit=u.electron),
    )
    transformerClass = importlib.import_module("soxspipe.commonutils.image_transformer").image_transformer
    monkeypatch.setattr(transformerClass, "uniqueOrders", [10], raising=False)
    monkeypatch.setattr(transformerClass, "orderSlitCentreCoeffs", [np.array([JUST_INSIDE])], raising=False)
    monkeypatch.setattr(transformerClass, "orderSlitCentreFallback", [False], raising=False)

    # ACT
    qc, *_ = extractor.extract()

    # ASSERT
    assert qc.loc[qc["qc_name"] == "N ORDERS NEAR SLIT EDGE", "qc_value"].tolist() == expected
