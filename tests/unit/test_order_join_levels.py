"""The order-level factors measured on a flux standard and applied before the order merge (DY-2485).

Each join's ratio is the level of its red order over that of its blue order in their overlap. One reference order per
arm keeps factor 1.0, and the factors of the other orders chain from it. A join that cannot be measured takes 1.0.
"""

from __future__ import annotations

import logging
import math
import re

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits

from soxspipe.commonutils.order_join_levels import (
    FACTORS_EXTNAME,
    JOINS_EXTNAME,
    NOT_MEASURED,
    REFERENCE_ORDER_CARD,
    UNMEASURED_COUNT_QC,
    apply_order_factors,
    chain_order_factors,
    combine_join_ratios,
    join_ratio,
    join_reason_kind,
    levels_from_ratios,
    measure_join_ratios,
    order_level_settings,
    order_levels_hdus,
    order_levels_qc_rows,
    read_order_level_factors,
    read_order_level_settings,
)

pytestmark = pytest.mark.unit

SETTINGS = order_level_settings(referenceOrder=3, overlapBins=8, maxRatioError=0.05)


def _order(order: int, start: float, stop: float, level: float, noise: float = 0.0, seed: int = 0) -> pd.DataFrame:
    """ONE ORDER OF A FLAT CONTINUUM AT ``level`` COUNTS, WITH GAUSSIAN NOISE OF ``noise`` COUNTS"""
    wavelength = np.arange(start, stop, 0.02)
    rng = np.random.default_rng(seed)
    flux = level + noise * rng.standard_normal(len(wavelength))
    variance = np.full(len(wavelength), max(noise, 1.0) ** 2)
    return pd.DataFrame(
        {
            "order": order,
            "wavelengthMean": wavelength,
            "pixelScaleNm": 0.02,
            "extractedFluxOptimal": flux,
            "extractedFluxBoxcar": flux,
            "extractedFluxBoxcarRobust": flux,
            "varianceSpectrum": variance,
            "skyFlux": 7.0,
        }
    )


def _vis_like_orders(redLevel: float = 900.0) -> pd.DataFrame:
    """FOUR VIS-LIKE ORDERS, REDDEST FIRST (4, 1, 3, 2), EACH OVERLAPPING ITS NEIGHBOUR BY 4 NM. ORDER 4 READS
    ``redLevel`` WHERE THE OTHERS READ 1000"""
    return pd.concat(
        [
            _order(4, 668.0, 690.0, redLevel, noise=5.0, seed=1),
            _order(1, 560.0, 672.0, 1000.0, noise=5.0, seed=2),
            _order(3, 450.0, 564.0, 1000.0, noise=5.0, seed=3),
            _order(2, 350.0, 454.0, 1000.0, noise=5.0, seed=4),
        ],
        ignore_index=True,
    )


def test_a_known_level_offset_between_two_orders_is_measured_in_their_overlap() -> None:
    # ARRANGE: ORDER 4 (RED) IS 10% BELOW ORDER 1 (BLUE)
    orders = _vis_like_orders(redLevel=900.0)

    # ACT
    ratios = measure_join_ratios(orders, [4, 1, 3, 2], SETTINGS)

    # ASSERT
    assert [one.key for one in ratios] == ["4-1", "1-3", "3-2"]
    assert ratios[0].is_measured
    assert ratios[0].ratio == pytest.approx(0.9, abs=0.005)
    assert 0 < ratios[0].error < 0.01
    assert ratios[1].ratio == pytest.approx(1.0, abs=0.005)


def test_orders_that_do_not_overlap_give_an_unmeasured_ratio_of_one() -> None:
    # ARRANGE
    orders = pd.concat([_order(4, 680.0, 690.0, 900.0), _order(1, 600.0, 670.0, 1000.0)], ignore_index=True)

    # ACT
    (ratio,) = measure_join_ratios(orders, [4, 1], SETTINGS)

    # ASSERT
    assert not ratio.is_measured
    assert ratio.ratio == 1.0
    assert math.isnan(ratio.error)
    assert "do not overlap" in ratio.reason


def test_a_noisy_overlap_gives_an_unmeasured_ratio_of_one() -> None:
    # ARRANGE: S/N OF ABOUT 1 PER PIXEL
    orders = pd.concat(
        [_order(4, 668.0, 690.0, 10.0, noise=10.0, seed=5), _order(1, 600.0, 672.0, 10.0, noise=10.0, seed=6)],
        ignore_index=True,
    )

    # ACT
    (ratio,) = measure_join_ratios(orders, [4, 1], SETTINGS)

    # ASSERT
    assert not ratio.is_measured
    assert ratio.ratio == 1.0
    assert "above the limit" in ratio.reason


def test_an_overlap_with_too_few_good_pixels_gives_an_unmeasured_ratio_of_one() -> None:
    # ARRANGE: THE RED ORDER HAS NO FINITE FLUX IN THE OVERLAP
    red = _order(4, 668.0, 690.0, 900.0)
    red.loc[red["wavelengthMean"] < 672.0, "extractedFluxOptimal"] = np.nan
    orders = pd.concat([red, _order(1, 600.0, 672.0, 1000.0)], ignore_index=True)

    # ACT
    (ratio,) = measure_join_ratios(orders, [4, 1], SETTINGS)

    # ASSERT
    assert not ratio.is_measured
    assert ratio.ratio == 1.0


def test_factors_chain_from_the_reference_order_in_both_directions() -> None:
    # ARRANGE: RED OVER BLUE RATIOS 0.9 (4-1), 1.1 (1-3) AND 0.8 (3-2); REFERENCE ORDER 3 (THE VIS g ORDER)
    ratios = (join_ratio(4, 1, 0.9, 0.01), join_ratio(1, 3, 1.1, 0.01), join_ratio(3, 2, 0.8, 0.01))

    # ACT
    factors = chain_order_factors(ratios, referenceOrder=3)

    # ASSERT: CORRECTED LEVELS MATCH ACROSS EVERY JOIN, AND ORDER 3 KEEPS 1.0
    assert factors[3].factor == 1.0
    assert factors[3].error == 0.0
    assert factors[2].factor == pytest.approx(0.8)
    assert factors[1].factor == pytest.approx(1 / 1.1)
    assert factors[4].factor == pytest.approx(1 / (1.1 * 0.9))
    # THE ERROR OF ORDER 4 ADDS THE RELATIVE ERRORS OF THE TWO JOINS BETWEEN IT AND THE REFERENCE
    expected = factors[4].factor * math.hypot(0.01 / 0.9, 0.01 / 1.1)
    assert factors[4].error == pytest.approx(expected)


def test_an_unmeasured_join_passes_the_factor_on_unchanged() -> None:
    # ARRANGE
    ratios = (join_ratio(4, 1, 1.0, math.nan, "no overlap"), join_ratio(1, 3, 1.1, 0.01))

    # ACT
    factors = chain_order_factors(ratios, referenceOrder=3)

    # ASSERT
    assert factors[4].factor == pytest.approx(factors[1].factor)
    assert factors[4].error == pytest.approx(factors[1].error)


def test_a_reference_order_that_is_not_merged_raises() -> None:
    # ARRANGE
    ratios = (join_ratio(4, 1, 0.9, 0.01),)

    # ACT / ASSERT
    with pytest.raises(ValueError, match="reference order 3"):
        chain_order_factors(ratios, referenceOrder=3)


def test_joins_that_do_not_chain_raise() -> None:
    # ARRANGE
    ratios = (join_ratio(4, 1, 0.9, 0.01), join_ratio(3, 2, 1.0, 0.01))

    # ACT / ASSERT
    with pytest.raises(ValueError, match="do not chain"):
        chain_order_factors(ratios, referenceOrder=4)


def test_two_measurements_of_a_join_are_averaged_with_inverse_variance_weights() -> None:
    # ARRANGE: THE A AND B POSITIONS OF A NOD STANDARD
    ratios = [join_ratio(4, 1, 0.90, 0.01), join_ratio(4, 1, 0.96, 0.02), join_ratio(4, 1, 1.0, math.nan, "noisy")]

    # ACT
    (combined,) = combine_join_ratios(ratios)

    # ASSERT
    assert combined.ratio == pytest.approx((0.90 / 0.01**2 + 0.96 / 0.02**2) / (1 / 0.01**2 + 1 / 0.02**2))
    assert combined.error == pytest.approx(1 / math.sqrt(1 / 0.01**2 + 1 / 0.02**2))
    assert combined.is_measured


def test_a_join_never_measured_keeps_its_reason_when_combined() -> None:
    # ARRANGE
    ratios = [join_ratio(4, 1, 1.0, math.nan, "noisy"), join_ratio(4, 1, 1.0, math.nan, "no overlap")]

    # ACT
    (combined,) = combine_join_ratios(ratios)

    # ASSERT
    assert not combined.is_measured
    assert combined.reason == "noisy"


def _orders_for_reason(reason: str) -> pd.DataFrame:
    """TWO ORDERS WHOSE JOIN (4-1) CANNOT BE MEASURED FOR THE NAMED REASON"""
    if reason == "no good pixels":
        red = _order(4, 668.0, 690.0, 900.0)
        red["extractedFluxOptimal"] = np.nan
        return pd.concat([red, _order(1, 600.0, 672.0, 1000.0)], ignore_index=True)
    if reason == "no overlap":
        return pd.concat([_order(4, 680.0, 690.0, 900.0), _order(1, 600.0, 670.0, 1000.0)], ignore_index=True)
    if reason == "too few bins":
        red = _order(4, 668.0, 690.0, 900.0)
        red.loc[(red["wavelengthMean"] > 668.5) & (red["wavelengthMean"] < 671.5), "extractedFluxOptimal"] = np.nan
        return pd.concat([red, _order(1, 600.0, 672.0, 1000.0)], ignore_index=True)
    if reason != "error above limit":
        raise ValueError(f"unknown reason {reason!r}")
    return pd.concat(
        [_order(4, 668.0, 690.0, 10.0, noise=10.0, seed=5), _order(1, 600.0, 672.0, 10.0, noise=10.0, seed=6)],
        ignore_index=True,
    )


REASON_LEVELS = [
    ("no good pixels", join_reason_kind.NO_DATA, logging.WARNING),
    ("no overlap", join_reason_kind.NO_DATA, logging.WARNING),
    ("too few bins", join_reason_kind.NO_DATA, logging.WARNING),
    ("error above limit", join_reason_kind.TOO_UNCERTAIN, logging.INFO),
]


@pytest.mark.parametrize(("reason", "kind", "level"), REASON_LEVELS)
def test_each_reason_a_join_is_unmeasured_has_its_kind(reason: str, kind: join_reason_kind, level: int) -> None:
    # ARRANGE
    orders = _orders_for_reason(reason)

    # ACT
    (ratio,) = measure_join_ratios(orders, [4, 1], SETTINGS)

    # ASSERT
    assert not ratio.is_measured
    assert ratio.reasonKind is kind


@pytest.mark.parametrize(("reason", "kind", "level"), REASON_LEVELS)
def test_each_reason_a_join_is_unmeasured_is_logged_at_its_level(
    reason: str, kind: join_reason_kind, level: int, caplog
) -> None:
    # ARRANGE
    log = logging.getLogger("test_order_join_levels")
    ratios = measure_join_ratios(_orders_for_reason(reason), [4, 1], SETTINGS)

    # ACT
    with caplog.at_level(logging.INFO, logger=log.name):
        levels_from_ratios(ratios, referenceOrder=1, log=log)

    # ASSERT
    joinRecords = [record for record in caplog.records if "order join 4-1" in record.getMessage()]
    assert [record.levelno for record in joinRecords] == [level]


def test_a_join_with_too_large_an_error_logs_its_ratio_error_and_limit_at_info(caplog) -> None:
    # ARRANGE
    log = logging.getLogger("test_order_join_levels")
    (ratio,) = measure_join_ratios(_orders_for_reason("error above limit"), [4, 1], SETTINGS)

    # ACT
    with caplog.at_level(logging.INFO, logger=log.name):
        levels_from_ratios([ratio], referenceOrder=1, log=log)

    # ASSERT
    (record,) = [record for record in caplog.records if "order join 4-1" in record.getMessage()]
    assert record.levelno == logging.INFO
    assert re.search(r"ratio \d+\.\d{3} has error \d+\.\d{3}, above the limit 0\.05\b", record.getMessage())
    assert "takes the ratio 1.0" in record.getMessage()


@pytest.mark.parametrize("uncertainFirst", [True, False])
def test_a_join_never_measured_is_too_uncertain_when_any_position_measured_a_ratio(uncertainFirst: bool) -> None:
    # ARRANGE
    uncertain = join_ratio(4, 1, 1.0, math.nan, "noisy", join_reason_kind.TOO_UNCERTAIN)
    noData = join_ratio(4, 1, 1.0, math.nan, "no overlap", join_reason_kind.NO_DATA)
    measurements = [uncertain, noData] if uncertainFirst else [noData, uncertain]

    # ACT
    (combined,) = combine_join_ratios(measurements)

    # ASSERT
    assert combined.reasonKind is join_reason_kind.TOO_UNCERTAIN
    assert combined.reason == "noisy"


def test_a_join_with_no_data_at_any_position_keeps_the_first_reason_when_combined() -> None:
    # ARRANGE
    first = join_ratio(4, 1, 1.0, math.nan, "no overlap", join_reason_kind.NO_DATA)
    second = join_ratio(4, 1, 1.0, math.nan, "no good pixels", join_reason_kind.NO_DATA)

    # ACT
    (combined,) = combine_join_ratios([first, second])

    # ASSERT
    assert combined is first


def test_applying_the_factors_removes_the_level_step_and_leaves_the_input_table_and_the_sky_alone() -> None:
    # ARRANGE
    orders = _vis_like_orders(redLevel=900.0)
    ratios = measure_join_ratios(orders, [4, 1, 3, 2], SETTINGS)
    factors = {order: one.factor for order, one in chain_order_factors(ratios, 3).items()}

    # ACT
    corrected = apply_order_factors(orders, factors)

    # ASSERT
    for order in (4, 1, 3, 2):
        level = corrected.loc[corrected["order"] == order, "extractedFluxOptimal"].median()
        assert level == pytest.approx(1000.0, rel=0.01)
    isRed = corrected["order"] == 4
    np.testing.assert_allclose(
        corrected.loc[isRed, "varianceSpectrum"], orders.loc[isRed, "varianceSpectrum"] * factors[4] ** 2
    )
    np.testing.assert_allclose(corrected["skyFlux"], orders["skyFlux"])
    assert orders.loc[isRed, "extractedFluxOptimal"].median() == pytest.approx(900.0, rel=0.01)


def test_an_order_without_a_factor_keeps_its_counts() -> None:
    # ARRANGE
    orders = _vis_like_orders()

    # ACT
    corrected = apply_order_factors(orders, {4: 2.0})

    # ASSERT
    isOther = corrected["order"] != 4
    np.testing.assert_allclose(
        corrected.loc[isOther, "extractedFluxOptimal"], orders.loc[isOther, "extractedFluxOptimal"]
    )


def test_an_unmeasured_join_logs_a_warning_that_names_it_and_falls_back_to_one(caplog) -> None:
    # ARRANGE
    log = logging.getLogger("test_order_join_levels")
    ratios = [
        join_ratio(4, 1, 1.0, math.nan, "the orders do not overlap", join_reason_kind.NO_DATA),
        join_ratio(1, 3, 1.1, 0.01),
    ]

    # ACT
    with caplog.at_level(logging.WARNING, logger=log.name):
        levels = levels_from_ratios(ratios, referenceOrder=3, log=log)

    # ASSERT
    assert "order join 4-1" in caplog.text
    assert levels.factors[4].factor == pytest.approx(levels.factors[1].factor)
    rows = {row["name"]: row["value"] for row in order_levels_qc_rows(levels)}
    assert rows["ORDER JOIN RATIO 4-1"] == NOT_MEASURED
    assert "ORDER JOIN RATIO 4-1 ERR" not in rows
    assert rows["ORDER JOIN RATIO 1-3"] == pytest.approx(1.1)
    assert rows[UNMEASURED_COUNT_QC] == 1
    assert rows["ORDER LEVEL REF"] == 3


def test_a_missing_reference_order_leaves_every_factor_at_one_with_a_warning(caplog) -> None:
    # ARRANGE
    log = logging.getLogger("test_order_join_levels")

    # ACT
    with caplog.at_level(logging.WARNING, logger=log.name):
        levels = levels_from_ratios([join_ratio(4, 1, 0.9, 0.01)], referenceOrder=3, log=log)

    # ASSERT
    assert "reference order 3" in caplog.text
    assert levels.plain_factors() == {1: 1.0, 4: 1.0}


def test_the_levels_round_trip_through_the_response_product_extensions(tmp_path) -> None:
    # ARRANGE
    log = logging.getLogger("test_order_join_levels")
    levels = levels_from_ratios([join_ratio(4, 1, 0.9, 0.01), join_ratio(1, 3, 1.0, math.nan, "noisy")], 3, log)
    path = tmp_path / "x_RESP.fits"
    fits.HDUList([fits.PrimaryHDU(), *order_levels_hdus(levels)]).writeto(path)

    # ACT
    factors = read_order_level_factors(str(path))

    # ASSERT
    assert factors == pytest.approx({1: 1.0, 3: 1.0, 4: 1 / 0.9})
    with fits.open(path) as hdul:
        assert hdul[FACTORS_EXTNAME].header[REFERENCE_ORDER_CARD] == 3
        joins = hdul[JOINS_EXTNAME].data
        assert list(joins["RED_ORDER"]) == [4, 1]
        assert list(joins["MEASURED"]) == [True, False]
        assert joins["RATIO_ERR"][0] == pytest.approx(0.01)


def test_a_response_product_without_the_extension_has_no_factors(tmp_path) -> None:
    # ARRANGE
    path = tmp_path / "old_RESP.fits"
    fits.HDUList([fits.PrimaryHDU()]).writeto(path)

    # ACT / ASSERT
    assert read_order_level_factors(str(path)) is None


@pytest.mark.parametrize(
    ("settings", "expected"),
    [
        ({}, None),
        ({"order-join-levels": {"vis": {"reference-order": None}}}, None),
        (
            {"order-join-levels": {"vis": {"reference-order": 3, "overlap-bins": 8, "max-ratio-error": 0.05}}},
            order_level_settings(3, 8, 0.05),
        ),
    ],
    ids=["no-block", "null-reference-switches-it-off", "vis-block"],
)
def test_the_settings_are_read_per_arm(settings: dict, expected: order_level_settings | None) -> None:
    # ACT
    levelSettings = read_order_level_settings(settings, "VIS")

    # ASSERT
    assert levelSettings == expected


def test_settings_with_no_bins_raise() -> None:
    # ARRANGE
    settings = {"order-join-levels": {"nir": {"reference-order": 16, "overlap-bins": 0, "max-ratio-error": 0.05}}}

    # ACT / ASSERT
    with pytest.raises(ValueError, match="overlap-bins"):
        read_order_level_settings(settings, "NIR")
