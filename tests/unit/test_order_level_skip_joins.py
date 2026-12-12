"""The order joins whose level factor is measured but not applied (DY-2585).

The ``skip-joins`` setting of an arm's ``order-join-levels`` block lists joins, keyed ``"<red order>-<blue order>"``,
whose measured ratio is recorded in ``ORDER_JOINS`` but chains as 1.0. The SOXS VIS default skips the g/u join
(``3-2``), so the u order keeps factor 1.0 while the r/g and i/r factors stay. A response made before DY-2585 has no
``APPLIED`` column in ``ORDER_JOINS``: science re-chains its factors from the stored joins with the current skips.
"""

from __future__ import annotations

import logging
import math
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml
from astropy.io import fits
from astropy.table import Table

from soxspipe.commonutils.order_join_levels import (
    FACTORS_EXTNAME,
    JOINS_EXTNAME,
    chain_order_factors,
    correct_order_levels,
    join_ratio,
    levels_from_ratios,
    mark_skipped_joins,
    order_level_settings,
    order_levels_hdus,
    order_levels_qc_rows,
    read_order_level_settings,
    response_order_level_factors,
)
from soxspipe.commonutils.settings_migration import apply_migration
from tests.unit.test_order_join_levels import _order

pytestmark = pytest.mark.unit

PACKAGE_DIR = Path(__file__).resolve().parents[2] / "soxspipe"
LOG = logging.getLogger("test_order_level_skip_joins")
# THE VIS JOINS RED PAIR FIRST: i/r (4-1), r/g (1-3) AND g/u (3-2). REFERENCE ORDER 3 (g)
VIS_RATIOS = (join_ratio(4, 1, 0.9, 0.01), join_ratio(1, 3, 1.1, 0.01), join_ratio(3, 2, 0.8258, 0.01))
VIS_BLOCK = {"reference-order": 3, "overlap-bins": 8, "max-ratio-error": 0.05}


def _settings(skipJoins: list[str] | None) -> dict:
    """THE ORDER-LEVEL SETTINGS OF THE VIS ARM, WITH ``skip-joins`` WHEN IT IS NOT None"""
    block = dict(VIS_BLOCK)
    if skipJoins is not None:
        block["skip-joins"] = skipJoins
    return {"order-join-levels": {"vis": block}}


def _write_response(path: Path, levels, withAppliedColumn: bool) -> None:
    """WRITE A RESPONSE WITH THE ORDER-LEVEL EXTENSIONS; WITHOUT THE ``APPLIED`` COLUMN IT IS ONE MADE BEFORE DY-2585"""
    hdus = order_levels_hdus(levels)
    if not withAppliedColumn:
        table = Table(hdus[0].data)
        table.remove_column("APPLIED")
        joinsHDU = fits.table_to_hdu(table)
        joinsHDU.name = JOINS_EXTNAME
        hdus = [joinsHDU, hdus[1]]
    fits.HDUList([fits.PrimaryHDU(), *hdus]).writeto(path)


def _default_settings(instrument: str) -> dict:
    """THE PACKAGED DEFAULT SETTINGS OF AN INSTRUMENT"""
    with open(PACKAGE_DIR / f"{instrument}_default_settings.yaml", encoding="utf-8") as stream:
        return yaml.safe_load(stream)


def test_a_skipped_join_passes_the_factor_on_unchanged_and_the_others_keep_their_chained_factors() -> None:
    # ARRANGE
    ratios = mark_skipped_joins(VIS_RATIOS, ("3-2",))

    # ACT
    factors = chain_order_factors(ratios, referenceOrder=3)

    # ASSERT: u KEEPS 1.0 WITH NO ERROR; r AND i KEEP THE FACTORS CHAINED FROM g
    assert factors[2].factor == 1.0
    assert factors[2].error == 0.0
    assert factors[1].factor == pytest.approx(1 / 1.1)
    assert factors[4].factor == pytest.approx(1 / (1.1 * 0.9))


def test_marking_a_join_as_skipped_keeps_its_measured_ratio_and_leaves_the_input_alone() -> None:
    # ACT
    marked = mark_skipped_joins(VIS_RATIOS, ("3-2",))

    # ASSERT
    assert [one.isApplied for one in marked] == [True, True, False]
    assert marked[2].ratio == pytest.approx(0.8258)
    assert marked[2].is_measured
    assert all(one.isApplied for one in VIS_RATIOS)


def test_a_skipped_join_is_logged_at_info_with_its_measured_ratio(caplog: pytest.LogCaptureFixture) -> None:
    # ACT
    with caplog.at_level(logging.INFO, logger=LOG.name):
        levels = levels_from_ratios(VIS_RATIOS, referenceOrder=3, log=LOG, skipJoins=("3-2",))

    # ASSERT
    skipped = [record for record in caplog.records if "3-2" in record.getMessage()]
    assert len(skipped) == 1
    assert skipped[0].levelno == logging.INFO
    assert "0.8258" in skipped[0].getMessage()
    assert levels.plain_factors() == pytest.approx({4: 1 / (1.1 * 0.9), 1: 1 / 1.1, 3: 1.0, 2: 1.0})


def test_the_response_records_the_skipped_join_ratio_marked_as_not_applied(tmp_path: Path) -> None:
    # ARRANGE
    levels = levels_from_ratios(VIS_RATIOS, referenceOrder=3, log=LOG, skipJoins=("3-2",))
    path = tmp_path / "x_RESP.fits"

    # ACT
    fits.HDUList([fits.PrimaryHDU(), *order_levels_hdus(levels)]).writeto(path)

    # ASSERT
    with fits.open(path) as hdul:
        joins = hdul[JOINS_EXTNAME].data
        assert list(joins["APPLIED"]) == [True, True, False]
        assert list(joins["MEASURED"]) == [True, True, True]
        assert joins["RATIO"][2] == pytest.approx(0.8258)
        factors = dict(zip(hdul[FACTORS_EXTNAME].data["ORDER"], hdul[FACTORS_EXTNAME].data["FACTOR"], strict=True))
        assert factors[2] == 1.0


def test_the_qc_of_a_skipped_join_keeps_its_ratio_and_says_it_is_not_applied() -> None:
    # ARRANGE
    levels = levels_from_ratios(VIS_RATIOS, referenceOrder=3, log=LOG, skipJoins=("3-2",))

    # ACT
    rows = {row["name"]: row for row in order_levels_qc_rows(levels)}

    # ASSERT
    assert rows["ORDER JOIN RATIO 3-2"]["value"] == pytest.approx(0.8258)
    assert "not applied" in rows["ORDER JOIN RATIO 3-2"]["comment"]
    assert "not applied" not in rows["ORDER JOIN RATIO 4-1"]["comment"]


def test_a_flux_standard_does_not_scale_the_order_beyond_a_skipped_join() -> None:
    # ARRANGE: u (ORDER 2) READS 17% LOWER THAN g IN THEIR OVERLAP; r AND g AGREE
    orders = pd.concat(
        [
            _order(1, 560.0, 672.0, 1000.0, noise=5.0, seed=2),
            _order(3, 450.0, 564.0, 1000.0, noise=5.0, seed=3),
            _order(2, 350.0, 454.0, 830.0, noise=5.0, seed=4),
        ],
        ignore_index=True,
    )
    levelSettings = order_level_settings(3, 8, 0.05, skipJoins=("3-2",))

    # ACT
    corrected, ratios = correct_order_levels(orders, [1, 3, 2], levelSettings, None, LOG, arm="VIS")

    # ASSERT: THE RATIO IS MEASURED AND RETURNED, BUT THE u COUNTS ARE NOT SCALED
    assert ratios[1].ratio == pytest.approx(1000.0 / 830.0, rel=1e-3)
    isU = orders["order"] == 2
    np.testing.assert_allclose(corrected.loc[isU, "extractedFluxOptimal"], orders.loc[isU, "extractedFluxOptimal"])


@pytest.mark.parametrize(
    ("skipJoins", "expected"),
    [(None, ()), ([], ()), (["3-2"], ("3-2",)), (["3-2", "4-1"], ("3-2", "4-1"))],
    ids=["absent", "empty", "g-u", "two"],
)
def test_the_skip_joins_setting_is_read_per_arm(skipJoins: list[str] | None, expected: tuple[str, ...]) -> None:
    # ACT
    levelSettings = read_order_level_settings(_settings(skipJoins), "VIS")

    # ASSERT
    assert levelSettings.skipJoins == expected


@pytest.mark.parametrize("badKey", ["3", "u", "3-2-1", 32, "³-2"])
def test_a_skip_join_that_is_not_a_join_key_raises(badKey: object) -> None:
    # ACT / ASSERT
    with pytest.raises(ValueError, match="skip-joins"):
        read_order_level_settings(_settings([badKey]), "VIS")


def test_a_response_made_before_skip_joins_does_not_reapply_the_skipped_factor_in_science(tmp_path, caplog) -> None:
    # ARRANGE: AN OLD RESPONSE WHOSE ORDER_LEVELS HOLD u = 0.8258
    oldLevels = levels_from_ratios(VIS_RATIOS, referenceOrder=3, log=LOG)
    # PRECONDITION: THE OLD RESPONSE DOES HOLD THE u FACTOR
    assert oldLevels.factors[2].factor == pytest.approx(0.8258)
    path = tmp_path / "old_RESP.fits"
    _write_response(path, oldLevels, withAppliedColumn=False)

    # ACT
    with caplog.at_level(logging.INFO, logger=LOG.name):
        factors = response_order_level_factors(str(path), _settings(["3-2"]), "VIS", LOG)

    # ASSERT: u IS BACK AT 1.0; r AND i KEEP THEIR STORED FACTORS
    assert factors == pytest.approx({4: 1 / (1.1 * 0.9), 1: 1 / 1.1, 3: 1.0, 2: 1.0})
    assert "3-2" in caplog.text


def test_a_response_made_before_skip_joins_keeps_its_stored_factors_when_nothing_is_skipped(tmp_path: Path) -> None:
    # ARRANGE
    oldLevels = levels_from_ratios(VIS_RATIOS, referenceOrder=3, log=LOG)
    path = tmp_path / "old_RESP.fits"
    _write_response(path, oldLevels, withAppliedColumn=False)

    # ACT
    factors = response_order_level_factors(str(path), _settings([]), "VIS", LOG)

    # ASSERT
    assert factors == pytest.approx(oldLevels.plain_factors())


def test_a_response_with_the_applied_column_is_read_from_its_order_levels(tmp_path: Path) -> None:
    # ARRANGE: A NEW RESPONSE MADE WITH THE g/u JOIN SKIPPED
    levels = levels_from_ratios(VIS_RATIOS, referenceOrder=3, log=LOG, skipJoins=("3-2",))
    path = tmp_path / "new_RESP.fits"
    _write_response(path, levels, withAppliedColumn=True)

    # ACT: THE SCIENCE SETTINGS SKIP NOTHING; THE RESPONSE IS THE PRODUCT OF RECORD
    factors = response_order_level_factors(str(path), _settings([]), "VIS", LOG)

    # ASSERT
    assert factors == pytest.approx(levels.plain_factors())
    assert factors[2] == 1.0


def test_an_unmeasured_join_of_an_old_response_still_chains_as_one(tmp_path: Path) -> None:
    # ARRANGE
    ratios = (join_ratio(4, 1, 1.0, math.nan, "noisy"), join_ratio(1, 3, 1.1, 0.01), join_ratio(3, 2, 0.8258, 0.01))
    path = tmp_path / "old_RESP.fits"
    _write_response(path, levels_from_ratios(ratios, 3, LOG), withAppliedColumn=False)

    # ACT
    factors = response_order_level_factors(str(path), _settings(["3-2"]), "VIS", LOG)

    # ASSERT
    assert factors == pytest.approx({4: 1 / 1.1, 1: 1 / 1.1, 3: 1.0, 2: 1.0})


def test_the_soxs_vis_default_skips_only_the_g_u_join_and_nir_skips_none() -> None:
    # ACT
    defaults = _default_settings("soxs")

    # ASSERT
    assert read_order_level_settings(defaults, "VIS").skipJoins == ("3-2",)
    assert read_order_level_settings(defaults, "NIR").skipJoins == ()


def test_prep_adds_skip_joins_to_a_workspace_settings_file_that_lacks_it() -> None:
    # ARRANGE: A WORKSPACE YAML WRITTEN BEFORE DY-2585
    defaults = _default_settings("soxs")
    session = {"order-join-levels": {"vis": dict(VIS_BLOCK), "nir": dict(defaults["order-join-levels"]["nir"])}}
    del session["order-join-levels"]["nir"]["skip-joins"]

    # ACT
    result = apply_migration(session, {"order-join-levels": defaults["order-join-levels"]}, ())

    # ASSERT
    assert result.settings["order-join-levels"]["vis"]["skip-joins"] == ["3-2"]
    assert result.settings["order-join-levels"]["nir"]["skip-joins"] == []
    # THE PRE-DY-2585 VIS BLOCK ALSO LACKS THE DY-2717 curve-orders KEY, WHICH PREP ADDS THE SAME WAY
    assert {change.path for change in result.changes} == {
        "order-join-levels/vis/skip-joins",
        "order-join-levels/nir/skip-joins",
        "order-join-levels/vis/curve-orders",
    }
    assert result.settings["order-join-levels"]["vis"]["curve-orders"] == []


def test_a_skip_joins_setting_that_is_a_bare_string_raises() -> None:
    # ARRANGE
    settings = _settings(None)
    settings["order-join-levels"]["vis"]["skip-joins"] = "3-2"

    # ACT / ASSERT
    with pytest.raises(ValueError, match="must be a list"):
        read_order_level_settings(settings, "VIS")


def test_the_two_positions_of_a_nod_standard_combine_before_the_skipped_join_is_marked() -> None:
    # ARRANGE: THE A AND B POSITIONS EACH MEASURE EVERY JOIN
    positionB = (join_ratio(4, 1, 0.92, 0.01), join_ratio(1, 3, 1.08, 0.01), join_ratio(3, 2, 0.8458, 0.01))

    # ACT
    levels = levels_from_ratios(VIS_RATIOS + positionB, referenceOrder=3, log=LOG, skipJoins=("3-2",))

    # ASSERT: THE SKIPPED JOIN KEEPS ITS COMBINED RATIO, NOT APPLIED; THE OTHERS CHAIN THEIR COMBINED RATIOS
    joins = {one.key: one for one in levels.joins}
    assert joins["3-2"].ratio == pytest.approx(0.8358)
    assert not joins["3-2"].isApplied
    assert levels.factors[2].factor == 1.0
    assert levels.factors[1].factor == pytest.approx(1 / 1.09)
    assert levels.factors[4].factor == pytest.approx(1 / (1.09 * 0.91))


def test_an_old_response_whose_reference_order_was_not_merged_keeps_its_stored_factors(tmp_path: Path) -> None:
    # ARRANGE: THE REFERENCE ORDER 5 IS NOT ONE OF THE MERGED ORDERS, SO EVERY STORED FACTOR IS 1.0
    path = tmp_path / "old_RESP.fits"
    _write_response(path, levels_from_ratios(VIS_RATIOS, referenceOrder=5, log=LOG), withAppliedColumn=False)

    # ACT
    factors = response_order_level_factors(str(path), _settings(["3-2"]), "VIS", LOG)

    # ASSERT
    assert factors == {1: 1.0, 2: 1.0, 3: 1.0, 4: 1.0}


def test_an_old_response_with_a_join_to_skip_but_no_reference_card_raises(tmp_path: Path) -> None:
    # ARRANGE
    path = tmp_path / "old_RESP.fits"
    _write_response(path, levels_from_ratios(VIS_RATIOS, referenceOrder=3, log=LOG), withAppliedColumn=False)
    with fits.open(path, mode="update") as hdul:
        del hdul[FACTORS_EXTNAME].header["REFORDER"]

    # ACT / ASSERT
    with pytest.raises(ValueError, match="REFORDER"):
        response_order_level_factors(str(path), _settings(["3-2"]), "VIS", LOG)
