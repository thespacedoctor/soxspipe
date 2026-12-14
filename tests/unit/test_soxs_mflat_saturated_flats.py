"""Synthetic contracts for dropping saturated VIS lamp flats from the master flat (DY-2749).

The flats are 300 rows by 10 columns, with one order whose centre runs down column 4. The detector parameters give a
half order width of 2 pixels, so columns 2 to 5 are in the order.
"""

from __future__ import annotations

import importlib
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits

from soxspipe.commonutils.saturation import saturated_frame
from tests.unit.test_mflat_helpers import _frame
from tests.unit.test_mflat_helpers import _recipe as _helper_recipe

pytestmark = pytest.mark.unit
mflatModule = importlib.import_module("soxspipe.recipes.soxs_mflat")

NROWS = 300
NCOLS = 10
ORDER_CENTRE_COLUMN = 4
IN_ORDER_COLUMNS = slice(2, 6)
OUT_OF_ORDER_COLUMNS = slice(8, 10)


def _recipe(log: object, monkeypatch: pytest.MonkeyPatch, arm: str = "VIS") -> Any:
    recipe = _helper_recipe(log)
    recipe.arm = arm
    recipe.inst = "soxs"
    recipe.detectorParams = {"slit_length": 4, "slit-step-arcsec": 1.0}
    recipe.saturatedFrames = ()
    centres = pd.DataFrame({"xcoord_centre": [ORDER_CENTRE_COLUMN] * NROWS, "ycoord": range(NROWS)})
    monkeypatch.setattr(mflatModule, "unpack_order_table", lambda **kwargs: (None, centres, None))
    return recipe


def _order_table(tmpPath: Path) -> str:
    path = tmpPath / "orders.fits"
    fits.PrimaryHDU().writeto(path)
    return str(path)


def _flats(recipe: Any, saturatedRows: list[tuple[int, int]]) -> tuple[list[Any], list[str]]:
    """One flat per entry: the saturated rows of its in-order columns, and of two columns outside the order.

    Each entry is ``(inOrderRows, outOfOrderRows)``. The saturation records go to ``recipe.saturatedFrames``.
    """
    flats, names, records = [], [], []
    for index, (inOrderRows, outOfOrderRows) in enumerate(saturatedRows):
        mjd = 60000.0 + index
        frame = _frame(np.full((NROWS, NCOLS), 1000.0))
        frame.header["MJDOBS"] = mjd
        mask = np.zeros((NROWS, NCOLS), dtype=bool)
        mask[:inOrderRows, IN_ORDER_COLUMNS] = True
        mask[:outOfOrderRows, OUT_OF_ORDER_COLUMNS] = True
        records.append(saturated_frame(mjd, int(mask.sum()), mask))
        flats.append(frame)
        names.append(f"flat_{index}.fits")
    recipe.saturatedFrames = tuple(records)
    return flats, names


def _qc(recipe: Any) -> dict[str, Any]:
    return dict(zip(recipe.qc["qc_name"], recipe.qc["qc_value"], strict=True))


def test_a_mixed_set_drops_the_saturated_flats_and_logs_each_by_name(
    log: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    # ARRANGE -- 60 ROWS OF 4 IN-ORDER COLUMNS IS 240 PIXELS, OVER THE LIMIT
    recipe = _recipe(log, monkeypatch)
    flats, names = _flats(recipe, [(0, 0), (60, 0), (0, 0), (0, 0), (60, 0), (0, 0), (0, 0)])

    # ACT
    keptFlats, keptNames = recipe._drop_saturated_flats(flats, names, _order_table(tmp_path))
    recipe._record_saturated_flat_qcs()

    # ASSERT
    assert keptNames == ["flat_0.fits", "flat_2.fits", "flat_3.fits", "flat_5.fits", "flat_6.fits"]
    assert keptFlats == [flats[i] for i in (0, 2, 3, 5, 6)]
    warnings = [message for level, message in log.messages if level == "warning"]
    assert any("flat_1.fits" in message and "240" in message for message in warnings)
    assert any("flat_4.fits" in message and "240" in message for message in warnings)
    assert _qc(recipe) == {"N SATURATED FLATS": 2, "N SATURATED ORDER PIX": 0}


def test_an_all_saturated_set_fails_the_master_flat(log: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    # ARRANGE
    recipe = _recipe(log, monkeypatch)
    flats, names = _flats(recipe, [(60, 0)] * 5)

    # ACT AND ASSERT
    expected = r"^5 of 5 flats saturated \(more than 200 saturated in-order pixels\); too few left"
    with pytest.raises(ValueError, match=expected):
        recipe._drop_saturated_flats(flats, names, _order_table(tmp_path))


def test_a_spot_only_set_drops_nothing_and_ignores_saturation_outside_the_orders(
    log: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    # ARRANGE -- 37 ROWS OF 4 IN-ORDER COLUMNS IS 148 PIXELS; THE 600 OUTSIDE THE ORDER DO NOT COUNT
    recipe = _recipe(log, monkeypatch)
    flats, names = _flats(recipe, [(37, 300), (37, 300), (0, 0), (0, 0), (37, 0)])

    # ACT
    keptFlats, keptNames = recipe._drop_saturated_flats(flats, names, _order_table(tmp_path))
    recipe._record_saturated_flat_qcs()

    # ASSERT
    assert keptNames == names
    assert keptFlats == flats
    assert _qc(recipe) == {"N SATURATED FLATS": 0, "N SATURATED ORDER PIX": 148}


def test_the_rule_is_not_applied_to_nir_flats(log: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    # ARRANGE
    recipe = _recipe(log, monkeypatch, arm="NIR")
    flats, names = _flats(recipe, [(60, 0)] * 5)

    # ACT
    keptFlats, keptNames = recipe._drop_saturated_flats(flats, names, _order_table(tmp_path))
    recipe._record_saturated_flat_qcs()

    # ASSERT
    assert keptNames == names
    assert keptFlats == flats
    assert recipe.qc.empty
