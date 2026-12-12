"""The nod and offset recipes write the per-order ``_EXTRACTED_ORDERS`` table of each extraction (DY-2718).

The recipes extract each difference frame with no products table unless ``save_single_frame_extractions`` is on, so
no single-frame spectrum is written. They ask the extractor for the per-order table anyway, as the stare recipe always
writes it, and add the row the extractor reports to their own products table. The extractor's side is tested in
``tests/unit/test_horne_extracted_orders_table.py``.
"""

from __future__ import annotations

from importlib import import_module
from typing import Any

import pandas as pd
import pytest

from soxspipe.recipes import soxs_nod, soxs_offset
from tests.factories import synthetic_ccd
from tests.factories.bare_recipes import bare_recipe

pytestmark = pytest.mark.integration

ORDERS_ROW = pd.DataFrame(
    [
        {
            "soxspipe_recipe": "soxs-nod",
            "product_label": "EXTRACTED_ORDERS_TABLE_A1",
            "file_name": "SOF_EXTRACTED_ORDERS_A1.fits",
            "file_type": "FITS",
            "obs_date_utc": "2024-01-02T03:04:05",
            "reduction_date_utc": "2024-01-03T03:04:05",
            "product_desc": "Table of the extracted source in each order",
            "file_path": "products/SOF_EXTRACTED_ORDERS_A1.fits",
            "label": "PROD",
        }
    ]
)


def _fake_extractor(captured: list[dict[str, Any]]) -> type:
    """A ``horne_extraction`` stand-in that records its arguments and, with no products table, reports a table row."""

    class FakeExtractor:
        slitEdgeOrders: list = []
        nearSlitEdgeOrders = ()
        extractionNotes: list = []
        flatPassHandoff = None
        joinRatios = ()
        curveSamples = ()

        def __init__(self, **kwargs: Any) -> None:
            captured.append(kwargs)
            self.products = kwargs["productsTable"]
            # THE REAL EXTRACTOR REPORTS A ROW ONLY WHEN IT HAS NO PRODUCTS TABLE TO ADD IT TO
            isRowReported = kwargs["writeOrdersTable"] and self.products is False
            self.ordersTableProduct = ORDERS_ROW if isRowReported else None

        def extract(self) -> tuple[Any, Any, Any, dict[str, float], str]:
            return "qc", self.products, pd.DataFrame({"WAVE": [500.0]}), {"4-1": 672.9}, "extraction.fits"

    return FakeExtractor


def _recipe(recipeClass: type, log: Any, monkeypatch: pytest.MonkeyPatch, captured: list[dict[str, Any]]) -> Any:
    """Return a nod or offset recipe whose Horne extraction is a stand-in."""
    recipe = bare_recipe(
        recipeClass,
        log,
        recipeSettings={},
        recipeName="soxs-nod" if recipeClass is soxs_nod else "soxs-offset",
        flatPassHandoffs={},
        extractionNotes=(),
        slitEdgeSpill=False,
        twoDMap="map.fits",
        dispMap="disp.fits",
        settings={},
        sofName="SOF",
        startNightDate="2024-01-02",
        generateReponseCurve=False,
    )
    monkeypatch.setattr(import_module("soxspipe.commonutils"), "horne_extraction", _fake_extractor(captured))
    monkeypatch.setattr(recipe, "_extraction_read_noise", lambda frame: 3.0)
    monkeypatch.setattr(recipe, "_collect_extraction_notes", lambda *_: None)
    return recipe


@pytest.mark.parametrize("recipeClass", [soxs_nod, soxs_offset])
def test_an_extraction_without_single_frame_products_adds_its_orders_table_to_the_recipe_products(
    log: Any, monkeypatch: pytest.MonkeyPatch, recipeClass: type
) -> None:
    # ARRANGE
    captured: list[dict[str, Any]] = []
    recipe = _recipe(recipeClass, log, monkeypatch, captured)
    frame = synthetic_ccd(seed=2718, prepared=True)

    # ACT
    theseProducts, _, _ = recipe._extract_difference(frame, frame, frame, False, (1, "A"), False)

    # ASSERT
    assert captured[0]["writeOrdersTable"] is True
    assert theseProducts is False
    assert recipe.products["product_label"].tolist() == ["EXTRACTED_ORDERS_TABLE_A1"]


def test_an_extraction_with_single_frame_products_leaves_the_row_to_its_products_table(
    log: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    """With ``save_single_frame_extractions`` on, the extractor registers the table in the table it was given."""
    # ARRANGE
    captured: list[dict[str, Any]] = []
    recipe = _recipe(soxs_nod, log, monkeypatch, captured)
    frame = synthetic_ccd(seed=2719, prepared=True)
    singleFrameProducts = recipe.products

    # ACT
    recipe._extract_difference(frame, frame, frame, singleFrameProducts, (1, "A"), False)

    # ASSERT
    assert recipe.products.empty
