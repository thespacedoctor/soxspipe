"""The per-order ``_EXTRACTED_ORDERS`` table of an extraction that saves no other product (DY-2718).

The nod and offset recipes extract each difference frame with no products table, so no single-frame spectrum is
written. They still ask for the per-order table, which the stare recipe always writes, so per-order diagnostics work
in every observing mode.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from astropy.io import fits

from tests.factories import qc_table
from tests.unit.test_horne_extraction_helpers import _configure_synthetic_orchestration

pytestmark = pytest.mark.unit


def _extract_without_products(
    log: object,
    monkeypatch: pytest.MonkeyPatch,
    productDir: Path,
    writeOrdersTable: bool,
    notFlattened: str = "",
) -> tuple[object, object]:
    """Run ``extract`` with no products table into the empty ``productDir``; return the extractor and its products."""
    extractor, _, _ = _configure_synthetic_orchestration(log, monkeypatch, products=False)
    extractor.recipeName = "soxs-nod"
    extractor.qc = qc_table()
    extractor.filenameTemplate = "SYNTHETIC.fits"
    productDir.mkdir()
    extractor.productDir = str(productDir)
    extractor.noddingSequence = "_A1"
    extractor.notFlattened = notFlattened
    extractor.writeOrdersTable = writeOrdersTable

    _, products, _, _, _ = extractor.extract()

    return extractor, products


def test_an_extraction_with_no_products_writes_the_orders_table_when_asked(
    log: object, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    # ARRANGE
    productDir = tmp_path / "products"

    # ACT
    extractor, products = _extract_without_products(log, monkeypatch, productDir, writeOrdersTable=True)

    # ASSERT
    assert products is False
    assert sorted(path.name for path in productDir.iterdir()) == ["SYNTHETIC_EXTRACTED_ORDERS_A1.fits"]
    with fits.open(productDir / "SYNTHETIC_EXTRACTED_ORDERS_A1.fits") as hdus:
        assert hdus[0].header["PRO_CATG"] == "SCI_SLIT_FLUX_VIS"
        assert {"order", "wavelengthMean", "extractedFluxOptimal"} <= set(hdus[1].columns.names)
    row = extractor.ordersTableProduct
    assert row["product_label"].tolist() == ["EXTRACTED_ORDERS_TABLE_A1"]
    assert row["file_name"].tolist() == ["SYNTHETIC_EXTRACTED_ORDERS_A1.fits"]
    assert row["file_path"].tolist() == [str(productDir / "SYNTHETIC_EXTRACTED_ORDERS_A1.fits")]
    assert row["soxspipe_recipe"].tolist() == ["soxs-nod"]


def test_an_extraction_with_no_products_writes_nothing_by_default(
    log: object, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    # ARRANGE
    productDir = tmp_path / "products"

    # ACT
    extractor, products = _extract_without_products(log, monkeypatch, productDir, writeOrdersTable=False)

    # ASSERT
    assert products is False
    assert not list(productDir.iterdir())
    assert extractor.ordersTableProduct is None


def test_a_not_flattened_orders_table_is_written_but_not_registered(
    log: object, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """As in the stare recipe, the not-flattened table is written and has no row in the products table."""
    # ARRANGE
    productDir = tmp_path / "products"

    # ACT
    extractor, _ = _extract_without_products(
        log, monkeypatch, productDir, writeOrdersTable=True, notFlattened="_NOTFLAT"
    )

    # ASSERT
    assert [path.name for path in productDir.iterdir()] == ["SYNTHETIC_EXTRACTED_ORDERS_A1_NOTFLAT.fits"]
    assert extractor.ordersTableProduct is None
