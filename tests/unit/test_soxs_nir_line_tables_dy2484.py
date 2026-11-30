"""Contracts the two packaged SOXS NIR pinhole line tables share after DY-2484.

Hg I 1692.027 nm moves to 1692.090 nm in orders 11 and 12, and the Ne I 1716.194 nm set leaves order 11. The values
come from the ruling of 2026-11-29, not from the tables. The order 11 checksum also reverts the two Hg I sets that
DY-2495 moves in the single-pinhole table.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
import pytest

from tests.unit._nir_line_tables import (
    HGI_5F_ARC_LINES,
    HGI_1692_ARC_LINES,
    MPH_TABLE,
    NEI_1716_ATOL_NM,
    NEI_1716_NM,
    NEI_1716_ORDER,
    O11_HGI_OBSERVED_LINES,
    OBSERVED_WAVELENGTH_ATOL_NM,
    PINHOLES_PER_LINE,
    SPH_TABLE,
    read_table,
    set_mask,
    set_rows,
    untouched_rows_checksum,
    with_ritz_wavelengths,
)

pytestmark = pytest.mark.unit


class TableContract(NamedTuple):
    """What one table must hold in order 11 once the Ne I 1716.194 nm set is gone."""

    name: str
    # ROWS OF ORDER 11 ON DEVELOP 52288ba0, AND THE ROWS OF THE Ne I 1716.194 nm SET AMONG THEM
    o11RowsBefore: int
    neRows: int
    # SHA-256 OF EVERY ORDER 11 ROW ON DEVELOP 52288ba0 BUT THAT SET, ONCE THE HgI SETS OF O11_HGI_OBSERVED_LINES,
    # HGI_1692_ARC_LINES AND HGI_5F_ARC_LINES ARE MOVED BACK TO RITZ: NO PINHOLE POSITION OR OTHER ORDER 11 ROW
    # CHANGED. BEFORE DY-2470 THE FULL BLOCK HASHED TO 448f47fc... (MPH) AND 12c276d2... (SPH)
    o11Checksum: str


CONTRACTS = [
    pytest.param(
        TableContract(MPH_TABLE, 180, 9, "1d60a315aa17eec3a157cf13b389d64c577e26dd2ddaf7e26f9bb2638a441158"),
        id="multi-pinhole",
    ),
    pytest.param(
        TableContract(SPH_TABLE, 299, 5, "45920b42bf7370ba5493a688366e7864ac3efb300cdc49bce74d77b401567ec6"),
        id="single-pinhole",
    ),
]


@pytest.mark.parametrize("contract", CONTRACTS)
@pytest.mark.parametrize(("order", "ion", "ritz", "arc"), HGI_1692_ARC_LINES)
def test_hgi_1692_set_carries_the_arc_wavelength(
    contract: TableContract, order: int, ion: str, ritz: float, arc: float
) -> None:
    # ARRANGE
    table = read_table(contract.name)

    # ACT
    arcRows = set_rows(table, order, ion, arc, OBSERVED_WAVELENGTH_ATOL_NM)
    ritzRows = set_rows(table, order, ion, ritz)

    # ASSERT
    assert sorted(arcRows["slit_index"]) == list(range(PINHOLES_PER_LINE))
    assert len(ritzRows) == 0


@pytest.mark.parametrize("contract", CONTRACTS)
def test_nei_1716_set_is_absent_from_order_11(contract: TableContract) -> None:
    # ARRANGE
    table = read_table(contract.name)

    # ACT
    rowCount = int(set_mask(table, NEI_1716_ORDER, "NeI", NEI_1716_NM, NEI_1716_ATOL_NM).sum())

    # ASSERT
    assert rowCount == 0


@pytest.mark.parametrize("contract", CONTRACTS)
def test_order_11_row_count_drops_by_the_nei_1716_set(contract: TableContract) -> None:
    # ARRANGE
    table = read_table(contract.name)

    # ACT
    rowCount = int(np.sum(np.asarray(table["order"]) == NEI_1716_ORDER))

    # ASSERT
    assert rowCount == contract.o11RowsBefore - contract.neRows


@pytest.mark.parametrize("contract", CONTRACTS)
def test_order_11_differs_from_develop_only_by_the_moved_hgi_wavelengths_and_the_removed_nei_set(
    contract: TableContract,
) -> None:
    # ARRANGE
    table = with_ritz_wavelengths(
        read_table(contract.name), O11_HGI_OBSERVED_LINES + HGI_1692_ARC_LINES + HGI_5F_ARC_LINES
    )

    # ACT
    checksum = untouched_rows_checksum(table, NEI_1716_ORDER, [])

    # ASSERT
    assert checksum == contract.o11Checksum
