"""The two O11 Hg I 6d-5f sets of the single-pinhole NIR line table carry the wavelengths the arcs show (DY-2495).

Hg I 1711.631 nm moves to 1711.671 nm and 1720.603 nm to 1720.641 nm, in every row of each set. The values come from the
ruling of 2026-11-30 (the arc-implied wavelengths), not from the table.
"""

from __future__ import annotations

import pytest

from tests.unit._nir_line_tables import (
    HGI_5F_ARC_LINES,
    MPH_TABLE,
    OBSERVED_WAVELENGTH_ATOL_NM,
    SPH_TABLE,
    read_table,
    set_rows,
)

pytestmark = pytest.mark.unit


@pytest.mark.parametrize(("order", "ion", "ritz", "arc", "rowCount"), HGI_5F_ARC_LINES)
def test_hgi_5f_set_carries_the_arc_wavelength_in_every_row(
    order: int, ion: str, ritz: float, arc: float, rowCount: int
) -> None:
    # ARRANGE
    table = read_table(SPH_TABLE)

    # ACT
    arcRows = set_rows(table, order, ion, arc, OBSERVED_WAVELENGTH_ATOL_NM)

    # ASSERT
    assert len(arcRows) == rowCount


@pytest.mark.parametrize(("order", "ion", "ritz", "arc", "rowCount"), HGI_5F_ARC_LINES)
def test_hgi_5f_set_no_longer_carries_the_ritz_wavelength(
    order: int, ion: str, ritz: float, arc: float, rowCount: int
) -> None:
    # ARRANGE
    table = read_table(SPH_TABLE)

    # ACT
    ritzRows = set_rows(table, order, ion, ritz)

    # ASSERT
    assert len(ritzRows) == 0


@pytest.mark.parametrize(("order", "ion", "ritz", "arc", "rowCount"), HGI_5F_ARC_LINES)
def test_multi_pinhole_table_carries_neither_wavelength_of_the_set(
    order: int, ion: str, ritz: float, arc: float, rowCount: int
) -> None:
    # ARRANGE
    table = read_table(MPH_TABLE)

    # ACT
    rows = len(set_rows(table, order, ion, ritz)) + len(set_rows(table, order, ion, arc))

    # ASSERT
    assert rows == 0
