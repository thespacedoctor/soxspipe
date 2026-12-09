"""A stack sets ``QUAL_STACK_REJECTED`` on a bin where a frame has a row but cannot contribute, and carries the other
bits (DY-2353).

A frame is rejected from a bin when its spectrum has a row there but no data (``QUAL_NO_DATA``) or a flux that is not
finite. A spectrum with no row in the bin is not rejected there. A bin that no frame contributes to has ``QUAL_NO_DATA``
alone: its frames were empty before the stack, and the stack left no frame out. ``QUAL_NO_DATA``, ``QUAL_MASKED_PIXEL``
and ``QUAL_SLIT_EDGE`` of the contributing spectra reach the stack by bitwise OR.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pytest
from astropy.table import Table

from soxspipe.commonutils.qual_bits import QUAL_MASKED_PIXEL, QUAL_NO_DATA, QUAL_SLIT_EDGE, QUAL_STACK_REJECTED
from soxspipe.recipes import soxs_nod, soxs_stare
from tests.unit.test_stack_by_bin_index import FIRST_BIN, _recipe
from tests.unit.test_stack_qual import _flagged_spectrum

pytestmark = pytest.mark.unit


@pytest.fixture
def nod(log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> soxs_nod:
    return _recipe(soxs_nod, log, tmp_path, monkeypatch, "soxs")


@pytest.fixture
def stare(log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> soxs_stare:
    return _recipe(soxs_stare, log, tmp_path, monkeypatch, "soxs")


def test_stack_rejected_bit_is_not_set_when_every_spectrum_contributes_to_every_bin(nod: soxs_nod) -> None:
    # ARRANGE
    first = _flagged_spectrum(FIRST_BIN, [10.0, 10.0, 10.0], [0, 0, 0])
    second = _flagged_spectrum(FIRST_BIN, [20.0, 20.0, 20.0], [0, 0, 0])

    # ACT
    stacked, _ = nod.stack_extractions([first, second])

    # ASSERT
    assert list(stacked["QUAL"]) == [0, 0, 0]


def test_stack_rejected_bit_is_set_on_a_bin_where_one_spectrum_has_no_data(nod: soxs_nod) -> None:
    # ARRANGE: BIN 1 HAS NO DATA IN SPECTRUM A ONLY
    first = _flagged_spectrum(FIRST_BIN, [10.0, 0.0, 10.0], [0, QUAL_NO_DATA, 0])
    second = _flagged_spectrum(FIRST_BIN, [10.0, 20.0, 10.0], [0, 0, 0])

    # ACT
    stacked, _ = nod.stack_extractions([first, second])

    # ASSERT: ONLY THE BIN THAT LOST A SPECTRUM CARRIES THE BIT, AND IT IS NOT FLAGGED AS HAVING NO DATA
    assert list(stacked["QUAL"]) == [0, QUAL_STACK_REJECTED, 0]


def test_a_bin_that_a_spectrum_has_no_row_for_has_no_stack_rejected_bit(nod: soxs_nod) -> None:
    # ARRANGE: SPECTRUM A COVERS BINS 0 TO 1, SPECTRUM B COVERS BINS 1 TO 2
    first = _flagged_spectrum(FIRST_BIN, [10.0, 10.0], [0, 0])
    second = _flagged_spectrum(FIRST_BIN + 1, [30.0, 30.0], [0, 0])

    # ACT
    stacked, _ = nod.stack_extractions([first, second])

    # ASSERT
    assert list(stacked["QUAL"]) == [0, 0, 0]


def test_stack_rejected_bit_is_set_on_a_bin_where_a_spectrum_has_a_nan_flux(nod: soxs_nod) -> None:
    # ARRANGE
    first = _flagged_spectrum(FIRST_BIN, [10.0, np.nan], [0, 0])
    second = _flagged_spectrum(FIRST_BIN, [20.0, 20.0], [0, 0])

    # ACT
    stacked, _ = nod.stack_extractions([first, second])

    # ASSERT
    assert list(stacked["QUAL"]) == [0, QUAL_STACK_REJECTED]
    assert list(stacked["FLUX_COUNTS"]) == pytest.approx([15.0, 20.0])


def test_stack_rejected_bit_is_set_in_a_stack_of_three_when_one_spectrum_has_no_data(nod: soxs_nod) -> None:
    # ARRANGE: THE THIRD SPECTRUM HAS NO DATA IN BIN 0, SO TWO OF THE THREE CONTRIBUTE
    spectra = [
        _flagged_spectrum(FIRST_BIN, [10.0, 10.0], [0, 0]),
        _flagged_spectrum(FIRST_BIN, [20.0, 20.0], [0, 0]),
        _flagged_spectrum(FIRST_BIN, [0.0, 30.0], [QUAL_NO_DATA, 0]),
    ]

    # ACT
    stacked, _ = nod.stack_extractions(spectra)

    # ASSERT
    assert list(stacked["QUAL"]) == [QUAL_STACK_REJECTED, 0]


def test_a_bin_with_no_data_in_every_spectrum_has_no_data_bit_alone(nod: soxs_nod) -> None:
    # ARRANGE
    first = _flagged_spectrum(FIRST_BIN, [10.0, 0.0], [0, QUAL_NO_DATA])
    second = _flagged_spectrum(FIRST_BIN, [20.0, 0.0], [0, QUAL_NO_DATA])

    # ACT
    stacked, _ = nod.stack_extractions([first, second])

    # ASSERT
    assert list(stacked["QUAL"]) == [0, QUAL_NO_DATA]


def test_stack_rejected_bit_joins_the_masked_pixel_and_slit_edge_bits_of_the_spectra_that_contribute(
    nod: soxs_nod,
) -> None:
    # ARRANGE: SPECTRUM C HAS NO DATA IN BIN 0, SO ONLY A AND B CARRY THEIR BITS INTO IT
    first = _flagged_spectrum(FIRST_BIN, [10.0, 10.0], [QUAL_MASKED_PIXEL, 0])
    second = _flagged_spectrum(FIRST_BIN, [10.0, 10.0], [QUAL_SLIT_EDGE, 0])
    third = _flagged_spectrum(FIRST_BIN, [0.0, 10.0], [QUAL_NO_DATA, 0])

    # ACT
    stacked, _ = nod.stack_extractions([first, second, third])

    # ASSERT
    assert list(stacked["QUAL"]) == [QUAL_MASKED_PIXEL | QUAL_SLIT_EDGE | QUAL_STACK_REJECTED, 0]


def test_an_input_stack_rejected_bit_reaches_the_stack(nod: soxs_nod) -> None:
    # ARRANGE: AN INPUT THAT IS ALREADY A STACK CARRIES QUAL_STACK_REJECTED IN BIN 0
    first = _flagged_spectrum(FIRST_BIN, [10.0, 10.0], [QUAL_STACK_REJECTED, 0])
    second = _flagged_spectrum(FIRST_BIN, [10.0, 10.0], [0, 0])

    # ACT
    stacked, _ = nod.stack_extractions([first, second])

    # ASSERT
    assert list(stacked["QUAL"]) == [QUAL_STACK_REJECTED, 0]


def test_a_position_with_no_spectrum_is_not_a_rejected_frame(nod: soxs_nod) -> None:
    # ARRANGE: A NOD POSITION THAT FOUND NO TRACE PASSES None, AND LEAVES THE ON-TARGET LIST
    only = _flagged_spectrum(FIRST_BIN, [10.0, 10.0], [0, 0])

    # ACT
    stacked, _ = nod.stack_extractions([only, None])

    # ASSERT
    assert list(stacked["QUAL"]) == [0, 0]


def test_the_stare_stack_of_a_nodding_sof_sets_stack_rejected_bit_too(stare: soxs_stare) -> None:
    # ARRANGE
    first = _flagged_spectrum(FIRST_BIN, [10.0, 0.0], [0, QUAL_NO_DATA])
    second = _flagged_spectrum(FIRST_BIN, [10.0, 20.0], [0, 0])

    # ACT
    stacked, _ = stare.stack_extractions([first, second])

    # ASSERT
    assert list(stacked["QUAL"]) == [0, QUAL_STACK_REJECTED]


def test_the_written_stack_holds_stack_rejected_bit(nod: soxs_nod) -> None:
    # ARRANGE
    first = _flagged_spectrum(FIRST_BIN, [10.0, 0.0], [0, QUAL_NO_DATA])
    second = _flagged_spectrum(FIRST_BIN, [10.0, 20.0], [0, 0])

    # ACT
    _, filePath = nod.stack_extractions([first, second])

    # ASSERT
    assert list(Table.read(filePath)["QUAL"]) == [0, QUAL_STACK_REJECTED]


@pytest.mark.parametrize("badFlux", [np.nan, np.inf, -np.inf])
def test_a_row_whose_flux_is_not_finite_passes_none_of_its_bits_to_the_bin(nod: soxs_nod, badFlux: float) -> None:
    # ARRANGE: SPECTRUM A HAS A NON-FINITE FLUX AND QUAL_MASKED_PIXEL IN BIN 0, SO IT DOES NOT CONTRIBUTE THERE
    first = _flagged_spectrum(FIRST_BIN, [badFlux, 10.0], [QUAL_MASKED_PIXEL, 0])
    second = _flagged_spectrum(FIRST_BIN, [20.0, 20.0], [0, 0])

    # ACT
    stacked, _ = nod.stack_extractions([first, second])

    # ASSERT
    assert list(stacked["QUAL"]) == [QUAL_STACK_REJECTED, 0]


def test_a_bin_with_a_nan_flux_in_every_spectrum_has_no_data_bit_alone_and_holds_zero(nod: soxs_nod) -> None:
    # ARRANGE
    first = _flagged_spectrum(FIRST_BIN, [10.0, np.nan], [0, 0])
    second = _flagged_spectrum(FIRST_BIN, [20.0, np.nan], [0, 0])

    # ACT
    stacked, _ = nod.stack_extractions([first, second])

    # ASSERT
    assert list(stacked["QUAL"]) == [0, QUAL_NO_DATA]
    assert stacked["FLUX_COUNTS"][1] == 0.0
    assert stacked["ERR_COUNTS"][1] == 0.0
