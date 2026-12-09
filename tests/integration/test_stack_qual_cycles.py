"""A nod or offset stack sets ``QUAL_STACK_REJECTED`` on a bin where one cycle's spectrum has a row but no data
(DY-2353).

The nod and offset recipes extract each cycle on its own and stack the cycle spectra, so a bin that one of N cycles
cannot contribute to has ``QUAL_STACK_REJECTED`` whatever N is. These tests run the real per-cycle loops of `soxs_nod`
and `soxs_offset` with stubbed extractions.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest
from astropy import units as u

from soxspipe.commonutils.log_wavelength_grid import grid_index, grid_wavelength
from soxspipe.commonutils.qual_bits import QUAL_NO_DATA, QUAL_STACK_REJECTED
from soxspipe.recipes import soxs_nod, soxs_offset
from tests.integration.test_soxs_nod_cycle_characterization import LOG_STEP_KMS
from tests.integration.test_soxs_nod_no_trace import (
    _cycle_loop_recipe,
    _run_nod_cycles,
    _run_offset_cycles,
    passthrough_snr_qcs,  # noqa: F401
)

pytestmark = pytest.mark.integration

FIRST_BIN = int(grid_index(np.array([500.12]), LOG_STEP_KMS)[0])
ORDER_JOINS = {"10-11": 1}


def _cycle_spectrum(fluxes: list[float], qual: list[int]) -> pd.DataFrame:
    """Return the order-merged spectrum of one cycle, whose ``QUAL_NO_DATA`` bins hold flux 0, as the merge writes."""
    count = len(fluxes)
    qual = np.asarray(qual, dtype=np.int32)
    flux = np.where((qual & QUAL_NO_DATA) != 0, 0.0, fluxes)
    waves = grid_wavelength(np.arange(FIRST_BIN, FIRST_BIN + count), LOG_STEP_KMS)
    return pd.DataFrame(
        {
            "WAVE": [wave * u.nm for wave in waves],
            "FLUX_COUNTS": flux,
            "ERR_COUNTS": np.where(flux == 0.0, 0.0, 2.0),
            "QUAL": qual,
            "SKY_COUNTS": np.zeros(count),
            "SNR": np.ones(count),
        }
    )


def test_a_three_cycle_nod_bin_that_loses_one_cycle_gets_stack_rejected_bit(
    log: Any,
    tmp_path: Path,
    passthrough_snr_qcs: None,  # noqa: F811
) -> None:
    # ARRANGE: THE A SPECTRUM OF THE SECOND CYCLE HAS NO DATA IN BIN 1. EVERY OTHER SPECTRUM HAS DATA EVERYWHERE
    recipe = _cycle_loop_recipe(soxs_nod, log, tmp_path, "soxs-nod")
    good = [10.0, 10.0, 10.0]
    cycles = [
        (_cycle_spectrum(good, [0, 0, 0]), _cycle_spectrum(good, [0, 0, 0]), ORDER_JOINS),
        (_cycle_spectrum(good, [0, QUAL_NO_DATA, 0]), _cycle_spectrum(good, [0, 0, 0]), ORDER_JOINS),
        (_cycle_spectrum(good, [0, 0, 0]), _cycle_spectrum(good, [0, 0, 0]), ORDER_JOINS),
    ]

    # ACT
    stacked, _ = _run_nod_cycles(recipe, cycles)

    # ASSERT
    assert list(stacked["QUAL"]) == [0, QUAL_STACK_REJECTED, 0]


def test_a_nod_stack_with_every_cycle_in_every_bin_has_no_stack_rejected_bit(
    log: Any,
    tmp_path: Path,
    passthrough_snr_qcs: None,  # noqa: F811
) -> None:
    # ARRANGE
    recipe = _cycle_loop_recipe(soxs_nod, log, tmp_path, "soxs-nod")
    cycles = [
        (_cycle_spectrum([10.0, 10.0], [0, 0]), _cycle_spectrum([10.0, 10.0], [0, 0]), ORDER_JOINS) for _ in range(3)
    ]

    # ACT
    stacked, _ = _run_nod_cycles(recipe, cycles)

    # ASSERT
    assert list(stacked["QUAL"]) == [0, 0]


def test_a_nod_cycle_with_no_trace_is_not_a_rejected_spectrum(
    log: Any,
    tmp_path: Path,
    passthrough_snr_qcs: None,  # noqa: F811
) -> None:
    # ARRANGE: THE SECOND CYCLE FOUND NO OBJECT TRACE, SO IT LEAVES THE STACK AND THE ON-TARGET LIST
    recipe = _cycle_loop_recipe(soxs_nod, log, tmp_path, "soxs-nod")
    cycles = [
        (_cycle_spectrum([10.0, 10.0], [0, 0]), _cycle_spectrum([10.0, 10.0], [0, 0]), ORDER_JOINS),
        (None, None, None),
        (_cycle_spectrum([10.0, 10.0], [0, 0]), _cycle_spectrum([10.0, 10.0], [0, 0]), ORDER_JOINS),
    ]

    # ACT
    stacked, _ = _run_nod_cycles(recipe, cycles)

    # ASSERT
    assert list(stacked["QUAL"]) == [0, 0]


def test_a_two_cycle_offset_bin_that_loses_one_cycle_gets_stack_rejected_bit(
    log: Any,
    tmp_path: Path,
    passthrough_snr_qcs: None,  # noqa: F811
) -> None:
    # ARRANGE: THE SECOND ON CYCLE HAS NO DATA IN BIN 1
    recipe = _cycle_loop_recipe(soxs_offset, log, tmp_path, "soxs-offset")
    cycles = [
        (_cycle_spectrum([10.0, 10.0, 10.0], [0, 0, 0]), None, ORDER_JOINS),
        (_cycle_spectrum([10.0, 10.0, 10.0], [0, QUAL_NO_DATA, 0]), None, ORDER_JOINS),
    ]

    # ACT
    stacked, _, _ = _run_offset_cycles(recipe, cycles)

    # ASSERT
    assert list(stacked["QUAL"]) == [0, QUAL_STACK_REJECTED, 0]


def test_a_one_cycle_offset_stack_has_no_stack_rejected_bit(
    log: Any,
    tmp_path: Path,
    passthrough_snr_qcs: None,  # noqa: F811
) -> None:
    # ARRANGE
    recipe = _cycle_loop_recipe(soxs_offset, log, tmp_path, "soxs-offset")
    cycles = [(_cycle_spectrum([10.0, 10.0], [0, 0]), None, ORDER_JOINS)]

    # ACT
    stacked, _, _ = _run_offset_cycles(recipe, cycles)

    # ASSERT
    assert list(stacked["QUAL"]) == [0, 0]


def test_the_cycle_stack_median_and_error_match_a_stack_of_the_two_concatenated_positions(
    log: Any,
    tmp_path: Path,
    passthrough_snr_qcs: None,  # noqa: F811
) -> None:
    # ARRANGE: THREE CYCLES WITH DIFFERENT FLUXES. THE RECIPE USED TO STACK ONE CONCATENATION OF EACH POSITION
    recipe = _cycle_loop_recipe(soxs_nod, log, tmp_path, "soxs-nod")
    pairs = [(_cycle_spectrum([10.0 * k] * 2, [0, 0]), _cycle_spectrum([float(k)] * 2, [0, 0])) for k in (1, 2, 4)]
    cycles = [(first, second, ORDER_JOINS) for first, second in pairs]

    # ACT
    stacked, _ = _run_nod_cycles(recipe, cycles)
    concatenated, _ = recipe.stack_extractions(
        [pd.concat([first for first, _ in pairs]), pd.concat([second for _, second in pairs])], orderJoins=ORDER_JOINS
    )

    # ASSERT: THE MEDIAN OF 1, 2, 4, 10, 20 AND 40 IS 7
    assert list(stacked["FLUX_COUNTS"]) == pytest.approx([7.0, 7.0])
    assert list(stacked["ERR_COUNTS"]) == pytest.approx(list(concatenated["ERR_COUNTS"]))
    assert list(stacked["FLUX_COUNTS"]) == pytest.approx(list(concatenated["FLUX_COUNTS"]))
