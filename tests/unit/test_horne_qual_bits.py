"""The SOXS merged spectrum has a QUAL column with bits 1, 2 and 4 for each bin (DY-2352).

Bit 1: every input pixel of the bin is gone (no overlapping pixel, or all of them left out by the variance clip). The
flux and error of the bin stay 0. Bits 2 and 4: any input pixel with a weight above 0 carries them: a pixel the
extraction rejected or that the bad-pixel mask flagged (2), and a slice cut off by the slit edge (4).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from soxspipe.commonutils.horne_extraction import horne_extraction
from soxspipe.commonutils.log_wavelength_grid import grid_index
from soxspipe.commonutils.qual_bits import QUAL_MASKED_PIXEL, QUAL_NO_DATA, QUAL_SLIT_EDGE
from tests.factories import soxs_merge_extractor

pytestmark = pytest.mark.unit

NIR_STEP_KMS = 13.16


def _extractor(log: object) -> horne_extraction:
    return soxs_merge_extractor(log, "NIR")


def _order(order: int, start: float, count: int, flux: float, qual: int | None = 0) -> pd.DataFrame:
    table = pd.DataFrame(
        {
            "order": order,
            "wavelengthMean": start + 0.05 * np.arange(count),
            "pixelScaleNm": 0.05,
            "extractedFluxOptimal": flux,
            "extractedFluxBoxcar": flux,
            "extractedFluxBoxcarRobust": flux,
            "varianceSpectrum": 4.0,
            "skyFlux": 1.5,
        }
    )
    if qual is not None:
        table["qual"] = qual
    return table


def _qual(merged: pd.DataFrame) -> np.ndarray:
    return np.asarray(merged["QUAL"])


def _bin_position(merged: pd.DataFrame, wavelength: float) -> int:
    waves = merged["WAVE"].values.value
    return int(grid_index(wavelength, NIR_STEP_KMS)) - int(grid_index(waves[0], NIR_STEP_KMS))


def test_the_merged_spectrum_has_an_integer_qual_column_that_is_zero_when_nothing_is_flagged(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)

    # ACT
    merged, _ = extractor.merge_extracted_orders(_order(10, 1000.0, 400, 50.0))

    # ASSERT
    assert "QUAL" in merged.columns
    assert np.issubdtype(_qual(merged).dtype, np.integer)
    assert len(merged["QUAL"]) == len(merged["WAVE"])
    assert not _qual(merged).any()


def test_an_extraction_table_without_a_qual_column_gives_a_zero_qual_column(log: object) -> None:
    # ARRANGE: A TABLE WRITTEN BEFORE THE EXTRACTION KEPT ITS FLAGS
    extractor = _extractor(log)

    # ACT
    merged, _ = extractor.merge_extracted_orders(_order(10, 1000.0, 400, 50.0, qual=None))

    # ASSERT
    assert not _qual(merged).any()


def test_a_gap_between_orders_keeps_its_rows_with_bit_1_and_zero_flux_and_error(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    orders = pd.concat([_order(10, 1031.5, 400, 150.0), _order(11, 1000.0, 400, 80.0)], ignore_index=True)

    # ACT
    merged, _ = extractor.merge_extracted_orders(orders)

    # ASSERT: THE ROWS OF THE GAP ARE THERE, FLAGGED, AND HOLD 0 (NOT NAN AND NOT A LARGE ERROR)
    noData = extractor.noDataBins
    assert noData.any()
    assert len(merged) == len(noData)
    np.testing.assert_array_equal(_qual(merged)[noData], QUAL_NO_DATA)
    np.testing.assert_array_equal(_qual(merged)[~noData] & QUAL_NO_DATA, 0)
    assert (merged["FLUX_COUNTS"].values.value[noData] == 0.0).all()
    assert (merged["ERR_COUNTS"].values.value[noData] == 0.0).all()


def test_a_bin_that_loses_every_pixel_to_the_variance_clip_gets_bit_1(log: object) -> None:
    # ARRANGE: A RUN OF 5 SPIKES IN THE MIDDLE OF A FLAT ORDER IS LEFT OUT, SO THE BINS INSIDE IT HAVE NO PIXEL LEFT
    extractor = _extractor(log)
    orders = _order(10, 1000.0, 400, 1000.0)
    orders.loc[198:202, ["extractedFluxOptimal", "varianceSpectrum", "skyFlux"]] = [-2.0e6, 5.0e12, 5.0e5]

    # ACT
    merged, _ = extractor.merge_extracted_orders(orders)

    # ASSERT: THE FLAGGED BINS ARE EXACTLY THE ONES WITH NO DATA, AND THEY HOLD 0
    flagged = (_qual(merged) & QUAL_NO_DATA).astype(bool)
    assert flagged.any()
    np.testing.assert_array_equal(flagged, extractor.noDataBins)
    assert (merged["FLUX_COUNTS"].values.value[flagged] == 0.0).all()
    assert (merged["ERR_COUNTS"].values.value[flagged] == 0.0).all()


def test_a_bin_that_loses_only_some_of_its_pixels_to_the_variance_clip_gets_no_flag(log: object) -> None:
    # ARRANGE: THE SPIKE IS LEFT OUT, BUT THE BINS THAT ONLY PART OF ITS PIXEL OVERLAPS KEEP THE NEIGHBOUR'S PIXEL
    extractor = _extractor(log)
    orders = _order(10, 1000.0, 400, 1000.0)
    orders.loc[200, ["extractedFluxOptimal", "varianceSpectrum", "skyFlux"]] = [-2.0e6, 5.0e12, 5.0e5]
    spikeEdge = 1000.0 + 0.05 * 200 - 0.025

    # ACT
    merged, _ = extractor.merge_extracted_orders(orders)

    # ASSERT: THE BIN ON THE EDGE OF THE SPIKE'S PIXEL HAS DATA AND NO FLAG
    position = _bin_position(merged, spikeEdge)
    assert not extractor.noDataBins[position]
    assert _qual(merged)[position] == 0


def test_a_masked_slice_sets_bit_2_on_the_bins_it_overlaps_and_no_other(log: object) -> None:
    # ARRANGE: SLICE 100 (1005.0 NM) HAS A MASKED PIXEL
    extractor = _extractor(log)
    orders = _order(10, 1000.0, 400, 50.0)
    orders.loc[100, "qual"] = QUAL_MASKED_PIXEL

    # ACT
    merged, _ = extractor.merge_extracted_orders(orders)

    # ASSERT
    qual = _qual(merged)
    assert qual[_bin_position(merged, 1005.0)] == QUAL_MASKED_PIXEL
    assert qual[_bin_position(merged, 1003.0)] == 0
    assert qual[_bin_position(merged, 1008.0)] == 0
    assert set(np.unique(qual)) == {0, QUAL_MASKED_PIXEL}


def test_a_slit_edge_slice_sets_bit_4(log: object) -> None:
    # ARRANGE
    extractor = _extractor(log)
    orders = _order(10, 1000.0, 400, 50.0)
    orders.loc[100, "qual"] = QUAL_SLIT_EDGE

    # ACT
    merged, _ = extractor.merge_extracted_orders(orders)

    # ASSERT
    assert _qual(merged)[_bin_position(merged, 1005.0)] == QUAL_SLIT_EDGE


def test_bits_2_and_4_of_neighbouring_slices_meet_in_the_bin_they_both_overlap(log: object) -> None:
    # ARRANGE: SLICES 100 AND 101 MEET AT 1005.025 NM
    extractor = _extractor(log)
    orders = _order(10, 1000.0, 400, 50.0)
    orders.loc[100, "qual"] = QUAL_MASKED_PIXEL
    orders.loc[101, "qual"] = QUAL_SLIT_EDGE

    # ACT
    merged, _ = extractor.merge_extracted_orders(orders)

    # ASSERT
    assert _qual(merged)[_bin_position(merged, 1005.025)] == QUAL_MASKED_PIXEL | QUAL_SLIT_EDGE


def test_the_bits_of_a_slice_the_variance_clip_leaves_out_do_not_reach_the_bins(log: object) -> None:
    # ARRANGE: THE SPIKE SLICE IS MASKED TOO, BUT IT HAS NO WEIGHT AFTER THE CLIP
    extractor = _extractor(log)
    orders = _order(10, 1000.0, 400, 1000.0)
    orders.loc[200, ["extractedFluxOptimal", "varianceSpectrum", "skyFlux", "qual"]] = [
        -2.0e6,
        5.0e12,
        5.0e5,
        QUAL_MASKED_PIXEL | QUAL_SLIT_EDGE,
    ]

    # ACT
    merged, _ = extractor.merge_extracted_orders(orders)

    # ASSERT
    assert not (_qual(merged) & (QUAL_MASKED_PIXEL | QUAL_SLIT_EDGE)).any()


def test_the_bits_follow_the_order_each_bin_is_cut_from(log: object) -> None:
    # ARRANGE: ONLY THE RED ORDER IS MASKED. THE ORDERS OVERLAP FROM 1005 TO 1010 NM AND JOIN AT 1007.5 NM
    extractor = _extractor(log)
    red = _order(10, 1005.0, 200, 100.0, qual=QUAL_MASKED_PIXEL)
    blue = _order(11, 995.0, 300, 200.0, qual=0)

    # ACT
    merged, joins = extractor.merge_extracted_orders(pd.concat([red, blue], ignore_index=True))

    # ASSERT
    waves = merged["WAVE"].values.value
    np.testing.assert_array_equal(_qual(merged)[waves > joins["10-11"]], QUAL_MASKED_PIXEL)
    np.testing.assert_array_equal(_qual(merged)[waves < joins["10-11"]], 0)


def test_the_bit_values_are_the_ones_the_phase_3_spec_fixes() -> None:
    # ARRANGE
    from soxspipe.commonutils import qual_bits

    # ASSERT
    assert (qual_bits.QUAL_NO_DATA, qual_bits.QUAL_MASKED_PIXEL, qual_bits.QUAL_SLIT_EDGE) == (1, 2, 4)


def test_the_residual_clip_bit_is_16_and_does_not_overlap_the_other_bits() -> None:
    # ARRANGE
    from soxspipe.commonutils import qual_bits

    # ASSERT: BIT 8 IS THE STACK REJECT, SO THE CLIP REJECT TAKES THE NEXT FREE BIT
    assert qual_bits.QUAL_CLIP_REJECTED == 16
    assert qual_bits.QUAL_STACK_REJECTED == 8
