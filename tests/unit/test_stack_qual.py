"""A stack leaves out the bins with ``QUAL_NO_DATA`` and combines the other QUAL bits per bin (DY-2352).

A bin with ``QUAL_NO_DATA`` holds flux 0 and error 0. Taking its 0 into the median would pull the stack down, and
weighting it by 1/sigma^2 would give it infinite weight. A bin takes ``QUAL_MASKED_PIXEL`` and ``QUAL_SLIT_EDGE`` from
the spectra that contribute to it. A bin that no spectrum contributes to keeps its row with ``QUAL_NO_DATA``, flux 0 and
error 0.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest
from astropy.table import Table

from soxspipe.commonutils.qual_bits import QUAL_MASKED_PIXEL, QUAL_NO_DATA, QUAL_SLIT_EDGE, QUAL_STACK_REJECTED
from soxspipe.recipes import soxs_nod
from tests.unit.test_stack_by_bin_index import FIRST_BIN, _grid, _recipe, _spectrum

pytestmark = pytest.mark.unit


@pytest.fixture
def nod(log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> soxs_nod:
    return _recipe(soxs_nod, log, tmp_path, monkeypatch, "soxs")


def _flagged_spectrum(first: int, fluxes: list[float], qual: list[int], variances: list[float] | None = None):
    """Return a merged spectrum whose ``QUAL_NO_DATA`` rows hold flux 0, error 0 and no SNR, as merged."""
    count = len(fluxes)
    qual = np.asarray(qual, dtype=np.int32)
    isNoData = (qual & QUAL_NO_DATA) != 0
    variances = np.full(count, 4.0) if variances is None else np.asarray(variances, dtype=float)
    spectrum = _spectrum(_grid(first, count), np.where(isNoData, 0.0, fluxes), np.where(isNoData, 0.0, variances))
    spectrum["SNR"] = np.where(isNoData, np.nan, 5.0)
    spectrum["QUAL"] = qual
    return spectrum


def test_a_bin_with_no_data_bit_in_one_spectrum_takes_the_value_of_the_other_not_the_mean_with_zero(
    nod: soxs_nod,
) -> None:
    # ARRANGE: BIN 1 HAS NO DATA IN SPECTRUM A. SPECTRUM B HOLDS 20 WITH A VARIANCE OF 16
    first = _flagged_spectrum(FIRST_BIN, [10.0, 0.0, 10.0], [0, QUAL_NO_DATA, 0])
    second = _flagged_spectrum(FIRST_BIN, [10.0, 20.0, 10.0], [0, 0, 0], [4.0, 16.0, 4.0])

    # ACT
    stacked, _ = nod.stack_extractions([first, second])

    # ASSERT: THE MEDIAN OF ONE SPECTRUM IS ITS OWN VALUE, AND SO IS ITS VARIANCE
    assert list(stacked["FLUX_COUNTS"]) == pytest.approx([10.0, 20.0, 10.0])
    assert float(stacked["ERR_COUNTS"][1]) ** 2 == pytest.approx(16.0)
    assert list(stacked["QUAL"]) == [0, QUAL_STACK_REJECTED, 0]


def test_a_bin_with_no_data_bit_in_every_spectrum_keeps_its_row_with_zero_flux_error_and_no_data_bit(
    nod: soxs_nod,
) -> None:
    # ARRANGE: BIN 1 IS IN THE GAP BETWEEN TWO ORDERS IN BOTH SPECTRA
    first = _flagged_spectrum(FIRST_BIN, [10.0, 0.0, 10.0], [0, QUAL_NO_DATA, 0])
    second = _flagged_spectrum(FIRST_BIN, [20.0, 0.0, 20.0], [0, QUAL_NO_DATA, 0])

    # ACT
    stacked, filePath = nod.stack_extractions([first, second])

    # ASSERT: THREE ROWS, AND THE MIDDLE ONE HOLDS 0 (NOT NAN, NOT A LARGE ERROR). ITS SNR IS NAN, AS IN THE MERGE
    assert len(stacked) == 3
    assert stacked["FLUX_COUNTS"][1] == 0.0
    assert stacked["ERR_COUNTS"][1] == 0.0
    assert stacked["SKY_COUNTS"][1] == 0.0
    assert list(stacked["QUAL"]) == [0, QUAL_NO_DATA, 0]
    assert np.isnan(Table.read(filePath, mask_invalid=False)["SNR"][1])


def test_a_bin_that_only_some_spectra_cover_takes_the_value_of_those_that_do(nod: soxs_nod) -> None:
    # ARRANGE: SPECTRUM A COVERS BINS 0 TO 1, SPECTRUM B COVERS BINS 1 TO 2, SO BIN 0 AND BIN 2 HAVE ONE SPECTRUM
    first = _flagged_spectrum(FIRST_BIN, [10.0, 10.0], [0, 0])
    second = _flagged_spectrum(FIRST_BIN + 1, [30.0, 30.0], [0, 0])

    # ACT
    stacked, _ = nod.stack_extractions([first, second])

    # ASSERT: A SPECTRUM WITH NO ROW IN A BIN IS NOT REJECTED THERE, SO THE END BINS HAVE NO QUAL_STACK_REJECTED
    assert list(stacked["FLUX_COUNTS"]) == pytest.approx([10.0, 20.0, 30.0])
    assert list(stacked["QUAL"]) == [0, 0, 0]


def test_masked_pixel_and_slit_edge_of_every_contributing_spectrum_reach_the_bin(nod: soxs_nod) -> None:
    # ARRANGE: THE TWO SPECTRA CARRY DIFFERENT BITS IN BIN 0, AND ONLY SPECTRUM A CARRIES QUAL_MASKED_PIXEL IN BIN 1
    first = _flagged_spectrum(FIRST_BIN, [10.0, 10.0, 10.0], [QUAL_MASKED_PIXEL, QUAL_MASKED_PIXEL, 0])
    second = _flagged_spectrum(FIRST_BIN, [10.0, 10.0, 10.0], [QUAL_SLIT_EDGE, 0, 0])

    # ACT
    stacked, _ = nod.stack_extractions([first, second])

    # ASSERT
    assert list(stacked["QUAL"]) == [QUAL_MASKED_PIXEL | QUAL_SLIT_EDGE, QUAL_MASKED_PIXEL, 0]


def test_the_bits_of_a_bin_that_a_spectrum_has_no_data_in_do_not_reach_the_stack(nod: soxs_nod) -> None:
    # ARRANGE: A BIN WITH NO DATA CARRIES NO OTHER BIT, BUT EVEN IF A FILE HELD ONE, IT DOES NOT CONTRIBUTE
    first = _flagged_spectrum(FIRST_BIN, [10.0, 0.0], [0, QUAL_NO_DATA | QUAL_MASKED_PIXEL])
    second = _flagged_spectrum(FIRST_BIN, [10.0, 20.0], [0, 0])

    # ACT
    stacked, _ = nod.stack_extractions([first, second])

    # ASSERT: THE BIN LOST ONE SPECTRUM, SO IT HAS QUAL_STACK_REJECTED AND NOT THE BITS OF THE SPECTRUM WITH NO DATA
    assert list(stacked["QUAL"]) == [0, QUAL_STACK_REJECTED]
    assert list(stacked["FLUX_COUNTS"]) == pytest.approx([10.0, 20.0])


def test_a_stack_of_three_leaves_out_the_spectrum_with_no_data_bit_when_it_counts_its_contributors(
    nod: soxs_nod,
) -> None:
    # ARRANGE: THREE SPECTRA, THE THIRD HAS NO DATA IN THE BIN. TWO REMAIN, SO THE MEDIAN IS THE MEAN
    spectra = [
        _flagged_spectrum(FIRST_BIN, [10.0], [0], [9.0]),
        _flagged_spectrum(FIRST_BIN, [20.0], [0], [16.0]),
        _flagged_spectrum(FIRST_BIN, [0.0], [QUAL_NO_DATA]),
    ]

    # ACT
    stacked, _ = nod.stack_extractions(spectra)

    # ASSERT: THE MEAN OF 10 AND 20 WITH THE VARIANCE (9 + 16) / 4. A MEDIAN OF 10, 20 AND 0 WOULD BE 10
    assert list(stacked["FLUX_COUNTS"]) == pytest.approx([15.0])
    assert float(stacked["ERR_COUNTS"][0]) ** 2 == pytest.approx(25.0 / 4.0)


def test_the_stack_has_one_row_for_every_bin_of_the_union_of_the_spectra(nod: soxs_nod) -> None:
    # ARRANGE: SPECTRUM A COVERS BINS 0 TO 3 AND HAS NO DATA IN BINS 1 AND 2. SPECTRUM B COVERS BINS 3 TO 5
    first = _flagged_spectrum(FIRST_BIN, [1.0, 0.0, 0.0, 1.0], [0, QUAL_NO_DATA, QUAL_NO_DATA, 0])
    second = _flagged_spectrum(FIRST_BIN + 3, [1.0, 1.0, 1.0], [0, 0, 0])

    # ACT
    stacked, _ = nod.stack_extractions([first, second])

    # ASSERT
    assert len(stacked) == 6
    assert list(stacked["QUAL"]) == [0, QUAL_NO_DATA, QUAL_NO_DATA, 0, 0, 0]


def test_the_qual_column_keeps_its_place_and_is_written_as_integers(nod: soxs_nod) -> None:
    # ARRANGE
    first = _flagged_spectrum(FIRST_BIN, [10.0, 10.0], [QUAL_MASKED_PIXEL, 0])
    second = _flagged_spectrum(FIRST_BIN, [10.0, 10.0], [0, 0])

    # ACT
    stacked, filePath = nod.stack_extractions([first, second])

    # ASSERT
    assert stacked.colnames.index("QUAL") == list(first.columns).index("QUAL")
    written = Table.read(filePath)
    assert np.issubdtype(np.asarray(written["QUAL"]).dtype, np.integer)
    assert list(written["QUAL"]) == [QUAL_MASKED_PIXEL, 0]


def test_spectra_without_a_qual_column_stack_as_they_did_and_get_none(nod: soxs_nod) -> None:
    # ARRANGE
    first = _spectrum(_grid(FIRST_BIN, 2), [10.0, 10.0])
    second = _spectrum(_grid(FIRST_BIN, 2), [20.0, 20.0])

    # ACT
    stacked, _ = nod.stack_extractions([first, second])

    # ASSERT
    assert "QUAL" not in stacked.colnames
    assert list(stacked["FLUX_COUNTS"]) == pytest.approx([15.0, 15.0])


def test_the_bin_median_leaves_the_concatenated_frame_unchanged_when_it_has_flagged_rows(nod: soxs_nod) -> None:
    # ARRANGE
    frame = pd.concat(
        [
            _flagged_spectrum(FIRST_BIN, [10.0, 0.0], [0, QUAL_NO_DATA]),
            _flagged_spectrum(FIRST_BIN, [20.0, 0.0], [QUAL_MASKED_PIXEL, QUAL_NO_DATA]),
        ]
    )
    frame["WAVE"] = [float(x.value) for x in frame["WAVE"]]
    before = frame.copy(deep=True)

    # ACT
    nod._median_by_bin(frame)

    # ASSERT
    pd.testing.assert_frame_equal(frame, before)


def _vis_merge(log: Any, orders: pd.DataFrame) -> pd.DataFrame:
    from tests.factories import soxs_merge_extractor

    extractor = soxs_merge_extractor(log, "VIS", {"ESO DET BINX": 1, "ESO DET BINY": 2})
    merged, _ = extractor.merge_extracted_orders(orders)
    return merged


def _vis_order(order: int, start: float, count: int, flux: float) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "order": order,
            "wavelengthMean": start + 0.04 * np.arange(count),
            "pixelScaleNm": 0.04,
            "extractedFluxOptimal": flux,
            "extractedFluxBoxcar": flux,
            "extractedFluxBoxcarRobust": flux,
            "varianceSpectrum": 4.0,
            "skyFlux": 1.5,
            "qual": 0,
        }
    )


def test_merged_spectra_with_a_gap_stack_leaving_the_gap_out_of_the_median(log: Any, nod: soxs_nod) -> None:
    # ARRANGE: THE MERGES OF TWO EXPOSURES. THE FIRST HAS A GAP BETWEEN ITS ORDERS, THE SECOND HAS ONE ORDER, NO GAP
    withGap = _vis_merge(
        log, pd.concat([_vis_order(2, 601.6, 200, 100.0), _vis_order(3, 600.0, 20, 100.0)], ignore_index=True)
    )
    noGap = _vis_merge(log, _vis_order(2, 600.0, 220, 200.0))
    gap = (np.asarray(withGap["QUAL"]) & QUAL_NO_DATA).astype(bool)
    assert gap.any()

    # ACT
    stacked, _ = nod.stack_extractions([withGap, noGap])

    # ASSERT: IN THE GAP ONLY THE SECOND EXPOSURE CONTRIBUTES, ELSEWHERE IN THEIR OVERLAP THE MEAN OF THE TWO
    waves = np.asarray(stacked["WAVE"])
    gapWaves = np.asarray(withGap["WAVE"].values.value)[gap]
    inGap = (waves >= gapWaves.min()) & (waves <= gapWaves.max())
    np.testing.assert_allclose(np.asarray(stacked["FLUX_COUNTS"])[inGap], 200.0, rtol=1e-6)
    overlap = ~inGap & (waves > 601.7) & (waves < 608.6)
    np.testing.assert_allclose(np.asarray(stacked["FLUX_COUNTS"])[overlap], 150.0, rtol=1e-6)
    qual = np.asarray(stacked["QUAL"])
    assert (qual[inGap] == QUAL_STACK_REJECTED).all()
    assert not qual[overlap].any()
