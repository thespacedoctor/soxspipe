"""The variance `soxs_nod.stack_extractions` reports for the per-wavelength median of N spectra (DY-1675).

`stack_extractions` combines N order-merged spectra (the nod per-cycle path, and every `soxs_offset` path) by
taking the median flux at each `WAVE`. The variance it reports is the variance of that median, not the median of
the input variances:

- N <= 2: the median is the mean, so the variance is sum(var) / N**2.
- N > 2: the large-N variance of the median of Gaussian samples, (pi / 2) * mean(var) / N.

N counts only the spectra that have a value at that `WAVE`. The expected values below are worked by hand.
"""

from __future__ import annotations

import math
from importlib import import_module
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest
from astropy import units as u
from astropy.io import fits

from soxspipe.commonutils.log_wavelength_grid import grid_index, grid_wavelength
from soxspipe.commonutils.phase3 import PER_ARM_MODE
from soxspipe.recipes import soxs_nod
from tests.factories import VIS_GRID_STEP_KMS, grid_point_nm, pipeline_settings, qc_table, synthetic_ccd

pytestmark = pytest.mark.unit

STEP_KMS = VIS_GRID_STEP_KMS


@pytest.fixture
def recipe(log: Any, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> soxs_nod:
    """Return an unconstructed recipe that can run `stack_extractions`, with the SNR QCs passed through."""
    monkeypatch.setattr(
        import_module("soxspipe.commonutils.toolkit"),
        "add_snr_efficiency_qcs",
        lambda **kwargs: kwargs["qcTable"],
    )
    nod = soxs_nod.__new__(soxs_nod)
    nod.log = log
    nod.arm = "VIS"
    nod.recipeName = "soxs-nod"
    nod.sofName = "SYNTHETIC"
    nod.settings = pipeline_settings(tmp_path)
    nod.productDir = str(tmp_path)
    _, nod.products = nod._empty_qc_and_product_tables(pd)
    nod.qc = qc_table().iloc[0:0].copy()
    nod.masterHeaderFrame = synthetic_ccd(shape=(3, 3), prepared=True)
    nod.detectorParams = {"log-wavelength-step-kms": STEP_KMS}
    nod.update_fits_keywords = lambda **_: None
    return nod


def _spectrum(
    waves: list[float],
    fluxes: list[float],
    variances: list[float],
    hasVarianceColumn: bool = False,
    onGrid: bool = True,
) -> pd.DataFrame:
    """Return an order-merged spectrum shaped like the extraction's output, on the log grid unless ``onGrid`` is off.

    A SOXS spectrum holds ``ERR_COUNTS``, the square root of the variances. With ``hasVarianceColumn`` it holds
    ``VARIANCE``, as an X-Shooter spectrum does.
    """
    errorColumn = {"VARIANCE": variances} if hasVarianceColumn else {"ERR_COUNTS": np.sqrt(variances)}
    return pd.DataFrame(
        {
            "WAVE": [(grid_point_nm(wave) if onGrid else wave) * u.nm for wave in waves],
            "FLUX_COUNTS": fluxes,
            **errorColumn,
            "SKY_COUNTS": [0.0] * len(waves),
            "SNR": [0.0] * len(waves),
            "FLUX_DENSITY_COUNTS": fluxes,
        }
    )


def _row(stacked: Any, wave: float) -> dict[str, float]:
    """Return the stacked row of the bin that holds `wave` as floats, with the variance as ``ERR_COUNTS`` squared."""
    index = list(grid_index(np.asarray(stacked["WAVE"]), STEP_KMS)).index(int(grid_index(wave, STEP_KMS)))
    row = {name: float(stacked[name][index]) for name in ("FLUX_COUNTS", "ERR_COUNTS", "SNR")}
    return {"FLUX_COUNTS": row["FLUX_COUNTS"], "VARIANCE": row["ERR_COUNTS"] ** 2, "SNR": row["SNR"]}


def test_a_single_spectrum_keeps_its_own_variance(recipe: soxs_nod) -> None:
    """With N = 1 there is nothing to combine, so the variance is not divided by N a second time."""
    stacked, _ = recipe.stack_extractions([_spectrum([500.0], [10.0], [4.0])])

    row = _row(stacked, 500.0)
    assert row["FLUX_COUNTS"] == pytest.approx(10.0)
    assert row["VARIANCE"] == pytest.approx(4.0)
    assert row["SNR"] == pytest.approx(5.0)


def test_two_spectra_report_the_variance_of_their_mean(recipe: soxs_nod) -> None:
    """The median of two values is their mean: flux 15, variance (9 + 16) / 4 = 6.25, SNR 15 / 2.5 = 6."""
    first = _spectrum([500.0], [10.0], [9.0])
    second = _spectrum([500.0], [20.0], [16.0])

    stacked, _ = recipe.stack_extractions([first, second])

    row = _row(stacked, 500.0)
    assert row["FLUX_COUNTS"] == pytest.approx(15.0)
    assert row["VARIANCE"] == pytest.approx(6.25)
    assert row["SNR"] == pytest.approx(6.0)


def test_three_spectra_report_the_variance_of_their_median(recipe: soxs_nod) -> None:
    """N = 3: flux median 2, variance (pi / 2) * mean(3, 4, 5) / 3 = 2 pi / 3, SNR 2 / sqrt(2 pi / 3)."""
    spectra = [
        _spectrum([500.0], [1.0], [3.0]),
        _spectrum([500.0], [2.0], [4.0]),
        _spectrum([500.0], [3.0], [5.0]),
    ]

    stacked, _ = recipe.stack_extractions(spectra)

    row = _row(stacked, 500.0)
    assert row["FLUX_COUNTS"] == pytest.approx(2.0)
    assert row["VARIANCE"] == pytest.approx(2 * math.pi / 3)
    assert row["SNR"] == pytest.approx(round(2.0 / math.sqrt(2 * math.pi / 3), 2))


def test_four_cycles_concatenated_into_one_spectrum_count_as_four(recipe: soxs_nod) -> None:
    """The per-cycle paths concatenate every cycle into one dataframe; each row at a `WAVE` is one input.

    Variances 1, 2, 3, 6 have mean 3, so the variance is (pi / 2) * 3 / 4 = 3 pi / 8.
    """
    cycles = pd.concat([_spectrum([500.0], [flux], [variance]) for flux, variance in [(1, 1), (2, 2), (4, 3), (8, 6)]])

    stacked, _ = recipe.stack_extractions([cycles])

    row = _row(stacked, 500.0)
    assert row["FLUX_COUNTS"] == pytest.approx(3.0)
    assert row["VARIANCE"] == pytest.approx(3 * math.pi / 8)


def test_a_wavelength_only_some_spectra_cover_counts_only_those(recipe: soxs_nod) -> None:
    """At 500 nm three spectra contribute (N = 3); at 510 nm only two do (N = 2); at 520 nm only one (N = 1)."""
    first = _spectrum([500.0, 510.0, 520.0], [1.0, 10.0, 7.0], [3.0, 9.0, 2.0])
    second = _spectrum([500.0, 510.0], [2.0, 20.0], [4.0, 16.0])
    third = _spectrum([500.0], [3.0], [5.0])

    stacked, _ = recipe.stack_extractions([first, second, third])

    assert _row(stacked, 500.0)["VARIANCE"] == pytest.approx(2 * math.pi / 3)
    assert _row(stacked, 510.0)["VARIANCE"] == pytest.approx(6.25)
    assert _row(stacked, 520.0)["VARIANCE"] == pytest.approx(2.0)


def test_a_spectrum_with_no_value_at_a_wavelength_does_not_count_there(recipe: soxs_nod) -> None:
    """A NaN flux is skipped by the median, so its row must not count towards N: N = 2 here, not 3."""
    first = _spectrum([500.0], [10.0], [9.0])
    second = _spectrum([500.0], [20.0], [16.0])
    gap = _spectrum([500.0], [np.nan], [np.nan])

    stacked, _ = recipe.stack_extractions([first, second, gap])

    row = _row(stacked, 500.0)
    assert row["FLUX_COUNTS"] == pytest.approx(15.0)
    assert row["VARIANCE"] == pytest.approx(6.25)


def test_a_flux_without_a_variance_leaves_the_stacked_variance_unknown(recipe: soxs_nod) -> None:
    """The median uses every flux, so a contributing flux whose variance is NaN makes the variance NaN, not N - 1."""
    first = _spectrum([500.0], [10.0], [9.0])
    second = _spectrum([500.0], [20.0], [np.nan])

    stacked, _ = recipe.stack_extractions([first, second])

    row = _row(stacked, 500.0)
    assert row["FLUX_COUNTS"] == pytest.approx(15.0)
    assert math.isnan(row["VARIANCE"])


def test_a_wavelength_no_spectrum_covers_has_no_variance(recipe: soxs_nod) -> None:
    """With N = 0 the variance and SNR are NaN, never infinite."""
    first = _spectrum([500.0], [np.nan], [np.nan])
    second = _spectrum([500.0], [np.nan], [np.nan])

    stacked, _ = recipe.stack_extractions([first, second])

    row = _row(stacked, 500.0)
    assert math.isnan(row["VARIANCE"])
    assert math.isnan(row["SNR"])


def test_the_error_column_keeps_the_extraction_float32_type(recipe: soxs_nod) -> None:
    """The extraction writes float32 errors; the stacked column keeps that type, as the median of it did."""
    first = _spectrum([500.0], [10.0], [9.0]).astype({"ERR_COUNTS": np.float32})
    second = _spectrum([500.0], [20.0], [16.0]).astype({"ERR_COUNTS": np.float32})

    stacked, _ = recipe.stack_extractions([first, second])

    assert stacked["ERR_COUNTS"].dtype == np.float32
    assert _row(stacked, 500.0)["VARIANCE"] == pytest.approx(6.25)


def _extraction_spectrum(waves: list[float], fluxes: list[float], variances: list[float]) -> pd.DataFrame:
    """Return a spectrum built the way `horne_extraction` builds its merged orders: float32 astropy quantities."""
    spectrum = pd.DataFrame()
    spectrum["WAVE"] = np.array([grid_point_nm(wave) for wave in waves]) * u.nm
    spectrum["FLUX_COUNTS"] = np.array(fluxes, dtype=np.float32) * u.electron
    spectrum["ERR_COUNTS"] = np.sqrt(np.array(variances, dtype=np.float32)) * u.electron
    spectrum["SKY_COUNTS"] = np.zeros(len(waves), dtype=np.float32) * u.electron
    spectrum["SNR"] = spectrum["FLUX_COUNTS"].values / spectrum["ERR_COUNTS"].values
    spectrum["FLUX_DENSITY_COUNTS"] = np.array(fluxes, dtype=np.float32) * u.electron / u.nm
    return spectrum


def test_spectra_built_like_the_extraction_output_stack(recipe: soxs_nod) -> None:
    """Real extractions hold float32 quantities in mixed units; stacking two of them gives sum(var) / 4."""
    first = _extraction_spectrum([500.0, 510.0], [10.0, 30.0], [9.0, 4.0])
    second = _extraction_spectrum([500.0, 510.0], [20.0, 50.0], [16.0, 12.0])

    stacked, _ = recipe.stack_extractions([first, second])

    assert _row(stacked, 500.0)["VARIANCE"] == pytest.approx(6.25)
    assert _row(stacked, 510.0)["VARIANCE"] == pytest.approx(4.0)
    assert _row(stacked, 510.0)["FLUX_COUNTS"] == pytest.approx(40.0)


def test_the_stacked_spectrum_is_written_with_the_phase_3_hygiene_but_not_the_strict_refusal(
    recipe: soxs_nod, monkeypatch: pytest.MonkeyPatch
) -> None:
    """`soxs_offset` inherits this write, so one test covers the nod stack and the offset stack."""
    # ARRANGE
    calls: list[dict[str, Any]] = []
    monkeypatch.setattr(
        import_module("soxspipe.commonutils.phase3"), "write_fits_table_to_disk", lambda **kwargs: calls.append(kwargs)
    )

    # ACT
    recipe.stack_extractions([_spectrum([500.0], [10.0], [4.0])])

    # ASSERT
    assert len(calls) == 1
    assert calls[0]["phase3"] == PER_ARM_MODE
    assert calls[0]["extname"] == "SPECTRUM"
    assert not calls[0].get("strict")


def test_the_stacked_spectrum_of_a_long_named_sof_is_written(recipe: soxs_nod, tmp_path: Path) -> None:
    """A real SOF stem makes a file name longer than 68 characters, which must not stop the write."""
    # ARRANGE
    recipe.sofName = "S" * 70

    # ACT
    _, filePath = recipe.stack_extractions([_spectrum([500.0], [10.0], [4.0])])

    # ASSERT
    assert Path(filePath).name == f"{'S' * 70}_SPECTRUM.fits"
    assert Path(filePath).exists()


def test_the_stacked_wave_is_the_grid_wavelength_not_rounded(recipe: soxs_nod, tmp_path: Path) -> None:
    """Log-grid bins are 0.02 to 0.09 nm wide, so rounding WAVE to 0.01 nm moves a point by up to half of one (DY-2348).

    The stack groups by bin index (DY-2349), so its WAVE is the grid wavelength of the bin to the last bit.
    """
    # ARRANGE: TWO CYCLES ON THE SAME GRID POINTS, KEPT TO 4 DECIMALS AS THE OLD STACK LEFT THEM
    expected = grid_wavelength(np.arange(300, 303), STEP_KMS)
    waves = np.round(expected, 4)
    first = _spectrum(list(waves), [10.0, 12.0, 14.0], [4.0, 4.0, 4.0])
    second = _spectrum(list(waves), [20.0, 22.0, 24.0], [4.0, 4.0, 4.0])

    # ACT
    stacked, filePath = recipe.stack_extractions([first, second])

    # ASSERT: THE TABLE AND THE FILE ON DISK BOTH HOLD THE EXACT GRID WAVELENGTH
    assert np.array_equal(np.asarray(stacked["WAVE"]), expected)
    with fits.open(filePath) as hdus:
        assert np.array_equal(np.asarray(hdus["SPECTRUM"].data["WAVE"]), expected)


def test_the_x_shooter_stack_keeps_its_two_decimal_wave(recipe: soxs_nod) -> None:
    """The 2-decimal WAVE rounding goes only for SOXS; X-Shooter output is unchanged (DY-2348)."""
    # ARRANGE
    recipe.settings["instrument"] = "xsh"
    waves = [500.01234, 500.03358]

    # ACT
    stacked, _ = recipe.stack_extractions(
        [
            _spectrum(waves, [10.0, 12.0], [4.0, 4.0], hasVarianceColumn=True, onGrid=False),
            _spectrum(waves, [20.0, 22.0], [4.0, 4.0], hasVarianceColumn=True, onGrid=False),
        ]
    )

    # ASSERT
    assert list(stacked["WAVE"]) == [500.01, 500.03]


def test_the_soxs_stack_holds_err_counts_in_electrons_and_no_variance(recipe: soxs_nod) -> None:
    """The stack writes ``ERR_COUNTS``, the root of its variance, where it used to write ``VARIANCE`` (DY-2350)."""
    # ARRANGE: TWO SPECTRA OF VARIANCES 9 AND 16, WHOSE MEAN HAS THE VARIANCE (9 + 16) / 4 = 6.25
    first = _extraction_spectrum([500.0], [10.0], [9.0])
    second = _extraction_spectrum([500.0], [20.0], [16.0])

    # ACT
    stacked, filePath = recipe.stack_extractions([first, second])

    # ASSERT
    assert "VARIANCE" not in stacked.colnames
    assert stacked.colnames == ["WAVE", "FLUX_COUNTS", "ERR_COUNTS", "SKY_COUNTS", "SNR", "FLUX_DENSITY_COUNTS"]
    assert float(stacked["ERR_COUNTS"][0]) == pytest.approx(2.5, rel=1e-6)
    with fits.open(filePath) as hdus:
        assert float(hdus["SPECTRUM"].data["ERR_COUNTS"][0]) == pytest.approx(2.5, rel=1e-6)


def test_the_soxs_stack_keeps_the_counts_at_full_precision_and_rounds_only_the_snr(recipe: soxs_nod) -> None:
    """SOXS drops the 3-decimal rounding of ``FLUX_COUNTS`` and ``FLUX_DENSITY_COUNTS``; ``SNR`` keeps 2 (DY-2350)."""
    # ARRANGE: THE MEAN OF 1.23456 AND 1.23457 IS 1.234565, WHICH ROUNDING TO 3 DECIMALS WOULD MAKE 1.235
    first = _spectrum([500.0], [1.23456], [4.0])
    second = _spectrum([500.0], [1.23457], [4.0])
    first["FLUX_DENSITY_COUNTS"] = [1.23456]
    second["FLUX_DENSITY_COUNTS"] = [1.23457]

    # ACT
    stacked, _ = recipe.stack_extractions([first, second])

    # ASSERT
    assert float(stacked["FLUX_COUNTS"][0]) == pytest.approx(1.234565, abs=1e-9)
    assert float(stacked["FLUX_DENSITY_COUNTS"][0]) == pytest.approx(1.234565, abs=1e-9)
    assert float(stacked["SNR"][0]) == round(float(stacked["SNR"][0]), 2)


def test_a_soxs_stack_refuses_spectra_with_a_variance_column(recipe: soxs_nod) -> None:
    """A SOXS stack of spectra in the layout of before DY-2350 stops with a clear error, not X-Shooter columns."""
    # ARRANGE
    stale = _spectrum([500.0], [10.0], [4.0], hasVarianceColumn=True)

    # ACT / ASSERT
    with pytest.raises(ValueError, match=r"holds VARIANCE, but SOXS spectra hold ERR_COUNTS"):
        recipe.stack_extractions([stale])


def test_the_x_shooter_stack_keeps_its_variance_column_and_its_three_decimal_counts(recipe: soxs_nod) -> None:
    """X-Shooter output is unchanged: ``VARIANCE`` stays and the counts keep their 3 decimals (DY-2350)."""
    # ARRANGE
    recipe.settings["instrument"] = "xsh"
    first = _spectrum([500.0], [1.23456], [9.0], hasVarianceColumn=True)
    second = _spectrum([500.0], [1.23457], [16.0], hasVarianceColumn=True)
    first["FLUX_DENSITY_COUNTS"] = [1.23456]
    second["FLUX_DENSITY_COUNTS"] = [1.23457]

    # ACT
    stacked, _ = recipe.stack_extractions([first, second])

    # ASSERT
    assert "ERR_COUNTS" not in stacked.colnames
    assert float(stacked["VARIANCE"][0]) == pytest.approx(6.25)
    assert float(stacked["FLUX_COUNTS"][0]) == 1.235
    assert float(stacked["FLUX_DENSITY_COUNTS"][0]) == 1.235


def test_an_upper_case_soxs_setting_keeps_the_log_grid_wave(recipe: soxs_nod, monkeypatch: pytest.MonkeyPatch) -> None:
    """The instrument check ignores case, so ``SOXS`` keeps the log-grid WAVE (DY-2348) and its bin-index grouping."""
    # ARRANGE: THE HEADER READS <instrument>_detector_parameters.yaml, WHICH ONLY THE LOWER-CASE NAME OPENS ON A
    # CASE-SENSITIVE FILE SYSTEM, SO THE HEADER IS BUILT WITH IT; ONLY THE WAVE ROUNDING SEES "SOXS"
    realHeader = recipe._merged_spectrum_header

    def header_with_the_lower_case_instrument(*args: Any, **kwargs: Any) -> fits.Header:
        monkeypatch.setitem(recipe.settings, "instrument", "soxs")
        try:
            return realHeader(*args, **kwargs)
        finally:
            monkeypatch.setitem(recipe.settings, "instrument", "SOXS")

    monkeypatch.setattr(recipe, "_merged_spectrum_header", header_with_the_lower_case_instrument)
    recipe.settings["instrument"] = "SOXS"
    expected = grid_wavelength(np.arange(300, 302), STEP_KMS)
    waves = list(np.round(expected, 4))

    # ACT
    stacked, _ = recipe.stack_extractions(
        [_spectrum(waves, [10.0, 12.0], [4.0, 4.0]), _spectrum(waves, [20.0, 22.0], [4.0, 4.0])]
    )

    # ASSERT
    assert np.array_equal(np.asarray(stacked["WAVE"]), expected)
