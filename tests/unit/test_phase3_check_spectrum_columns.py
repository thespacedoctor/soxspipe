"""Unit tests for the checks of the spectrum columns and the keywords that describe them (DY-2362)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from soxspipe.commonutils.phase3_check import FAILURE, WARNING, check_phase3
from soxspipe.commonutils.qual_bits import QUAL_MASKED_PIXEL, QUAL_NO_DATA
from tests.factories.phase3_products import (
    COUNT_ERR_CARDS,
    COUNT_FLUX_CARDS,
    COUNT_UNIT,
    FLUX_UNIT,
    PRODUCT_NAME,
    SPECTRUM_LENGTH,
    UNCALIBRATED_PRIMARY,
    failure_messages,
    finding_messages,
    phase3_spectrum_file,
)

pytestmark = pytest.mark.unit

BACKGROUND_CARDS = (FLUX_UNIT, "phot.flux.density;em.wl;src.net", "spec:Data.BackgroundModel.Value")
EXPOSURE_CARDS = ("s", "time.duration;obs.exposure", "")
BACKGROUND_COUNT_CARDS = (COUNT_UNIT, "phot.count;src.net", "eso:Data.BackgroundModel.Value")
BOXCAR_CARDS = (FLUX_UNIT, "phot.flux.density;em.wl", "")
BOXCAR_COUNT_CARDS = (COUNT_UNIT, "phot.count", "")


def _single(value: float) -> np.ndarray:
    """A single-precision array of one value, the type the layout gives the flux columns."""
    return np.full(SPECTRUM_LENGTH, value, dtype=np.float32)


def _uncalibrated_failures(tmp_path: Path, log: object, **factoryArguments: object) -> list[str]:
    """The failures of an uncalibrated product: counts in FLUX and ERR, and no count columns of their own."""
    return failure_messages(tmp_path, log, uncalibrated=True, **factoryArguments)


def test_a_good_uncalibrated_product_has_no_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE, ACT
    failures = _uncalibrated_failures(tmp_path, log)

    # ASSERT
    assert failures == []


def test_a_good_product_with_a_background_and_an_exposure_column_has_no_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE
    columns = {"BGFLUX": _single(1.0e-17), "EXPOSURE": _single(1800.0)}

    # ACT
    failures = failure_messages(
        tmp_path, log, columns=columns, columnCards={"BGFLUX": BACKGROUND_CARDS, "EXPOSURE": EXPOSURE_CARDS}
    )

    # ASSERT
    assert failures == []


def test_a_flux_unit_spelled_another_way_is_accepted(tmp_path: Path, log: object) -> None:
    # ARRANGE
    unit = "erg cm**(-2) s**(-1) angstrom**(-1)"
    cards = {
        "FLUX": (unit, "phot.flux.density;em.wl;src.net;meta.main", "spec:Data.FluxAxis.Value"),
        "ERR": (unit, "stat.error;phot.flux.density;em.wl;src.net;meta.main", "spec:Data.FluxAxis.Accuracy.StatError"),
    }

    # ACT
    failures = failure_messages(tmp_path, log, columnCards=cards)

    # ASSERT
    assert failures == []


def test_an_absolute_flux_in_counts_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE
    cards = {
        "FLUX": ("count", "phot.flux.density;em.wl;src.net;meta.main", "spec:Data.FluxAxis.Value"),
        "ERR": (
            "count",
            "stat.error;phot.flux.density;em.wl;src.net;meta.main",
            "spec:Data.FluxAxis.Accuracy.StatError",
        ),
    }

    # ACT
    failures = failure_messages(tmp_path, log, columnCards=cards)

    # ASSERT
    assert any("TUNIT2" in message and "FLUXCAL is 'ABSOLUTE'" in message for message in failures)


def test_an_uncalibrated_flux_in_physical_units_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE
    cards = {
        "FLUX": (FLUX_UNIT, "phot.flux.density;em.wl;src.net;meta.main", "spec:Data.FluxAxis.Value"),
        "ERR": (
            FLUX_UNIT,
            "stat.error;phot.flux.density;em.wl;src.net;meta.main",
            "spec:Data.FluxAxis.Accuracy.StatError",
        ),
    }

    # ACT
    failures = _uncalibrated_failures(tmp_path, log, columnCards=cards)

    # ASSERT
    assert any("TUNIT2" in message and "FLUXCAL is 'UNCALIBRATED'" in message for message in failures)


@pytest.mark.parametrize("column", ["FLUX", "ERR"])
def test_a_calibrated_flux_or_error_ucd_without_the_net_source_token_is_a_failure(
    tmp_path: Path, log: object, column: str
) -> None:
    # ARRANGE
    ucd = "phot.flux.density;em.wl;meta.main" if column == "FLUX" else "stat.error;phot.flux.density;em.wl;meta.main"
    utype = "spec:Data.FluxAxis.Value" if column == "FLUX" else "spec:Data.FluxAxis.Accuracy.StatError"

    # ACT
    failures = failure_messages(tmp_path, log, columnCards={column: (FLUX_UNIT, ucd, utype)})

    # ASSERT
    assert any(column in message and "src.net" in message for message in failures)


def test_an_uncalibrated_flux_ucd_for_a_flux_density_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE
    cards = {"FLUX": (COUNT_UNIT, "phot.flux.density;em.wl;src.net;meta.main", "spec:Data.FluxAxis.Value")}

    # ACT
    failures = _uncalibrated_failures(tmp_path, log, columnCards={**{"ERR": COUNT_ERR_CARDS}, **cards})

    # ASSERT
    assert any("TUCD2" in message and "phot.count" in message for message in failures)


@pytest.mark.parametrize(
    ("column", "cards", "expected"),
    [
        ("QUAL", ("", "meta.code", "spec:Data.FluxAxis.Accuracy.QualityStatus"), "TUCD4"),
        ("QUAL", ("", "meta.code.qual", "eso:Data.FluxAxis.Quality"), "TUTYP4"),
        ("QUAL", ("count", "meta.code.qual", "spec:Data.FluxAxis.Accuracy.QualityStatus"), "TUNIT4"),
        ("FLUX_COUNTS", ("adu", "phot.count;src.net", "eso:Data.FluxAxis.Value"), "TUNIT5"),
        ("FLUX_COUNTS", (COUNT_UNIT, "phot.count", "eso:Data.FluxAxis.Value"), "TUCD5"),
        ("FLUX_COUNTS", (COUNT_UNIT, "phot.count;src.net", "spec:Data.FluxAxis.Value"), "TUTYP5"),
        ("ERR_COUNTS", (COUNT_UNIT, "stat.error;phot.count;src.net", "eso:Data.FluxAxis.Value"), "TUTYP6"),
        ("ERR_COUNTS", ("adu", "stat.error;phot.count;src.net", "eso:Data.FluxAxis.Accuracy.StatError"), "TUNIT6"),
    ],
)
def test_a_column_with_a_unit_ucd_or_utype_other_than_the_layout_gives_is_a_failure(
    tmp_path: Path, log: object, column: str, cards: tuple[str, str, str], expected: str
) -> None:
    # ARRANGE, ACT
    failures = failure_messages(tmp_path, log, columnCards={column: cards})

    # ASSERT
    assert any(expected in message and "DY-2293" in message for message in failures)


def test_a_background_column_with_the_wrong_utype_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE
    cards = (FLUX_UNIT, "phot.flux.density;em.wl;src.net", "eso:Data.FluxAxis.Value")

    # ACT
    failures = failure_messages(
        tmp_path,
        log,
        columns={"BGFLUX": _single(1.0e-17)},
        columnCards={"BGFLUX": cards},
    )

    # ASSERT
    assert any("TUTYP7" in message and "BackgroundModel" in message for message in failures)


def test_an_exposure_column_in_another_unit_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE
    cards = ("min", "time.duration;obs.exposure", "")

    # ACT
    failures = failure_messages(
        tmp_path,
        log,
        columns={"EXPOSURE": _single(30.0)},
        columnCards={"EXPOSURE": cards},
    )

    # ASSERT
    assert any("TUNIT7" in message and "EXPOSURE" in message for message in failures)


@pytest.mark.parametrize("exposure", [0.0, -1800.0])
def test_an_exposure_that_is_not_above_zero_is_a_failure(tmp_path: Path, log: object, exposure: float) -> None:
    # ARRANGE
    values = _single(1800.0)
    values[2] = exposure

    # ACT
    failures = failure_messages(tmp_path, log, columns={"EXPOSURE": values}, columnCards={"EXPOSURE": EXPOSURE_CARDS})

    # ASSERT
    assert any("EXPOSURE" in message and "above 0" in message for message in failures)


@pytest.mark.parametrize(
    ("column", "dtype", "letter"),
    [("WAVE", np.float32, "E"), ("QUAL", np.int16, "I"), ("FLUX", np.float64, "D"), ("ERR_COUNTS", np.float64, "D")],
)
def test_a_column_stored_in_another_format_than_the_layout_gives_is_a_failure(
    tmp_path: Path, log: object, column: str, dtype: type, letter: str
) -> None:
    # ARRANGE
    default = {"WAVE": 600.0 + 0.5 * np.arange(SPECTRUM_LENGTH), "QUAL": np.zeros(SPECTRUM_LENGTH)}
    default.update({"FLUX": np.full(SPECTRUM_LENGTH, 1.0e-16), "ERR_COUNTS": np.full(SPECTRUM_LENGTH, 10.0)})

    # ACT
    failures = failure_messages(tmp_path, log, columns={column: default[column].astype(dtype)})

    # ASSERT
    assert any(
        "TFORM" in message and column in message and f"'{SPECTRUM_LENGTH}{letter}'" in message for message in failures
    )


def test_a_product_with_no_qual_column_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE, ACT
    failures = failure_messages(tmp_path, log, dropColumns=("QUAL",))

    # ASSERT
    assert any("QUAL" in message and "missing" in message for message in failures)


@pytest.mark.parametrize("dropped", [("FLUX_COUNTS",), ("ERR_COUNTS",), ("FLUX_COUNTS", "ERR_COUNTS")])
def test_an_absolute_product_without_both_count_columns_is_a_failure(
    tmp_path: Path, log: object, dropped: tuple[str, ...]
) -> None:
    # ARRANGE, ACT
    failures = failure_messages(tmp_path, log, dropColumns=dropped)

    # ASSERT
    assert any("FLUX_COUNTS and ERR_COUNTS" in message and "ABSOLUTE" in message for message in failures)


def test_an_uncalibrated_product_that_keeps_the_count_columns_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE
    product = phase3_spectrum_file(
        tmp_path / PRODUCT_NAME,
        log,
        primary=UNCALIBRATED_PRIMARY,
        columnCards={"FLUX": COUNT_FLUX_CARDS, "ERR": COUNT_ERR_CARDS},
    )

    # ACT
    failures = finding_messages(check_phase3(product), FAILURE)

    # ASSERT
    assert any("UNCALIBRATED" in message and "left out" in message for message in failures)


def test_a_column_outside_the_layout_is_a_warning_not_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE
    product = phase3_spectrum_file(tmp_path / PRODUCT_NAME, log, columns={"SNR": np.full(SPECTRUM_LENGTH, 10.0)})

    # ACT
    findings = check_phase3(product)

    # ASSERT
    assert any("SNR" in message for message in finding_messages(findings, WARNING))
    assert finding_messages(findings, FAILURE) == []


@pytest.mark.parametrize("name", ["FLUX", "ERR", "BGFLUX", "FLUX_COUNTS", "ERR_COUNTS"])
def test_a_no_data_bin_that_is_not_zero_is_a_failure(tmp_path: Path, log: object, name: str) -> None:
    # ARRANGE
    qual = np.zeros(SPECTRUM_LENGTH, dtype=np.int32)
    qual[2] = QUAL_NO_DATA
    columns = {"QUAL": qual, "BGFLUX": _single(1.0e-17)}
    columns[name] = _single(0.0)
    columns[name][3] = 1.0e-17
    columns[name][2] = 5.0

    # ACT
    failures = failure_messages(tmp_path, log, columns=columns, columnCards={"BGFLUX": BACKGROUND_CARDS})

    # ASSERT
    assert any(name in message and "QUAL" in message and "0" in message for message in failures)


def test_a_no_data_bin_with_zero_values_is_not_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE
    qual = np.zeros(SPECTRUM_LENGTH, dtype=np.int32)
    qual[2] = QUAL_NO_DATA
    zeroed = {
        name: _single(value)
        for name, value in (("FLUX", 1e-16), ("ERR", 1e-17), ("FLUX_COUNTS", 100.0), ("ERR_COUNTS", 10.0))
    }
    for name in zeroed:
        zeroed[name][2] = 0.0

    # ACT
    failures = failure_messages(tmp_path, log, columns={"QUAL": qual, **zeroed})

    # ASSERT
    assert not any("QUAL" in message for message in failures)


@pytest.mark.parametrize(("keyword", "value"), [("WAVELMIN", 599.0), ("WAVELMAX", 603.0)])
def test_a_wavelength_range_outside_the_wave_array_is_a_failure(
    tmp_path: Path, log: object, keyword: str, value: float
) -> None:
    # ARRANGE, ACT
    failures = failure_messages(tmp_path, log, primary={keyword: value})

    # ASSERT
    assert any(keyword in message for message in failures)


def test_a_spec_bin_that_is_not_the_median_wavelength_step_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE, ACT
    failures = failure_messages(tmp_path, log, primary={"SPEC_BIN": 0.25})

    # ASSERT
    assert any("SPEC_BIN" in message and "median" in message for message in failures)


def test_an_snr_that_is_not_the_median_of_the_unflagged_ratios_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE, ACT
    failures = failure_messages(tmp_path, log, primary={"SNR": 12.5})

    # ASSERT
    assert any("SNR" in message and "median" in message for message in failures)


def test_the_snr_leaves_out_the_flagged_bins(tmp_path: Path, log: object) -> None:
    # ARRANGE: THE FLAGGED BIN HAS A RATIO OF 1000, AND THE OTHER FIVE A RATIO OF 10
    flux = _single(1.0e-16)
    flux[0] = 1.0e-14
    qual = np.zeros(SPECTRUM_LENGTH, dtype=np.int32)
    qual[0] = QUAL_MASKED_PIXEL

    # ACT
    failures = failure_messages(tmp_path, log, columns={"FLUX": flux, "QUAL": qual}, primary={"SNR": 10.0})

    # ASSERT
    assert failures == []


def test_a_negative_median_snr_written_as_zero_is_accepted(tmp_path: Path, log: object) -> None:
    # ARRANGE: EVERY RATIO IS -10, SO THE WRITER CLAMPS THE SNR TO 0 (DAVE, 2026-12-01)
    flux = _single(-1.0e-16)

    # ACT
    failures = failure_messages(tmp_path, log, columns={"FLUX": flux}, primary={"SNR": 0.0})

    # ASSERT
    assert failures == []


def test_a_negative_snr_card_is_still_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE: THE CARD CARRIES THE UNCLAMPED MEDIAN
    flux = _single(-1.0e-16)

    # ACT
    failures = failure_messages(tmp_path, log, columns={"FLUX": flux}, primary={"SNR": -10.0})

    # ASSERT
    assert any("SNR" in message and "median" in message for message in failures)


def test_the_snr_leaves_out_a_bin_with_a_non_finite_flux(tmp_path: Path, log: object) -> None:
    # ARRANGE: AN UNFLAGGED BIN WITH A NAN FLUX, THE OTHER FIVE A RATIO OF 10
    flux = _single(1.0e-16)
    flux[0] = np.nan

    # ACT
    failures = failure_messages(tmp_path, log, columns={"FLUX": flux}, primary={"SNR": 10.0})

    # ASSERT
    assert not any("SNR" in message for message in failures)


def test_the_layout_rules_skip_a_merged_spectrum_that_is_not_a_ph3_product(tmp_path: Path, log: object) -> None:
    # ARRANGE: THE INTERNAL SPECTRUM KEEPS THE COUNTS NEXT TO AN UNCALIBRATED FLUX, IN DOUBLE PRECISION
    product = phase3_spectrum_file(
        tmp_path / "SOF_STEM_SPECTRUM.fits",
        log,
        primary=UNCALIBRATED_PRIMARY,
        columns={"FLUX": np.full(SPECTRUM_LENGTH, 1.0e-16), "SKY_COUNTS": np.full(SPECTRUM_LENGTH, 2.0)},
    )

    # ACT
    findings = check_phase3(product)

    # ASSERT
    assert [message for message in finding_messages(findings, FAILURE) if "DY-2293" in message] == []
    assert [message for message in finding_messages(findings, WARNING) if "DY-2293" in message] == []


VACUUM_WAVE_CARDS = ("nm", "em.wl", "spec:Data.SpectralAxis.Value")


def test_a_vacuum_wave_ucd_on_a_ph3_product_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE, ACT
    failures = failure_messages(tmp_path, log, columnCards={"WAVE": VACUUM_WAVE_CARDS})

    # ASSERT
    assert any("TUCD1" in message and "em.wl;obs.atmos" in message and "air" in message for message in failures)


def test_a_vacuum_wave_ucd_is_not_a_failure_on_a_file_that_is_not_a_ph3_product(tmp_path: Path, log: object) -> None:
    # ARRANGE
    product = phase3_spectrum_file(tmp_path / "SOF_STEM_SPECTRUM.fits", log, columnCards={"WAVE": VACUUM_WAVE_CARDS})

    # ACT
    failures = finding_messages(check_phase3(product), FAILURE)

    # ASSERT
    assert not any("air" in message for message in failures)


def test_a_good_product_with_a_boxcar_flux_has_no_failure_and_no_warning(tmp_path: Path, log: object) -> None:
    # ARRANGE
    product = phase3_spectrum_file(
        tmp_path / PRODUCT_NAME,
        log,
        columns={"FLUX_BOXCAR": _single(9.0e-17)},
        columnCards={"FLUX_BOXCAR": BOXCAR_CARDS},
    )

    # ACT
    findings = check_phase3(product)

    # ASSERT
    assert finding_messages(findings, FAILURE) == []
    assert not any("FLUX_BOXCAR" in message for message in finding_messages(findings, WARNING))


def _with_background_counts(tmp_path: Path, log: object, **factoryArguments: object) -> list[str]:
    """The failures of a product that holds ``BGFLUX`` and ``BGFLUX_COUNTS`` as the layout has them, unless changed."""
    cards = {
        "BGFLUX": BACKGROUND_CARDS,
        "BGFLUX_COUNTS": BACKGROUND_COUNT_CARDS,
        **factoryArguments.pop("columnCards", {}),
    }
    columns = {
        "BGFLUX": _single(1.0e-17),
        "BGFLUX_COUNTS": _single(36.0),
        **factoryArguments.pop("columns", {}),
    }
    return failure_messages(tmp_path, log, columns=columns, columnCards=cards, **factoryArguments)


def test_a_good_product_with_background_counts_has_no_failure_and_no_warning(tmp_path: Path, log: object) -> None:
    # ARRANGE
    product = phase3_spectrum_file(
        tmp_path / PRODUCT_NAME,
        log,
        columns={"BGFLUX": _single(1.0e-17), "BGFLUX_COUNTS": _single(36.0)},
        columnCards={"BGFLUX": BACKGROUND_CARDS, "BGFLUX_COUNTS": BACKGROUND_COUNT_CARDS},
    )

    # ACT
    findings = check_phase3(product)

    # ASSERT
    assert finding_messages(findings, FAILURE) == []
    assert not any("BGFLUX_COUNTS" in message for message in finding_messages(findings, WARNING))


def test_an_absolute_product_from_before_background_counts_is_not_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE, ACT
    failures = failure_messages(
        tmp_path, log, columns={"BGFLUX": _single(1.0e-17)}, columnCards={"BGFLUX": BACKGROUND_CARDS}
    )

    # ASSERT
    assert failures == []


@pytest.mark.parametrize(
    ("cards", "expected"),
    [
        (("adu", "phot.count;src.net", "eso:Data.BackgroundModel.Value"), "TUNIT8"),
        ((COUNT_UNIT, "phot.count", "eso:Data.BackgroundModel.Value"), "TUCD8"),
        ((COUNT_UNIT, "phot.count;src.net", "spec:Data.BackgroundModel.Value"), "TUTYP8"),
    ],
)
def test_background_counts_with_a_unit_ucd_or_utype_other_than_the_layout_gives_is_a_failure(
    tmp_path: Path, log: object, cards: tuple[str, str, str], expected: str
) -> None:
    # ARRANGE, ACT
    failures = _with_background_counts(tmp_path, log, columnCards={"BGFLUX_COUNTS": cards})

    # ASSERT
    assert any(expected in message and "BGFLUX_COUNTS" in message and "DY-2293" in message for message in failures)


def test_background_counts_stored_in_double_precision_are_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE, ACT
    failures = _with_background_counts(tmp_path, log, columns={"BGFLUX_COUNTS": np.full(SPECTRUM_LENGTH, 36.0)})

    # ASSERT
    assert any("TFORM" in message and "BGFLUX_COUNTS" in message and "'E'" in message for message in failures)


def test_background_counts_that_are_not_zero_in_a_no_data_bin_are_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE
    qual = np.zeros(SPECTRUM_LENGTH, dtype=np.int32)
    qual[2] = QUAL_NO_DATA
    flux, err, fluxCounts, errCounts = (_single(value) for value in (1.0e-16, 1.0e-17, 100.0, 10.0))
    for column in (flux, err, fluxCounts, errCounts):
        column[2] = 0.0

    # ACT
    failures = _with_background_counts(
        tmp_path,
        log,
        columns={"QUAL": qual, "FLUX": flux, "ERR": err, "FLUX_COUNTS": fluxCounts, "ERR_COUNTS": errCounts},
    )

    # ASSERT
    assert any("BGFLUX_COUNTS" in message and "QUAL" in message for message in failures)


def test_background_counts_without_a_background_are_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE, ACT
    failures = failure_messages(
        tmp_path,
        log,
        columns={"BGFLUX_COUNTS": _single(36.0)},
        columnCards={"BGFLUX_COUNTS": BACKGROUND_COUNT_CARDS},
    )

    # ASSERT
    assert any("BGFLUX_COUNTS" in message and "no BGFLUX column" in message for message in failures)


def test_an_uncalibrated_product_with_background_counts_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE, ACT
    failures = _uncalibrated_failures(
        tmp_path,
        log,
        columns={"BGFLUX_COUNTS": _single(36.0)},
        columnCards={"BGFLUX_COUNTS": BACKGROUND_COUNT_CARDS},
    )

    # ASSERT
    assert any("BGFLUX_COUNTS" in message and "UNCALIBRATED" in message for message in failures)


def test_a_good_uncalibrated_product_with_a_boxcar_flux_in_counts_has_no_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE, ACT
    failures = _uncalibrated_failures(
        tmp_path, log, columns={"FLUX_BOXCAR": _single(90.0)}, columnCards={"FLUX_BOXCAR": BOXCAR_COUNT_CARDS}
    )

    # ASSERT
    assert failures == []


def test_a_boxcar_flux_that_holds_the_main_ucd_tag_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE: meta.main STAYS ON FLUX (DY-1339)
    cards = (FLUX_UNIT, "phot.flux.density;em.wl;meta.main", "")

    # ACT
    failures = failure_messages(
        tmp_path, log, columns={"FLUX_BOXCAR": _single(9.0e-17)}, columnCards={"FLUX_BOXCAR": cards}
    )

    # ASSERT
    assert any("FLUX_BOXCAR" in message and "meta.main" in message for message in failures)


def test_a_boxcar_flux_ucd_without_the_flux_density_tokens_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE
    cards = (FLUX_UNIT, "phot.flux.density", "")

    # ACT
    failures = failure_messages(
        tmp_path, log, columns={"FLUX_BOXCAR": _single(9.0e-17)}, columnCards={"FLUX_BOXCAR": cards}
    )

    # ASSERT
    assert any("TUCD" in message and "FLUX_BOXCAR" in message and "em.wl" in message for message in failures)


def test_an_absolute_boxcar_flux_in_counts_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE
    cards = (COUNT_UNIT, "phot.flux.density;em.wl", "")

    # ACT
    failures = failure_messages(
        tmp_path, log, columns={"FLUX_BOXCAR": _single(9.0e-17)}, columnCards={"FLUX_BOXCAR": cards}
    )

    # ASSERT
    assert any("TUNIT" in message and "FLUX_BOXCAR" in message and "ABSOLUTE" in message for message in failures)


def test_a_boxcar_flux_stored_in_double_precision_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE, ACT
    failures = failure_messages(
        tmp_path,
        log,
        columns={"FLUX_BOXCAR": np.full(SPECTRUM_LENGTH, 9.0e-17)},
        columnCards={"FLUX_BOXCAR": BOXCAR_CARDS},
    )

    # ASSERT
    assert any("TFORM" in message and "FLUX_BOXCAR" in message and "'E'" in message for message in failures)


def test_a_boxcar_flux_that_is_not_zero_in_a_no_data_bin_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE
    qual = np.zeros(SPECTRUM_LENGTH, dtype=np.int32)
    qual[2] = QUAL_NO_DATA
    flux, err, fluxCounts, errCounts = (_single(value) for value in (1.0e-16, 1.0e-17, 100.0, 10.0))
    for column in (flux, err, fluxCounts, errCounts):
        column[2] = 0.0

    # ACT
    failures = failure_messages(
        tmp_path,
        log,
        columns={
            "QUAL": qual,
            "FLUX": flux,
            "ERR": err,
            "FLUX_COUNTS": fluxCounts,
            "ERR_COUNTS": errCounts,
            "FLUX_BOXCAR": _single(9.0e-17),
        },
        columnCards={"FLUX_BOXCAR": BOXCAR_CARDS},
    )

    # ASSERT
    assert any("FLUX_BOXCAR" in message and "QUAL" in message for message in failures)


def test_a_boxcar_flux_with_another_comment_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE: THE SIX COLUMNS OF THE LAYOUT COME FIRST, SO FLUX_BOXCAR IS COLUMN 7
    # ACT
    failures = failure_messages(
        tmp_path,
        log,
        columns={"FLUX_BOXCAR": _single(9.0e-17)},
        columnCards={"FLUX_BOXCAR": BOXCAR_CARDS},
        extension={"TCOMM7": "boxcar flux"},
    )

    # ASSERT
    assert any("TCOMM7" in message and "robust boxcar extraction" in message for message in failures)


def test_a_boxcar_flux_with_a_utype_is_a_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE
    cards = (FLUX_UNIT, "phot.flux.density;em.wl", "spec:Data.FluxAxis.Value")

    # ACT
    failures = failure_messages(
        tmp_path, log, columns={"FLUX_BOXCAR": _single(9.0e-17)}, columnCards={"FLUX_BOXCAR": cards}
    )

    # ASSERT
    assert any("TUTYP7" in message and "FLUX_BOXCAR" in message and "empty" in message for message in failures)
