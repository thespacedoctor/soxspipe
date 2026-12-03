"""The real-data gate's Phase 3 product checks, run against hand-built products (DY-2375)."""

from __future__ import annotations

from pathlib import Path

import pytest

from tests.factories.phase3_products import PRODUCT_NAME, phase3_spectrum_file
from tests.real_data.phase3_products import (
    ExpectedProduct,
    ProductName,
    checker_failures,
    find_phase3_files,
    find_product,
    parse_product_name,
    phase3_product_problems,
)

pytestmark = pytest.mark.unit

JOINED_STARE = ExpectedProduct(arms=("VIS", "NIR"), mode="STARE")
NIR_OFFSET = ExpectedProduct(arms=("NIR",), mode="OFFSET")
NIR_OFFSET_NAME = "SOXS_NIR_20250514T040311_OFFSET_ph3.fits"


def test_a_joined_product_name_has_no_arm_and_names_both_arms() -> None:
    # ARRANGE
    name = "SOXS_20260124T080809_STARE_ph3.fits"

    # ACT
    parsed = parse_product_name(name)

    # ASSERT
    assert parsed == ProductName(arms=("VIS", "NIR"), stamp="20260124T080809", mode="STARE", isFailed=False)


def test_a_single_arm_product_name_names_its_arm() -> None:
    # ARRANGE
    name = "SOXS_NIR_20250514T040311_OFFSET_ph3.fits"

    # ACT
    parsed = parse_product_name(name)

    # ASSERT
    assert parsed == ProductName(arms=("NIR",), stamp="20250514T040311", mode="OFFSET", isFailed=False)


def test_a_failed_product_name_is_marked_failed() -> None:
    # ARRANGE
    name = "SOXS_VIS_20260124T080811_STARE_ph3_FAILED.fits"

    # ACT
    parsed = parse_product_name(name)

    # ASSERT
    assert parsed == ProductName(arms=("VIS",), stamp="20260124T080811", mode="STARE", isFailed=True)


@pytest.mark.parametrize(
    "name",
    [
        "SOXS_20260124T080809_STARE_ph3_2D.fits",
        "SOXS_20260124T080809_STARE_ph3_preview.png",
        "20260124T080809_NIR_3_STARE_OBJ_SLIT5_0_150_0S_SOXS_CD-325613_SPECTRUM.fits",
        "SOXS_20260124T080809_STARE_ph3.txt",
    ],
)
def test_a_file_that_is_not_a_phase3_product_has_no_parsed_name(name: str) -> None:
    # ACT
    parsed = parse_product_name(name)

    # ASSERT
    assert parsed is None


def _touch(directory: Path, *names: str) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    for name in names:
        (directory / name).write_bytes(b"")


def test_finds_every_phase3_product_below_the_workspace_and_no_other_file(tmp_path: Path) -> None:
    # ARRANGE
    joinFolder = tmp_path / "reduced" / "2026-01-23" / "soxs-join"
    _touch(
        joinFolder,
        "SOXS_20260124T080809_STARE_ph3.fits",
        "SOXS_20260124T080809_STARE_ph3_2D.fits",
        "SOXS_20260124T080809_STARE_ph3_preview.png",
    )
    _touch(tmp_path / "reduced" / "2025-05-13" / "soxs-join", "SOXS_NIR_20250514T040311_OFFSET_ph3.fits")
    _touch(tmp_path / "reduced" / "2025-05-13" / "soxs-offset", "20250514T040311_NIR_SPECTRUM.fits")

    # ACT
    found = find_phase3_files(tmp_path)

    # ASSERT
    assert [path.name for path in found] == [
        "SOXS_NIR_20250514T040311_OFFSET_ph3.fits",
        "SOXS_20260124T080809_STARE_ph3.fits",
    ]


def test_finds_a_failed_phase3_product_too(tmp_path: Path) -> None:
    # ARRANGE
    _touch(tmp_path / "reduced" / "2026-01-23" / "soxs-join", "SOXS_VIS_20260124T080811_STARE_ph3_FAILED.fits")

    # ACT
    found = find_phase3_files(tmp_path)

    # ASSERT
    assert [path.name for path in found] == ["SOXS_VIS_20260124T080811_STARE_ph3_FAILED.fits"]


def test_a_compliant_product_has_no_checker_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE
    product = phase3_spectrum_file(tmp_path / PRODUCT_NAME, log)

    # ACT
    failures = checker_failures(product)

    # ASSERT
    assert failures == []


def test_a_product_that_breaks_a_rule_reports_the_check_and_the_message(tmp_path: Path, log: object) -> None:
    # ARRANGE
    product = phase3_spectrum_file(tmp_path / PRODUCT_NAME, log, primary={"PRODCATG": None})

    # ACT
    failures = checker_failures(product)

    # ASSERT
    assert failures
    assert all(failure.startswith(f"{PRODUCT_NAME}: [") for failure in failures)
    assert any("PRODCATG" in failure for failure in failures)


def test_a_warning_is_not_a_checker_failure(tmp_path: Path, log: object) -> None:
    # ARRANGE: LAMRMS IS AN OPTIONAL KEYWORD, SO ITS ABSENCE IS ONLY A WARNING
    product = phase3_spectrum_file(tmp_path / PRODUCT_NAME, log, primary={"LAMRMS": None})

    # ACT
    failures = checker_failures(product)

    # ASSERT
    assert failures == []


def test_a_file_that_is_not_fits_is_a_checker_failure(tmp_path: Path) -> None:
    # ARRANGE
    product = tmp_path / PRODUCT_NAME
    product.write_text("not a FITS file")

    # ACT
    failures = checker_failures(product)

    # ASSERT
    assert len(failures) == 1
    assert "cannot be opened" in failures[0]


def _product_folder(workspace: Path) -> Path:
    folder = workspace / "reduced" / "2026-01-23" / "soxs-join"
    folder.mkdir(parents=True)
    return folder


def test_the_expected_products_pass_when_each_is_present_once_and_compliant(tmp_path: Path, log: object) -> None:
    # ARRANGE
    folder = _product_folder(tmp_path)
    phase3_spectrum_file(folder / PRODUCT_NAME, log)
    phase3_spectrum_file(folder / NIR_OFFSET_NAME, log)

    # ACT
    problems = phase3_product_problems(tmp_path, [JOINED_STARE, NIR_OFFSET])

    # ASSERT
    assert problems == []


def test_a_missing_expected_product_is_a_problem(tmp_path: Path, log: object) -> None:
    # ARRANGE
    folder = _product_folder(tmp_path)
    phase3_spectrum_file(folder / PRODUCT_NAME, log)

    # ACT
    problems = phase3_product_problems(tmp_path, [JOINED_STARE, NIR_OFFSET])

    # ASSERT
    assert problems == ["expected one NIR OFFSET Phase 3 product, found none"]


def test_an_unexpected_product_is_a_problem(tmp_path: Path, log: object) -> None:
    # ARRANGE
    folder = _product_folder(tmp_path)
    phase3_spectrum_file(folder / PRODUCT_NAME, log)
    phase3_spectrum_file(folder / NIR_OFFSET_NAME, log)

    # ACT
    problems = phase3_product_problems(tmp_path, [JOINED_STARE])

    # ASSERT
    assert problems == [f"unexpected Phase 3 product {NIR_OFFSET_NAME}"]


def test_a_second_product_of_one_expected_kind_is_a_problem(tmp_path: Path, log: object) -> None:
    # ARRANGE
    folder = _product_folder(tmp_path)
    phase3_spectrum_file(folder / PRODUCT_NAME, log)
    phase3_spectrum_file(folder / "SOXS_20260102T030406_STARE_ph3.fits", log)

    # ACT
    problems = phase3_product_problems(tmp_path, [JOINED_STARE])

    # ASSERT
    assert problems == [
        "expected one VIS+NIR STARE Phase 3 product, found 2: "
        "SOXS_20260102T030405_STARE_ph3.fits, SOXS_20260102T030406_STARE_ph3.fits"
    ]


def test_a_failed_product_is_a_problem_even_when_a_good_one_stands_beside_it(tmp_path: Path, log: object) -> None:
    # ARRANGE
    folder = _product_folder(tmp_path)
    phase3_spectrum_file(folder / PRODUCT_NAME, log)
    (folder / "SOXS_20260102T030406_STARE_ph3_FAILED.fits").write_bytes(b"")

    # ACT
    problems = phase3_product_problems(tmp_path, [JOINED_STARE])

    # ASSERT
    assert problems == ["the checker rejected SOXS_20260102T030406_STARE_ph3_FAILED.fits"]


def test_a_checker_failure_names_the_product_that_has_it(tmp_path: Path, log: object) -> None:
    # ARRANGE
    folder = _product_folder(tmp_path)
    phase3_spectrum_file(folder / PRODUCT_NAME, log, primary={"PRODCATG": None})

    # ACT
    problems = phase3_product_problems(tmp_path, [JOINED_STARE])

    # ASSERT
    assert problems
    assert all(problem.startswith(f"{PRODUCT_NAME}: [") for problem in problems)


def test_find_product_returns_the_one_product_of_the_expected_kind(tmp_path: Path, log: object) -> None:
    # ARRANGE
    folder = _product_folder(tmp_path)
    joined = phase3_spectrum_file(folder / PRODUCT_NAME, log)
    phase3_spectrum_file(folder / NIR_OFFSET_NAME, log)

    # ACT
    found = find_product(tmp_path, JOINED_STARE)

    # ASSERT
    assert found == joined


def test_find_product_raises_when_no_product_has_the_expected_kind(tmp_path: Path, log: object) -> None:
    # ARRANGE
    folder = _product_folder(tmp_path)
    phase3_spectrum_file(folder / NIR_OFFSET_NAME, log)

    # ACT
    with pytest.raises(LookupError) as raised:
        find_product(tmp_path, JOINED_STARE)

    # ASSERT
    assert str(raised.value) == "expected one VIS+NIR STARE Phase 3 product, found none"


def test_find_product_raises_when_two_products_have_the_expected_kind(tmp_path: Path, log: object) -> None:
    # ARRANGE
    folder = _product_folder(tmp_path)
    phase3_spectrum_file(folder / PRODUCT_NAME, log)
    phase3_spectrum_file(folder / "SOXS_20260102T030406_STARE_ph3.fits", log)

    # ACT
    with pytest.raises(LookupError) as raised:
        find_product(tmp_path, JOINED_STARE)

    # ASSERT
    assert "found 2:" in str(raised.value)


def test_find_product_ignores_a_failed_product_of_the_expected_kind(tmp_path: Path) -> None:
    # ARRANGE
    _touch(_product_folder(tmp_path), "SOXS_20260102T030405_STARE_ph3_FAILED.fits")

    # ACT
    with pytest.raises(LookupError) as raised:
        find_product(tmp_path, JOINED_STARE)

    # ASSERT
    assert str(raised.value).endswith("found none")
