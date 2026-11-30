"""Unit tests for the barycentric-wavelength checks of the Phase 3 checker (DY-2361).

The standard lists `SPECSYS` as mandatory and allows several frames. The house rules of the spec (DY-2393) are that a
Phase 3 science spectrum is barycentric, and that the velocities recorded for it are sensible. Every good product is
written by the real Phase 3 table writer, then one fault is put in.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from soxspipe.commonutils.fits_headers import hierarch
from soxspipe.commonutils.phase3_check import check_phase3
from tests.factories.phase3_products import PRODUCT_NAME, failure_messages, finding_messages, phase3_spectrum_file

pytestmark = pytest.mark.unit

BARYCOR = "ESO QC VRAD BARYCOR"
HELICOR = "ESO QC VRAD HELICOR"
GOOD_VELOCITIES = {hierarch(BARYCOR): -23.94, hierarch(HELICOR): -23.96}


def _mentioning(messages: list[str], text: str) -> list[str]:
    return [message for message in messages if text in message]


def test_a_barycentric_product_with_both_velocities_has_no_finding(tmp_path: Path, log: object) -> None:
    # ARRANGE
    product = phase3_spectrum_file(tmp_path / PRODUCT_NAME, log, primary={"SPECSYS": "BARYCENT", **GOOD_VELOCITIES})

    # ACT / ASSERT
    assert check_phase3(product) == []


def test_the_velocity_cards_of_the_default_good_product_are_checked_without_a_finding(
    tmp_path: Path, log: object
) -> None:
    # ARRANGE
    product = phase3_spectrum_file(tmp_path / PRODUCT_NAME, log)

    # ACT / ASSERT
    assert check_phase3(product) == []


@pytest.mark.parametrize("frame", ["TOPOCENT", "HELIOCEN", "GEOCENTR"])
def test_a_phase_3_product_that_is_not_barycentric_fails(tmp_path: Path, log: object, frame: str) -> None:
    # ACT
    messages = failure_messages(tmp_path, log, primary={"SPECSYS": frame, **GOOD_VELOCITIES})

    # ASSERT
    assert any("SPECSYS" in message and "BARYCENT" in message for message in messages)


def test_a_file_that_is_not_a_phase_3_product_may_be_topocentric(tmp_path: Path, log: object) -> None:
    # ARRANGE: AN INTERNAL MERGED SPECTRUM OF A STANDARD STAR IS TOPOCENTRIC
    product = phase3_spectrum_file(
        tmp_path / "SOXS_STD_SPECTRUM.fits", log, primary={"SPECSYS": "TOPOCENT", **GOOD_VELOCITIES}
    )

    # ACT
    messages = finding_messages(check_phase3(product), "failure")

    # ASSERT
    assert _mentioning(messages, "SPECSYS") == []


@pytest.mark.parametrize("keyword", [BARYCOR, HELICOR])
@pytest.mark.parametrize("value", [31.5, -45.0, 1.0e3])
def test_a_velocity_outside_the_range_of_the_earths_motion_fails(
    tmp_path: Path, log: object, keyword: str, value: float
) -> None:
    # ARRANGE: THE EARTH MOVES AT UP TO ABOUT 30.4 KM/S ABOUT THE BARYCENTRE, AND ITS ROTATION ADDS 0.5 KM/S
    cards = {**GOOD_VELOCITIES, hierarch(keyword): value}

    # ACT
    messages = failure_messages(tmp_path, log, primary={"SPECSYS": "BARYCENT", **cards})

    # ASSERT
    assert any(keyword in message and "outside" in message for message in messages)


def test_a_velocity_that_is_not_a_number_fails(tmp_path: Path, log: object) -> None:
    # ARRANGE
    cards = {**GOOD_VELOCITIES, hierarch(BARYCOR): "fast"}

    # ACT
    messages = failure_messages(tmp_path, log, primary={"SPECSYS": "BARYCENT", **cards})

    # ASSERT
    assert any(BARYCOR in message and "number" in message for message in messages)


def test_a_barycentric_phase_3_product_with_no_barycentric_velocity_fails(tmp_path: Path, log: object) -> None:
    # ARRANGE: SOXS-JOIN WRITES THE VELOCITY CARDS (DY-2369), SO A PHASE 3 PRODUCT WITHOUT THEM IS FAULTY
    product = phase3_spectrum_file(
        tmp_path / PRODUCT_NAME, log, primary={"SPECSYS": "BARYCENT", hierarch(BARYCOR): None, hierarch(HELICOR): None}
    )

    # ACT
    findings = check_phase3(product)

    # ASSERT
    assert any(BARYCOR in message and "missing" in message for message in finding_messages(findings, "failure"))


def test_a_barycentric_file_that_is_not_a_phase_3_product_with_no_velocity_gets_a_warning(
    tmp_path: Path, log: object
) -> None:
    # ARRANGE: AN INTERNAL MERGED SPECTRUM IS NOT SENT TO ESO
    product = phase3_spectrum_file(
        tmp_path / "SOXS_STD_SPECTRUM.fits",
        log,
        primary={"SPECSYS": "BARYCENT", hierarch(BARYCOR): None, hierarch(HELICOR): None},
    )

    # ACT
    findings = check_phase3(product)

    # ASSERT
    assert _mentioning(finding_messages(findings, "failure"), BARYCOR) == []
    assert any(BARYCOR in message and "missing" in message for message in finding_messages(findings, "warning"))
