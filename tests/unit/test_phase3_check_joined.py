"""Unit tests for the checks of the joined UV-VIS + NIR spectrum (DY-2369).

A joined product is recognised by its `EXPOSURE` column. Each good product is written by the real Phase 3 writer in the
joined mode, then one fault is put in. The checks of other topics are not the subject here, so only the findings of the
joined checks are read.
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from soxspipe.commonutils.phase3_check import FAILURE, WARNING, check_phase3
from soxspipe.commonutils.phase3_check_joined import check_joined_against_arms
from tests.factories.joined_keywords import (
    JOINED_NAME,
    NIR_PRODUCT_NAME,
    VIS_PRODUCT_NAME,
    arm_product_file,
    joined_product_file,
)
from tests.factories.phase3_products import SPECTRUM_LENGTH, add_cards, phase3_spectrum_file, rewrite_product

pytestmark = pytest.mark.unit

JOINED_CHECK_PREFIX = "check_joined"


def _joined_findings(path: Path, severity: str = FAILURE) -> list[str]:
    return [
        finding.message
        for finding in check_phase3(path)
        if finding.check.startswith(JOINED_CHECK_PREFIX) and finding.severity == severity
    ]


def _remove_primary_cards(path: Path, *keywords: str) -> Path:
    def remove(hdus: fits.HDUList) -> None:
        for keyword in keywords:
            hdus[0].header.remove(keyword, ignore_missing=True, remove_all=True)

    return rewrite_product(path, remove)


def _mentioning(messages: list[str], text: str) -> list[str]:
    return [message for message in messages if text in message]


@pytest.fixture(name="joinedPath")
def _joined_path(tmp_path: Path, log: object) -> Path:
    return joined_product_file(tmp_path / JOINED_NAME, log)


def test_a_good_joined_product_has_no_finding_from_the_joined_checks(joinedPath: Path) -> None:
    # ACT / ASSERT
    assert _joined_findings(joinedPath, FAILURE) == []
    assert _joined_findings(joinedPath, WARNING) == []


def test_a_product_with_an_exposure_column_and_no_join_card_is_not_checked_as_a_joined_product(
    tmp_path: Path, log: object
) -> None:
    # ARRANGE: THE EXPOSURE COLUMN ALONE IS A TABLE RULE OF THE PROJECTION, NOT A SIGN OF A JOIN
    product = phase3_spectrum_file(
        tmp_path / JOINED_NAME,
        log,
        primary={"HIERARCH ESO DET NDIT": 2},
        columns={"EXPOSURE": np.full(SPECTRUM_LENGTH, 600.0)},
    )

    # ACT / ASSERT
    assert _joined_findings(product, FAILURE) == []


def test_a_product_without_an_exposure_column_is_not_checked_as_a_joined_product(tmp_path: Path, log: object) -> None:
    # ARRANGE: A PER-ARM PRODUCT KEEPS ITS DET, INS AND SEQ CARDS
    product = phase3_spectrum_file(
        tmp_path / JOINED_NAME,
        log,
        primary={"HIERARCH ESO DET NDIT": 2, "HIERARCH ESO SEQ ARM": "VIS", "HIERARCH ESO QC NIR SCALE": 1.0},
    )

    # ACT / ASSERT
    assert _joined_findings(product, FAILURE) == []


@pytest.mark.parametrize("keyword", ["ESO QC NIR SCALE", "ESO QC NIR SCALE ERR"])
def test_a_joined_product_without_the_nir_scale_cards_fails(joinedPath: Path, keyword: str) -> None:
    # ARRANGE
    _remove_primary_cards(joinedPath, keyword)

    # ACT
    messages = _joined_findings(joinedPath)

    # ASSERT
    assert _mentioning(messages, f"{keyword} is missing")


@pytest.mark.parametrize("value", [0.0, -1.5, "large"])
def test_a_nir_scale_that_is_not_a_positive_number_fails(joinedPath: Path, value: object) -> None:
    # ARRANGE
    add_cards(joinedPath, primary={"HIERARCH ESO QC NIR SCALE": value})

    # ACT
    messages = _joined_findings(joinedPath)

    # ASSERT
    assert _mentioning(messages, "ESO QC NIR SCALE ")


@pytest.mark.parametrize("value", [-0.01, "small"])
def test_a_nir_scale_error_that_is_negative_or_not_a_number_fails(joinedPath: Path, value: object) -> None:
    # ARRANGE
    add_cards(joinedPath, primary={"HIERARCH ESO QC NIR SCALE ERR": value})

    # ACT
    messages = _joined_findings(joinedPath)

    # ASSERT
    assert _mentioning(messages, "ESO QC NIR SCALE ERR")


def test_a_nir_scale_error_of_zero_is_allowed(joinedPath: Path) -> None:
    # ARRANGE
    add_cards(joinedPath, primary={"HIERARCH ESO QC NIR SCALE ERR": 0.0})

    # ACT / ASSERT
    assert _joined_findings(joinedPath) == []


@pytest.mark.parametrize("card", ["ESO DET NDIT", "ESO INS VISE NAME", "ESO SEQ ARM"])
def test_a_joined_product_that_keeps_an_arm_card_fails(joinedPath: Path, card: str) -> None:
    # ARRANGE
    add_cards(joinedPath, primary={f"HIERARCH {card}": "left over"})

    # ACT
    messages = _joined_findings(joinedPath)

    # ASSERT
    assert _mentioning(messages, card)


def test_a_joined_product_that_keeps_a_qc_card_of_an_arm_fails(joinedPath: Path) -> None:
    # ARRANGE
    add_cards(joinedPath, primary={"HIERARCH ESO QC RON": 3.2})

    # ACT
    messages = _joined_findings(joinedPath)

    # ASSERT
    assert _mentioning(messages, "ESO QC RON")


@pytest.mark.parametrize("group", ["OBS", "TPL", "TEL"])
def test_a_joined_product_without_obs_tpl_or_tel_cards_fails(joinedPath: Path, group: str) -> None:
    # ARRANGE
    with fits.open(joinedPath) as hdus:
        keywords = [key for key in hdus[0].header if key.startswith(f"ESO {group} ")]
    _remove_primary_cards(joinedPath, *keywords)

    # ACT
    messages = _joined_findings(joinedPath)

    # ASSERT
    assert _mentioning(messages, f"ESO {group}")


def test_a_joined_product_whose_instrument_is_not_soxs_fails(joinedPath: Path) -> None:
    # ARRANGE
    add_cards(joinedPath, primary={"INSTRUME": "MULTI"})

    # ACT
    messages = _joined_findings(joinedPath)

    # ASSERT
    assert _mentioning(messages, "INSTRUME")


def test_a_joined_exptime_above_the_total_exposure_fails(joinedPath: Path) -> None:
    # ARRANGE: THE MEDIAN OF THE ARMS CANNOT BE ABOVE THE LONGER ARM
    add_cards(joinedPath, primary={"EXPTIME": 1900.0, "TEXPTIME": 1800.0})

    # ACT
    messages = _joined_findings(joinedPath)

    # ASSERT
    assert _mentioning(messages, "EXPTIME")


def test_a_joined_exptime_below_the_total_exposure_is_allowed(joinedPath: Path) -> None:
    # ARRANGE: ONE ARM EXPOSED FOR HALF AS LONG
    add_cards(joinedPath, primary={"EXPTIME": 1350.0, "TEXPTIME": 1800.0})

    # ACT / ASSERT
    assert _joined_findings(joinedPath) == []


@pytest.mark.parametrize("keyword", ["ESO QC NIR APERTURE"])
def test_a_joined_product_without_the_nir_aperture_fails(joinedPath: Path, keyword: str) -> None:
    # ARRANGE
    _remove_primary_cards(joinedPath, keyword)

    # ACT
    messages = _joined_findings(joinedPath)

    # ASSERT
    assert _mentioning(messages, f"{keyword} is missing")


def test_a_nir_aperture_that_is_not_above_zero_fails(joinedPath: Path) -> None:
    # ARRANGE
    add_cards(joinedPath, primary={"HIERARCH ESO QC NIR APERTURE": 0.0})

    # ACT
    messages = _joined_findings(joinedPath)

    # ASSERT
    assert _mentioning(messages, "ESO QC NIR APERTURE")


def test_an_aperture_in_the_table_header_that_is_not_above_zero_fails(joinedPath: Path) -> None:
    # ARRANGE
    add_cards(joinedPath, extension={"APERTURE": 0.0})

    # ACT
    messages = _joined_findings(joinedPath)

    # ASSERT
    assert _mentioning(messages, "APERTURE is 0.0")


def test_a_joined_product_without_the_aperture_in_the_table_header_fails(joinedPath: Path) -> None:
    # ARRANGE: THE STANDARD KEEPS APERTURE IN THE TABLE HEADER, SO THE PRIMARY HEADER DOES NOT COUNT
    def move_to_primary(hdus: fits.HDUList) -> None:
        hdus[0].header["APERTURE"] = hdus[1].header["APERTURE"]
        del hdus[1].header["APERTURE"]

    rewrite_product(joinedPath, move_to_primary)

    # ACT
    messages = _joined_findings(joinedPath)

    # ASSERT
    assert _mentioning(messages, "APERTURE is missing from the extension header")


def _card_name(card: str) -> str:
    return "OBID1" if card == "OBID" else card


def _arms(tmp_path: Path, visOverrides: dict | None = None, nirOverrides: dict | None = None) -> tuple[Path, Path]:
    return (
        arm_product_file(tmp_path / VIS_PRODUCT_NAME, "VIS", **(visOverrides or {})),
        arm_product_file(tmp_path / NIR_PRODUCT_NAME, "NIR", **(nirOverrides or {})),
    )


def _cross_check(tmp_path: Path, log: object, edit: Callable[[Path], object] | None = None) -> list[str]:
    visPath, nirPath = _arms(tmp_path)
    joinedPath = joined_product_file(tmp_path / JOINED_NAME, log)
    if edit is not None:
        edit(joinedPath)
    return [finding.message for finding in check_joined_against_arms(joinedPath, visPath, nirPath)]


def test_a_joined_product_made_from_its_arms_passes_the_cross_check(tmp_path: Path, log: object) -> None:
    # ACT / ASSERT
    assert _cross_check(tmp_path, log) == []


@pytest.mark.parametrize(
    ("card", "wrongValue"),
    [
        ("EXPTIME", 1000.0),
        ("TEXPTIME", 1000.0),
        ("MJD-OBS", 61000.2),
        ("MJD-END", 61000.0),
        ("NCOMBINE", 3),
        ("SPEC_RES", 1000.0),
        ("LAMNLIN", 100),
        ("LAMRMS", 0.001),
        ("SPEC_SYE", 0.001),
        ("HIERARCH ESO QC VRAD BARYCOR", -20.0),
        ("HIERARCH ESO QC VRAD HELICOR", -20.0),
    ],
)
def test_a_joined_keyword_that_is_not_the_rule_applied_to_the_arms_fails_the_cross_check(
    tmp_path: Path, log: object, card: str, wrongValue: float
) -> None:
    # ACT
    messages = _cross_check(tmp_path, log, lambda path: add_cards(path, primary={_card_name(card): wrongValue}))

    # ASSERT
    assert _mentioning(messages, card.removeprefix("HIERARCH "))


def test_a_joined_provenance_that_is_not_the_frames_of_both_arms_fails_the_cross_check(
    tmp_path: Path, log: object
) -> None:
    # ACT
    messages = _cross_check(tmp_path, log, lambda path: add_cards(path, primary={"PROV3": "SOXS.other"}))

    # ASSERT
    assert _mentioning(messages, "PROV")


def test_a_joined_obs_card_that_differs_from_the_vis_arm_fails_the_cross_check(tmp_path: Path, log: object) -> None:
    # ACT
    messages = _cross_check(tmp_path, log, lambda path: add_cards(path, primary={"HIERARCH ESO OBS ID": 99}))

    # ASSERT
    assert _mentioning(messages, "ESO OBS ID")


def test_a_nir_arm_of_another_observation_fails_the_cross_check(tmp_path: Path, log: object) -> None:
    # ARRANGE
    visPath, nirPath = _arms(tmp_path, nirOverrides={"ESO TPL START": "2026-01-02T09:00:00"})
    joinedPath = joined_product_file(tmp_path / JOINED_NAME, log)

    # ACT
    messages = [finding.message for finding in check_joined_against_arms(joinedPath, visPath, nirPath)]

    # ASSERT
    assert _mentioning(messages, "ESO TPL START")


@pytest.mark.parametrize("keyword", ["ESO QC NIR SCALE", "ESO QC NIR SCALE ERR", "ESO QC NIR APERTURE"])
def test_the_cross_check_fails_a_joined_product_without_a_join_qc_card(
    tmp_path: Path, log: object, keyword: str
) -> None:
    # ARRANGE: THE CROSS-CHECK IS ASKED ABOUT A JOINED PRODUCT, SO IT NEEDS NO SIGN IN THE FILE THAT IT IS ONE
    messages = _cross_check(tmp_path, log, lambda path: _remove_primary_cards(path, keyword))

    # ASSERT
    assert _mentioning(messages, f"{keyword} is missing")


def test_the_cross_check_fails_a_joined_product_with_no_exposure_column(tmp_path: Path, log: object) -> None:
    # ARRANGE
    def drop_exposure(path: Path) -> None:
        def change(hdus: fits.HDUList) -> fits.HDUList:
            columns = [column for column in hdus[1].columns if column.name != "EXPOSURE"]
            return fits.HDUList([hdus[0], fits.BinTableHDU.from_columns(columns, header=None, name="SPECTRUM")])

        rewrite_product(path, change)

    # ACT
    messages = _cross_check(tmp_path, log, drop_exposure)

    # ASSERT
    assert _mentioning(messages, "EXPOSURE")


@pytest.mark.parametrize("card", ["ESO TEL TARG ALPHA", "ESO TEL TARG DELTA"])
def test_a_nir_arm_with_another_target_position_gives_a_warning_not_a_failure(
    tmp_path: Path, log: object, card: str
) -> None:
    # ARRANGE: A MOVING TARGET TAKES THE TEL TARG OF EACH ARM'S OWN FRAMES
    visPath, nirPath = _arms(tmp_path, nirOverrides={card: 123457.0})
    joinedPath = joined_product_file(tmp_path / JOINED_NAME, log)

    # ACT
    findings = check_joined_against_arms(joinedPath, visPath, nirPath)

    # ASSERT
    assert [finding.severity for finding in findings] == [WARNING]
    assert card in findings[0].message


@pytest.mark.parametrize(
    ("card", "wrongValue"),
    [
        ("SPEC_ERR", 0.5),
        ("OBID", 7),
        ("PROG_ID", "999.Z.001"),
        ("WAVELMIN", 600.0),
        ("WAVELMAX", 1100.0),
        ("SNR", 99.0),
    ],
)
def test_a_joined_card_of_the_second_group_that_is_not_the_rule_applied_fails_the_cross_check(
    tmp_path: Path, log: object, card: str, wrongValue: object
) -> None:
    # ACT
    messages = _cross_check(tmp_path, log, lambda path: add_cards(path, primary={_card_name(card): wrongValue}))

    # ASSERT
    assert _mentioning(messages, card)


def test_a_joined_programme_list_that_is_not_the_programmes_of_both_arms_fails_the_cross_check(
    tmp_path: Path, log: object
) -> None:
    # ARRANGE: THE NIR ARM HAS ANOTHER PROGRAMME, SO THE JOINED PRODUCT MUST BE MULTI WITH BOTH LISTED
    visPath, nirPath = _arms(tmp_path, nirOverrides={"PROG_ID": "115.WXYZ.002"})
    joinedPath = joined_product_file(tmp_path / JOINED_NAME, log, nirOverrides={"PROG_ID": "115.WXYZ.002"})
    assert check_joined_against_arms(joinedPath, visPath, nirPath) == []
    add_cards(joinedPath, primary={"PROGID2": "999.Z.001"})

    # ACT
    messages = [finding.message for finding in check_joined_against_arms(joinedPath, visPath, nirPath)]

    # ASSERT
    assert _mentioning(messages, "PROGID")


def test_a_joined_texptime_above_the_telapse_of_the_product_fails(joinedPath: Path) -> None:
    # ARRANGE
    add_cards(joinedPath, primary={"TEXPTIME": 1e6, "EXPTIME": 1e6})

    # ACT
    failures = [finding for finding in check_phase3(joinedPath) if finding.severity == FAILURE]

    # ASSERT
    assert any(finding.check == "check_exposure_within_elapsed_time" for finding in failures)


@pytest.mark.parametrize(("card", "wrongValue"), [("TELAPSE", 5.0), ("TMID", 61000.0)])
def test_a_telapse_or_tmid_that_does_not_follow_from_the_times_fails_the_cross_check(
    tmp_path: Path, log: object, card: str, wrongValue: float
) -> None:
    # ACT
    messages = _cross_check(tmp_path, log, lambda path: add_cards(path, extension={card: wrongValue}))

    # ASSERT
    assert _mentioning(messages, card)


@pytest.mark.parametrize("card", ["LAMRMS", "LAMNLIN", "SPEC_ERR"])
def test_a_joined_accuracy_card_that_the_arms_cannot_give_fails_the_cross_check(
    tmp_path: Path, log: object, card: str
) -> None:
    # ARRANGE: THE ARMS HAVE NO LINE STATISTICS, YET THE JOINED PRODUCT STILL CARRIES THEM
    overrides = {"LAMRMS": None, "LAMNLIN": None, "SPEC_ERR": None}
    visPath, nirPath = _arms(tmp_path, overrides, overrides)
    joinedPath = joined_product_file(tmp_path / JOINED_NAME, log)

    # ACT
    messages = [finding.message for finding in check_joined_against_arms(joinedPath, visPath, nirPath)]

    # ASSERT
    assert _mentioning(messages, f"{card} is")


def test_the_cross_check_skips_a_card_that_neither_arm_nor_the_product_has(tmp_path: Path, log: object) -> None:
    # ARRANGE: NO ARM HAS LINE STATISTICS, SO THE JOINED PRODUCT HAS NONE
    overrides = {"LAMRMS": None, "LAMNLIN": None, "SPEC_ERR": None}
    visPath, nirPath = _arms(tmp_path, overrides, overrides)
    joinedPath = joined_product_file(tmp_path / JOINED_NAME, log, visOverrides=overrides, nirOverrides=overrides)

    # ACT
    findings = check_joined_against_arms(joinedPath, visPath, nirPath)

    # ASSERT
    assert findings == []


def test_the_cross_check_reports_an_arm_file_that_cannot_be_opened(tmp_path: Path, log: object) -> None:
    # ARRANGE
    joinedPath = joined_product_file(tmp_path / JOINED_NAME, log)

    # ACT
    findings = check_joined_against_arms(joinedPath, tmp_path / "missing.fits", tmp_path / "missing_too.fits")

    # ASSERT
    assert [finding.severity for finding in findings] == [FAILURE]
    assert "cannot be opened" in findings[0].message
