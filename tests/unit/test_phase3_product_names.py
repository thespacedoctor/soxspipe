"""The file names of the Phase 3 product and the ancillary files that go with it (DY-2372, DY-2298, DY-2328)."""

from __future__ import annotations

import pytest

from soxspipe.commonutils.spectrum_names import (
    Phase3NameError,
    ancillary_file_names,
    mode_from_join_sof_name,
    phase3_product_file_name,
    template_start_stamp,
)

pytestmark = pytest.mark.unit

STAMP = "20260102T030405"


def test_a_joined_product_name_has_no_arm_field() -> None:
    # ACT
    name = phase3_product_file_name(STAMP, "STARE")

    # ASSERT
    assert name == "SOXS_20260102T030405_STARE_ph3.fits"


def test_a_single_arm_product_name_has_the_arm_field_before_the_time_stamp() -> None:
    # ACT
    name = phase3_product_file_name(STAMP, "NOD", arm="NIR")

    # ASSERT
    assert name == "SOXS_NIR_20260102T030405_NOD_ph3.fits"


def test_the_template_start_stamp_is_the_template_start_without_separators() -> None:
    # ACT
    stamp = template_start_stamp("2026-01-02T03:04:05")

    # ASSERT
    assert stamp == "20260102T030405"


def test_the_template_start_stamp_cuts_the_fraction_of_a_second_without_rounding() -> None:
    # ACT
    stamp = template_start_stamp("2026-01-02T03:04:05.987")

    # ASSERT
    assert stamp == "20260102T030405"


def test_a_template_start_that_is_not_a_time_stamp_raises_a_name_error() -> None:
    # ACT / ASSERT
    with pytest.raises(Phase3NameError, match="ESO TPL START"):
        template_start_stamp("not a time")


@pytest.mark.parametrize(
    ("sofName", "mode"),
    [
        ("20260102T030405_VISNIR_JOIN_STARE_SN2024ABC.sof", "STARE"),
        ("20260102T030405_NIR_JOIN_NOD_HD_1234_567.sof", "NOD"),
        ("20260102T030405_VIS_JOIN_OFFSET_V_V818_SCO_0A1B2C3D.sof", "OFFSET"),
    ],
)
def test_the_mode_is_read_from_the_join_sof_name(sofName: str, mode: str) -> None:
    # ACT / ASSERT
    assert mode_from_join_sof_name(sofName) == mode


def test_a_sof_name_with_no_join_mode_is_refused() -> None:
    # ACT / ASSERT
    with pytest.raises(ValueError, match="observing mode"):
        mode_from_join_sof_name("20260102T030405_VIS_STARE_OBJ_SN2024abc.sof")


def test_the_ancillary_files_of_a_product_are_the_preview_and_the_two_2d_files_of_its_stem() -> None:
    # ARRANGE
    names = [
        "SOXS_20260102T030405_STARE_ph3.fits",
        "SOXS_20260102T030405_STARE_ph3_preview.png",
        "SOXS_20260102T030405_STARE_ph3_2D.fits",
        "SOXS_20260102T030405_STARE_ph3_2D_NOSKYSUB.fits",
        "SOXS_20260102T030405_STARE_ph3_notes.txt",
        "SOXS_20260102T030405_STARE_ph3_FAILED.fits",
        "SOXS_20260102T030405_STARE_ph3_UV_2D.fits",
        "SOXS_20260102T030406_STARE_ph3_preview.png",
        "SOXS_VIS_20260102T030405_STARE_ph3_preview.png",
    ]

    # ACT
    found = ancillary_file_names("SOXS_20260102T030405_STARE_ph3", names)

    # ASSERT
    assert found == [
        "SOXS_20260102T030405_STARE_ph3_2D.fits",
        "SOXS_20260102T030405_STARE_ph3_2D_NOSKYSUB.fits",
        "SOXS_20260102T030405_STARE_ph3_preview.png",
    ]


def test_the_ancillary_files_of_a_joined_product_include_the_2d_files_of_each_arm() -> None:
    # ARRANGE
    names = [
        "SOXS_20260102T030405_STARE_ph3_preview.png",
        "SOXS_20260102T030405_STARE_ph3_UVVIS_2D.fits",
        "SOXS_20260102T030405_STARE_ph3_UVVIS_2D_NOSKYSUB.fits",
        "SOXS_20260102T030405_STARE_ph3_NIR_2D.fits",
        "SOXS_20260102T030405_STARE_ph3_NIR_2D_NOSKYSUB.fits",
        "SOXS_20260102T030405_STARE_ph3_VIS_2D.fits",
        "SOXS_20260102T030405_STARE_ph3_UVVIS_2D_FAILED.fits",
    ]

    # ACT
    found = ancillary_file_names("SOXS_20260102T030405_STARE_ph3", names)

    # ASSERT
    assert found == sorted(names[:5])


def test_the_ancillary_files_of_a_failed_product_take_the_failed_stem() -> None:
    # ARRANGE
    stem = "SOXS_20260102T030405_STARE_ph3_FAILED"
    names = [
        f"{stem}.fits",
        f"{stem}_preview.png",
        f"{stem}_UVVIS_2D.fits",
        f"{stem}_NIR_2D_NOSKYSUB.fits",
        f"{stem}_2D.fits",
        "SOXS_20260102T030405_STARE_ph3_UVVIS_2D.fits",
    ]

    # ACT
    found = ancillary_file_names(stem, names)

    # ASSERT
    assert found == sorted(names[1:5])
