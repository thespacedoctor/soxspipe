"""The suffix of the merged spectrum is the one the sof map predicts (DY-2346)."""

from __future__ import annotations

import pytest

from soxspipe.commonutils.spectrum_names import (
    FAILED_SUFFIX,
    PHASE3_STEM_SUFFIX,
    SPECTRUM_SUFFIX,
    failed_file_name,
    is_rectified_2d_file_name,
    original_file_name,
    preview_file_name,
    rectified_2d_file_name,
    rectified_2d_label,
    rectified_2d_pro_catg,
)

pytestmark = pytest.mark.unit


def test_the_suffix_is_the_one_the_sof_map_predicts() -> None:
    from pathlib import Path

    import yaml

    import soxspipe

    sofMap = yaml.safe_load((Path(soxspipe.__file__).parent / "resources" / "soxs_sof_map.yaml").read_text())
    predictedSuffixes = {
        table["replace"][0]["to"]
        for entry in sofMap.values()
        if isinstance(entry, dict)
        for table in (product.get("fits table", {}) for product in entry.get("products") or [])
        if table.get("eso pro catg") == "SCI_SLIT_FLUX"
    }

    assert len(predictedSuffixes) > 0
    assert predictedSuffixes == {f"{SPECTRUM_SUFFIX}.fits"}


def test_the_2d_file_name_adds_the_kind_tag_to_the_phase_3_stem() -> None:
    # ARRANGE
    stem = "SOXS_20260112T012345_STARE_ph3"

    # ACT
    skySubtracted = rectified_2d_file_name(stem, isSkySubtracted=True)
    skyNotSubtracted = rectified_2d_file_name(stem, isSkySubtracted=False)

    # ASSERT
    assert skySubtracted == "SOXS_20260112T012345_STARE_ph3_2D.fits"
    assert skyNotSubtracted == "SOXS_20260112T012345_STARE_ph3_2D_NOSKYSUB.fits"


def test_the_2d_file_name_of_a_single_arm_product_keeps_the_arm_field() -> None:
    # ARRANGE
    stem = "SOXS_VIS_20260112T012345_NOD_ph3"

    # ACT
    name = rectified_2d_file_name(stem)

    # ASSERT
    assert name == "SOXS_VIS_20260112T012345_NOD_ph3_2D.fits"


@pytest.mark.parametrize(
    ("arm", "isSkySubtracted", "expected"),
    [
        ("VIS", True, "SOXS_20260112T012345_STARE_ph3_UVVIS_2D.fits"),
        ("nir", False, "SOXS_20260112T012345_STARE_ph3_NIR_2D_NOSKYSUB.fits"),
    ],
)
def test_the_2d_file_name_of_a_joined_product_adds_the_arm_before_the_kind_tag(
    arm: str, isSkySubtracted: bool, expected: str
) -> None:
    # ACT
    name = rectified_2d_file_name("SOXS_20260112T012345_STARE_ph3", isSkySubtracted, arm=arm)

    # ASSERT
    assert name == expected


@pytest.mark.parametrize(
    ("isSkySubtracted", "expected"),
    [(True, "SCI_SLIT_FLUX_2D_VIS"), (False, "SCI_SLIT_FLUX_2D_NOSKYSUB_VIS")],
)
def test_the_2d_product_category_names_the_kind_and_the_arm(isSkySubtracted: bool, expected: str) -> None:
    # ACT
    category = rectified_2d_pro_catg("vis", isSkySubtracted)

    # ASSERT
    assert category == expected


def test_the_2d_product_labels_differ_for_the_two_kinds() -> None:
    # ASSERT
    assert rectified_2d_label(True) == "SPECTRUM_2D"
    assert rectified_2d_label(False) == "SPECTRUM_2D_NOSKYSUB"


def test_the_preview_file_name_adds_the_kind_tag_to_the_phase_3_stem() -> None:
    # ARRANGE
    joinedStem = "SOXS_20260112T012345_STARE_ph3"
    singleArmStem = "SOXS_NIR_20260112T012345_OFFSET_ph3"

    # ACT
    joinedName = preview_file_name(joinedStem)
    singleArmName = preview_file_name(singleArmStem)

    # ASSERT
    assert joinedName == "SOXS_20260112T012345_STARE_ph3_preview.png"
    assert singleArmName == "SOXS_NIR_20260112T012345_OFFSET_ph3_preview.png"


def test_the_phase_3_stem_and_failed_suffixes_are_the_ones_the_checker_recognises() -> None:
    # ARRANGE
    from soxspipe.commonutils import phase3_check_framework

    # ACT AND ASSERT
    assert PHASE3_STEM_SUFFIX == "_ph3"
    assert FAILED_SUFFIX == "_FAILED"
    assert phase3_check_framework.is_phase3_name(f"SOXS_20260112T012345_STARE{PHASE3_STEM_SUFFIX}.fits")
    assert phase3_check_framework.is_phase3_name(f"SOXS_20260112T012345_STARE{PHASE3_STEM_SUFFIX}{FAILED_SUFFIX}.fits")


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("SOXS_20260102T030405_STARE_ph3.fits", "SOXS_20260102T030405_STARE_ph3_FAILED.fits"),
        ("SOXS_20260102T030405_STARE_ph3_2D.fits", "SOXS_20260102T030405_STARE_ph3_FAILED_2D.fits"),
        ("SOXS_20260102T030405_STARE_ph3_UVVIS_2D.fits", "SOXS_20260102T030405_STARE_ph3_FAILED_UVVIS_2D.fits"),
        (
            "SOXS_NIR_20260102T030405_STARE_ph3_NIR_2D_NOSKYSUB.fits",
            "SOXS_NIR_20260102T030405_STARE_ph3_FAILED_NIR_2D_NOSKYSUB.fits",
        ),
        ("SOXS_20260102T030405_STARE_ph3_preview.png", "SOXS_20260102T030405_STARE_ph3_FAILED_preview.png"),
    ],
)
def test_a_failed_file_name_puts_the_failed_suffix_after_the_ph3_stem(name: str, expected: str) -> None:
    # ACT
    failedName = failed_file_name(name)

    # ASSERT
    assert failedName == expected
    assert f"{PHASE3_STEM_SUFFIX}{FAILED_SUFFIX}" in failedName


@pytest.mark.parametrize(
    "name", ["SOXS_VIS_SPECTRUM.fits", "SOXS_20260102T030405_STARE_ph3_FAILED.fits", "SOXS_x_ph3x_2D.fits"]
)
def test_a_file_that_has_no_open_ph3_stem_or_is_already_failed_cannot_be_given_a_failed_name(name: str) -> None:
    # ACT / ASSERT
    with pytest.raises(ValueError, match="_ph3"):
        failed_file_name(name)


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("SOXS_20260102T030405_STARE_ph3.fits", "SOXS_20260102T030405_STARE_ph3.fits"),
        ("SOXS_20260102T030405_STARE_ph3_FAILED.fits", "SOXS_20260102T030405_STARE_ph3.fits"),
        ("SOXS_20260102T030405_STARE_ph3_FAILED_2D.fits", "SOXS_20260102T030405_STARE_ph3_2D.fits"),
        ("SOXS_20260102T030405_STARE_ph3_FAILED_UVVIS_2D.fits", "SOXS_20260102T030405_STARE_ph3_UVVIS_2D.fits"),
        ("SOXS_20260102T030405_STARE_ph3_2D_FAILED.fits", "SOXS_20260102T030405_STARE_ph3_2D_FAILED.fits"),
        ("VIS_SPECTRUM_FAILED.fits", "VIS_SPECTRUM_FAILED.fits"),
    ],
)
def test_the_original_file_name_removes_the_failed_suffix_that_follows_the_ph3_stem_only(
    name: str, expected: str
) -> None:
    # ACT / ASSERT
    assert original_file_name(name) == expected


@pytest.mark.parametrize(
    "name",
    [
        "../SOXS_20260102T030405_STARE_ph3.fits",
        "out/SOXS_20260102T030405_STARE_ph3.fits",
        "/tmp/SOXS_20260102T030405_STARE_ph3.fits",  # noqa: S108
        "..\\SOXS_20260102T030405_STARE_ph3.fits",
        "../x_ph3",
        "..",
        "",
    ],
)
def test_a_name_that_is_not_a_bare_file_name_is_refused_by_both_name_functions(name: str) -> None:
    # ACT / ASSERT
    with pytest.raises(ValueError, match="bare file name"):
        failed_file_name(name)
    with pytest.raises(ValueError, match="bare file name"):
        original_file_name(name)


def test_the_2d_file_name_refuses_an_arm_that_has_no_arm_field() -> None:
    # ACT / ASSERT
    with pytest.raises(ValueError, match="UVIS"):
        rectified_2d_file_name("SOXS_20260112T012345_STARE_ph3", arm="UVIS")


@pytest.mark.parametrize(
    ("fileName", "expected"),
    [
        ("SOXS_20260102T030405_STARE_ph3_2D.fits", True),
        ("SOXS_20260102T030405_STARE_ph3_NIR_2D_NOSKYSUB.fits", True),
        ("SOXS_20260102T030405_STARE_ph3_FAILED_UVVIS_2D.fits", True),
        ("SOXS_20260102T030405_STARE_ph3.fits", False),
        ("SOXS_20260102T030405_STARE_ph3_preview.png", False),
        ("SOXS_20260102T030405_STARE_ph3_OTHER.fits", False),
        ("another_file_2D.fits", False),
    ],
)
def test_only_the_name_of_a_2d_file_of_a_phase_3_product_is_a_2d_file_name(fileName: str, expected: bool) -> None:
    # ACT / ASSERT
    assert is_rectified_2d_file_name(fileName) is expected
