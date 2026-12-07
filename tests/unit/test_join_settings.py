"""The ``soxs-join`` settings give the cut, the scale windows and the limits of the joined spectrum (DY-2368)."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

import soxspipe
from soxspipe.commonutils.join_settings import read_join_settings
from soxspipe.commonutils.log_wavelength_grid import covered_bin_range, grid_step_kms
from soxspipe.commonutils.settings_migration import apply_migration, superseded_defaults
from tests.factories.shipped_settings import shipped_settings

pytestmark = pytest.mark.unit

PACKAGE_DIR = Path(soxspipe.__file__).parent
# HOW MANY TIMES scale-min-bins THE SHIPPED WINDOWS MUST HOLD ON EVERY ARM GRID
BIN_MARGIN = 5


def test_the_shipped_soxs_defaults_give_the_cut_the_windows_and_the_limits_of_the_spec() -> None:
    # ARRANGE
    settings = shipped_settings()

    # ACT
    join = read_join_settings(settings)

    # ASSERT
    assert join.joinWavelengthNm == 844.78
    assert join.scaleWindowsNm == ((836.0, 846.0),)
    assert join.acceptableScaleRange == (0.7, 1.3)


def test_the_shipped_telluric_regions_are_regions_the_vis_response_fit_leaves_out() -> None:
    # ARRANGE
    settings = shipped_settings()
    responseRegions = {tuple(region) for region in settings["soxs-response"]["vis"]["telluric_regions"]}

    # ACT
    join = read_join_settings(settings)

    # ASSERT
    assert join.telluricRegionsNm
    assert set(join.telluricRegionsNm) <= responseRegions


def test_the_scale_windows_lie_outside_the_shipped_telluric_regions() -> None:
    # ARRANGE
    join = read_join_settings(shipped_settings())

    # ACT
    overlaps = [
        (window, region)
        for window in join.scaleWindowsNm
        for region in join.telluricRegionsNm
        if window[0] < region[1] and region[0] < window[1]
    ]

    # ASSERT
    assert overlaps == []


def test_the_shipped_scale_window_holds_the_cut_and_avoids_nir_order_24() -> None:
    # ARRANGE: THE NIR RESPONSE FIT EXTRAPOLATES OVER NIR ORDER 24 BELOW 828.5 NM, SO THE SCALE IS MEASURED ABOVE IT,
    # NEXT TO THE CUT WHERE THE JOINED SPECTRUM TAKES ITS NIR FLUX (DY-2604, DY-2608)
    join = read_join_settings(shipped_settings())

    # ACT
    (lower, upper), *others = join.scaleWindowsNm

    # ASSERT
    assert others == []
    assert lower > 828.5
    assert lower < join.joinWavelengthNm < upper


@pytest.mark.parametrize(("arm", "binning"), [("VIS", 1), ("VIS", 2), ("NIR", 1)])
def test_the_shipped_scale_window_gives_each_arm_grid_the_fewest_bins_with_room_to_mask(arm: str, binning: int) -> None:
    # ARRANGE: THE STEP OF THE ARM GRID COMES FROM THE SHIPPED DETECTOR PARAMETERS, TIMES THE SPECTRAL BINNING
    join = read_join_settings(shipped_settings())
    detectorParams = yaml.safe_load((PACKAGE_DIR / "resources" / "soxs_detector_parameters.yaml").read_text())[arm]
    stepKms = grid_step_kms(detectorParams, binning)

    # ACT
    binCount = 0
    for lower, upper in join.scaleWindowsNm:
        firstIndex, lastIndex = covered_bin_range(lower, upper, stepKms)
        binCount += lastIndex - firstIndex + 1

    # ASSERT: THE JOIN STILL WORKS WHEN MOST OF THE BINS ARE MASKED, IN A TELLURIC REGION OR CLIPPED
    assert binCount >= BIN_MARGIN * join.minBins


def test_x_shooter_default_settings_carry_the_join_block_with_the_same_keys() -> None:
    # ARRANGE
    xshSettings = shipped_settings("xsh_default_settings.yaml")

    # ACT / ASSERT
    assert set(xshSettings["soxs-join"]) == set(shipped_settings()["soxs-join"])


def test_settings_without_the_block_raise_an_error_that_names_it() -> None:
    # ARRANGE
    settings = {key: value for key, value in shipped_settings().items() if key != "soxs-join"}

    # ACT / ASSERT
    with pytest.raises(ValueError, match="soxs-join"):
        read_join_settings(settings)


def test_a_missing_key_raises_an_error_that_names_the_key() -> None:
    # ARRANGE
    settings = shipped_settings()
    del settings["soxs-join"]["scale-windows-nm"]

    # ACT / ASSERT
    with pytest.raises(ValueError, match="scale-windows-nm"):
        read_join_settings(settings)


@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("scale-windows-nm", [[810, 795]]),
        ("scale-windows-nm", []),
        ("telluric-regions-nm", [[772, 758]]),
        ("scale-acceptable-range", [1.3, 0.7]),
        ("scale-acceptable-range", [0, 1.3]),
        ("join-wavelength-nm", -822),
        ("scale-clip-sigma", 0),
        ("scale-clip-iterations", -1),
        ("scale-min-bins", 0),
    ],
)
def test_a_value_that_cannot_work_raises_an_error_that_names_its_key(key: str, value: object) -> None:
    # ARRANGE
    settings = shipped_settings()
    settings["soxs-join"][key] = value

    # ACT / ASSERT
    with pytest.raises(ValueError, match=key):
        read_join_settings(settings)


def test_a_session_yaml_from_before_the_block_gets_it_at_its_defaults_from_the_migration() -> None:
    # ARRANGE: THE SESSION SETTINGS OF A WORKSPACE PREPARED BEFORE THE JOIN
    defaults = shipped_settings()
    session = {key: value for key, value in defaults.items() if key != "soxs-join"}

    # ACT
    migrated = apply_migration(session, defaults, superseded_defaults("soxs")).settings

    # ASSERT
    assert read_join_settings(migrated) == read_join_settings(defaults)


@pytest.mark.parametrize("key", ["scale-clip-iterations", "scale-min-bins"])
@pytest.mark.parametrize("value", [2.5, "5", True])
def test_a_count_that_is_not_a_whole_number_raises_an_error_that_names_its_key(key: str, value: object) -> None:
    # ARRANGE
    settings = shipped_settings()
    settings["soxs-join"][key] = value

    # ACT / ASSERT
    with pytest.raises(ValueError, match=key):
        read_join_settings(settings)


def test_a_whole_number_written_as_a_float_is_accepted_as_a_count() -> None:
    # ARRANGE
    settings = shipped_settings()
    settings["soxs-join"]["scale-min-bins"] = 12.0

    # ACT
    join = read_join_settings(settings)

    # ASSERT
    assert join.minBins == 12


@pytest.mark.parametrize("key", ["scale-windows-nm", "telluric-regions-nm"])
@pytest.mark.parametrize("value", [[["a", "b"]], [[795, 810, 820]], [795, 810], "795-810"])
def test_a_range_list_with_a_malformed_range_raises_an_error_that_names_its_key(key: str, value: object) -> None:
    # ARRANGE
    settings = shipped_settings()
    settings["soxs-join"][key] = value

    # ACT / ASSERT
    with pytest.raises(ValueError, match=key):
        read_join_settings(settings)


@pytest.mark.parametrize("key", ["scale-windows-nm", "telluric-regions-nm", "scale-acceptable-range"])
@pytest.mark.parametrize("value", [[795, float("inf")], [float("nan"), 810]])
def test_a_range_with_a_bound_that_is_not_finite_raises_an_error_that_names_its_key(key: str, value: list) -> None:
    # ARRANGE
    settings = shipped_settings()
    settings["soxs-join"][key] = value if key == "scale-acceptable-range" else [value]

    # ACT / ASSERT
    with pytest.raises(ValueError, match=key):
        read_join_settings(settings)
