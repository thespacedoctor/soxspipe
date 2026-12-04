"""The ``soxs-join`` settings give the cut, the scale windows and the limits of the joined spectrum (DY-2368)."""

from __future__ import annotations

import math
from pathlib import Path

import pytest
import yaml

import soxspipe
from soxspipe.commonutils.join_settings import read_join_settings
from soxspipe.commonutils.settings_migration import apply_migration, superseded_defaults

pytestmark = pytest.mark.unit

PACKAGE_DIR = Path(soxspipe.__file__).parent


def _shipped(fileName: str = "soxs_default_settings.yaml") -> dict:
    return yaml.safe_load((PACKAGE_DIR / fileName).read_text())


def test_the_shipped_soxs_defaults_give_the_cut_the_windows_and_the_limits_of_the_spec() -> None:
    # ARRANGE
    settings = _shipped()

    # ACT
    join = read_join_settings(settings)

    # ASSERT
    assert join.joinWavelengthNm == 844.78
    assert join.scaleWindowsNm == ((836.0, 846.0),)
    assert join.acceptableScaleRange == (0.7, 1.3)


def test_the_shipped_telluric_regions_are_regions_the_vis_response_fit_leaves_out() -> None:
    # ARRANGE
    settings = _shipped()
    responseRegions = {tuple(region) for region in settings["soxs-response"]["vis"]["telluric_regions"]}

    # ACT
    join = read_join_settings(settings)

    # ASSERT
    assert join.telluricRegionsNm
    assert set(join.telluricRegionsNm) <= responseRegions


def test_the_scale_windows_lie_outside_the_shipped_telluric_regions() -> None:
    # ARRANGE
    join = read_join_settings(_shipped())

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
    join = read_join_settings(_shipped())

    # ACT
    (lower, upper), *others = join.scaleWindowsNm

    # ASSERT
    assert others == []
    assert lower > 828.5
    assert lower < join.joinWavelengthNm < upper


def test_the_shipped_scale_window_gives_each_arm_grid_the_fewest_bins_many_times_over() -> None:
    # ARRANGE: THE SOXS ARM GRIDS ARE LOG-LAMBDA, WITH STEPS OF 17.83 KM/S (UV-VIS) AND 13.16 KM/S (NIR)
    join = read_join_settings(_shipped())
    speedOfLightKms = 299792.458

    # ACT
    binsPerArm = {
        arm: sum(math.log(upper / lower) * speedOfLightKms / stepKms for lower, upper in join.scaleWindowsNm)
        for arm, stepKms in (("VIS", 17.83), ("NIR", 13.16))
    }

    # ASSERT: ABOUT 200 UV-VIS AND 271 NIR BINS, SO HALF THE BINS CAN BE MASKED OR CLIPPED AND THE JOIN STILL WORKS
    assert binsPerArm["VIS"] == pytest.approx(199.9, abs=0.5)
    assert binsPerArm["NIR"] == pytest.approx(270.9, abs=0.5)
    assert min(binsPerArm.values()) > 10 * join.minBins


def test_x_shooter_default_settings_carry_no_join_block() -> None:
    # ARRANGE
    settings = _shipped("xsh_default_settings.yaml")

    # ACT / ASSERT
    assert "soxs-join" not in settings


def test_settings_without_the_block_raise_an_error_that_names_it() -> None:
    # ARRANGE
    settings = {key: value for key, value in _shipped().items() if key != "soxs-join"}

    # ACT / ASSERT
    with pytest.raises(ValueError, match="soxs-join"):
        read_join_settings(settings)


def test_a_missing_key_raises_an_error_that_names_the_key() -> None:
    # ARRANGE
    settings = _shipped()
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
    settings = _shipped()
    settings["soxs-join"][key] = value

    # ACT / ASSERT
    with pytest.raises(ValueError, match=key):
        read_join_settings(settings)


def test_a_session_yaml_from_before_the_block_gets_it_at_its_defaults_from_the_migration() -> None:
    # ARRANGE: THE SESSION SETTINGS OF A WORKSPACE PREPARED BEFORE THE JOIN
    defaults = _shipped()
    session = {key: value for key, value in defaults.items() if key != "soxs-join"}

    # ACT
    migrated = apply_migration(session, defaults, superseded_defaults("soxs")).settings

    # ASSERT
    assert read_join_settings(migrated) == read_join_settings(defaults)


@pytest.mark.parametrize("key", ["scale-clip-iterations", "scale-min-bins"])
@pytest.mark.parametrize("value", [2.5, "5", True])
def test_a_count_that_is_not_a_whole_number_raises_an_error_that_names_its_key(key: str, value: object) -> None:
    # ARRANGE
    settings = _shipped()
    settings["soxs-join"][key] = value

    # ACT / ASSERT
    with pytest.raises(ValueError, match=key):
        read_join_settings(settings)


def test_a_whole_number_written_as_a_float_is_accepted_as_a_count() -> None:
    # ARRANGE
    settings = _shipped()
    settings["soxs-join"]["scale-min-bins"] = 12.0

    # ACT
    join = read_join_settings(settings)

    # ASSERT
    assert join.minBins == 12


@pytest.mark.parametrize("key", ["scale-windows-nm", "telluric-regions-nm"])
@pytest.mark.parametrize("value", [[["a", "b"]], [[795, 810, 820]], [795, 810], "795-810"])
def test_a_range_list_with_a_malformed_range_raises_an_error_that_names_its_key(key: str, value: object) -> None:
    # ARRANGE
    settings = _shipped()
    settings["soxs-join"][key] = value

    # ACT / ASSERT
    with pytest.raises(ValueError, match=key):
        read_join_settings(settings)


@pytest.mark.parametrize("key", ["scale-windows-nm", "telluric-regions-nm", "scale-acceptable-range"])
@pytest.mark.parametrize("value", [[795, float("inf")], [float("nan"), 810]])
def test_a_range_with_a_bound_that_is_not_finite_raises_an_error_that_names_its_key(key: str, value: list) -> None:
    # ARRANGE
    settings = _shipped()
    settings["soxs-join"][key] = value if key == "scale-acceptable-range" else [value]

    # ACT / ASSERT
    with pytest.raises(ValueError, match=key):
        read_join_settings(settings)
